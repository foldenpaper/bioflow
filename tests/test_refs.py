"""Reference library: parsing PubMed/Crossref/BibTeX/RIS, citations in text, checks, insert, export, Zotero."""
import json
import threading
import urllib.request

import pytest

from bioflow import cli, notebook as nb, paper, refs

XML = """<PubmedArticleSet><PubmedArticle><MedlineCitation><PMID>30954476</PMID><Article>
<Journal><JournalIssue><Volume>8</Volume><Issue>4</Issue><PubDate><Year>2019</Year></PubDate></JournalIssue>
<ISOAbbreviation>Cell Syst</ISOAbbreviation></Journal>
<ArticleTitle>Scrublet: Computational Identification of Cell Doublets in Single-Cell Transcriptomic Data.</ArticleTitle>
<Pagination><MedlinePgn>281-291.e9</MedlinePgn></Pagination>
<Abstract><AbstractText>Single-cell RNA-sequencing has become a widely used method. Doublets can confound
clustering; Scrublet identifies doublets in single-cell transcriptomic data.</AbstractText></Abstract>
<AuthorList><Author><LastName>Wolock</LastName><Initials>SL</Initials></Author>
<Author><LastName>Lopez</LastName><Initials>R</Initials></Author><Author><LastName>Klein</LastName><Initials>AM</Initials></Author></AuthorList>
</Article></MedlineCitation><PubmedData><ArticleIdList><ArticleId IdType="pubmed">30954476</ArticleId>
<ArticleId IdType="doi">10.1016/j.cels.2018.11.005</ArticleId></ArticleIdList>
<ReferenceList><Reference><ArticleIdList><ArticleId IdType="doi">10.1101/570614</ArticleId></ArticleIdList></Reference></ReferenceList>
</PubmedData></PubmedArticle></PubmedArticleSet>"""

SCRUBLET = refs.parse_pubmed_xml(XML)[0]
SQUAIR = {"pmid": "34584091", "doi": "10.1038/s41467-021-25960-2", "year": "2021", "journal": "Nat Commun",
          "title": "Confronting false discoveries in single-cell differential expression",
          "authors": ["Squair JW", "Gautier M"], "abstract": "Pseudobulk methods avoid false discoveries in "
          "differential expression between conditions; cell-level tests are biased.", "type": "article"}


@pytest.fixture
def online(monkeypatch):
    """PubMed / Crossref answered from the two records above."""
    recs = [SCRUBLET, SQUAIR]
    monkeypatch.setattr(refs, "fetch_pubmed", lambda ids: [dict(r) for r in recs if r["pmid"] in map(str, ids)])
    monkeypatch.setattr(refs, "fetch_doi", lambda d: next((dict(r) for r in recs if r["doi"] == refs.norm_doi(d)), None))
    monkeypatch.setattr(refs, "search_title", lambda t: None)


def _proj(tmp_path):
    p = tmp_path / "dss"
    p.mkdir(parents=True)
    (p / "project.json").write_text("{}")
    return p


def test_parse_pubmed_takes_the_articles_own_doi_not_a_cited_one():
    e = SCRUBLET
    assert e["doi"] == "10.1016/j.cels.2018.11.005" and e["pmid"] == "30954476"
    assert e["authors"][0] == "Wolock SL" and e["year"] == "2019" and e["pages"] == "281-291.e9"
    assert not e["title"].endswith(".") and "Doublets" in e["abstract"]


def test_crossref_record():
    m = {"DOI": "10.1101/2020.01.01.1", "type": "posted-content", "title": ["A preprint"],
         "author": [{"family": "Doe", "given": "Jane Q."}], "posted": {"date-parts": [[2020, 1, 2]]},
         "institution": [{"name": "bioRxiv"}], "abstract": "<jats:p>Abstract Something.</jats:p>"}
    e = refs.parse_crossref(m)
    assert e["authors"] == ["Doe JQ"] and e["year"] == "2020" and e["type"] == "preprint"
    assert e["journal"] == "bioRxiv" and e["abstract"] == "Something."


def test_add_dedups_and_keys(tmp_path, online):
    p = _proj(tmp_path)
    a = refs.add(p, ["30954476", "doi:10.1038/S41467-021-25960-2"])
    assert [e["key"] for e in a] == ["wolock2019scrublet", "squair2021confronting"]
    assert all(e["verification"]["status"] == "verified" for e in a)
    again = refs.add(p, ["https://doi.org/10.1016/j.cels.2018.11.005"])
    assert again[0]["key"] == "wolock2019scrublet" and len(refs.library(p)) == 2
    with pytest.raises(LookupError):
        refs.add(p, ["12345678"])  # not in PubMed: nothing invented
    with pytest.raises(ValueError):
        refs.add(p, ["Smith et al. 2020"])


def test_library_is_shared_by_subtopics(tmp_path, online):
    p = _proj(tmp_path)
    t = p / "topics" / "neutro"
    t.mkdir(parents=True)
    (t / "project.json").write_text("{}")
    refs.add(t, ["30954476"])
    assert refs.folder(t) == p / "literature" and refs.by_key(p)["wolock2019scrublet"]


def test_verify_finds_mismatch_and_fills_offline_entries(tmp_path, online):
    p = _proj(tmp_path)
    refs.upsert(p, [{"pmid": "30954476", "title": "A different paper about livers", "year": "2019", "authors": ["Wolock S"]},
                    {"doi": "10.1038/s41467-021-25960-2", "title": "Confronting false discoveries in single-cell "
                     "differential expression", "authors": ["Squair J"], "year": "2021"},
                    {"pmid": "99999999", "title": "Made up", "year": "2020"}], "test")
    st = {e["title"][:9]: e["verification"] for e in refs.verify(p)}
    assert st["A differe"]["status"] == "mismatch" and "title differs" in st["A differe"]["notes"]
    assert st["Confronti"]["status"] == "verified"
    assert st["Made up"]["status"] == "not_found"
    sq = next(e for e in refs.library(p) if e.get("doi", "").startswith("10.1038"))
    assert sq["pmid"] == "34584091" and sq["abstract"]  # filled from the authority


def test_offline_import_marks_unchecked(tmp_path):
    p = _proj(tmp_path)
    (p / "literature").mkdir()
    (p / "literature" / "papers.json").write_text(json.dumps({"query": "x", "reviews": [
        {"pmid": "30954476", "title": "Scrublet", "authors": "Wolock SL, Lopez R, Klein AM", "year": "2019",
         "journal": "Cell Syst", "doi": "10.1016/j.cels.2018.11.005", "found_by": "bioflow.search"}]}))
    e = refs.import_papers_json(p)[0]
    assert e["verification"]["status"] == "unchecked" and e["authors"] == ["Wolock SL", "Lopez R", "Klein AM"]
    c = refs.import_cards(p, {"doublet_scrublet"})  # offline: the card's own words, unchecked
    assert c[0]["key"] == "wolock2019scrublet" and len(refs.library(p)) == 1  # same DOI: merged


MD = """# T

## Introduction

Doublets confound clustering (Wolock et al., 2019; doi:10.1016/j.cels.2018.11.005). Pseudobulk avoids false discoveries PMID 34584091.

Cells were filtered as before [@wolock2019scrublet]. Then e.g. this [@nobody2020x; @squair2021confronting] and [3].

| a | [1] |

## References

<!-- refs: numbered -->

- GSE1: https://example.org
"""


def test_normalize_check_render(tmp_path, online):
    p = _proj(tmp_path)
    refs.add(p, ["30954476", "34584091"])
    md, missing = refs.normalize(MD, refs.library(p))
    assert "Doublets confound clustering [@wolock2019scrublet]." in md
    assert "false discoveries [@squair2021confronting]." in md and not missing
    res = refs.check(p, md)
    assert res["not_in_library"] == ["@nobody2020x"] and res["numbered"] == ["3"]  # the table's [1] is ignored
    assert len(res["needs_judgement"]) == 4 and not res["raw_ids"]
    out = refs.render(md, refs.library(p))
    assert "clustering [1]." in out and "discoveries [2]." in out and "this [2,3]" in out
    ref = out.split("## References")[1]
    assert ref.strip().startswith("1. Wolock SL, Lopez R, Klein AM. Scrublet") and "3. @nobody2020x UNVERIFIED" in ref
    assert "- GSE1: https://example.org" in ref and "et al.." not in out


def test_judge_and_support(tmp_path, online):
    p = _proj(tmp_path)
    refs.add(p, ["30954476", "34584091"])
    md = refs.normalize(MD, refs.library(p))[0]
    pend = refs.pending_support(p, md)
    first = next(x for x in pend if x["key"] == "wolock2019scrublet" and "Doublets" in x["sentence"])
    assert first["overlap"] > 0.5 and "Doublets" in first["abstract"]
    refs.judge(p, "wolock2019scrublet", "Doublets confound", "supports", md=md)
    refs.judge(p, "wolock2019scrublet", "filtered as before", "no", note="Scrublet is not a QC filter", md=md)
    with pytest.raises(ValueError):
        refs.judge(p, "squair2021confronting", "zzz", "supports", md=md)
    res = refs.check(p, md)
    assert len(res["unsupported"]) == 1 and "not a QC filter" in res["unsupported"][0]
    assert len(res["needs_judgement"]) == 2
    s = refs.summary(p, md)["cited"]
    assert s[0]["key"] == "wolock2019scrublet" and s[0]["support"] == {"supports": 1, "no": 1}
    assert s[2]["status"] == "missing"


def test_insert():
    md = "# T\n\nA claim here. Another claim.\n"
    out = refs.insert(md, 1, ["a1"], after="A claim here")
    assert "A claim here [@a1]. Another claim." in out
    out = refs.insert(out, 1, ["b2", "a1"], after="A claim here")
    assert "A claim here [@a1; @b2]." in out
    out = refs.insert(out, 1, ["c3"])
    assert out.rstrip().endswith("Another claim [@c3].")
    out = refs.insert("# T\n\nOne. Two.\n", 1, ["d4"], after="One.")  # selection ends with the full stop
    assert "One [@d4]. Two." in out


def test_bibtex_ris_roundtrip(tmp_path, online):
    p = _proj(tmp_path)
    refs.add(p, ["30954476", "34584091"])
    refs.upsert(p, [{"title": "Unchecked thing", "authors": ["Doe J"], "year": "2020"}], "test")
    bib = refs.export(p, "bib").read_text()
    assert "@article{wolock2019scrublet," in bib and "author = {Wolock, S. L. and Lopez, R. and Klein, A. M.}" in bib
    assert "pages = {281--291.e9}" in bib and "UNVERIFIED (unchecked)" in bib
    ris = refs.export(p, "ris").read_text()
    assert "TY  - JOUR" in ris and "AU  - Wolock, S. L." in ris and "AN  - PMID:30954476" in ris
    back_b, back_r = refs.parse_bibtex(bib), refs.parse_ris(ris)
    for back in (back_b, back_r):
        w = next(e for e in back if e["key"] == "wolock2019scrublet")
        assert w["authors"][:2] == ["Wolock SL", "Lopez R"] and w["doi"] == "10.1016/j.cels.2018.11.005"
        assert w["pmid"] == "30954476" and w["pages"] == "281-291.e9"
    q = _proj(tmp_path / "q")
    (tmp_path / "z.ris").write_text(ris)
    assert len(refs.import_file(q, tmp_path / "z.ris")) == 3
    cited = refs.export(p, "bib", cited_md="x [@squair2021confronting] y [@wolock2019scrublet]", out=tmp_path / "c.bib")
    assert cited.read_text().index("squair") < cited.read_text().index("wolock")


class _Resp:
    def __init__(self, data):
        self.data = data

    def json(self):
        return self.data

    def raise_for_status(self):
        pass


class _Zotero:
    def __init__(self):
        self.posted = []

    def post(self, url, json, headers, timeout):
        assert headers["Zotero-API-Key"] == "k" and url.endswith("/users/1/items")
        self.posted += json
        return _Resp({"successful": {str(i): {"key": f"Z{i}"} for i in range(len(json))}})

    def get(self, url, params, headers, timeout):
        return _Resp([{"data": {"itemType": "journalArticle", "title": "From Zotero", "date": "2018-03-01",
                                "creators": [{"creatorType": "author", "lastName": "Roe", "firstName": "Ann B"}],
                                "DOI": "10.1/XYZ", "extra": "PMID: 111111\nCitation Key: roe2018zot", "key": "ZZ"}},
                      {"data": {"itemType": "attachment", "title": "pdf"}}])


def test_zotero(tmp_path, online, monkeypatch):
    p = _proj(tmp_path)
    refs.add(p, ["30954476"])
    with pytest.raises(RuntimeError):
        refs.zotero_push(p)
    monkeypatch.setenv("ZOTERO_API_KEY", "k")
    monkeypatch.setenv("ZOTERO_LIBRARY", "users/1")
    z = _Zotero()
    assert refs.zotero_push(p, "COLL", session=z) == {"pushed": 1, "already": 0}
    it = z.posted[0]
    assert it["itemType"] == "journalArticle" and it["creators"][0] == {"creatorType": "author", "lastName": "Wolock",
                                                                         "firstName": "SL"}
    assert it["collections"] == ["COLL"] and "Citation Key: wolock2019scrublet" in it["extra"]
    assert refs.zotero_push(p, session=z)["pushed"] == 0  # already has a zotero_key
    got = refs.zotero_pull(p, session=z)
    assert len(got) == 1 and got[0]["key"] == "roe2018zot" and got[0]["authors"] == ["Roe AB"]
    assert got[0]["verification"]["status"] == "unchecked" and got[0]["doi"] == "10.1/xyz"


REPORT = """# DSS colitis

## 1. Background
Colitis is common.

## 3. Methods

- Doublets were removed with Scrublet (Wolock et al., Cell Systems, 2019; doi:10.1016/j.cels.2018.11.005). Card `doublet_scrublet`.

## 4. Results

Neutrophils rose.

## References
<!-- AGENT: numbered, verified -->

- GSE1: https://example.org
"""


def test_paper_draft_cite_check_and_page(tmp_path, online, monkeypatch):
    p = _proj(tmp_path)
    (p / "report").mkdir()
    (p / "report" / "report.md").write_text(REPORT)
    paper.draft(p)
    v1 = paper.text(p)
    assert "Scrublet [@wolock2019scrublet]." in v1  # the card source became a citation
    assert "<!-- refs:" in v1 and "- GSE1: https://example.org" in v1 and "AGENT: numbered" not in v1
    i = next(k for k, x in enumerate(paper.paragraphs(v1)) if x.startswith("Colitis"))
    v = paper.cite(p, i, ["34584091"], after="Colitis is common", by="user")
    assert v["v"] == 2 and "Colitis is common [@squair2021confronting]." in paper.text(p)
    res = paper.check(p)
    assert res["cite_not_in_library"] == [] and len(res["cite_needs_judgement"]) == 2
    st = paper.state(p)
    assert [r["key"] for r in st["refs"]["cited"]] == ["squair2021confronting", "wolock2019scrublet"]

    # page endpoint: cite by key, verify
    srv = nb_server(tmp_path, monkeypatch)
    try:
        def post(path, body):
            req = urllib.request.Request(srv + path, json.dumps(body).encode(), {"Content-Type": "application/json"})
            return json.loads(urllib.request.urlopen(req).read())
        j = next(k for k, x in enumerate(paper.paragraphs(paper.text(p))) if x.startswith("Neutrophils"))
        out = post("/api/paper/cite", {"project": "dss", "para": j, "ids": "wolock2019scrublet",
                                       "after": "", "expect": paper.paragraphs(paper.text(p))[j]})
        assert out["ok"] and "Neutrophils rose [@wolock2019scrublet]." in paper.text(p)
        assert post("/api/paper/verify", {"project": "dss"})["ok"]
    finally:
        srv.shutdown_fn()

    # export renders the numbers (pandoc may be missing: only the text transform is tested)
    out = refs.render(paper.text(p), refs.library(p))
    assert "Colitis is common [1]." in out and "1. Squair JW" in out


def nb_server(tmp_path, monkeypatch):
    from http.server import ThreadingHTTPServer
    from bioflow import notebook_server
    H = notebook_server.make_handler(tmp_path) if hasattr(notebook_server, "make_handler") else None
    if H is None:
        pytest.skip("no handler factory")
    s = ThreadingHTTPServer(("127.0.0.1", 0), H)
    threading.Thread(target=s.serve_forever, daemon=True).start()

    class U(str):
        pass
    u = U(f"http://127.0.0.1:{s.server_address[1]}")
    u.shutdown_fn = s.shutdown
    return u


def test_cli(tmp_path, online, capsys, monkeypatch):
    p = _proj(tmp_path)
    cli.main(["refs", "add", str(p), "30954476"])
    assert "wolock2019scrublet" in capsys.readouterr().out
    cli.main(["refs", "export", str(p), "--to", "ris"])
    assert (p / "literature" / "library.ris").exists()
