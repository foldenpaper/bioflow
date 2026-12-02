"""Paper: draft from the report, comments anchored to text, revisions as new versions, web endpoints."""
import json
import threading
import urllib.request

import pytest

from bioflow import cli, edits, notebook as nb, paper

REPORT = """# DSS colitis

Topic: DSS · Date: 2026-11-28

## Summary
<!-- AGENT: summary -->

## 1. Background
Colitis is common.

## 2. Data

| Dataset | Modality |
|---|---|
| GSE1 | scRNA-seq |

## 3. Methods

- scRNA-seq: cells were filtered by MAD. Card `qc_mad_filtering`.

## 4. Results

Neutrophils rose from 2.1% to 9.8% of cells.

![Figure GSE1](../results/figures/Figure_GSE1.png)

*Figure GSE1.* a, UMAP. b, composition.

## 5. Key findings and candidate targets

| Rank | Gene |
|---|---|
| 1 | Thbs1 |

## 6. Limitations

- GSE1: 2 replicates in the smallest group; DE is exploratory.

## References
- GSE1: https://example.org
"""


def _topic(tmp_path):
    p = tmp_path / "dss"
    p.mkdir()
    (p / "project.json").write_text(json.dumps({"topic": "DSS colitis"}), encoding="utf-8")
    nb.init_notebook(p, [])
    (p / "report").mkdir()
    (p / "report" / "report.md").write_text(REPORT, encoding="utf-8")
    return p


def test_draft_comment_revise(tmp_path):
    p = _topic(tmp_path)
    f = paper.draft(p)
    md = f.read_text(encoding="utf-8")
    heads = [x for x in paper.paragraphs(md) if x.startswith("## ")]
    assert heads == ["## " + s for s in paper.SECTIONS]
    assert "Neutrophils rose from 2.1% to 9.8% of cells." in md and "Colitis is common." in md
    assert "](../../results/figures/Figure_GSE1.png)" in md  # path fixed for paper/versions/
    assert "**Figure GSE1.** a, UMAP. b, composition." in md and "Thbs1" in md
    with pytest.raises(FileExistsError):
        paper.draft(p)

    paras = paper.paragraphs(md)
    i = next(k for k, x in enumerate(paras) if x.startswith("Neutrophils"))
    with pytest.raises(ValueError):
        paper.add_comment(p, i, "x", quote="not there")
    c1 = paper.add_comment(p, i, "give the replicate n", quote="rose from 2.1% to 9.8%")
    c2 = paper.add_comment(p, 0, "shorter title")
    assert [c["id"] for c in paper.open_comments(p)] == ["c1", "c2"]
    txt = paper.comments_text(p)
    assert "[c1] open" in txt and "“rose from 2.1% to 9.8%”" in txt and f"paragraph {i}: Neutrophils" in txt

    # agent revision: the quoted text survives, so c1 still anchors; c2's paragraph (title) changes
    paras[i] = "Intro sentence. Neutrophils rose from 2.1% to 9.8% of cells (n = 3 mice per group)."
    paras[0] = "# DSS colitis neutrophils"
    v = paper.save_version(p, paper.join(paras), note="per comments", done=["c2"], replies={"c1": "added n"})
    assert v["v"] == 2 and v["addressed"] == ["c2"] and paper.meta(p)["current"] == 2
    assert paper.version_path(p, 1).read_text(encoding="utf-8") == md  # old version kept
    st = paper.state(p)
    a = {c["id"]: c for c in st["comments"]}
    assert a["c1"]["anchor"] == i and a["c1"]["status"] == "open" and a["c1"]["reply"] == "added n"
    assert a["c2"]["status"] == "done" and a["c2"]["resolved_in"] == 2
    with pytest.raises(ValueError):
        paper.save_version(p, paper.text(p))  # no change
    with pytest.raises(KeyError):
        paper.save_version(p, paper.text(p) + "x", done=["c9"])
    assert paper.meta(p)["current"] == 2  # a refused save writes nothing

    # the user rewrites a paragraph in the page; a stale edit is refused
    with pytest.raises(ValueError):
        paper.edit_paragraph(p, i, "old text", "new")
    paper.edit_paragraph(p, i, paras[i], "Neutrophils increased (n = 3 per group).")
    assert paper.meta(p)["versions"][-1]["by"] == "user"
    assert paper.state(p)["comments"][0]["anchor"] is None  # its quoted text is gone
    d = paper.state(p, compare=2)["diff"]
    chg = next(x for x in d if x["op"] == "~")
    assert ("+", "increased") in chg["runs"] and any(o == "-" for o, _ in chg["runs"])
    assert any(l.startswith("+Neutrophils increased") for l in paper.diff(p))
    r = paper.request_revision(p)
    assert r["comments"] == ["c1"]
    paper.save_version(p, paper.text(p) + "\nMore.\n", done=["c1"])
    assert paper.meta(p)["request"] is None and paper.open_comments(p) == []
    s = nb.summarize(p)["paper"]
    assert s["current"] == 4 and s["open"] == 0 and s["closed"] == 2
    res = paper.check(p)
    assert res["agent_items"] and res["open_comments"] == []


def test_paper_web_and_cli(tmp_path, monkeypatch, capsys):
    from http.server import ThreadingHTTPServer
    from bioflow import notebook_server
    p = _topic(tmp_path)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{srv.server_address[1]}"

    def post(path, body):
        req = urllib.request.Request(url + path, method="POST", data=json.dumps(dict(project="dss", **body)).encode(),
                                     headers={"Content-Type": "application/json"})
        try:
            return json.load(urllib.request.urlopen(req))
        except urllib.error.HTTPError as e:
            return json.load(e)
    try:
        assert json.load(urllib.request.urlopen(url + "/api/paper?project=dss"))["exists"] is False
        st = post("/api/paper/draft", {})
        assert st["v"] == 1 and st["exists"]
        i = next(k for k, x in enumerate(st["paragraphs"]) if x.startswith("Neutrophils"))
        st = post("/api/paper/comment", {"para": i, "quote": "9.8%", "text": "check this number"})
        assert st["comments"][0]["anchor"] == i
        assert "error" in post("/api/paper/comment", {"para": i, "quote": "nope", "text": "x"})
        st = post("/api/paper/request", {})
        assert st["meta"]["request"]["comments"] == ["c1"]
        st = post("/api/paper/para", {"para": i, "expect": st["paragraphs"][i], "text": "Neutrophils rose to 9.8%."})
        assert st["meta"]["current"] == 2
        old = json.load(urllib.request.urlopen(url + "/api/paper?project=dss&v=1&compare="))
        assert old["v"] == 1 and "Neutrophils rose from" in "\n".join(old["paragraphs"])
    finally:
        srv.shutdown()
    E = edits.load(p)
    assert [e["item"] for e in E] == ["论文", "论文批注", "论文", "论文正文"]
    assert E[3]["before"].startswith("Neutrophils rose from") and E[3]["after"] == "Neutrophils rose to 9.8%."

    monkeypatch.setenv("BIOFLOW_PROJECTS", str(tmp_path))
    cli.main(["paper", "comments", "dss"])
    assert "[c1] open" in capsys.readouterr().out
    work = tmp_path / "work.md"
    work.write_text(paper.text(p).replace("Neutrophils rose to 9.8%.", "Neutrophils rose to 9.8% (Table 1)."), encoding="utf-8")
    cli.main(["paper", "save", "dss", str(work), "--done", "c1", "--reply", "c1=checked against the table"])
    assert "saved v003" in capsys.readouterr().out
    assert paper.comments(p)[0]["reply"] == "checked against the table" and paper.meta(p)["request"] is None
    cli.main(["paper", "history", "dss"])
    assert "closed c1" in capsys.readouterr().out


def test_version_conflict_after_insert_and_wontfix(tmp_path):
    from bioflow import paper
    from bioflow.project import init_project
    import pytest

    p = init_project("edits", tmp_path)
    (p / "report/report.md").parent.mkdir(exist_ok=True)
    (p / "report/report.md").write_text("# Draft\n\n## Results\n\nObserved result.\n")
    paper.draft(p)
    initial = paper.paragraphs(paper.text(p))
    i = next(i for i, s in enumerate(initial) if "Observed result" in s)
    c = paper.add_comment(p, i, "Clarify source", quote="Observed result")
    revised = paper.text(p).replace("Observed result.", "Inserted paragraph.\n\nObserved result.")
    paper.save_version(p, revised, wontfix=[c["id"]], replies={c["id"]: "Existing source retained."})
    with pytest.raises(ValueError, match="changed"):
        paper.edit_paragraph(p, i, initial[i], "stale replacement")
    assert paper.comments(p)[0]["status"] == "wontfix"
    assert "Existing source retained" in str(paper.comments(p)[0])
    assert paper.anchor(c, paper.paragraphs(revised), 2) == i + 1
    removed = revised.replace("Observed result.", "")
    paper.save_version(p, removed)
    assert paper.anchor(c, paper.paragraphs(paper.text(p)), 3) is None
