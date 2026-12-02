"""Reference library and citation checks for reports and papers.

One library per big project, shared by its sub-topics:

    <big project>/literature/
        library.json     every reference: key, PMID, DOI, title, authors, year, journal, abstract,
                         found_by, verification (verified / mismatch / not_found / unchecked)
        support.json     per citation sentence: does the paper support it (supports / partial / no),
                         who judged, note

Text cites with pandoc keys, `[@wolock2019scrublet]` or `[@a; @b]`. Versions keep the keys; the
page and the export number them in order of first use (Vancouver) and write the References section.

    python -m bioflow refs add <project> 30954476 10.1038/s41467-021-25960-2   # fetched, so verified
    python -m bioflow refs import <project> [file.bib|file.ris]                 # default: papers.json
    python -m bioflow refs verify <project>                                     # re-check every entry
    python -m bioflow refs check <topic>          # citations in the paper: real, in library, supported
    python -m bioflow refs support <topic>        # sentence + abstract pairs waiting for a judgement
    python -m bioflow refs judge <topic> <key> "<sentence words>" supports|partial|no --note …
    python -m bioflow refs export <project> --to bib|ris [--cited <topic>]
    python -m bioflow refs zotero push|pull <project> [--collection KEY]       # needs ZOTERO_API_KEY

"Real" is decided by PubMed or Crossref, never by the agent's memory: an entry is `verified` only
when its PMID or DOI resolves and the title (and first author, year) match what was recorded.
Whether a paper supports a sentence needs reading: the check gives a word-overlap hint and the
abstract; an agent (or the user) records the judgement, which the check then reports.
"""
from __future__ import annotations

import difflib
import hashlib
import json
import os
import re
import time
import unicodedata
import xml.etree.ElementTree as ET
from datetime import datetime
from pathlib import Path
from zoneinfo import ZoneInfo

import requests

LIB = "library.json"
SUPPORT = "support.json"
STATUS = ("verified", "mismatch", "not_found", "unchecked")
VERDICTS = ("supports", "partial", "no")
CITE = re.compile(r"\[(@[^\[\]]+?)\]")        # [@a] or [@a; @b] or [@a, p. 3]
KEY = re.compile(r"@([A-Za-z0-9_:\-.]+[A-Za-z0-9_])")
RAW_ID = re.compile(r"\b(?:PMID:?\s*(\d{5,9})|doi:\s*(10\.\d{4,9}/[^\s;,)\]]+))", re.I)
NUMBERED = re.compile(r"(?<![\w\]])\[(\d{1,3}(?:\s*[,–-]\s*\d{1,3})*)\](?!\()")
STOP = set("""a an the of in on and or for to with by from at as is are was were be been this that these
those it its into than then their our we which who also not no but can may might via using based
increase increased decrease decreased high higher low lower cell cells study studies shown show""".split())
UA = {"User-Agent": "bioflow-refs/1 (reference check)"}


def _now() -> str:
    from .notebook import TZ
    return datetime.now(ZoneInfo(TZ)).strftime("%Y-%m-%d %H:%M:%S")


# ---------------------------------------------------------------- storage
def folder(project) -> Path:
    from .project import program_of
    return program_of(Path(project)) / "literature"


def _read(f: Path, default):
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else default


def _write(f: Path, obj) -> None:
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(obj, ensure_ascii=False, indent=1) + "\n", encoding="utf-8")


def library(project) -> list[dict]:
    return _read(folder(project) / LIB, [])


def _save(project, lib: list[dict]) -> None:
    _write(folder(project) / LIB, lib)


def by_key(project) -> dict[str, dict]:
    return {e["key"]: e for e in library(project)}


def norm_doi(doi) -> str:
    d = str(doi or "").strip().lower()
    for pre in ("https://doi.org/", "http://doi.org/", "https://dx.doi.org/", "doi.org/", "doi:"):
        d = d.removeprefix(pre)
    return d.rstrip(".")


def norm_title(t) -> str:
    return re.sub(r"[^a-z0-9]+", "", unicodedata.normalize("NFKD", str(t or "")).lower())


def find(lib: list[dict], e: dict) -> dict | None:
    """The library entry for the same paper: same DOI, PMID or normalized title."""
    doi, pmid, t = norm_doi(e.get("doi")), str(e.get("pmid") or ""), norm_title(e.get("title"))
    for x in lib:
        if (doi and norm_doi(x.get("doi")) == doi) or (pmid and str(x.get("pmid") or "") == pmid) \
                or (len(t) > 20 and norm_title(x.get("title")) == t):
            return x
    return None


def make_key(e: dict, taken) -> str:
    """firstauthor + year + first content word of the title: wolock2019scrublet."""
    au = (e.get("authors") or [""])[0]
    fam = unicodedata.normalize("NFKD", au.split(",")[0].split(" ")[0] if "," in au else au.split(" ")[0])
    fam = re.sub(r"[^a-z]", "", fam.lower()) or "anon"
    word = next((w for w in re.findall(r"[a-z0-9]+", norm_words(e.get("title"))) if w not in STOP and len(w) > 2), "")
    base = f"{fam}{e.get('year') or ''}{word}"
    key, i = base, 0
    while key in taken:
        i += 1
        key = base + "abcdefghijklmnopqrstuvwxyz"[i - 1] if i <= 26 else f"{base}{i}"
    return key


def norm_words(t) -> str:
    return unicodedata.normalize("NFKD", str(t or "")).encode("ascii", "ignore").decode().lower()


# ---------------------------------------------------------------- fetch from the authorities
_LAST = [0.0]


def _get(url: str, **params) -> requests.Response:
    if os.environ.get("BIOFLOW_OFFLINE"):
        raise requests.ConnectionError("BIOFLOW_OFFLINE is set")
    key = os.environ.get("NCBI_API_KEY")
    if "eutils" in url:
        params.setdefault("tool", "bioflow")
        if key:
            params["api_key"] = key
    wait = (0.11 if key else 0.35) - (time.time() - _LAST[0])
    if wait > 0:
        time.sleep(wait)
    for attempt in range(3):
        r = requests.get(url, params=params, headers=UA, timeout=30)
        _LAST[0] = time.time()
        if r.status_code == 429 or r.status_code >= 500:
            time.sleep(1 + attempt)
            continue
        return r
    return r


EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"


def _txt(el) -> str:
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip() if el is not None else ""


def parse_pubmed_xml(xml: str) -> list[dict]:
    out = []
    for art in ET.fromstring(xml).iter("PubmedArticle"):
        mc = art.find("MedlineCitation")
        a = mc.find("Article")
        # the article's own ids only: ReferenceList further down carries the ids of papers it cites
        ids = {i.get("IdType"): (i.text or "").strip() for i in art.findall("PubmedData/ArticleIdList/ArticleId")}
        if not ids.get("doi"):
            ids["doi"] = next(((x.text or "").strip() for x in a.findall("ELocationID")
                               if x.get("EIdType") == "doi"), "")
        authors = []
        for au in a.iter("Author"):
            last, ini = au.findtext("LastName"), au.findtext("Initials")
            if last:
                authors.append(f"{last} {ini or ''}".strip())
            elif au.findtext("CollectiveName"):
                authors.append(au.findtext("CollectiveName"))
        ji = a.find("Journal/JournalIssue")
        year = ji.findtext("PubDate/Year") or (ji.findtext("PubDate/MedlineDate") or "")[:4] if ji is not None else ""
        abstract = " ".join(_txt(t) for t in a.iter("AbstractText"))
        out.append({"pmid": mc.findtext("PMID"), "doi": norm_doi(ids.get("doi")), "pmcid": ids.get("pmc", ""),
                    "title": _txt(a.find("ArticleTitle")).rstrip("."), "authors": authors,
                    "year": year, "journal": a.findtext("Journal/ISOAbbreviation") or a.findtext("Journal/Title") or "",
                    "volume": ji.findtext("Volume") or "" if ji is not None else "",
                    "issue": ji.findtext("Issue") or "" if ji is not None else "",
                    "pages": a.findtext("Pagination/MedlinePgn") or "", "abstract": abstract,
                    "retracted": (
                        any(x.text == "Retracted Publication" for x in a.iter("PublicationType"))
                        or any(x.get("RefType") == "RetractionIn" for x in mc.iter("CommentsCorrections"))
                    ),
                    "corrected": any(
                        x.get("RefType") in ("ErratumIn", "CorrectedandRepublishedIn")
                        for x in mc.iter("CommentsCorrections")
                    ),
                    "type": "article"})
    return out


def fetch_pubmed(pmids) -> list[dict]:
    pmids = [str(p) for p in pmids if str(p).strip()]
    if not pmids:
        return []
    r = _get(f"{EUTILS}/efetch.fcgi", db="pubmed", id=",".join(pmids), retmode="xml")
    r.raise_for_status()
    return parse_pubmed_xml(r.text)


def pmid_for_doi(doi: str) -> str:
    r = _get(f"{EUTILS}/esearch.fcgi", db="pubmed", term=f"{doi}[aid]", retmode="json")
    ids = r.json().get("esearchresult", {}).get("idlist", []) if r.ok else []
    return ids[0] if len(ids) == 1 else ""


def _initials(given: str) -> str:
    return "".join(x[0].upper() for x in re.split(r"[\s.\-]+", given or "") if x)


def parse_crossref(m: dict) -> dict:
    au = [f"{a.get('family', '')} {_initials(a.get('given', ''))}".strip() or a.get("name", "")
          for a in m.get("author", [])]
    dp = (m.get("published-print") or m.get("published-online") or m.get("issued") or m.get("posted") or {})
    year = str((dp.get("date-parts") or [[""]])[0][0] or "")
    abstract = re.sub(r"<[^>]+>", " ", m.get("abstract", "") or "")
    updated = {x.get("type") for x in (m.get("updated-by") or []) if isinstance(x, dict)}
    relation = m.get("relation") or {}
    return {"retracted": bool(m.get("is-retracted") or relation.get("is-retracted-by") or "retraction" in updated),
            "corrected": bool(relation.get("is-corrected-by") or "correction" in updated or "erratum" in updated),
            "update_notice": [x.get("type") for x in (m.get("update-to") or []) if isinstance(x, dict)],
            "doi": norm_doi(m.get("DOI")), "title": " ".join(m.get("title") or [""]).strip().rstrip("."),
            "authors": [a for a in au if a], "year": year,
            "journal": (m.get("short-container-title") or m.get("container-title") or [""])[0] or
                       (m.get("institution") or [{}])[0].get("name", ""),
            "volume": m.get("volume", ""), "issue": m.get("issue", ""), "pages": m.get("page", ""),
            "abstract": re.sub(r"\s+", " ", abstract).strip().removeprefix("Abstract ").strip(),
            "type": "preprint" if m.get("type") == "posted-content" else "article"}


def fetch_doi(doi: str) -> dict | None:
    """PubMed first (full author list and abstract), Crossref otherwise (preprints, books)."""
    doi = norm_doi(doi)
    pmid = pmid_for_doi(doi)
    if pmid:
        hits = fetch_pubmed([pmid])
        if hits and norm_doi(hits[0]["doi"]) == doi:
            return hits[0]
    r = _get(f"https://api.crossref.org/works/{doi}")
    if r.status_code == 404:
        return None
    r.raise_for_status()
    e = parse_crossref(r.json()["message"])
    if not e["abstract"] and doi.startswith("10.1101/"):
        b = _get(f"https://api.biorxiv.org/details/biorxiv/{doi}")
        coll = b.json().get("collection", []) if b.ok else []
        if coll:
            e["abstract"] = coll[-1].get("abstract", "")
    return e


def search_title(title: str) -> dict | None:
    """Exact-title lookup in PubMed, for entries that came without ids (a .bib, a manual note)."""
    r = _get(f"{EUTILS}/esearch.fcgi", db="pubmed", term=f"{title}[ti]", retmode="json", retmax=5)
    ids = r.json().get("esearchresult", {}).get("idlist", []) if r.ok else []
    for e in fetch_pubmed(ids):
        if norm_title(e["title"]) == norm_title(title):
            return e
    return None


def _parse_ids(items) -> list[tuple[str, str]]:
    out = []
    for it in items:
        s = str(it).strip()
        if re.fullmatch(r"(?i)(pmid:?\s*)?\d{5,9}", s):
            out.append(("pmid", re.sub(r"\D", "", s)))
        elif "10." in s:
            out.append(("doi", norm_doi(s[s.index("10."):] if not s.lower().startswith(("doi", "http")) else s)))
        else:
            raise ValueError(f"not a PMID or DOI: {s}")
    return out


# ---------------------------------------------------------------- add / import
def _stamp(e: dict, status: str, source: str, notes: str = "") -> dict:
    e["verification"] = {"status": status, "at": _now(), "source": source, "notes": notes}
    return e


def upsert(project, entries: list[dict], found_by: str, by: str = "agent") -> list[dict]:
    """Add entries (merged into an existing one when it is the same paper). Returns the stored entries."""
    lib = library(project)
    taken = {x["key"] for x in lib}
    out = []
    for e in entries:
        e = {k: v for k, v in e.items() if v not in (None, "")}
        old = find(lib, e)
        if old:
            for k, v in e.items():
                if k == "verification":
                    if v["status"] != "unchecked" or old.get("verification", {}).get("status") in (None, "unchecked"):
                        old[k] = v
                elif k not in ("key", "found_by", "added_at", "added_by") and (not old.get(k) or k == "abstract"):
                    old[k] = v
            out.append(old)
            continue
        e.setdefault("verification", {"status": "unchecked", "at": "", "source": "", "notes": ""})
        e["key"] = e.get("key") if e.get("key") and e["key"] not in taken else make_key(e, taken)
        e["found_by"], e["added_at"], e["added_by"] = e.get("found_by") or found_by, _now(), by
        taken.add(e["key"])
        lib.append(e)
        out.append(e)
    _save(project, lib)
    return out


def add(project, ids, found_by: str = "bioflow.refs", by: str = "agent") -> list[dict]:
    """Fetch PMIDs / DOIs from PubMed or Crossref and store them as verified."""
    got = []
    parsed = _parse_ids(ids)
    pm = [v for k, v in parsed if k == "pmid"]
    found = {e["pmid"]: e for e in fetch_pubmed(pm)}
    for k, v in parsed:
        e = found.get(v) if k == "pmid" else fetch_doi(v)
        if not e:
            raise LookupError(f"{k.upper()} {v} not found in {'PubMed' if k == 'pmid' else 'PubMed or Crossref'}")
        got.append(_stamp(e, "verified", "pubmed" if e.get("pmid") else "crossref"))
    return upsert(project, got, found_by, by)


def _fetch_one(s: dict) -> dict:
    if s.get("pmid"):
        hits = fetch_pubmed([s["pmid"]])
        if hits:
            return hits[0]
    if s.get("doi"):
        e = fetch_doi(s["doi"])
        if e:
            return e
    raise LookupError(f"not found: {s.get('pmid') or s.get('doi')}")


def import_papers_json(project) -> list[dict]:
    """literature/papers.json from intake (and whatever agents added there), unchecked until verify."""
    f = folder(project) / "papers.json"
    data = _read(f, {})
    rows = [p for v in data.values() if isinstance(v, list) for p in v if isinstance(p, dict)]
    ents = [{"pmid": str(p.get("pmid") or ""), "doi": norm_doi(p.get("doi")), "title": p.get("title", ""),
             "authors": [a.strip() for a in re.split(r",\s*", (p.get("authors") or "").replace(" et al.", ""))
                         if a.strip()], "year": str(p.get("year") or ""), "journal": p.get("journal", ""),
             "found_by": p.get("found_by") or "bioflow.search"} for p in rows if p.get("title")]
    return upsert(project, ents, "bioflow.search")


def import_cards(project, card_ids=None) -> list[dict]:
    """Method card sources (`source.doi` / `source.pmid`), so the Methods section can cite them."""
    from . import methods
    ents = []
    for c in methods.load_cards():
        if card_ids is not None and c["id"] not in card_ids:
            continue
        s = c.get("source") or {}
        if not (s.get("doi") or s.get("pmid")):
            continue
        try:  # online: the real record, verified, keyed by its real first author and title
            ents.append(_stamp(_fetch_one(s), "verified", "pubmed" if s.get("pmid") else "crossref")
                        | {"note": f"method card {c['id']}", "found_by": "method card"})
            continue
        except (requests.RequestException, LookupError):
            pass
        if True:  # offline: what the card says, unchecked until `refs verify`
            first = (s.get("citation") or "").split(";")[0]
            m = re.match(r"\s*([^,]+?)\s+et al\.?,?.*?(\d{4})", first)
            ents.append({"doi": norm_doi(s.get("doi")), "pmid": str(s.get("pmid") or ""),
                         "title": c.get("name", c["id"]) if not s.get("title") else s["title"],
                         "authors": [m.group(1).strip()] if m else [], "year": m.group(2) if m else "",
                         "note": f"method card {c['id']}: {s.get('citation', '')}", "title_is_placeholder": not s.get("title"),
                         "found_by": "method card"})
    return upsert(project, ents, "method card")


def import_file(project, path) -> list[dict]:
    """A .bib or .ris file, e.g. exported from Zotero. Unchecked until `verify`."""
    text = Path(path).read_text(encoding="utf-8", errors="replace")
    ents = parse_ris(text) if Path(path).suffix.lower() in (".ris", ".txt") or text.lstrip().startswith("TY  -") \
        else parse_bibtex(text)
    return upsert(project, ents, f"import:{Path(path).name}")


# ---------------------------------------------------------------- verify
def _similar(a, b) -> float:
    return difflib.SequenceMatcher(None, norm_title(a), norm_title(b)).ratio()


_RETRACT_PREFIX_RE = re.compile(r"^(?:retracted(?:\s+article)?\s*:\s*|\[retracted\]\s*)", re.I)


def compare(e: dict, auth: dict) -> list[str]:
    """Differences between what was recorded and what the authority says."""
    out = []
    auth_title = str(auth.get("title") or "")
    cmp_auth_title = _RETRACT_PREFIX_RE.sub("", auth_title).strip() if auth.get("retracted") else auth_title
    rec_title = _RETRACT_PREFIX_RE.sub("", str(e.get("title") or "")).strip() if auth.get("retracted") else str(e.get("title") or "")
    if e.get("title") and not e.get("title_is_placeholder") and _similar(rec_title, cmp_auth_title) < 0.9:
        out.append(f"title differs: recorded “{e['title'][:90]}”, actual “{auth_title[:90]}”")
    if e.get("year") and auth.get("year") and abs(int(str(e["year"])[:4]) - int(str(auth["year"])[:4])) > 1:
        out.append(f"year differs: recorded {e['year']}, actual {auth['year']}")
    fa = lambda x: norm_words((x.get("authors") or [""])[0]).split(" ")[0].strip(",")  # noqa: E731
    if e.get("authors") and auth.get("authors") and fa(e) and fa(e) != fa(auth):
        out.append(f"first author differs: recorded {e['authors'][0]}, actual {auth['authors'][0]}")
    if e.get("pmid") and auth.get("pmid") and str(e["pmid"]) != str(auth["pmid"]):
        out.append(f"PMID differs: recorded {e['pmid']}, the DOI belongs to {auth['pmid']}")
    return out


def verify_entry(e: dict) -> dict:
    """Look the entry up by PMID, then DOI, then exact title; fill what is missing; stamp the result."""
    auth, source = None, ""
    try:
        if e.get("pmid"):
            hits = fetch_pubmed([e["pmid"]])
            auth, source = (hits[0], "pubmed") if hits else (None, "pubmed")
            if auth:
                for flag in ("retracted", "corrected"):
                    if flag in auth:
                        e[flag] = auth[flag]
            if auth and e.get("doi") and auth.get("doi") and norm_doi(auth["doi"]) != norm_doi(e["doi"]):
                return _stamp(e, "mismatch", source, f"PMID {e['pmid']} has DOI {auth['doi']}, recorded {e['doi']}")
        if auth is None and e.get("doi"):
            auth, source = fetch_doi(e["doi"]), "crossref"
        if auth is None and not e.get("pmid") and not e.get("doi") and e.get("title"):
            auth, source = search_title(e["title"]), "pubmed title"
    except requests.RequestException as err:
        return _stamp(e, e.get("verification", {}).get("status", "unchecked"), source, f"lookup failed: {err}")
    if auth is None:
        return _stamp(e, "not_found", source or "none", "no PMID/DOI resolves" if (e.get("pmid") or e.get("doi"))
                      else "no id and no exact title match in PubMed")
    for flag in ("retracted", "corrected"):
        if flag in auth:
            e[flag] = auth[flag]
    diffs = compare(e, auth)
    if diffs:
        return _stamp(e, "mismatch", source, "; ".join(diffs))
    for k, v in auth.items():
        if v and (not e.get(k) or e.get("title_is_placeholder") and k in ("title", "authors")):
            e[k] = v
    e.pop("title_is_placeholder", None)
    return _stamp(e, "verified", source)


def verify(project, keys=None, only_unchecked: bool = False) -> list[dict]:
    lib = library(project)
    for e in lib:
        if keys and e["key"] not in keys:
            continue
        if only_unchecked and e.get("verification", {}).get("status") == "verified":
            continue
        verify_entry(e)
    _save(project, lib)
    return [e for e in lib if not keys or e["key"] in keys]


# ---------------------------------------------------------------- citations in text
def _strip_comments(md: str) -> str:
    return re.sub(r"<!--.*?-->", "", md, flags=re.S)


def body_and_refs(md: str) -> tuple[str, str]:
    """Text before the References heading, and the heading onwards."""
    m = re.search(r"(?mi)^#{1,3}\s+(?:\d+\.\s*)?References\s*$", md)
    return (md[:m.start()], md[m.start():]) if m else (md, "")


def sentences(para: str) -> list[str]:
    """Split after . ! ? 。 (not inside 'et al.', 'e.g.', 'Fig.', numbers like 2.1)."""
    protected = re.sub(r"\b(et al|e\.g|i\.e|Fig|Figs|vs|approx|ca|cf|Ref|No)\.", lambda m: m.group(0).replace(".", "\0"),
                       para)
    parts = re.split(r"(?<=[.!?。！？])(?:\s+|(?=[A-Z一-鿿]))(?!\[@)", protected)
    out = []
    for p in parts:
        p = p.replace("\0", ".").strip()
        if not p:
            continue
        if out and re.match(r"^\[@[^\]]+\][.。]?$", p):
            out[-1] += " " + p  # a citation after the full stop belongs to the sentence before
        else:
            out.append(p)
    return out


def keys_in(group: str) -> list[str]:
    return KEY.findall(group)


def citations(md: str) -> list[dict]:
    """Every [@key] in the body: key, paragraph index (paper.paragraphs), sentence."""
    from .paper import paragraphs
    body, _ = body_and_refs(md)
    out = []
    for i, p in enumerate(paragraphs(md)):
        if p.startswith("#") or p.startswith("<!--") or p not in body:
            continue
        for s in sentences(_strip_comments(p)):
            for g in CITE.findall(s):
                for k in keys_in(g):
                    out.append({"key": k, "para": i, "sentence": s})
    return out


def order(md: str) -> list[str]:
    """Keys in order of first citation in the body."""
    body, _ = body_and_refs(_strip_comments(md))
    seen = []
    for g in CITE.findall(body):
        for k in keys_in(g):
            if k not in seen:
                seen.append(k)
    return seen


def raw_ids(md: str) -> list[tuple[str, str]]:
    """PMID / DOI mentions in the body that are not yet [@key] citations."""
    body, _ = body_and_refs(_strip_comments(md))
    return [("pmid", a) if a else ("doi", norm_doi(b)) for a, b in RAW_ID.findall(body)]


def normalize(md: str, lib: list[dict]) -> tuple[str, list[str]]:
    """Turn '(Wolock et al., 2019; doi:10.…)' and bare 'PMID 123' into [@key] where the library knows
    the id. Returns the new text and the ids it could not resolve (add them, then normalize again)."""
    ids = {}
    for e in lib:
        if e.get("pmid"):
            ids[("pmid", str(e["pmid"]))] = e["key"]
        if e.get("doi"):
            ids[("doi", norm_doi(e["doi"]))] = e["key"]
    missing = []
    body, refs = body_and_refs(md)

    def paren(m):
        found = [(("pmid", a) if a else ("doi", norm_doi(b))) for a, b in RAW_ID.findall(m.group(0))]
        keys = [ids.get(f) for f in found]
        if found and all(keys):
            return " [" + "; ".join(f"@{k}" for k in dict.fromkeys(keys)) + "]"
        return m.group(0)

    body = re.sub(r"\s?\((?:[^()]*?)(?:PMID:?\s*\d{5,9}|doi:\s*10\.[^\s;,)]+)[^()]*\)", paren, body, flags=re.I)

    def bare(m):
        f = ("pmid", m.group(1)) if m.group(1) else ("doi", norm_doi(m.group(2)))
        if f in ids:
            return f"[@{ids[f]}]"
        missing.append(f"{f[0]}:{f[1]}")
        return m.group(0)

    body = RAW_ID.sub(bare, body)
    return body + refs, sorted(set(missing))


def format_entry(e: dict) -> str:
    """Vancouver: Authors (up to 6, then et al.). Title. Journal. Year;Vol(Issue):Pages. doi/PMID."""
    au = e.get("authors") or []
    a = (", ".join(au[:6]) + (", et al" if len(au) > 6 else "")) if au else ""
    vol = f";{e['volume']}" if e.get("volume") else ""
    iss = f"({e['issue']})" if e.get("issue") else ""
    pg = f":{e['pages']}" if e.get("pages") else ""
    ids = " ".join(x for x in (f"doi:{e['doi']}" if e.get("doi") else "", f"PMID: {e['pmid']}" if e.get("pmid") else "")
                   if x)
    st = e.get("verification", {}).get("status", "unchecked")
    flag = "" if st == "verified" else " UNVERIFIED" if st == "unchecked" else f" UNVERIFIED ({st})"
    pre = " [preprint]" if e.get("type") == "preprint" else ""
    return f"{a + '. ' if a else ''}{e.get('title', '').rstrip('.')}.{pre} {e.get('journal', '')}. " \
           f"{e.get('year', '')}{vol}{iss}{pg}. {ids}{flag}".replace(" . ", " ").strip()


def _ranges(nums: list[int]) -> str:
    nums, out, i = sorted(set(nums)), [], 0
    while i < len(nums):
        j = i
        while j + 1 < len(nums) and nums[j + 1] == nums[j] + 1:
            j += 1
        out.append(f"{nums[i]}–{nums[j]}" if j - i >= 2 else ",".join(map(str, nums[i:j + 1])))
        i = j + 1
    return ",".join(out)


STYLES = ("vancouver", "nature", "cell", "apa")


def render(md: str, lib: list[dict], style: str = "vancouver") -> str:
    """[@key] → [n] (or journal style) in order of first use, and References rebuilt from library."""
    if style not in STYLES:
        raise ValueError(f"unknown citation style {style}")
    keys = order(md)
    num = {k: i + 1 for i, k in enumerate(keys)}
    lk = {e["key"]: e for e in lib}
    body, refs = body_and_refs(md)

    def author(k: str) -> str:
        au = lk.get(k, {}).get("authors") or [k]
        names = [re.sub(r" [A-Z]+$", "", a) for a in au]
        if len(names) > 2:
            return names[0] + " et al."
        return (" & " if style == "apa" else " and ").join(names)

    def cite(m):
        group = keys_in(m.group(1))
        active = [k for k in group if k in num]
        if not active or not any(k in lk for k in active):
            return m.group(0)
        if style in ("apa", "cell") and any(k not in lk for k in active):
            return m.group(0)
        digits = _ranges([num[k] for k in active])
        if style == "nature":
            return digits.replace("–", "-").translate(str.maketrans("0123456789-", "⁰¹²³⁴⁵⁶⁷⁸⁹⁻"))
        if style == "vancouver":
            return "[" + digits + "]"
        return "(" + "; ".join(f"{author(k)}, {lk[k].get('year', '')}" for k in active) + ")"

    # Protect HTML comments from accidental citation expansion while keeping them intact in body
    comments_saved: list[str] = []

    def _stash_comment(cm):
        comments_saved.append(cm.group(0))
        return f"\x00COMMENT_{len(comments_saved) - 1}\x00"

    body_masked = re.sub(r"<!--.*?-->", _stash_comment, body, flags=re.S)
    body_rendered = CITE.sub(cite, body_masked)
    for idx, orig in enumerate(comments_saved):
        body_rendered = body_rendered.replace(f"\x00COMMENT_{idx}\x00", orig)

    if style in ("apa", "cell"):
        keys = sorted(keys, key=lambda k: (author(k).casefold(), str(lk.get(k, {}).get("year", "")), k))
    lines = []
    for k in keys:
        e = lk.get(k)
        if not e:
            lines.append((f"{num[k]}. " if style in ("nature", "vancouver") else "") + f"@{k} UNVERIFIED (not in the library)")
        elif style == "vancouver":
            lines.append(f"{num[k]}. {format_entry(e)}")
        else:
            authors = ", ".join(e.get("authors") or [])
            j_parts = [str(e.get(x) or "").strip() for x in ("journal", "volume", "pages")]
            journal = " ".join(x for x in j_parts if x)
            year = str(e.get("year") or "")
            title = str(e.get("title") or "").rstrip(".")
            if style == "nature":
                tail_j = f" {journal}" if journal else ""
                yr_s = f" ({year})" if year else ""
                entry = f"{num[k]}. {authors}. {title}.{tail_j}{yr_s}."
            else:
                yr_s = f" ({year})" if year else ""
                tail_j = f" {journal}." if journal else ""
                entry = f"{authors}{yr_s}. {title}.{tail_j}"
            lines.append(entry + (" UNVERIFIED" if e.get("verification", {}).get("status") != "verified" else ""))
    head = (refs.split("\n", 1)[0] if refs else "## References")
    rest = refs.split("\n", 1)[1] if "\n" in refs else ""
    extra = re.split(r"(?m)^(?=#{1,2}\s)", rest, maxsplit=1)
    tail = extra[1] if len(extra) > 1 else ""  # sections after References (supplementary) are kept
    keep = [l for l in _strip_comments(extra[0]).splitlines() if l.strip() and not re.match(r"^\s*\d+\.\s", l)]
    return body_rendered.rstrip() + "\n\n" + head + "\n\n" + "\n".join(lines + ([""] + keep if keep and lines else keep)) + "\n" + ("\n" + tail if tail else "")


# ---------------------------------------------------------------- support judgements
def _sid(key: str, sentence: str) -> str:
    s = re.sub(r"\s+", " ", CITE.sub("", sentence)).strip().lower()
    return f"{key}:{hashlib.sha1(s.encode()).hexdigest()[:10]}"


def judgements(project) -> dict:
    return _read(folder(project) / SUPPORT, {})


def judge(project, key: str, sentence: str, verdict: str, note: str = "", by: str = "agent", md: str | None = None) -> dict:
    """Record whether `key` supports the cited sentence. `sentence` may be a fragment of it when `md`
    (the current text) is given: it is resolved to the one full sentence citing `key` that contains it."""
    if verdict not in VERDICTS:
        raise ValueError(f"verdict must be one of {VERDICTS}")
    if md is not None:
        hits = [c["sentence"] for c in citations(md) if c["key"] == key and sentence.strip() in c["sentence"]]
        if len(set(hits)) != 1:
            raise ValueError(f"{len(set(hits))} sentences citing @{key} contain “{sentence[:60]}”; quote more words")
        sentence = hits[0]
    J = judgements(project)
    J[_sid(key, sentence)] = {"key": key, "sentence": re.sub(r"\s+([.。,;:])", r"\1", CITE.sub("", sentence)).strip(), "verdict": verdict, "note": note,
                              "by": by, "at": _now()}
    _write(folder(project) / SUPPORT, J)
    return J[_sid(key, sentence)]


def overlap(sentence: str, e: dict) -> float:
    """Share of the sentence's content words found in the title + abstract (a hint, not a verdict)."""
    words = lambda s: {w for w in re.findall(r"[a-z][a-z0-9\-]{2,}", norm_words(s)) if w not in STOP}  # noqa: E731
    sw = words(CITE.sub("", sentence))
    if not sw:
        return 0.0
    ref = words(f"{e.get('title', '')} {e.get('abstract', '')}")
    stem = lambda w: w[:6]  # noqa: E731
    rs = {stem(w) for w in ref}
    return round(sum(stem(w) in rs for w in sw) / len(sw), 2)


# ---------------------------------------------------------------- the check
def check(project, md: str) -> dict:
    """Citation problems in a text. Every list empty = every citation is real, in the library,
    verified and judged to support its sentence."""
    lib = by_key(project)
    J = judgements(project)
    cites = citations(md)
    out = {"retracted": sorted({f"@{c['key']}" for c in cites if lib.get(c["key"], {}).get("retracted")}),
           "not_in_library": [], "not_verified": [], "unsupported": [], "needs_judgement": [],
           "raw_ids": [], "numbered": [], "unverified_marks": []}
    for k in dict.fromkeys(c["key"] for c in cites):
        if k not in lib:
            out["not_in_library"].append(f"@{k}")
            continue
        st = lib[k].get("verification", {})
        if st.get("status") != "verified":
            out["not_verified"].append(f"@{k}: {st.get('status', 'unchecked')}"
                                       + (f" ({st['notes']})" if st.get("notes") else ""))
    for c in cites:
        e = lib.get(c["key"])
        if not e:
            continue
        j = J.get(_sid(c["key"], c["sentence"]))
        if j is None:
            out["needs_judgement"].append(f"@{c['key']} · overlap {overlap(c['sentence'], e):.2f} · {c['sentence'][:160]}")
        elif j["verdict"] != "supports":
            out["unsupported"].append(f"@{c['key']} · {j['verdict']}{' · ' + j['note'] if j.get('note') else ''} · "
                                      f"{c['sentence'][:160]}")
    out["raw_ids"] = [f"{k}:{v}" for k, v in raw_ids(md)]
    body, _ = body_and_refs(_strip_comments(md))
    body = re.sub(r"(?m)^\|.*$", "", body)  # tables carry [n] for other reasons
    out["numbered"] = sorted(set(NUMBERED.findall(body)))
    out["unverified_marks"] = [l.strip()[:160] for l in body.splitlines() if "UNVERIFIED" in l]
    return out


def pending_support(project, md: str) -> list[dict]:
    """What an agent needs to judge: each citing sentence with the reference's title and abstract."""
    lib, J = by_key(project), judgements(project)
    out = []
    for c in citations(md):
        e = lib.get(c["key"])
        if e and _sid(c["key"], c["sentence"]) not in J:
            out.append({**c, "title": e.get("title", ""), "abstract": e.get("abstract", ""),
                        "overlap": overlap(c["sentence"], e), "status": e.get("verification", {}).get("status")})
    return out


def check_text(res: dict) -> str:
    names = {"retracted": "retracted publication cited (remove or replace)",
             "not_in_library": "cited key not in the library (add it by PMID/DOI)",
             "not_verified": "reference not verified against PubMed/Crossref",
             "unsupported": "judged not to support its sentence",
             "needs_judgement": "support not judged yet (`refs support` lists them)",
             "raw_ids": "PMID/DOI written in the text instead of [@key] (`refs normalize`)",
             "numbered": "hand-numbered citation [n]: use [@key]",
             "unverified_marks": "lines marked UNVERIFIED"}
    out = []
    for k, v in res.items():
        out.append(f"{k}: {len(v)}  {names.get(k, '')}" if v else f"{k}: 0")
        out += [f"  - {x}" for x in v]
    return "\n".join(out)


# ---------------------------------------------------------------- insert
def insert(md: str, para: int, keys: list[str], after: str = "") -> str:
    """Put [@k…] into paragraph `para`: right after `after` (moved past a closing word), or at the end of
    the paragraph's last sentence, before its full stop. Joins an adjacent [@…] group."""
    from .paper import join, paragraphs
    paras = paragraphs(md)
    if not 0 <= para < len(paras):
        raise ValueError(f"paragraph {para} not in the text")
    p = paras[para]
    if after:
        if after not in p:
            raise ValueError("the text to cite after is not in that paragraph")
        pos = p.index(after) + len(after)
    else:
        pos = len(p.rstrip())
        while pos > 0 and p[pos - 1] in ".。!?！？":
            pos -= 1
    if pos > 0 and p[pos - 1] in ".。!?！？;,，；" and after:
        pos -= 1
    m = re.match(r"\s*\[(@[^\[\]]+)\]", p[pos:])
    if m:
        have = keys_in(m.group(1))
        new = have + [k for k in keys if k not in have]
        p = p[:pos] + p[pos:].replace(m.group(0), " [" + "; ".join(f"@{k}" for k in new) + "]", 1)
    else:
        m = re.search(r"\s*\[(@[^\[\]]+)\]$", p[:pos])
        if m:
            have = keys_in(m.group(1))
            new = have + [k for k in keys if k not in have]
            p = p[:m.start()] + " [" + "; ".join(f"@{k}" for k in new) + "]" + p[pos:]
        else:
            p = p[:pos].rstrip() + " [" + "; ".join(f"@{k}" for k in keys) + "]" + p[pos:]
    paras[para] = p
    return join(paras)


# ---------------------------------------------------------------- BibTeX / RIS
def _bib_escape(s: str) -> str:
    return str(s).replace("\\", "\\\\").replace("{", "\\{").replace("}", "\\}").replace("&", "\\&").replace("%", "\\%")


def _bib_author(a: str) -> str:
    """'Wolock SL' → 'Wolock, S. L.'"""
    m = re.match(r"^(.+?)\s+([A-Z]{1,4})$", a.strip())
    return f"{m.group(1)}, {' '.join(c + '.' for c in m.group(2))}" if m else a


def to_bibtex(entries: list[dict]) -> str:
    out = []
    for e in entries:
        typ = "misc" if e.get("type") == "preprint" else "article"
        f = {"title": "{" + _bib_escape(e.get("title", "")) + "}",
             "author": " and ".join(_bib_escape(_bib_author(a)) for a in e.get("authors") or []),
             "journal" if typ == "article" else "howpublished": _bib_escape(e.get("journal", "")),
             "year": e.get("year", ""), "volume": e.get("volume", ""), "number": e.get("issue", ""),
             "pages": str(e.get("pages", "")).replace("-", "--"), "doi": e.get("doi", ""), "pmid": e.get("pmid", ""),
             "abstract": _bib_escape(e.get("abstract", ""))}
        st = e.get("verification", {}).get("status", "unchecked")
        if st != "verified":
            f["note"] = f"UNVERIFIED ({st})"
        body = ",\n".join(f"  {k} = {{{v}}}" for k, v in f.items() if v)
        out.append(f"@{typ}{{{e['key']},\n{body}\n}}")
    return "\n\n".join(out) + "\n"


def to_ris(entries: list[dict]) -> str:
    out = []
    for e in entries:
        L = [f"TY  - {'UNPB' if e.get('type') == 'preprint' else 'JOUR'}", f"ID  - {e['key']}",
             f"TI  - {e.get('title', '')}"]
        L += [f"AU  - {_bib_author(a)}" for a in e.get("authors") or []]
        for tag, k in (("PY", "year"), ("JO", "journal"), ("VL", "volume"), ("IS", "issue"), ("DO", "doi"),
                       ("AB", "abstract")):
            if e.get(k):
                L.append(f"{tag}  - {e[k]}")
        if e.get("pages"):
            sp, _, ep = str(e["pages"]).partition("-")
            L.append(f"SP  - {sp}")
            if ep:
                L.append(f"EP  - {ep}")
        if e.get("pmid"):
            L.append(f"AN  - PMID:{e['pmid']}")
        st = e.get("verification", {}).get("status", "unchecked")
        if st != "verified":
            L.append(f"N1  - UNVERIFIED ({st})")
        out.append("\n".join(L + ["ER  - "]))
    return "\n\n".join(out) + "\n"


def _bib_fields(body: str) -> dict:
    f, i = {}, 0
    for m in re.finditer(r"(\w+)\s*=\s*", body):
        if m.start() < i:
            continue
        j = m.end()
        if j < len(body) and body[j] == "{":
            depth, k = 0, j
            while k < len(body):
                depth += body[k] == "{"
                depth -= body[k] == "}"
                if depth == 0:
                    break
                k += 1
            val, i = body[j + 1:k], k + 1
        elif j < len(body) and body[j] == '"':
            k = body.index('"', j + 1)
            val, i = body[j + 1:k], k + 1
        else:
            mm = re.match(r"[^,\n}]+", body[j:])
            val, i = (mm.group(0) if mm else ""), j + (len(mm.group(0)) if mm else 0)
        f[m.group(1).lower()] = re.sub(r"\s+", " ", val.replace("{", "").replace("}", "").replace("\\&", "&")).strip()
    return f


def _au_from(name: str) -> str:
    """'Wolock, Samuel L.' or 'Samuel L. Wolock' → 'Wolock SL'."""
    name = name.strip()
    if "," in name:
        fam, given = [x.strip() for x in name.split(",", 1)]
    else:
        parts = name.split()
        fam, given = (parts[-1], " ".join(parts[:-1])) if len(parts) > 1 else (name, "")
    return f"{fam} {_initials(given)}".strip()


def parse_bibtex(text: str) -> list[dict]:
    out = []
    for m in re.finditer(r"@(\w+)\s*\{\s*([^,\s]+)\s*,", text):
        start, depth, k = m.end() - 1, 0, m.start() + text[m.start():].index("{")
        while k < len(text):
            depth += text[k] == "{"
            depth -= text[k] == "}"
            if depth == 0:
                break
            k += 1
        f = _bib_fields(text[m.end():k])
        typ = m.group(1).lower()
        if typ in ("comment", "string", "preamble"):
            continue
        out.append({"key": m.group(2), "title": f.get("title", ""), "year": f.get("year", "")[:4],
                    "authors": [_au_from(a) for a in re.split(r"\s+and\s+", f.get("author", "")) if a.strip()],
                    "journal": f.get("journal") or f.get("journaltitle") or f.get("booktitle") or f.get("howpublished", ""),
                    "volume": f.get("volume", ""), "issue": f.get("number", ""),
                    "pages": f.get("pages", "").replace("--", "-"), "doi": norm_doi(f.get("doi")),
                    "pmid": re.sub(r"\D", "", f.get("pmid", "")), "abstract": f.get("abstract", ""),
                    "type": "preprint" if typ in ("misc", "unpublished", "online") and "rxiv" in
                    (f.get("howpublished", "") + f.get("publisher", "") + f.get("doi", "")).lower() else "article"})
    return out


def parse_ris(text: str) -> list[dict]:
    out, cur = [], None
    for line in text.replace("\r", "").split("\n"):
        m = re.match(r"^([A-Z][A-Z0-9])  -\s?(.*)$", line)
        if not m:
            continue
        tag, val = m.group(1), m.group(2).strip()
        if tag == "TY":
            cur = {"authors": [], "type": "preprint" if val in ("UNPB", "PREPRINT") else "article"}
        elif cur is None:
            continue
        elif tag == "ER":
            out.append(cur)
            cur = None
        elif tag in ("AU", "A1"):
            cur["authors"].append(_au_from(val))
        elif tag in ("TI", "T1"):
            cur["title"] = val
        elif tag in ("PY", "Y1", "DA") and not cur.get("year"):
            cur["year"] = val[:4]
        elif tag in ("JO", "JF", "T2", "JA") and not cur.get("journal"):
            cur["journal"] = val
        elif tag == "VL":
            cur["volume"] = val
        elif tag == "IS":
            cur["issue"] = val
        elif tag == "SP":
            cur["pages"] = val
        elif tag == "EP":
            cur["pages"] = f"{cur.get('pages', '')}-{val}"
        elif tag == "DO":
            cur["doi"] = norm_doi(val)
        elif tag == "AB":
            cur["abstract"] = val
        elif tag == "ID":
            cur["key"] = val
        elif tag == "AN" and "pmid" in val.lower():
            cur["pmid"] = re.sub(r"\D", "", val)
    return out


def export(project, to: str = "bib", cited_md: str | None = None, out: Path | None = None) -> Path:
    """The whole library, or only what `cited_md` cites (in citation order)."""
    lib = library(project)
    if cited_md is not None:
        lk = {e["key"]: e for e in lib}
        lib = [lk[k] for k in order(cited_md) if k in lk]
    to = {"bibtex": "bib"}.get(to, to)
    if to not in ("bib", "ris"):
        raise ValueError("export to bib or ris")
    out = Path(out or folder(project) / f"library.{to}")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(to_bibtex(lib) if to == "bib" else to_ris(lib), encoding="utf-8")
    return out


# ---------------------------------------------------------------- Zotero (optional, web API v3)
ZOTERO = "https://api.zotero.org"


def _zotero_env() -> tuple[str, dict]:
    key, lib = os.environ.get("ZOTERO_API_KEY"), os.environ.get("ZOTERO_LIBRARY")
    if not key or not lib:
        raise RuntimeError("set ZOTERO_API_KEY and ZOTERO_LIBRARY (users/<id> or groups/<id>); "
                           "without them, move references with `refs export --to ris` and Zotero's import")
    if not re.fullmatch(r"(users|groups)/\d+", lib):
        raise ValueError("ZOTERO_LIBRARY looks like users/1234567 or groups/12345")
    return f"{ZOTERO}/{lib}", {"Zotero-API-Key": key, "Zotero-API-Version": "3"}


def zotero_item(e: dict, collection: str | None = None) -> dict:
    """Library entry → Zotero journalArticle / preprint item."""
    creators = []
    for a in e.get("authors") or []:
        m = re.match(r"^(.+?)\s+([A-Z]{1,4})$", a)
        creators.append({"creatorType": "author", "lastName": m.group(1), "firstName": m.group(2)} if m
                        else {"creatorType": "author", "name": a})
    pre = e.get("type") == "preprint"
    it = {"itemType": "preprint" if pre else "journalArticle", "title": e.get("title", ""), "creators": creators,
          "date": str(e.get("year", "")), "DOI": e.get("doi", ""), "abstractNote": e.get("abstract", ""),
          "extra": "\n".join(x for x in (f"PMID: {e['pmid']}" if e.get("pmid") else "", f"Citation Key: {e['key']}")
                             if x),
          "tags": [{"tag": "bioflow"}] + ([] if e.get("verification", {}).get("status") == "verified"
                                          else [{"tag": "UNVERIFIED"}]),
          "collections": [collection] if collection else []}
    if pre:
        it["repository"] = e.get("journal", "")
    else:
        it.update({"publicationTitle": e.get("journal", ""), "volume": e.get("volume", ""),
                   "issue": e.get("issue", ""), "pages": e.get("pages", "")})
    return it


def from_zotero(d: dict) -> dict:
    au = [f"{c.get('lastName', '')} {_initials(c.get('firstName', ''))}".strip() or c.get("name", "")
          for c in d.get("creators", []) if c.get("creatorType") in ("author", None)]
    extra = d.get("extra", "")
    pm = re.search(r"PMID:\s*(\d+)", extra)
    ck = re.search(r"Citation Key:\s*(\S+)", extra)
    return {"title": d.get("title", ""), "authors": au, "year": (re.search(r"\d{4}", d.get("date", "")) or [""])[0],
            "journal": d.get("publicationTitle") or d.get("repository", ""), "volume": d.get("volume", ""),
            "issue": d.get("issue", ""), "pages": d.get("pages", ""), "doi": norm_doi(d.get("DOI")),
            "pmid": pm.group(1) if pm else "", "abstract": d.get("abstractNote", ""),
            "type": "preprint" if d.get("itemType") == "preprint" else "article",
            "key": ck.group(1) if ck else None, "zotero_key": d.get("key")}


def zotero_push(project, collection: str | None = None, keys=None, session=requests) -> dict:
    """Create items for library entries that have no zotero_key yet (50 per request)."""
    base, h = _zotero_env()
    lib = library(project)
    todo = [e for e in lib if not e.get("zotero_key") and (not keys or e["key"] in keys)]
    made = 0
    for i in range(0, len(todo), 50):
        chunk = todo[i:i + 50]
        r = session.post(f"{base}/items", json=[zotero_item(e, collection) for e in chunk], headers=h, timeout=60)
        r.raise_for_status()
        for idx, obj in (r.json().get("successful") or {}).items():
            chunk[int(idx)]["zotero_key"] = obj["key"]
            made += 1
    _save(project, lib)
    return {"pushed": made, "already": sum(bool(e.get("zotero_key")) for e in lib) - made}


def zotero_pull(project, collection: str | None = None, session=requests) -> list[dict]:
    """Items from the library (or one collection) into the BioFlow library, unchecked until `verify`."""
    base, h = _zotero_env()
    url = f"{base}/collections/{collection}/items/top" if collection else f"{base}/items/top"
    got, start = [], 0
    while True:
        r = session.get(url, params={"format": "json", "limit": 100, "start": start}, headers=h, timeout=60)
        r.raise_for_status()
        page = r.json()
        got += [from_zotero(x["data"]) for x in page
                if x.get("data", {}).get("itemType") not in ("attachment", "note")]
        if len(page) < 100:
            break
        start += 100
    return upsert(project, [g for g in got if g.get("title")], "zotero")


# ---------------------------------------------------------------- for the page
def summary(project, md: str | None = None) -> dict:
    """Library counts and, for a text, its numbered reference list with status and support."""
    lib = library(project)
    counts = {s: sum(e.get("verification", {}).get("status", "unchecked") == s for e in lib) for s in STATUS}
    out = {"n": len(lib), "counts": counts,
           "entries": [{k: e.get(k, "") for k in ("key", "title", "authors", "year", "journal", "pmid", "doi", "type")}
                       | {"status": e.get("verification", {}).get("status", "unchecked")} for e in lib]}
    if md is not None:
        J, lk = judgements(project), {e["key"]: e for e in lib}
        cites = citations(md)
        rows = []
        for i, k in enumerate(order(md)):
            e = lk.get(k)
            vs = [J.get(_sid(k, c["sentence"]), {}).get("verdict", "unjudged") for c in cites if c["key"] == k]
            rows.append({"n": i + 1, "key": k, "in_library": bool(e), "text": format_entry(e) if e else f"@{k}",
                         "status": e.get("verification", {}).get("status", "unchecked") if e else "missing",
                         "notes": e.get("verification", {}).get("notes", "") if e else "",
                         "support": {v: vs.count(v) for v in set(vs)}})
        out["cited"] = rows
    return out
