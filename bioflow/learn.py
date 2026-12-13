"""Literature watch: track new methods, propose draft cards and lessons, wait for review.

How BioFlow learns from new papers (see skills/learn.md):

1. `watch()` searches PubMed (E-utilities) and bioRxiv (api.biorxiv.org) with the topics in
   `learn/watch.yaml`, skips everything already screened (`learn/seen.json`), scores each paper
   by modality priority and "is this a method" words, and writes a digest to
   `learn/digests/<date>.md` + `.json`. This part is deterministic and needs no LLM.
2. An agent reads the top candidates (abstract, full text, the package docs) and, only for
   methods that solve something the existing cards cannot, writes a proposal with
   `propose_card()` or `propose_lesson()`. Proposals go to `learn/inbox/`, never to `methods/`
   or `LESSONS.md`, and are marked pending.
3. The user reviews them in the notebook (知识库 → 待审核) or with `python -m bioflow learn`.
   `accept()` moves a card into `methods/<id>/` (status stays draft/contract, `default: false`)
   or prepends a lesson to `LESSONS.md`; `reject()` drops it and remembers why.

Nothing here edits `bioflow/rules.py`: a reviewed card is offered as an alternative only after
someone adds it to the rules by hand, in a pull request.
"""
from __future__ import annotations

import json
import re
import shutil
import time
from datetime import date, datetime, timedelta, timezone
from pathlib import Path

import requests
import yaml

from . import methods as M
from .project import ROOT

BIORXIV = "https://api.biorxiv.org/details/biorxiv"
METHOD_WORDS = r"\b(we (present|develop|introduce|propose)|benchmark\w*|toolkit|package|framework|" \
               r"algorithm|software|pipeline|tool\b|method\b|github|python|r package|scalable|deep learning|" \
               r"foundation model)"
TOP_JOURNALS = ("nature methods", "nature biotechnology", "genome biology", "nature communications",
                "bioinformatics", "nucleic acids research", "cell systems", "genome research",
                "nature computational science", "briefings in bioinformatics")
LESSON_FIELDS = ["id", "text", "why", "applies_to", "source", "found_by"]


# ---------------- paths ----------------

def paths(root: Path = ROOT) -> dict:
    root = Path(root)
    learn = root / "learn"
    return {"root": root, "learn": learn, "watch": learn / "watch.yaml", "seen": learn / "seen.json",
            "inbox": learn / "inbox", "lessons": learn / "inbox" / "lessons.yaml",
            "digests": learn / "digests", "log": learn / "review_log.jsonl",
            "retired": learn / "retired_lessons.md", "dreams": learn / "dreams",
            "methods": root / "methods", "LESSONS": root / "LESSONS.md"}


def load_watch(root: Path = ROOT) -> dict:
    return yaml.safe_load(paths(root)["watch"].read_text(encoding="utf-8"))


def _read_json(f: Path, default):
    return json.loads(f.read_text(encoding="utf-8")) if f.exists() else default


def _write_json(f: Path, obj) -> None:
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(obj, ensure_ascii=False, indent=1, sort_keys=True) + "\n", encoding="utf-8")


def _log(root: Path, **entry) -> None:
    f = paths(root)["log"]
    f.parent.mkdir(parents=True, exist_ok=True)
    entry = {"at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), **entry}
    with f.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(entry, ensure_ascii=False) + "\n")


def norm_doi(doi: str) -> str:
    d = (doi or "").strip().lower()
    for pre in ("https://doi.org/", "http://doi.org/", "doi.org/", "doi:"):
        d = d.removeprefix(pre)
    return d


def norm_title(title: str) -> str:
    """Lower case, letters and digits only: a preprint and its journal version usually match."""
    return re.sub(r"[^a-z0-9]+", "", (title or "").lower())[:120]


def paper_key(p: dict) -> str:
    """Stable id for de-duplication: DOI (lower case) if known, else PMID, else title."""
    doi = norm_doi(p.get("doi"))
    if doi:
        return f"doi:{doi}"
    if p.get("pmid"):
        return f"pmid:{p['pmid']}"
    return f"title:{norm_title(p.get('title'))}"


class Seen:
    """Every paper ever screened (learn/seen.json), matched by DOI, PMID or normalized title,
    so the same work is not proposed twice even when its preprint and journal DOIs differ."""

    def __init__(self, root: Path = ROOT):
        self.f = paths(root)["seen"]
        self.d: dict = _read_json(self.f, {})
        self._index()

    def _index(self):
        self.by = {}
        for k, v in self.d.items():
            self.by[k] = k
            for alias in (f"pmid:{v['pmid']}" if v.get("pmid") else None,
                          f"doi:{norm_doi(v['doi'])}" if v.get("doi") else None,
                          f"title:{v['title_norm']}" if v.get("title_norm") else None):
                if alias:
                    self.by[alias] = k

    def match(self, p: dict) -> str | None:
        """The seen.json key this paper matches, or None if it is new."""
        for alias in (f"doi:{norm_doi(p.get('doi'))}" if p.get("doi") else None,
                      f"pmid:{p['pmid']}" if p.get("pmid") else None,
                      f"title:{norm_title(p.get('title'))}" if len(norm_title(p.get("title"))) >= 25 else None):
            if alias and alias in self.by:
                return self.by[alias]
        return None

    def add(self, p: dict, state: str, **extra) -> str:
        k = self.match(p) or paper_key(p)
        old = self.d.get(k, {})
        self.d[k] = {**old, "state": state if old.get("state") not in ("drafted", "rejected") else old["state"],
                     "date": old.get("date") or date.today().isoformat(),
                     "title": (p.get("title") or old.get("title", ""))[:160],
                     "title_norm": norm_title(p.get("title")) or old.get("title_norm", ""),
                     "doi": norm_doi(p.get("doi")) or old.get("doi", ""),
                     "pmid": str(p.get("pmid") or old.get("pmid", "")), **extra}
        self._index()
        return k

    def save(self):
        _write_json(self.f, self.d)


# ---------------- 1. watch ----------------

def _pubmed(query: str, days: int, n: int) -> list[dict]:
    from . import search
    term = f"({query}) AND english[la] NOT review[pt]"
    params = dict(db="pubmed", term=term, retmax=n, sort="pub_date", datetype="edat", reldate=days)
    ids = search._eutils("esearch", **params)["esearchresult"].get("idlist", [])
    if not ids:
        return []
    summ = search._eutils("esummary", db="pubmed", id=",".join(ids))["result"]
    out = []
    for pmid in ids:
        s = summ.get(pmid, {})
        doi = next((a["value"] for a in s.get("articleids", []) if a.get("idtype") == "doi"), "")
        out.append({"pmid": pmid, "doi": doi, "title": s.get("title", "").rstrip("."),
                    "journal": s.get("fulljournalname", ""), "date": s.get("sortpubdate", "")[:10],
                    "authors": ", ".join(a["name"] for a in s.get("authors", [])[:3]),
                    "abstract": "", "url": f"https://pubmed.ncbi.nlm.nih.gov/{pmid}/",
                    "server": "pubmed"})
    try:
        abstracts = _pubmed_abstracts(ids)
        for p in out:
            p["abstract"] = abstracts.get(p["pmid"], "")
    except requests.RequestException:
        pass  # titles alone still score
    return out


def _pubmed_abstracts(ids: list[str]) -> dict[str, str]:
    """PMID -> abstract text, via efetch XML (one request per 100 ids)."""
    from . import search
    out = {}
    for i in range(0, len(ids), 100):
        search._eutils("einfo", db="pubmed")  # respects the shared rate limit
        r = requests.get(f"{search.EUTILS}/efetch.fcgi", timeout=60,
                         params={"db": "pubmed", "id": ",".join(ids[i:i + 100]), "retmode": "xml",
                                 "tool": "bioflow"})
        r.raise_for_status()
        for art in re.findall(r"<PubmedArticle>(.*?)</PubmedArticle>", r.text, flags=re.S):
            pmid = re.search(r"<PMID[^>]*>(\d+)</PMID>", art)
            parts = re.findall(r"<AbstractText[^>]*>(.*?)</AbstractText>", art, flags=re.S)
            if pmid:
                out[pmid.group(1)] = re.sub(r"<[^>]+>", "", " ".join(parts))
    return out


def _biorxiv(categories, days: int, max_pages: int = 20) -> list[dict]:
    end = date.today()
    start = end - timedelta(days=days)
    out = []
    for cat in categories:
        cursor = 0
        for _ in range(max_pages):
            url = f"{BIORXIV}/{start}/{end}/{cursor}"
            r = requests.get(url, params={"category": cat.replace(" ", "_")}, timeout=30)
            r.raise_for_status()
            js = r.json()
            coll = js.get("collection", [])
            for x in coll:
                out.append({"pmid": "", "doi": x.get("doi", ""), "title": x.get("title", "").strip(),
                            "journal": f"bioRxiv ({x.get('category', cat)})", "date": x.get("date", ""),
                            "authors": x.get("authors", "")[:120], "abstract": x.get("abstract", ""),
                            "url": f"https://www.biorxiv.org/content/{x.get('doi')}v{x.get('version', 1)}",
                            "server": "biorxiv", "version": x.get("version")})
            msg = (js.get("messages") or [{}])[0]
            total = int(msg.get("total") or 0)
            cursor += len(coll)
            if not coll or cursor >= total:
                break
            time.sleep(0.3)
    # keep the newest version of each DOI
    best: dict[str, dict] = {}
    for p in out:
        k = p["doi"].lower()
        if k not in best or int(p.get("version") or 1) > int(best[k].get("version") or 1):
            best[k] = p
    return list(best.values())


def score(p: dict, topic: dict, card_terms: dict[str, list[str]], matched: bool = False) -> tuple[float, list[str]]:
    """Heuristic relevance: modality keywords x priority, method words, journal; card mentions.

    `matched`: the paper came from this topic's own PubMed query (which already filters by modality).
    """
    text = f"{p.get('title', '')} {p.get('abstract', '')}".lower()
    hits = [k for k in topic.get("keywords", []) if k.lower() in text] or (["query"] if matched else [])
    if not hits:
        return 0.0, []
    s = 1.0 + 0.5 * min(len(hits), 3)
    if re.search(METHOD_WORDS, text):
        s += 2.0
    if any(j in (p.get("journal") or "").lower() for j in TOP_JOURNALS):
        s += 1.0
    s *= {1: 1.5, 2: 1.0, 3: 0.7}.get(int(topic.get("priority", 2)), 0.7)
    related = [cid for cid, terms in card_terms.items() if any(t in text for t in terms)]
    return round(s, 2), related


def _card_terms(root: Path) -> dict[str, list[str]]:
    """Words that tie a paper to an existing card (package names in requires/title)."""
    out = {}
    for f in sorted(paths(root)["methods"].glob("*/card.yaml")):
        c = yaml.safe_load(f.read_text(encoding="utf-8"))
        terms = [t.lower() for t in (c.get("requires") or {}).get("packages", []) if len(t) > 3]
        terms += [w.lower() for w in re.findall(r"[A-Za-z][A-Za-z0-9]{4,}", c.get("title", ""))
                  if w[0].isupper() and w.lower() not in {"leiden", "spatial", "marker", "reference"}][:2]
        out[c["id"]] = sorted(set(terms))
    return out


def watch(days: int | None = None, root: Path = ROOT, per_query: int = 40, top: int = 25,
          sources=("pubmed", "biorxiv"), fetched: dict[str, list[dict]] | None = None,
          today: str | None = None, mark_seen: bool = True) -> dict:
    """Screen new papers and write learn/digests/<date>.{md,json}. Returns the digest.

    `fetched` lets an agent pass in results it got from PubMed/bioRxiv MCP tools instead
    ({"pubmed": [...], "biorxiv": [...]}, each paper with title, doi/pmid, journal, date,
    abstract); then no network call is made for that source.
    """
    P = paths(root)
    cfg = load_watch(root)
    days = days or int(cfg.get("window_days", 30))
    seen = Seen(root)
    card_terms = _card_terms(root)
    fetched = fetched or {}
    pool: list[tuple[dict, dict, bool]] = []  # (paper, topic, came from the topic's own query)
    errors = []
    if "biorxiv" in sources:
        try:
            brx = fetched.get("biorxiv")
            if brx is None:
                brx = _biorxiv(cfg.get("biorxiv_categories", ["bioinformatics"]), days)
            for t in cfg["topics"]:
                pool += [(p, t, False) for p in brx]
        except requests.RequestException as e:
            errors.append(f"bioRxiv: {e}")
    if "pubmed" in sources:
        for t in cfg["topics"]:
            if not t.get("pubmed"):
                continue
            try:
                pm = fetched.get("pubmed") if "pubmed" in fetched else _pubmed(t["pubmed"], days, per_query)
                pool += [(p, t, "pubmed" not in fetched) for p in pm]
            except requests.RequestException as e:
                errors.append(f"PubMed {t['id']}: {e}")
    best: dict[str, dict] = {}
    n_screened = set()
    for p, t, matched in pool:
        k = paper_key(p)
        n_screened.add(k)
        if seen.match(p):
            continue
        s, related = score(p, t, card_terms, matched)
        if s <= 0:
            continue
        cand = {**p, "key": k, "score": s, "topic": t["id"], "modality": t["modality"],
                "priority": t.get("priority", 2), "related_cards": related}
        if k not in best or s > best[k]["score"]:
            best[k] = cand
    ranked = _rank(list(best.values()), cfg["topics"], top)
    today = today or date.today().isoformat()
    if mark_seen:  # screened candidates are not shown again in the next digest
        for c in ranked:
            seen.add(c, "candidate", found_by="bioflow.learn.watch")
        seen.save()
    digest = {"date": today, "window_days": days, "n_screened": len(n_screened),
              "n_candidates": len(ranked), "errors": errors, "candidates": ranked}
    _write_json(P["digests"] / f"{today}.json", digest)
    (P["digests"] / f"{today}.md").write_text(digest_md(digest), encoding="utf-8")
    st = _read_json(P["learn"] / "state.json", {})
    st["last_run"] = max(st.get("last_run", ""), today)
    _write_json(P["learn"] / "state.json", st)
    return digest


QUOTA = {1: 0.25, 2: 0.08, 3: 0.06}  # share of `top` reserved per topic, by priority


def _rank(cands: list[dict], topics: list[dict], top: int) -> list[dict]:
    """Best first, but every topic keeps a small quota so bulk, omics and docking are not
    crowded out by the much larger single-cell / spatial stream."""
    order = sorted(cands, key=lambda c: (-c["score"], c["priority"], c.get("date", "")))
    picked, keys = [], set()
    for t in topics:
        q = max(1, round(top * QUOTA.get(int(t.get("priority", 2)), 0.06)))
        for c in [c for c in order if c["topic"] == t["id"]][:q]:
            picked.append(c)
            keys.add(c["key"])
    picked += [c for c in order if c["key"] not in keys][:max(0, top - len(picked))]
    return sorted(picked[:top], key=lambda c: (-c["score"], c["priority"]))


def digest_md(d: dict) -> str:
    lines = [f"# Literature watch {d['date']}", "",
             f"Window {d['window_days']} days · {d['n_screened']} papers screened · "
             f"{d['n_candidates']} new candidates (not reviewed yet, nothing changed in methods/).", ""]
    if d.get("errors"):
        lines += ["Errors: " + "; ".join(d["errors"]), ""]
    lines += ["| score | modality | paper | source | related card |", "| --- | --- | --- | --- | --- |"]
    for c in d["candidates"]:
        ident = f"PMID {c['pmid']}" if c.get("pmid") else f"doi {c['doi']}"
        lines.append(f"| {c['score']} | {c['modality']} | [{c['title'][:110]}]({c['url']}) | "
                     f"{c['journal'][:40]} · {ident} | {', '.join(c['related_cards']) or ''} |")
    for x in d.get("drafted", []):
        lines.append(f"\nDrafted for review: {x}")
    return "\n".join(lines) + "\n"


# ---------------- 1b. agent search (Antigravity / any LLM with web search) ----------------

OVERLAP_DAYS = 3


def window(root: Path = ROOT, today: str | None = None) -> tuple[str, int]:
    """Search window for this run: from the last run (minus a 3-day overlap) to today, so a
    skipped week leaves no gap. 7 to 60 days; the first run uses watch.yaml window_days."""
    st = _read_json(paths(root)["learn"] / "state.json", {})
    t = date.fromisoformat(today) if today else date.today()
    if st.get("last_run"):
        days = (t - date.fromisoformat(st["last_run"])).days + OVERLAP_DAYS
        days = min(max(days, 7), 60)
    else:
        days = int(load_watch(root).get("window_days", 30))
    return (t - timedelta(days=days)).isoformat(), days


def check_seen(items: list[str], root: Path = ROOT) -> list[tuple[str, str | None]]:
    """For DOIs, PMIDs or titles: which are already screened (key) and which are new (None)."""
    seen = Seen(root)
    out = []
    for x in items:
        x = str(x).strip()
        if x.isdigit() or x.lower().startswith("pmid:"):
            p = {"pmid": x.lower().removeprefix("pmid:")}
        elif norm_doi(x).startswith("10."):
            p = {"doi": x}
        else:
            p = {"title": x}
        out.append((x, seen.match(p)))
    return out


def ingest(found: list[dict], found_by: str, root: Path = ROOT, crosscheck: bool = True,
           today: str | None = None, fetched: dict | None = None) -> dict:
    """Record what an agent found with its own search, drop repeats, and look for misses.

    `found`: papers with title and doi or pmid (journal, date, url, topic = a watch.yaml topic id,
    note optional). Returns the digest: `new` (never screened before), `duplicates` (already in
    seen.json, also preprint vs journal by title), `missed` (the PubMed + bioRxiv cross-check found
    them in the same window but the agent did not; the agent must look at these too), and
    `coverage` (topics the agent returned nothing for)."""
    P = paths(root)
    cfg = load_watch(root)
    today = today or date.today().isoformat()
    start, days = window(root, today)
    seen = Seen(root)
    new, dups, batch = [], [], set()
    for p in found:
        p = {**p, "doi": norm_doi(p.get("doi")), "pmid": str(p.get("pmid") or "").strip()}
        if not p.get("title") or not (p["doi"] or p["pmid"]):
            dups.append({**p, "why": "skipped: needs title and doi or pmid"})
            continue
        k = seen.match(p)
        if k or paper_key(p) in batch:
            dups.append({**p, "why": f"already screened ({k or 'same batch'})"})
            continue
        batch.add(paper_key(p))
        seen.add(p, "screened", found_by=found_by, topic=p.get("topic", ""))
        new.append(p)
    seen.save()
    missed, errors, n_cross = [], [], 0
    if crosscheck:
        d = watch(days, root, fetched=fetched, today=today, mark_seen=True)
        missed, errors, n_cross = d["candidates"], d["errors"], d["n_screened"]
        for c in missed:
            c["via"] = "cross-check"
    topics = [t["id"] for t in cfg["topics"]]
    got = {t: sum(1 for p in found if p.get("topic") == t) for t in topics}
    digest = {"date": today, "window_days": days, "window_start": start, "found_by": found_by,
              "n_found": len(found), "n_screened": len(found) + n_cross, "new": new, "duplicates": dups,
              "missed": missed, "coverage": got, "empty_topics": [t for t, n in got.items() if n == 0],
              "errors": errors, "candidates": [{**p, "via": "agent"} for p in new] + missed}
    digest["n_candidates"] = len(digest["candidates"])
    _write_json(P["digests"] / f"{today}.json", digest)
    (P["digests"] / f"{today}.md").write_text(ingest_md(digest), encoding="utf-8")
    st = _read_json(P["learn"] / "state.json", {})
    st["last_run"] = today
    st.setdefault("runs", []).append({"date": today, "found_by": found_by, "window_days": days,
                                      "found": len(found), "new": len(new), "duplicates": len(dups),
                                      "missed": len(missed)})
    _write_json(P["learn"] / "state.json", st)
    return digest


def ingest_md(d: dict) -> str:
    def row(p):
        ident = f"doi {p['doi']}" if p.get("doi") else f"PMID {p.get('pmid')}"
        return f"| {p.get('topic') or p.get('modality', '')} | [{p['title'][:110]}]({p.get('url', '')}) | {ident} |"
    L = [f"# Literature watch {d['date']}", "",
         f"Window {d['window_start']} → {d['date']} ({d['window_days']} days) · found by {d['found_by']}: "
         f"{d['n_found']} papers, {len(d['new'])} new, {len(d['duplicates'])} already screened · "
         f"cross-check found {len(d['missed'])} more.", ""]
    if d["empty_topics"]:
        L += [f"**Topics with no results from the agent:** {', '.join(d['empty_topics'])}. Search them again.", ""]
    for title, items in (("New (agent search)", d["new"]), ("Missed by the agent (PubMed + bioRxiv cross-check)", d["missed"])):
        L += [f"## {title}", "", "| topic | paper | id |", "| --- | --- | --- |"] + [row(p) for p in items] + [""]
    if d["duplicates"]:
        L += ["## Already screened (skipped)", ""] + [f"- {p['title'][:110]}: {p['why']}" for p in d["duplicates"]] + [""]
    if d.get("errors"):
        L += ["Errors: " + "; ".join(d["errors"])]
    return "\n".join(L) + "\n"


# ---------------- 2. propose ----------------

def _review_block(found_by: str, evidence: list[str], why: str, kind: str = "new",
                  updates: str | None = None, by: str = "agent") -> dict:
    b = {"state": "pending", "proposed": date.today().isoformat(), "proposed_by": by,
         "found_by": found_by, "evidence": evidence, "why_new": why, "kind": kind}
    if updates:
        b["updates"] = updates
    return b


def propose_card(card: dict, found_by: str, evidence: list[str], why: str, run_py: str | None = None,
                 updates: str | None = None, by: str = "agent", root: Path = ROOT) -> Path:
    """Write a draft card to learn/inbox/<id>/card.yaml for review. Returns its folder.

    The card is forced to `default: false`; `verified` is refused (only a toy-data test can
    promote a card). Without `run_py` the status is `draft`.
    """
    P = paths(root)
    card = {k: v for k, v in card.items() if not k.startswith("_")}
    cid = card["id"]
    if updates and not run_py:
        card["status"] = "draft"  # metadata-only revision; accept() keeps the card's own status and code
    if card.get("status") == "verified":
        raise ValueError("a literature proposal cannot be verified; use draft or contract")
    card.setdefault("status", "contract" if run_py else "draft")
    if card["status"] == "contract" and not run_py:
        raise ValueError("status contract needs run_py")
    card["default"] = False
    card["review"] = _review_block(found_by, evidence, why, "update" if updates else "new", updates, by)
    if (P["methods"] / cid).exists() and not updates:
        raise ValueError(f"methods/{cid} already exists; pass updates={cid!r} to propose a revision")
    d = P["inbox"] / cid
    d.mkdir(parents=True, exist_ok=True)
    (d / "card.yaml").write_text(yaml.safe_dump(card, sort_keys=False, allow_unicode=True, width=100),
                                 encoding="utf-8")
    if run_py:
        (d / "run.py").write_text(run_py, encoding="utf-8")
    errs = check_card(d)
    if errs:
        shutil.rmtree(d)
        raise ValueError(f"{cid}: " + "; ".join(errs))
    _mark_seen(root, evidence, "drafted", cid)
    return d


def propose_lesson(text: str, why: str, applies_to: str, source: str, found_by: str,
                   lid: str | None = None, by: str = "agent", origin: str = "literature watch",
                   supersedes: str | None = None, root: Path = ROOT) -> dict:
    """Add a pending lesson to learn/inbox/lessons.yaml.

    `supersedes`: id (`lesson_` + first 10 hex of the line's sha1) or exact line of a LESSONS.md entry that this
    lesson replaces. Accepting it puts the new lesson in that entry's place and moves the old line
    to `learn/retired_lessons.md` with the date and reason, so nothing is silently deleted.
    """
    P = paths(root)
    items = _read_lessons(root)
    lid = lid or re.sub(r"[^a-z0-9]+", "_", text.lower())[:40].strip("_")
    if any(x["id"] == lid for x in items):
        raise ValueError(f"lesson {lid!r} already pending")
    item = {"id": lid, "text": text.rstrip("."), "why": why.rstrip("."), "applies_to": applies_to.rstrip("."),
            "source": source, "found_by": found_by, "origin": origin, "state": "pending",
            "proposed": date.today().isoformat(), "proposed_by": by}
    if supersedes:
        old = _find_lesson_line(root, supersedes)
        if old is None:
            raise ValueError(f"no LESSONS.md entry matches {supersedes!r}")
        item["action"] = "supersede"
        item["lesson_line"] = old
    items.append(item)
    _write_lessons(root, items)
    _mark_seen(root, [source], "drafted", f"lesson:{lid}")
    return item


def _find_lesson_line(root: Path, ref: str) -> str | None:
    """A LESSONS.md bullet by its id (lesson_<first 10 hex of sha1 of the line>) or its exact text."""
    import hashlib
    ref = ref.strip()
    f = Path(root) / "LESSONS.md"
    for raw in (f.read_text(encoding="utf-8").splitlines() if f.exists() else []):
        line = raw.strip()
        if line.startswith("- ") and ref in ("lesson_" + hashlib.sha1(line.encode("utf-8")).hexdigest()[:10], line):
            return line
    return None


def lesson_line(text: str, why: str, applies_to: str, source: str, origin: str, today: str) -> str:
    """One LESSONS.md bullet: what, why, where it applies, where it came from, when it was last checked."""
    line = f"- [{today} · {origin}] {text.rstrip('.')}. Why: {why.rstrip('.')}. Applies to: {applies_to.rstrip('.')}."
    if source:
        line += f" Source: {source.rstrip('.')}."
    return line + f" Verified: {today}."


def retire_lesson(root: Path, line: str, reason: str, today: str, replaced_by: str = "") -> None:
    """Move a bullet out of LESSONS.md into learn/retired_lessons.md (kept for audit, never deleted)."""
    P = paths(root)
    lines = P["LESSONS"].read_text(encoding="utf-8").splitlines()
    kept = [l for l in lines if l.strip() != line.strip()]
    if len(kept) == len(lines):
        raise ValueError("lesson line not found in LESSONS.md")
    P["LESSONS"].write_text("\n".join(kept) + "\n", encoding="utf-8")
    f = P["retired"]
    head = ("# Retired lessons\n\nLessons taken out of `LESSONS.md` (pruned as unused or replaced by a newer one).\n"
            "Kept for audit; agents do not follow them. Newest first.\n\n")
    old = f.read_text(encoding="utf-8") if f.exists() else head
    why = reason.replace("]", ")").strip() or "retired"
    if replaced_by:
        why += f"; replaced by: {replaced_by.replace(']', ')')}"
    entry = f"- [{today} · retired: {why}] {line.strip()[2:]}"
    body = old.split("\n")
    at = next((i for i, l in enumerate(body) if l.startswith("- [")), len(body))
    body.insert(at, entry)
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text("\n".join(body).rstrip("\n") + "\n", encoding="utf-8")


def _read_lessons(root: Path) -> list[dict]:
    f = paths(root)["lessons"]
    return (yaml.safe_load(f.read_text(encoding="utf-8")) or []) if f.exists() else []


def _write_lessons(root: Path, items: list[dict]) -> None:
    f = paths(root)["lessons"]
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(yaml.safe_dump(items, sort_keys=False, allow_unicode=True, width=100), encoding="utf-8")


def _mark_seen(root: Path, evidence: list[str], state: str, what: str) -> None:
    seen = Seen(root)
    changed = False
    for e in evidence:
        e = str(e).strip()
        if not e:
            continue
        low = e.lower()
        if low.startswith("pmid:") or e.isdigit():
            p = {"pmid": low.removeprefix("pmid:")}
        elif low.startswith("doi:") or low.startswith("10."):
            p = {"doi": e}
        else:
            continue  # non-literature evidence (e.g. reflection:, adhoc:, LESSONS.md:) never pollutes seen.json
        k = seen.add(p, state)
        seen.d[k]["state"], seen.d[k]["as"] = state, what
        changed = True
    if changed:
        seen.save()


# ---------------- 3. review ----------------

def check_card(d: Path) -> list[str]:
    c = yaml.safe_load((d / "card.yaml").read_text(encoding="utf-8"))
    c["_dir"] = d
    errs = M.validate(c)
    if c.get("default"):
        errs.append("proposals cannot be default (defaults change only in rules.py, by hand)")
    if c.get("status") == "verified":
        errs.append("proposals cannot be verified")
    rv = c.get("review") or {}
    if not rv.get("evidence") or not rv.get("found_by"):
        errs.append("review.evidence and review.found_by are required")
    return errs


def inbox(root: Path = ROOT) -> dict:
    P = paths(root)
    cards = []
    for f in sorted(P["inbox"].glob("*/card.yaml")):
        c = yaml.safe_load(f.read_text(encoding="utf-8"))
        c["problems"] = check_card(f.parent)
        c["has_code"] = (f.parent / "run.py").exists()
        c["code"] = (f.parent / "run.py").read_text(encoding="utf-8") if c["has_code"] else ""
        c["card_yaml"] = f.read_text(encoding="utf-8")
        if (c.get("review") or {}).get("kind") == "update":
            from . import arena
            c["arena"] = arena.load(c["id"], root)
            c["arena_status"] = arena.status(c["id"], root) if c["arena"] else None
            c["blocked"] = arena.gate(c["id"], root)
            c["problems"] = c["problems"] + c["blocked"]
        cards.append(c)
    from . import checks
    pending_checks = checks.pending(root)
    lessons = [x for x in _read_lessons(root) if x.get("state") == "pending"]
    digests = sorted(P["digests"].glob("*.json"))
    last = _read_json(digests[-1], {}) if digests else {}
    if last:
        last = {k: last.get(k) for k in ("date", "window_days", "n_screened", "n_candidates", "errors",
                                         "found_by", "empty_topics")} | {"n_missed": len(last.get("missed", [])),
            "top": [{k: c.get(k) for k in ("title", "url", "journal", "score", "modality", "topic", "via", "related_cards")}
                    for c in last.get("candidates", [])[:20]]}
    log = []
    if P["log"].exists():
        log = [json.loads(l) for l in P["log"].read_text(encoding="utf-8").splitlines() if l.strip()][-15:][::-1]
    return {"cards": cards, "lessons": lessons, "checks": pending_checks, "last_digest": last, "log": log,
            "watch": load_watch(root) if P["watch"].exists() else {}}


def accept(kind: str, item_id: str, by: str = "user", note: str = "", root: Path = ROOT) -> str:
    """Accept a pending card (moves into methods/) or lesson (prepends to LESSONS.md)."""
    P = paths(root)
    today = date.today().isoformat()
    if kind == "card":
        src = P["inbox"] / item_id
        errs = check_card(src)
        if errs:
            raise ValueError("; ".join(errs))
        c = yaml.safe_load((src / "card.yaml").read_text(encoding="utf-8"))
        dst = P["methods"] / item_id
        if dst.exists() and (c["review"].get("kind") != "update"):
            raise ValueError(f"methods/{item_id} already exists")
        from . import arena
        blocked = arena.gate(item_id, root) if dst.exists() else []
        if blocked:  # new code for a benchmarked card only through the arena (bioflow.arena)
            raise ValueError("; ".join(blocked))
        c["review"].update({"state": "accepted", "reviewed": today, "reviewed_by": by})
        if note:
            c["review"]["note"] = note
        won = arena.load(item_id, root) if dst.exists() else None
        if won:
            arena.install(item_id, c, src, today, root)
            shutil.rmtree(src)
            _log(root, action="accept", kind="card", id=item_id, by=by, note=note,
                 version=c.get("version"), arena=won.get("verdict"))
            return f"methods/{item_id} (v{c.get('version')})"
        if dst.exists():  # a revision of an existing card: keep its code unless one was proposed
            old = yaml.safe_load((dst / "card.yaml").read_text(encoding="utf-8"))
            c["default"] = bool(old.get("default"))  # never changed by a proposal
            if not (src / "run.py").exists() and (dst / "run.py").exists():
                c["status"] = old.get("status", c["status"])
                c["receipts"] = old.get("receipts", c.get("receipts"))
        dst.mkdir(parents=True, exist_ok=True)
        (dst / "card.yaml").write_text(yaml.safe_dump(c, sort_keys=False, allow_unicode=True, width=100),
                                       encoding="utf-8")
        for filename in M.CARD_FILES:
            if (src / filename).is_file():
                shutil.copy2(src / filename, dst / filename)
        shutil.rmtree(src)
        _log(root, action="accept", kind="card", id=item_id, by=by, note=note)
        return f"methods/{item_id}"
    if kind == "check":
        from . import checks
        written = checks.accept(item_id, root=root)
        _log(root, action="accept", kind="check", id=item_id, by=by, note=note, written=written)
        return ", ".join(written)
    if kind == "lesson":
        items = _read_lessons(root)
        x = next((i for i in items if i["id"] == item_id and i.get("state") == "pending"), None)
        if x is None:
            raise KeyError(item_id)
        if x.get("action") == "prune":
            target = (x.get("lesson_line") or "").strip()
            try:
                retire_lesson(root, target, f"pruned, {x.get('why') or 'unused'}" + (f"; {note}" if note else ""), today)
            except ValueError:
                raise ValueError(f"lesson line not found in LESSONS.md for {item_id}")
            _write_lessons(root, [i for i in items if i["id"] != item_id])
            _log(root, action="accept", kind="lesson", id=item_id, by=by, note=note, pruned_line=target)
            return "LESSONS.md"
        origin = x.get("origin") or "literature watch"
        line = lesson_line(x["text"], x["why"], x["applies_to"], x.get("source", ""), origin, today)
        lines = P["LESSONS"].read_text(encoding="utf-8").splitlines()
        old = (x.get("lesson_line") or "").strip() if x.get("action") == "supersede" else ""
        at = next((i for i, l in enumerate(lines) if old and l.strip() == old), None)
        if old and at is None:
            raise ValueError(f"lesson to replace no longer in LESSONS.md for {item_id}")
        if at is None:
            at = next((i for i, l in enumerate(lines) if l.startswith("- [")), len(lines))
        lines.insert(at, line)
        P["LESSONS"].write_text("\n".join(lines) + "\n", encoding="utf-8")
        if old:
            retire_lesson(root, old, f"superseded{'; ' + note if note else ''}", today, replaced_by=x["text"])
        _write_lessons(root, [i for i in items if i["id"] != item_id])
        _log(root, action="accept", kind="lesson", id=item_id, by=by, note=note)
        return "LESSONS.md"
    raise ValueError(f"unknown kind {kind!r}")


def reject(kind: str, item_id: str, reason: str = "", by: str = "user", root: Path = ROOT) -> str:
    """Drop a pending proposal; its sources stay in seen.json as rejected, with the reason."""
    P = paths(root)
    if kind == "card":
        src = P["inbox"] / item_id
        c = yaml.safe_load((src / "card.yaml").read_text(encoding="utf-8"))
        _mark_seen(root, (c.get("review") or {}).get("evidence", []), "rejected", item_id)
        shutil.rmtree(src)
    elif kind == "check":
        from . import checks
        checks.reject(item_id, root=root)
    elif kind == "lesson":
        items = _read_lessons(root)
        x = next((i for i in items if i["id"] == item_id), None)
        if x is None:
            raise KeyError(item_id)
        if x.get("action") != "prune":
            _mark_seen(root, [x["source"]], "rejected", f"lesson:{item_id}")
        _write_lessons(root, [i for i in items if i["id"] != item_id])
    else:
        raise ValueError(f"unknown kind {kind!r}")
    _log(root, action="reject", kind=kind, id=item_id, by=by, note=reason)
    return "rejected"


def check(root: Path = ROOT) -> dict[str, list[str]]:
    """Validate the inbox, and that rules.py never names a card that is not in methods/."""
    P = paths(root)
    problems = {f.parent.name: check_card(f.parent) for f in sorted(P["inbox"].glob("*/card.yaml"))}
    problems = {k: v for k, v in problems.items() if v}
    rules = (P["root"] / "bioflow" / "rules.py")
    if rules.exists():
        named = set(re.findall(r'"([a-z0-9_]+)"', rules.read_text(encoding="utf-8")))
        inbox_ids = {f.parent.name for f in P["inbox"].glob("*/card.yaml")
                     if not (P["methods"] / f.parent.name).exists()}  # a new version of an existing card is fine
        for cid in named & inbox_ids:
            problems.setdefault(cid, []).append("rules.py names a card that is still pending review")
    for x in _read_lessons(root):
        miss = [k for k in LESSON_FIELDS if not x.get(k)]
        if miss:
            problems.setdefault(f"lesson:{x.get('id')}", []).append("missing " + ", ".join(miss))
    return problems

