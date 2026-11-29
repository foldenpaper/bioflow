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


def paper_key(p: dict) -> str:
    """Stable id for de-duplication: DOI (lower case) if known, else PMID."""
    doi = (p.get("doi") or "").lower().strip()
    return f"doi:{doi}" if doi else f"pmid:{p.get('pmid')}"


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
          today: str | None = None) -> dict:
    """Screen new papers and write learn/digests/<date>.{md,json}. Returns the digest.

    `fetched` lets an agent pass in results it got from PubMed/bioRxiv MCP tools instead
    ({"pubmed": [...], "biorxiv": [...]}, each paper with title, doi/pmid, journal, date,
    abstract); then no network call is made for that source.
    """
    P = paths(root)
    cfg = load_watch(root)
    days = days or int(cfg.get("window_days", 30))
    seen = _read_json(P["seen"], {})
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
        if k in seen:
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
    for c in ranked:  # screened candidates are not shown again in the next digest
        seen[c["key"]] = {"state": "candidate", "date": today, "title": c["title"][:140]}
    _write_json(P["seen"], seen)
    digest = {"date": today, "window_days": days, "n_screened": len(n_screened),
              "n_candidates": len(ranked), "errors": errors, "candidates": ranked}
    _write_json(P["digests"] / f"{today}.json", digest)
    (P["digests"] / f"{today}.md").write_text(digest_md(digest), encoding="utf-8")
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
                   lid: str | None = None, by: str = "agent", root: Path = ROOT) -> dict:
    """Add a pending lesson to learn/inbox/lessons.yaml."""
    P = paths(root)
    items = _read_lessons(root)
    lid = lid or re.sub(r"[^a-z0-9]+", "_", text.lower())[:40].strip("_")
    if any(x["id"] == lid for x in items):
        raise ValueError(f"lesson {lid!r} already pending")
    item = {"id": lid, "text": text.rstrip("."), "why": why.rstrip("."), "applies_to": applies_to.rstrip("."),
            "source": source, "found_by": found_by, "state": "pending",
            "proposed": date.today().isoformat(), "proposed_by": by}
    items.append(item)
    _write_lessons(root, items)
    _mark_seen(root, [source], "drafted", f"lesson:{lid}")
    return item


def _read_lessons(root: Path) -> list[dict]:
    f = paths(root)["lessons"]
    return (yaml.safe_load(f.read_text(encoding="utf-8")) or []) if f.exists() else []


def _write_lessons(root: Path, items: list[dict]) -> None:
    f = paths(root)["lessons"]
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(yaml.safe_dump(items, sort_keys=False, allow_unicode=True, width=100), encoding="utf-8")


def _mark_seen(root: Path, evidence: list[str], state: str, what: str) -> None:
    P = paths(root)
    seen = _read_json(P["seen"], {})
    for e in evidence:
        e = str(e).strip()
        k = e.lower() if e.lower().startswith(("doi:", "pmid:")) else (
            f"pmid:{e}" if e.isdigit() else f"doi:{e.lower().removeprefix('https://doi.org/')}")
        seen[k] = {**seen.get(k, {}), "state": state, "date": date.today().isoformat(), "as": what}
    _write_json(P["seen"], seen)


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
        cards.append(c)
    lessons = [x for x in _read_lessons(root) if x.get("state") == "pending"]
    digests = sorted(P["digests"].glob("*.json"))
    last = _read_json(digests[-1], {}) if digests else {}
    if last:
        last = {k: last[k] for k in ("date", "window_days", "n_screened", "n_candidates", "errors")} | {
            "top": [{k: c.get(k) for k in ("title", "url", "journal", "score", "modality", "related_cards")}
                    for c in last.get("candidates", [])[:12]]}
    log = []
    if P["log"].exists():
        log = [json.loads(l) for l in P["log"].read_text(encoding="utf-8").splitlines() if l.strip()][-15:][::-1]
    return {"cards": cards, "lessons": lessons, "last_digest": last, "log": log,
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
        c["review"].update({"state": "accepted", "reviewed": today, "reviewed_by": by})
        if note:
            c["review"]["note"] = note
        if dst.exists():  # a revision of an existing card: keep its code unless one was proposed
            old = yaml.safe_load((dst / "card.yaml").read_text(encoding="utf-8"))
            c["default"] = bool(old.get("default"))  # never changed by a proposal
            if not (src / "run.py").exists() and (dst / "run.py").exists():
                c["status"] = old.get("status", c["status"])
                c["receipts"] = old.get("receipts", c.get("receipts"))
        dst.mkdir(parents=True, exist_ok=True)
        (dst / "card.yaml").write_text(yaml.safe_dump(c, sort_keys=False, allow_unicode=True, width=100),
                                       encoding="utf-8")
        if (src / "run.py").exists():
            shutil.copy2(src / "run.py", dst / "run.py")
        shutil.rmtree(src)
        _log(root, action="accept", kind="card", id=item_id, by=by, note=note)
        return f"methods/{item_id}"
    if kind == "lesson":
        items = _read_lessons(root)
        x = next((i for i in items if i["id"] == item_id and i.get("state") == "pending"), None)
        if x is None:
            raise KeyError(item_id)
        line = (f"- [{today} · literature watch] {x['text']}. Why: {x['why']} ({x['source']}). "
                f"Applies to: {x['applies_to']}.")
        text = P["LESSONS"].read_text(encoding="utf-8")
        lines = text.splitlines()
        at = next((i for i, l in enumerate(lines) if l.startswith("- [")), len(lines))
        lines.insert(at, line)
        P["LESSONS"].write_text("\n".join(lines) + "\n", encoding="utf-8")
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
    elif kind == "lesson":
        items = _read_lessons(root)
        x = next((i for i in items if i["id"] == item_id), None)
        if x is None:
            raise KeyError(item_id)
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
        inbox_ids = {f.parent.name for f in P["inbox"].glob("*/card.yaml")}
        for cid in named & inbox_ids:
            problems.setdefault(cid, []).append("rules.py names a card that is still pending review")
    for x in _read_lessons(root):
        miss = [k for k in LESSON_FIELDS if not x.get(k)]
        if miss:
            problems.setdefault(f"lesson:{x.get('id')}", []).append("missing " + ", ".join(miss))
    return problems


# ---------------- weekly schedule (macOS launchd, no LLM) ----------------

LAUNCHD_LABEL = "com.bioflow.learnwatch"


def launchd_plist(python: str, repo: Path = ROOT, weekday: int = 1, hour: int = 9, days: int = 10) -> str:
    """A LaunchAgent that runs `learn watch` every week (weekday 1 = Monday) and shows a
    macOS notification. The window overlaps the week; seen.json drops repeats."""
    log = Path(repo) / "learn" / "watch.log"
    cmd = (f'cd "{repo}" && "{python}" -m bioflow learn watch --days {days} >> "{log}" 2>&1; '
           f'n=$("{python}" -c "import json,glob;f=sorted(glob.glob(\'learn/digests/*.json\'))[-1];'
           f'print(json.load(open(f))[\'n_candidates\'])"); '
           f'osascript -e "display notification \\"本周 $n 篇候选，让 Antigravity 提炼\\" with title \\"BioFlow 文献追踪\\""')
    esc = cmd.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
    return f"""<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE plist PUBLIC "-//Apple//DTD PLIST 1.0//EN" "http://www.apple.com/DTDs/PropertyList-1.0.dtd">
<plist version="1.0">
<dict>
  <key>Label</key><string>{LAUNCHD_LABEL}</string>
  <key>ProgramArguments</key><array><string>/bin/bash</string><string>-lc</string><string>{esc}</string></array>
  <key>StartCalendarInterval</key><dict><key>Weekday</key><integer>{weekday}</integer><key>Hour</key><integer>{hour}</integer><key>Minute</key><integer>0</integer></dict>
  <key>RunAtLoad</key><false/>
</dict>
</plist>
"""


def schedule(install: bool = True, weekday: int = 1, hour: int = 9) -> str:
    """Install or remove the weekly LaunchAgent on this Mac (runs only while the Mac is awake;
    a missed run happens at the next wake)."""
    import subprocess
    import sys
    f = Path.home() / "Library" / "LaunchAgents" / f"{LAUNCHD_LABEL}.plist"
    subprocess.run(["launchctl", "unload", str(f)], capture_output=True)
    if not install:
        f.unlink(missing_ok=True)
        return f"removed {f}"
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(launchd_plist(sys.executable, ROOT, weekday, hour), encoding="utf-8")
    subprocess.run(["launchctl", "load", str(f)], check=True)
    return f"installed {f}: every weekday {weekday} at {hour}:00, log learn/watch.log"
