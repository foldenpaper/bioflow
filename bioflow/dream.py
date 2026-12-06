"""Weekly memory review ("dreaming"): look back over recent work and queue lesson proposals.

Modelled on the offline consolidation Anthropic calls dreaming, but built on BioFlow's own files so
every agent (Antigravity, Claude Code, Codex) can run it and no API quota is needed. It reads the
event logs (results/runs/, reflection.json, edits.jsonl, decisions.yaml, lesson hits), never edits
LESSONS.md, methods/ or rules.py, and writes only:

- proposals to `learn/inbox/lessons.yaml` (reviewed by the user in the notebook, like the
  literature watch): recurring run problems (`reflect.promote_recurring`), long-unused lessons
  (`memory.propose_prune_lessons`) and recommendations the user keeps overriding;
- a report `learn/dreams/<date>.md` + `.json`: activity in the window, lessons that lack a source or
  a verified date, possible duplicate lessons, and notes in agent-private memory that mention
  BioFlow science and belong in the repository instead.

The agent that runs it reads the report and may add its own `learn.propose_lesson(...)` items
(with `supersedes=` when a lesson is contradicted). Deterministic, no LLM.
"""
from __future__ import annotations

import datetime as _dt
import json
import re
from pathlib import Path

import yaml

from . import learn, memory
from . import notebook as nb
from .project import ROOT, default_base, program_of, topic_id

# Words that mark a private note as being about analysis rather than about how to talk to the user.
SCIENCE_TERMS = ("阈值", "线粒体", "批次", "重复", "样本", "注释", "差异", "通路", "富集", "质控", "细胞",
                 "threshold", "cutoff", "replicate", "batch", "pseudobulk", "marker", "qc", "doublet",
                 "deseq", "limma", "leiden", "harmony", "scvi", "enrichment", "gsea", "lessons.md")
_TOKEN = re.compile(r"[a-z0-9_]+|[一-鿿]")


def _date(s) -> str:
    s = str(s or "")[:10]
    return s if re.match(r"^\d{4}-\d{2}-\d{2}$", s) else ""


def _decision_class(key: str) -> str:
    """`GSE1:qc:mt_cap` -> `qc:mt_cap`; per-sample and numbered parts collapse so topics compare."""
    parts = str(key).split(":")
    if len(parts) < 2:
        return key
    rest = parts[1:]
    if rest[0] == "qc" and len(rest) > 1 and rest[1] != "mt_cap":
        return "qc:sample"
    if rest[0] in ("hypothesis",):
        return rest[0]
    return ":".join(rest)


def _topics(base: Path) -> list[Path]:
    return nb.all_topics(base) if base.exists() else []


def activity(base: Path, since: str) -> list[dict]:
    """Runs, reflection findings, user edits and user-answered decisions per topic since `since`."""
    out, seen_programs = [], set()
    for proj in _topics(base):
        tid = topic_id(proj)
        row = {"topic": tid, "runs": 0, "failed_runs": 0, "reflections": 0, "edits": 0, "answered": 0}
        rdir = proj / "results" / "runs"
        if rdir.exists():
            for rf in rdir.glob("*/run.json"):
                try:
                    r = json.loads(rf.read_text(encoding="utf-8"))
                except (OSError, ValueError):
                    continue
                d = _date(r.get("started")) or _dt.date.fromtimestamp(rf.stat().st_mtime).isoformat()
                if d >= since:
                    row["runs"] += 1
                    row["failed_runs"] += r.get("status") == "failed"
            for ff in rdir.glob("*/reflection.json"):
                try:
                    data = json.loads(ff.read_text(encoding="utf-8"))
                except (OSError, ValueError):
                    continue
                for e in data.get("entries") or []:
                    if (_date((e.get("source") or {}).get("date")) or _date(data.get("time"))) >= since:
                        row["reflections"] += 1
        for d in _load_decisions(proj):
            if d.get("status") == "resolved" and d.get("by") not in (None, "agent") \
                    and _date(d.get("resolved_at")) >= since:
                row["answered"] += 1
        prog = program_of(proj)
        if prog not in seen_programs:
            seen_programs.add(prog)
            ef = prog / "edits.jsonl"
            if ef.exists():
                for line in ef.read_text(encoding="utf-8").splitlines():
                    try:
                        e = json.loads(line)
                    except ValueError:
                        continue
                    if _date(e.get("at")) >= since:
                        row["edits"] += 1
        if any(row[k] for k in ("runs", "reflections", "edits", "answered")):
            out.append(row)
    return out


def _load_decisions(proj: Path) -> list[dict]:
    f = proj / "decisions.yaml"
    if not f.exists():
        return []
    try:
        data = yaml.safe_load(f.read_text(encoding="utf-8")) or []
    except yaml.YAMLError:
        return []
    return [d for d in data if isinstance(d, dict)] if isinstance(data, list) else []


def user_overrides(base: Path) -> list[dict]:
    """Decisions the user answered differently from the recommendation, grouped across topics."""
    groups: dict[tuple[str, str], dict] = {}
    for proj in _topics(base):
        for d in _load_decisions(proj):
            rec, chosen = d.get("recommended"), d.get("chosen")
            if d.get("status") != "resolved" or d.get("by") in (None, "agent") or not rec or not chosen \
                    or str(rec) == str(chosen):
                continue
            k = (_decision_class(d.get("key", "")), str(chosen))
            g = groups.setdefault(k, {"class": k[0], "chosen": k[1], "recommended": str(rec),
                                      "title": d.get("title", ""), "label": "", "where": []})
            g["label"] = next((o.get("label", "") for o in d.get("options") or [] if o.get("id") == chosen), "")
            g["where"].append(f"{topic_id(proj)}/decisions.yaml:{d.get('key')}")
    return sorted(groups.values(), key=lambda g: -len(g["where"]))


def propose_overrides(base: Path, root: Path = ROOT, min_topics: int = 2) -> list[dict]:
    """A recommendation the user overrode the same way in >= min_topics topics becomes a lesson proposal."""
    from .reflect import _existing_lesson_markers
    markers = _existing_lesson_markers(root)
    out = []
    for g in user_overrides(base):
        topics = {w.split("/decisions.yaml")[0] for w in g["where"]}
        if len(topics) < min_topics:
            continue
        lid = "override_" + re.sub(r"[^a-z0-9]+", "_", f"{g['class']}_{g['chosen']}".lower()).strip("_")[:40]
        if lid.lower() in markers:
            continue
        choice = g["label"] or g["chosen"]
        out.append(learn.propose_lesson(
            text=f"For '{g['title'] or g['class']}' the user prefers {choice} over the recommended {g['recommended']}",
            why=f"the user chose {g['chosen']} instead of {g['recommended']} in {len(topics)} topics",
            applies_to=f"decision {g['class']} (consider changing the default in bioflow/rules.py by pull request)",
            source="; ".join(g["where"]), found_by="bioflow.dream", lid=lid, by="bioflow.dream",
            origin="memory review", root=root))
        markers.add(lid.lower())
    return out


def _tokens(text: str) -> set[str]:
    return set(_TOKEN.findall(text.lower()))


def lesson_health(root: Path = ROOT, base: Path | None = None, hits_path=None, today: str | None = None,
                  dup_threshold: float = 0.5) -> dict:
    """Lessons with no source or verified date, and pairs that look like duplicates."""
    lessons = memory.parse_lessons(root)
    usage = {u["id"]: u for u in memory.lesson_usage(base=base, root=root, hits_path=hits_path, today=today)}
    no_source = [{"id": x["id"], "line": x["line"], "text": x["text"]} for x in lessons if not x["source"]]
    no_verified = [{"id": x["id"], "line": x["line"], "text": x["text"],
                    "last_used": usage.get(x["id"], {}).get("last_used", x["date"])}
                   for x in lessons if not x["verified"]]
    dups = []
    toks = [(x, _tokens(x["text"])) for x in lessons]
    for i, (a, ta) in enumerate(toks):
        for b, tb in toks[i + 1:]:
            if ta and tb:
                j = len(ta & tb) / len(ta | tb)
                if j >= dup_threshold:
                    dups.append({"a": f"LESSONS.md:{a['line']}", "b": f"LESSONS.md:{b['line']}",
                                 "similarity": round(j, 2)})
    return {"n": len(lessons), "no_source": no_source, "no_verified": no_verified, "duplicates": dups}


def default_private_dirs() -> list[Path]:
    """Claude Code auto memory for a clone named *bioflow* (~/.claude/projects/<path>/memory/)."""
    root = Path.home() / ".claude" / "projects"
    if not root.exists():
        return []
    return sorted(d / "memory" for d in root.iterdir() if "bioflow" in d.name.lower() and (d / "memory").is_dir())


def private_notes(dirs: list[Path], root: Path = ROOT) -> list[dict]:
    """Agent-private memory files that talk about analysis (cards, thresholds, QC...) instead of
    communication preferences. Those belong in LESSONS.md, a card or a skill, via the inbox."""
    mdir = root / "methods"
    cards = [c.parent.name for c in mdir.glob("*/card.yaml")] if mdir.exists() else []
    out = []
    for d in dirs:
        d = Path(d).expanduser()
        if not d.is_dir():
            continue
        for f in sorted(d.rglob("*.md")):
            if f.name.upper() == "MEMORY.MD":
                continue
            try:
                text = f.read_text(encoding="utf-8")
            except (OSError, UnicodeDecodeError):
                continue
            low = text.lower()
            hits = sorted({c for c in cards if c in low} | {t for t in SCIENCE_TERMS if t in low})
            if not hits:
                continue
            desc = next((l.split(":", 1)[1].strip() for l in text.splitlines() if l.startswith("description:")), "")
            out.append({"path": str(f), "terms": hits[:8], "description": desc or text.strip().splitlines()[0][:120]})
    return out


def upgrade_candidates(base: Path, root: Path = ROOT) -> dict:
    """Where a tool should improve (Hyra-style): cards failing their benchmark (-> `learn challenge`) and
    problems that keep coming back across topics (-> `learn propose-check`, a new benchmark case)."""
    out = {"failing_cards": [], "recurring_causes": [], "recurring_review": []}
    try:
        from . import bench
        inbox = Path(root) / "learn" / "inbox"
        for r in bench.coverage():
            if r["grade"] == "fail":
                out["failing_cards"].append({"card": r["card"], "default": r["default"], "failed": r["failed"],
                                             "challenger": (inbox / r["card"] / "card.yaml").exists()})
    except Exception:  # noqa: BLE001 - the report must not fail on one broken card
        pass
    if not base.exists():
        return out
    from .reflect import collect_reflections
    groups: dict[tuple, list] = {}
    for e in collect_reflections(base):
        if e.get("cause_key"):
            groups.setdefault((e["cause_key"], e.get("card") or ""), []).append(e)
    for (ck, card), items in sorted(groups.items()):
        projects = sorted({x["source"]["project"] for x in items})
        if len(items) >= 2:
            out["recurring_causes"].append({"cause_key": ck, "card": card, "n": len(items), "projects": projects,
                                            "example": f"{items[0]['source']['project']}/results/runs/"
                                                       f"{items[0]['source']['run_id']}/reflection.json"})
    seen: dict[tuple, set] = {}
    for proj in _topics(base):
        f = proj / "results" / "review" / "latest.json"
        try:
            items = json.loads(f.read_text(encoding="utf-8")).get("items") or [] if f.exists() else []
        except (OSError, ValueError):
            continue
        for i in items:
            if i.get("level") in ("block", "warn") and i.get("section") not in ("decisions",):
                k = (i.get("section", ""), i.get("kind") or str(i.get("msg", ""))[:60])
                seen.setdefault(k, set()).add(topic_id(proj))
    out["recurring_review"] = [{"section": k[0], "what": k[1], "topics": sorted(v)}
                               for k, v in sorted(seen.items(), key=lambda kv: -len(kv[1])) if len(v) >= 2]
    return out


def dream(base=None, root: Path = ROOT, days: int = 7, today: str | None = None, private_dirs=None,
          stale_days: int = 90, hits_path=None, propose: bool = True, write: bool = True) -> dict:
    """Run the weekly memory review. Returns the report; writes learn/dreams/<date>.{md,json}."""
    root = Path(root)
    base = Path(base) if base is not None else default_base()
    today = today or _dt.date.today().isoformat()
    since = (_dt.date.fromisoformat(today) - _dt.timedelta(days=days)).isoformat()
    proposals = []
    if propose:
        from .reflect import promote_recurring
        if base.exists():
            proposals += promote_recurring(base, root=root)
        proposals += memory.propose_prune_lessons(base=base, stale_days=stale_days, root=root,
                                                  hits_path=hits_path, today=today)
        proposals += propose_overrides(base, root=root)
    dirs = [Path(d) for d in private_dirs] if private_dirs is not None else default_private_dirs()
    report = {
        "date": today, "since": since, "days": days,
        "proposals": [{"id": p["id"], "action": p.get("action", "add"), "text": p["text"],
                       "found_by": p.get("found_by", "")} for p in proposals],
        "activity": activity(base, since),
        "overrides": user_overrides(base),
        "lessons": lesson_health(root, base=base, hits_path=hits_path, today=today),
        "private_notes": private_notes(dirs, root=root),
        "private_dirs": [str(d) for d in dirs],
        "upgrades": upgrade_candidates(base, root),
    }
    if write:
        out = learn.paths(root)["dreams"]
        out.mkdir(parents=True, exist_ok=True)
        (out / f"{today}.json").write_text(json.dumps(report, indent=2, ensure_ascii=False), encoding="utf-8")
        (out / f"{today}.md").write_text(report_md(report), encoding="utf-8")
        state_f = learn.paths(root)["learn"] / "state.json"
        state = json.loads(state_f.read_text(encoding="utf-8")) if state_f.exists() else {}
        state["last_dream"] = today
        state_f.write_text(json.dumps(state, indent=2, ensure_ascii=False), encoding="utf-8")
    return report


def report_md(r: dict) -> str:
    L = [f"# Memory review {r['date']}", "", f"Window: {r['since']} to {r['date']} ({r['days']} days).", ""]
    L += ["## New proposals in learn/inbox/lessons.yaml", ""]
    L += [f"- `{p['id']}` ({p['action']}, {p['found_by']}): {p['text']}" for p in r["proposals"]] or ["- none"]
    L += ["", "## Activity", ""]
    if r["activity"]:
        L += ["| topic | runs | failed | reflection findings | user edits | user answers |", "|---|---|---|---|---|---|"]
        L += [f"| {a['topic']} | {a['runs']} | {a['failed_runs']} | {a['reflections']} | {a['edits']} | {a['answered']} |"
              for a in r["activity"]]
    else:
        L.append("- nothing recorded in this window")
    L += ["", "## Recommendations the user overrode", ""]
    L += [f"- {o['class']}: chose {o['label'] or o['chosen']} over {o['recommended']} "
          f"({len(o['where'])}x: {', '.join(o['where'][:4])})" for o in r["overrides"]] or ["- none"]
    h = r["lessons"]
    L += ["", f"## Lesson health ({h['n']} in LESSONS.md)", ""]
    L += [f"- no source: LESSONS.md:{x['line']} {x['text'][:80]}" for x in h["no_source"]]
    L += [f"- never verified (last used {x['last_used']}): LESSONS.md:{x['line']}" for x in h["no_verified"]]
    L += [f"- possible duplicates: {d['a']} and {d['b']} (similarity {d['similarity']})" for d in h["duplicates"]]
    if not (h["no_source"] or h["no_verified"] or h["duplicates"]):
        L.append("- all lessons have a source and a verified date; no duplicates")
    L += ["", "## Agent-private notes about analysis (move into the repository via the inbox)", ""]
    L += [f"- {p['path']}: {p['description']} [{', '.join(p['terms'])}]" for p in r["private_notes"]] or \
         [f"- none found in {', '.join(r['private_dirs']) or 'no private memory folder'}"]
    u = r.get("upgrades") or {}
    L += ["", "## Tools to improve (arena and new checks)", ""]
    L += [f"- card `{c['card']}`{' (default)' if c['default'] else ''} fails {', '.join(c['failed'])}: "
          + ("challenger pending in learn/inbox/" if c["challenger"] else
             f"`python -m bioflow learn challenge {c['card']} --why ...`, improve run.py, `bench --arena {c['card']}`")
          for c in u.get("failing_cards") or []]
    L += [f"- recurring run problem `{c['cause_key']}`{' on ' + c['card'] if c['card'] else ''} "
          f"({c['n']}x in {', '.join(c['projects'])}; e.g. {c['example']}): write a benchmark case that exposes it, "
          "`learn propose-check`" for c in u.get("recurring_causes") or []]
    L += [f"- review keeps finding {c['section']} / {c['what']} in {', '.join(c['topics'])}: "
          "a benchmark case or gate rule could catch it before review" for c in u.get("recurring_review") or []]
    if not any(u.get(k) for k in ("failing_cards", "recurring_causes", "recurring_review")):
        L.append("- none: every benchmarked card passes and no problem repeats")
    L += ["", "## For the agent running this", "",
          "1. Read the activity rows with failures or many user edits; if a cause repeats, propose a lesson with "
          "`learn.propose_lesson(..., source='<run id or file:line>')`.",
          "2. For each private note listed, propose its analysis content as a lesson (or a card/skill change); "
          "leave communication preferences where they are.",
          "3. A lesson contradicted by new evidence: `propose_lesson(..., supersedes='<lesson id>')`.",
          "4. For each item under 'Tools to improve': a failing card gets a challenger (`learn challenge`, then "
          "`bench --arena`); a recurring problem gets a benchmark case (`learn propose-check check.yaml case.py`). "
          "Never loosen a pass rule.",
          "5. Never edit LESSONS.md, methods/ or rules.py directly. Commit learn/ in the weekly pull request.", ""]
    return "\n".join(L)
