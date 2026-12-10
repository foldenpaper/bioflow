"""Knowledge base for the notebook view: method cards, LESSONS.md, skills/*.md, style.json.

Read-only: everything comes from the tool repository, so it always shows what agents use.
Usage of a card is collected from each project's progress.md (method column) and
results/run_params.jsonl (exact parameters).
"""
from __future__ import annotations

import json
from pathlib import Path

from . import i18n
from . import methods as M
from . import notebook as nb
from .project import ROOT


def preview_file(card_id: str) -> Path | None:
    """methods/<id>/preview.png of a known card, or None."""
    try:
        f = M.get(card_id)["_dir"] / "preview.png"
    except KeyError:
        return None
    return f if f.is_file() else None


def _summary(c: dict) -> dict:
    src = c.get("source") or {}
    d = {"id": c["id"], "title": c.get("title"), "slot": c.get("slot"),
         "slot_zh": i18n.slot_zh(c.get("slot")),
         "modalities": c.get("modalities") or [],
         "status": c.get("status"), "default": bool(c.get("default")), "language": c.get("language"),
         "when_to_use": c.get("when_to_use"), "citation": src.get("citation"), "doi": src.get("doi"),
         "from_literature": (c.get("review") or {}).get("state") == "accepted",
         "has_preview": (c["_dir"] / "preview.png").is_file(),
         "bench": _bench(c)}
    return i18n.localize_card(d, c)


def _bench(c: dict) -> dict:
    from . import bench
    try:
        return bench.summary(c)
    except Exception:  # a broken scores.json must not break the page
        return {"grade": "untested", "passed": 0, "total": 0, "date": "", "failed": []}


def usage(base, card_id: str) -> list[dict]:
    """Where a card was used: one entry per project × dataset, newest first."""
    out = []
    for p in nb.all_topics(base):
        meta = nb.summarize(p)
        params = {}
        f = p / "results" / "run_params.jsonl"
        if f.exists():
            for line in f.read_text(encoding="utf-8").splitlines():
                try:
                    r = json.loads(line)
                except ValueError:
                    continue
                if r.get("card") == card_id:
                    params[r.get("dataset")] = r
        for ds, rows in meta["progress"]["datasets"].items():
            for r in rows:
                if card_id in [m.strip() for m in r["method"].split(",")]:
                    run = params.get(ds) or {}
                    out.append({"project": meta["name"], "topic": meta["topic"], "dataset": ds, "step": r["step"],
                                "label": r["label"], "status": r["status"], "updated": r["updated"],
                                "note": r["note"], "params": run.get("params")})
    return sorted(out, key=lambda x: x["updated"] or "", reverse=True)


def tuning(base, card_id: str) -> list[dict]:
    """A card's tunable parameters (card.yaml `tunable`) with the value each project used, so experience with them
    builds up across projects: [{'param', 'why', 'default', 'used': [{'project', 'dataset', 'value', 'changed'}]}]."""
    c = M.get(card_id)
    code_f = c["_dir"] / ("run.R" if c.get("language") == "r" else "run.py")
    defaults, _ = nb._read_defaults(code_f.read_text(encoding="utf-8")) if code_f.exists() else ({}, [])
    runs = [u for u in usage(base, card_id) if u.get("params")]
    out = []
    for t in c.get("tunable") or []:
        k = t["param"]
        d = defaults.get(k)
        used = [{"project": u["project"], "dataset": u["dataset"], "value": u["params"].get(k, d),
                 "changed": k in u["params"] and u["params"][k] != d} for u in runs]
        out.append({"param": k, "why": t.get("why", ""), "default": d, "used": used})
    return out


def index(base) -> dict:
    cards = [c for c in M.load_cards()]
    counts = {}
    from .project import topic_id
    for p in nb.all_topics(base):
        for rows in nb.read_progress(p)["datasets"].values():
            for r in rows:
                for m in r["method"].split(","):
                    counts.setdefault(m.strip(), set()).add(topic_id(p))
    items = []
    for c in cards:
        s = _summary(c)
        s["n_projects"] = len(counts.get(c["id"], ()))
        items.append(s)
    skills = []
    for f in sorted((ROOT / "skills").glob("*.md")):
        text = f.read_text(encoding="utf-8")
        title = next((l.lstrip("# ").strip() for l in text.splitlines() if l.startswith("# ")), f.stem)
        skills.append({"name": f.stem, "title": title, "md": text})
    style = json.loads((ROOT / "style.json").read_text(encoding="utf-8"))
    read = lambda n: (ROOT / n).read_text(encoding="utf-8") if (ROOT / n).exists() else ""
    from . import learn
    ib = learn.inbox()
    lessons_en = read("LESSONS.md")
    return {"cards": items, "slots": M.SLOTS, "slots_zh": {k: i18n.slot_zh(k) for k in M.SLOTS},
            "glossary": i18n.glossary(),
            "inbox_count": len(ib["cards"]) + len(ib["lessons"]) + len(ib.get("checks") or []),
            "statuses": M.STATUSES, "lessons": lessons_en,
            "lessons_zh": i18n.localize_lessons_md(lessons_en),
            "agents": read("AGENTS.md"), "skills": skills, "style": style}


def method(base, card_id: str) -> dict:
    c = M.get(card_id)
    code_f = c["_dir"] / ("run.R" if c.get("language") == "r" else "run.py")
    code = code_f.read_text(encoding="utf-8") if code_f.exists() else ""
    defaults, notes = nb._read_defaults(code)
    d = _summary(c)
    d.update({"when_not_to_use": c.get("when_not_to_use"), "pitfalls": c.get("pitfalls") or [],
              "requires": c.get("requires") or {}, "inputs": c.get("inputs") or [], "outputs": c.get("outputs") or [],
              "source": c.get("source") or {}, "review": c.get("review") or {}, "receipts": c.get("receipts") or {}, "benchmark": _bench_detail(c), "defaults": defaults,
              "default_notes": notes, "code": code, "parts": M.parts(c),
              "tunable": [t.get("param") for t in c.get("tunable") or []],
              "code_path": str(code_f.relative_to(ROOT)) if code_f.exists() else "",
              "card_yaml": (c["_dir"] / "card.yaml").read_text(encoding="utf-8"),
              "used": None, "tables": [], "usage": usage(base, card_id)})
    return i18n.localize_card(d, c)


def _bench_detail(c: dict) -> dict:
    from . import bench
    try:
        return i18n.localize_bench(bench.detail(c), c)
    except Exception:
        return {"grade": "untested", "cases": []}
