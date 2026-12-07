"""Benchmarks for method cards: every card is scored on data with a known answer.

A card declares its benchmark in card.yaml; the code of each case lives in bioflow.bench_cases:

    benchmark:
      - case: sc_pseudobulk_null          # a function registered in bioflow/bench_cases.py
        tier: trap                        # toy | trap | public
        why: no planted effect, so every hit is a false positive
        params: {}                        # card parameters for this case (optional)
        pass:                             # metric -> rule; every rule must hold for the case to pass
          false_positive_share: "<= 0.01"

Tiers:
- toy     synthetic data with planted truth (bioflow.toydata), seconds, runs everywhere;
- trap    data built to catch a known mistake (no effect, one replicate, mt-rich tissue):
          the card must refuse, flag or stay calibrated;
- public  small public reference data (downloads; run on Colab, not by default).

`python -m bioflow bench [card …] [--tier toy,trap]` runs them and writes the outcome to
methods/<id>/scores.json (latest result per case + a short history). The notebook knowledge page
shows it, `rules.choose` attaches it to each plan step, and `methods --check` fails when a
default card's latest benchmark failed.

Rules never change to make a card pass (AGENTS.md hard rule): a failing case is a finding.
"""
from __future__ import annotations

import datetime as _dt
import importlib.util
import json
import re
import tempfile
import time
import traceback
from pathlib import Path

from . import methods as M

TIERS = ("toy", "trap", "public")
DEFAULT_TIERS = ("toy", "trap")
HISTORY = 20
_RULE = re.compile(r"^\s*(<=|>=|==|<|>)\s*(-?\d+(?:\.\d+)?(?:e-?\d+)?)\s*$")


def parse_rule(rule) -> tuple[str, float]:
    m = _RULE.match(str(rule))
    if not m:
        raise ValueError(f"bad rule {rule!r}: use '>= 0.9', '<= 0.05', '== 1'")
    return m.group(1), float(m.group(2))


def holds(value, rule) -> bool:
    op, x = parse_rule(rule)
    if value is None:
        return False
    v = float(value)
    return {"<=": v <= x, ">=": v >= x, "<": v < x, ">": v > x, "==": abs(v - x) < 1e-9}[op]


def cases_of(card: dict) -> list[dict]:
    return list(card.get("benchmark") or [])


def check_card(card: dict) -> list[str]:
    """Problems with a card's benchmark block (used by methods.validate)."""
    from . import bench_cases
    errs = []
    for i, c in enumerate(cases_of(card)):
        name = c.get("case")
        if name not in bench_cases.REGISTRY:
            errs.append(f"benchmark[{i}]: unknown case {name!r}")
        if c.get("tier") not in TIERS:
            errs.append(f"benchmark[{i}]: tier must be one of {TIERS}")
        if not c.get("pass"):
            errs.append(f"benchmark[{i}]: needs pass rules")
        for metric, rule in (c.get("pass") or {}).items():
            try:
                parse_rule(rule)
            except ValueError as e:
                errs.append(f"benchmark[{i}].{metric}: {e}")
    return errs


def _missing_packages(case_name: str) -> list[str]:
    from . import bench_cases
    need = bench_cases.REGISTRY[case_name].get("packages", ())
    return [p for p in need if importlib.util.find_spec(p) is None]


def run_case(card: dict, spec: dict, workdir: Path, cache: dict) -> dict:
    """Run one case and judge its metrics. Never raises: errors become a failed result."""
    from . import bench_cases
    name, tier = spec["case"], spec.get("tier")
    out = {"card": card["id"], "case": name, "tier": tier, "why": spec.get("why", ""),
           "metrics": {}, "ok": False, "seconds": 0.0, "error": "", "skipped": ""}
    missing = _missing_packages(name)
    if missing:
        out["skipped"] = "missing packages: " + ", ".join(missing)
        return out
    if card.get("language") == "r":
        r_miss = M.check_r(card)
        if r_miss:
            out["skipped"] = "; ".join(r_miss)
            return out
    elif (card.get("requires") or {}).get("r_packages") and (card.get("implementation") or {}).get("kind") == "wrapper":
        from . import rcall
        r_miss = rcall.missing(card["requires"]["r_packages"])
        if r_miss:
            out["skipped"] = "missing R packages: " + ", ".join(r_miss)
            return out
    t0 = time.time()
    try:
        values = bench_cases.REGISTRY[name]["fn"](dict(spec.get("params") or {}), workdir, cache)
    except Exception as e:  # a crash is a failed case, with the reason kept
        out["error"] = f"{type(e).__name__}: {e}"[:300]
        out["trace"] = traceback.format_exc(limit=3)[-1200:]
        out["seconds"] = round(time.time() - t0, 1)
        return out
    out["seconds"] = round(time.time() - t0, 1)
    ok = True
    for metric, rule in (spec.get("pass") or {}).items():
        v = values.get(metric)
        good = holds(v, rule)
        ok &= good
        out["metrics"][metric] = {"value": None if v is None else round(float(v), 4), "rule": str(rule),
                                  "ok": good}
    extra = {k: v for k, v in values.items() if k not in out["metrics"]}
    if extra:
        out["info"] = {k: (round(float(v), 4) if isinstance(v, (int, float)) else v) for k, v in extra.items()}
    out["ok"] = bool(ok)
    return out


def _version() -> dict:
    from . import __version__
    v = {"bioflow": __version__}
    try:
        from . import provenance
        c = provenance.code_version().get("commit")
        if c:
            v["commit"] = c
    except Exception:
        pass
    return v


def scores_path(card: dict) -> Path:
    return Path(card["_dir"]) / "scores.json"


def load_scores(card: dict) -> dict:
    f = scores_path(card)
    if not f.exists():
        return {}
    try:
        return json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def summary(card_or_id) -> dict:
    """{'grade': pass|fail|partial|untested, 'passed', 'total', 'date', 'failed': [case …]} from scores.json.

    Only cases still declared in card.yaml count; a case not run yet makes the grade 'partial'.
    Recorded public-tier failures also mark the card failed, and cards declaring only public
    benchmarks report their public results once run."""
    card = M.get(card_or_id) if isinstance(card_or_id, str) else card_or_id
    all_cases = cases_of(card)
    if not all_cases:
        return {"grade": "untested", "passed": 0, "total": 0, "date": "", "failed": []}
    declared = [c for c in all_cases if c.get("tier") in DEFAULT_TIERS]
    latest = load_scores(card).get("latest") or {}
    extra_got = [latest[c["case"]] for c in all_cases if c.get("tier") not in DEFAULT_TIERS and c["case"] in latest]
    if not declared:
        declared = all_cases
        got = extra_got
        extra_failed = []
    else:
        got = [latest[c["case"]] for c in declared if c["case"] in latest]
        extra_failed = [r["case"] for r in extra_got if not r.get("ok") and not r.get("skipped")]
    passed = sum(1 for r in got if r.get("ok"))
    failed = [r["case"] for r in got if not r.get("ok") and not r.get("skipped")] + extra_failed
    dates = sorted(r.get("date", "") for r in got + extra_got if r.get("date"))
    if failed:
        grade = "fail"
    elif not got:
        grade = "untested"
    elif len(got) < len(declared) or any(r.get("skipped") for r in got):
        grade = "partial"
    else:
        grade = "pass"
    return {"grade": grade, "passed": passed, "total": len(declared), "date": dates[0][:10] if dates else "",
            "failed": failed}


def detail(card: dict) -> dict:
    """Summary plus every declared case with its latest result (for the notebook card page)."""
    latest = load_scores(card).get("latest") or {}
    cases = []
    for c in cases_of(card):
        r = latest.get(c["case"]) or {}
        cases.append({"case": c["case"], "tier": c.get("tier"), "why": c.get("why", ""), "pass": c.get("pass") or {},
                      "ok": r.get("ok"), "date": (r.get("date") or "")[:10], "metrics": r.get("metrics") or {},
                      "error": r.get("error", "")})
    return {**summary(card), "card": card["id"], "cases": cases, "history": (load_scores(card).get("history") or [])[:5]}


def short(card_id: str | None) -> str:
    """One line for a plan step: 'benchmark 4/4 passed (2026-11-30)'."""
    if not card_id:
        return ""
    try:
        s = summary(card_id)
    except KeyError:
        return ""
    if s["grade"] == "untested":
        return "benchmark: not run" if s["total"] else "benchmark: none yet"
    word = {"pass": "passed", "fail": "FAILED " + ", ".join(s["failed"]), "partial": "partly run"}[s["grade"]]
    return f"benchmark {s['passed']}/{s['total']} {word} ({s['date']})"


def save(card: dict, results: list[dict], when: str) -> Path:
    data = load_scores(card)
    latest = data.get("latest") or {}
    for r in results:
        if r.get("skipped"):
            continue
        latest[r["case"]] = {**{k: v for k, v in r.items() if k not in ("card", "trace")}, "date": when}
    run = {"date": when, **_version(),
           "cases": {r["case"]: ("skipped" if r.get("skipped") else "pass" if r["ok"] else "fail") for r in results}}
    data = {"card": card["id"], "latest": latest,
            "history": ([run] + list(data.get("history") or []))[:HISTORY]}
    f = scores_path(card)
    f.write_text(json.dumps(data, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
    return f


def run(card_ids=None, tiers=DEFAULT_TIERS, write: bool = True, log=print) -> list[dict]:
    """Run the benchmark of the given cards (default: every card that declares one)."""
    cards = [M.get(i) for i in card_ids] if card_ids else [c for c in M.load_cards() if cases_of(c)]
    when = _dt.datetime.now().astimezone().isoformat(timespec="seconds")
    cache: dict = {}  # intermediate objects shared between cases of one run (e.g. the annotated toy sc object)
    allres = []
    with tempfile.TemporaryDirectory(prefix="bioflow_bench_") as tmp:
        for card in cards:
            specs = [s for s in cases_of(card) if s.get("tier") in tiers]
            if not specs:
                continue
            res = []
            for s in specs:
                r = run_case(card, s, Path(tmp), cache)
                res.append(r)
                log(line(r))
            if write:
                save(card, res, when)
            allres += res
        from . import provenance
        scratch = Path(tmp) / "bench"
        if scratch.exists():  # close the scratch project's run record before its folder goes away
            provenance.finish_run(scratch)
    return allres


def line(r: dict) -> str:
    if r.get("skipped"):
        return f"  SKIP  {r['card']} · {r['case']} ({r['tier']}): {r['skipped']}"
    mark = "PASS" if r["ok"] else "FAIL"
    ms = ", ".join(f"{k}={v['value']} ({v['rule']}{'' if v['ok'] else ' ✗'})" for k, v in r["metrics"].items())
    err = f" error: {r['error']}" if r.get("error") else ""
    return f"  {mark}  {r['card']} · {r['case']} ({r['tier']}, {r['seconds']}s): {ms}{err}"


def coverage() -> list[dict]:
    """Every verified card and whether it has a benchmark yet (for `bench --list`)."""
    rows = []
    for c in M.load_cards():
        s = summary(c)
        rows.append({"card": c["id"], "status": c.get("status"), "default": bool(c.get("default")),
                     "cases": len(cases_of(c)), "tiers": sorted({x.get("tier") for x in cases_of(c)}), **s})
    return rows
