"""Flaws become checks: a problem found once turns into a benchmark case every card of that step must pass.

Hyra 2.0 turns flaws found in review into automated checks in its toolchain, so later work cannot
repeat them. In BioFlow the automated check is a benchmark case (bioflow.bench): data built so
that the mistake shows, plus pass rules in each target card's card.yaml.

1. An agent that finds a flaw (a `review` block, a recurring run-reflection cause, a user note on a
   figure, a pattern found in the weekly review) writes the case as a small Python file and calls
   `propose(spec, code)` (CLI: `learn propose-check check.yaml case.py`). The case is run on every
   target card right away; the preview shows which cards the new check would catch.
2. The proposal waits in learn/inbox/checks/<case>/ (check.yaml + case.py). The user accepts or
   rejects it in the notebook (知识库 → 待审核) or with `learn accept check <case>`.
3. Accepting moves case.py to bioflow/bench_extra/<case>.py (loaded by bench_cases at import) and
   appends the case to each target card's `benchmark:` list. A card that fails it now shows
   a failed benchmark; a default card that fails it no longer passes `methods --check`, and the
   way to fix it is a challenger through the arena (bioflow.arena), never a looser rule.

spec (check.yaml):

    case: sc_doublet_low_depth           # snake_case, unique
    tier: trap                            # toy | trap | public
    why: what mistake the data exposes
    origin: review                        # review | reflection | user | bench | literature | dream
    source: <project>/results/review/latest.json   # where the flaw was found (run id, file:line, DOI)
    applies_to:
      doublet_scrublet:
        pass: {singlets_flagged: "<= 0.05"}
        params: {}                         # optional
"""
from __future__ import annotations

import datetime as _dt
import re
import shutil
import tempfile
from pathlib import Path

import yaml

from . import bench
from . import methods as M

ROOT = M.ROOT
ORIGINS = ("review", "reflection", "user", "bench", "literature", "dream")
_NAME = re.compile(r"^[a-z][a-z0-9_]{2,60}$")


def _dir(root: Path) -> Path:
    return Path(root) / "learn" / "inbox" / "checks"


def _extra(root: Path) -> Path:
    return Path(root) / "bioflow" / "bench_extra"


def validate(spec: dict, root: Path = ROOT) -> list[str]:
    errs = []
    name = str(spec.get("case") or "")
    if not _NAME.match(name):
        errs.append("case must be a snake_case name (3-61 characters)")
    if spec.get("tier") not in bench.TIERS:
        errs.append(f"tier must be one of {bench.TIERS}")
    for k in ("why", "source"):
        if not str(spec.get(k) or "").strip():
            errs.append(f"{k} is required (where the flaw was found: run id, file:line, review, DOI)")
    if spec.get("origin") not in ORIGINS:
        errs.append(f"origin must be one of {ORIGINS}")
    targets = spec.get("applies_to") or {}
    if not isinstance(targets, dict) or not targets:
        errs.append("applies_to must name at least one card with its pass rules")
        targets = {}
    known = {c["id"] for c in M.load_cards()}
    for cid, t in targets.items():
        if cid not in known:
            errs.append(f"applies_to: no method card {cid!r}")
            continue
        rules = (t or {}).get("pass") or {}
        if not rules:
            errs.append(f"applies_to.{cid}: needs pass rules")
        for metric, rule in rules.items():
            try:
                bench.parse_rule(rule)
            except ValueError as e:
                errs.append(f"applies_to.{cid}.{metric}: {e}")
        card = M.get(cid)
        if any(s.get("case") == name for s in bench.cases_of(card)):
            errs.append(f"{cid} already has a case named {name}")
    return errs


def _entry(spec: dict, cid: str) -> dict:
    t = spec["applies_to"][cid] or {}
    e = {"case": spec["case"], "tier": spec["tier"], "why": spec["why"]}
    if t.get("params"):
        e["params"] = t["params"]
    e["pass"] = dict(t["pass"])
    return e


def preview(spec: dict, case_file: Path) -> dict:
    """Run the proposed case on each target card (nothing written). {card: {ok, metrics, error, skipped}}"""
    from . import bench_cases
    names = bench_cases.load_file(case_file)
    try:
        if spec["case"] not in names:
            raise ValueError(f"case.py must register @case({spec['case']!r}); it registered {names or 'nothing'}")
        out = {}
        with tempfile.TemporaryDirectory(prefix="bioflow_check_") as tmp:
            cache: dict = {}
            for cid in spec["applies_to"]:
                r = bench.run_case(M.get(cid), _entry(spec, cid), Path(tmp), cache)
                out[cid] = {k: r.get(k) for k in ("ok", "metrics", "error", "skipped", "seconds")}
            scratch = Path(tmp) / "bench"
            if scratch.exists():
                from . import provenance
                provenance.finish_run(scratch)
        return out
    finally:
        for n in names:  # a pending case is not part of the benchmark until it is accepted
            bench_cases.REGISTRY.pop(n, None)


def propose(spec: dict, code: str, by: str = "agent", root: Path = ROOT, run_preview: bool = True) -> Path:
    """Queue a new benchmark case in learn/inbox/checks/<case>/. Returns its folder."""
    from . import bench_cases
    spec = {k: v for k, v in spec.items() if k not in ("review", "preview")}
    errs = validate(spec, root)
    if spec.get("case") in bench_cases.REGISTRY:
        errs.append(f"a case named {spec['case']} already exists")
    d = _dir(root) / str(spec.get("case"))
    if d.exists():
        errs.append(f"learn/inbox/checks/{spec.get('case')} is already pending")
    if errs:
        raise ValueError("; ".join(errs))
    d.mkdir(parents=True)
    (d / "case.py").write_text(code, encoding="utf-8")
    try:
        prev = preview(spec, d / "case.py") if run_preview else {}
    except Exception:
        shutil.rmtree(d)
        raise
    spec["review"] = {"state": "pending", "proposed": _dt.date.today().isoformat(), "proposed_by": by}
    spec["preview"] = prev
    (d / "check.yaml").write_text(yaml.safe_dump(spec, sort_keys=False, allow_unicode=True, width=100),
                                  encoding="utf-8")
    return d


def pending(root: Path = ROOT) -> list[dict]:
    out = []
    for f in sorted(_dir(root).glob("*/check.yaml")):
        spec = yaml.safe_load(f.read_text(encoding="utf-8")) or {}
        code = f.parent / "case.py"
        spec["code"] = code.read_text(encoding="utf-8") if code.exists() else ""
        spec["caught"] = sorted(c for c, r in (spec.get("preview") or {}).items()
                                if r and not r.get("ok") and not r.get("skipped"))
        out.append(spec)
    return out


def _append_case(card_yaml: Path, entry: dict) -> None:
    """Append one benchmark entry, keeping the rest of card.yaml as it is written."""
    text = card_yaml.read_text(encoding="utf-8")
    lines = text.rstrip("\n").split("\n")
    at = next((i for i, l in enumerate(lines) if re.match(r"^benchmark:\s*(\[\])?\s*(#.*)?$", l)), None)
    item = next((re.match(r"^(\s*)- ", l) for l in lines[(at or 0) + 1:] if at is not None and re.match(r"^\s*- ", l)),
                None)
    pad = item.group(1) if item else "  "  # follow the file's own list indent
    block = yaml.safe_dump([entry], sort_keys=False, allow_unicode=True, width=100)
    block = "".join(pad + line if line.strip() else line for line in block.splitlines(True))
    old = yaml.safe_load(text) or {}
    if at is None and "benchmark" not in old:
        new = text.rstrip("\n") + "\nbenchmark:\n" + block
    elif at is not None:  # insert at the end of the benchmark section, before the next top-level key
        lines[at] = re.sub(r"^benchmark:\s*\[\]", "benchmark:", lines[at])
        nxt = next((j for j in range(at + 1, len(lines)) if re.match(r"^[A-Za-z_#]", lines[j])), len(lines))
        while nxt > at + 1 and not lines[nxt - 1].strip():
            nxt -= 1
        new = "\n".join(lines[:nxt]) + "\n" + block + "".join(l + "\n" for l in lines[nxt:])
    else:  # benchmark written in flow style: rewrite the whole file
        old["benchmark"] = list(old.get("benchmark") or []) + [entry]
        new = yaml.safe_dump(old, sort_keys=False, allow_unicode=True, width=100)
    parsed = yaml.safe_load(new) or {}
    if (parsed.get("benchmark") or [])[-1:] != [entry] or {k: v for k, v in parsed.items() if k != "benchmark"} \
            != {k: v for k, v in old.items() if k != "benchmark"}:
        raise RuntimeError(f"could not append the case to {card_yaml} cleanly")
    card_yaml.write_text(new, encoding="utf-8")


def accept(case: str, root: Path = ROOT) -> list[str]:
    """Install a pending case and add it to its target cards. Returns the files written."""
    from . import bench_cases
    root = Path(root)
    d = _dir(root) / case
    spec = yaml.safe_load((d / "check.yaml").read_text(encoding="utf-8"))
    errs = validate(spec, root)
    if errs:
        raise ValueError("; ".join(errs))
    dst = _extra(root) / f"{case}.py"
    if dst.exists():
        raise ValueError(f"bioflow/bench_extra/{case}.py already exists")
    dst.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(d / "case.py", dst)
    if Path(root).resolve() == ROOT.resolve():
        bench_cases.load_file(dst)  # known to this process, so the cards validate at once
    written = [str(dst.relative_to(root))]
    for cid in spec["applies_to"]:
        f = root / "methods" / cid / "card.yaml"
        _append_case(f, _entry(spec, cid))
        written.append(str(f.relative_to(root)))
        pending_challenger = root / "learn" / "inbox" / cid / "card.yaml"
        if pending_challenger.exists():  # a challenger must pass the new case too (its arena has to run again)
            _append_case(pending_challenger, _entry(spec, cid))
            written.append(str(pending_challenger.relative_to(root)))
    shutil.rmtree(d)
    return written


def reject(case: str, root: Path = ROOT) -> None:
    d = _dir(root) / case
    if not d.exists():
        raise KeyError(case)
    shutil.rmtree(d)


def summary_md(spec: dict) -> str:
    L = [f"## Check {spec['case']} ({spec['tier']}, from {spec['origin']})", "", spec["why"], "",
         f"Source: {spec['source']}", "", "| card | now | metrics |", "|---|---|---|"]
    for cid, r in (spec.get("preview") or {}).items():
        now = "skip" if r.get("skipped") else "passes" if r.get("ok") else "CAUGHT (fails)"
        ms = ", ".join(f"{k}={v.get('value')} ({v.get('rule')})" for k, v in (r.get("metrics") or {}).items())
        L.append(f"| {cid} | {now} | {ms or r.get('error') or r.get('skipped') or ''} |")
    return "\n".join(L) + "\n"
