"""Card arena: an improved version of a method card must beat the current one before it replaces it.

Hyra 2.0 (Tencent Hunyuan, 2026) improves its tools by keeping every improvement only when the
evidence supports it. BioFlow does the same for method cards:

1. `challenge(card_id, why)` copies methods/<id>/ to learn/inbox/<id>/ as an update proposal with
   version + 1 (status contract while it waits). The agent then edits the copy's run.py
   (and may add benchmark cases; it may never drop or loosen one).
2. `compare(card_id)` runs every benchmark case of both versions on the same data and writes
   learn/inbox/<id>/arena.json. Verdicts:
   - win         no case goes from pass to fail, every trap case passes, at least one case is
                 fixed (fail -> pass) or has better metrics;
   - no_gain     nothing broke, nothing got better;
   - lose        a case that passed now fails, or a trap case fails;
   - incomplete  a case could not run here (missing package, public tier not run);
   - invalid     the challenger dropped or changed one of the champion's cases.
3. The user accepts it in the notebook (知识库 → 待审核) or with `learn accept card <id>`.
   `learn.accept` refuses code changes to a benchmarked card unless the arena verdict is `win` and
   the code has not changed since the arena ran. On acceptance the old version is archived in
   methods/<id>/history/v<N>/, the card gets `version` + 1 and a `changelog` entry, and its
   scores.json starts from the challenger's arena results.

Pass rules are never loosened to let a challenger win (AGENTS.md hard rule).
"""
from __future__ import annotations

import datetime as _dt
import hashlib
import json
import shutil
import tempfile
from pathlib import Path

import yaml

from . import bench
from . import methods as M

ROOT = M.ROOT
ARENA_FILE = "arena.json"
CODE_FILES = ("run.py", "run.R")
TOL = 1e-6
VERDICT_ZH = {"win": "胜出", "no_gain": "没有变好", "lose": "退步", "incomplete": "没跑全", "invalid": "改了考题"}


def _inbox(root: Path) -> Path:
    return Path(root) / "learn" / "inbox"


def _now() -> str:
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def fingerprint(d: Path) -> str:
    """Checksum of a card folder's card.yaml (without its review block) and code."""
    d = Path(d)
    card = yaml.safe_load((d / "card.yaml").read_text(encoding="utf-8")) or {}
    card.pop("review", None)
    h = hashlib.sha256(yaml.safe_dump(card, sort_keys=True, allow_unicode=True).encode())
    for name in CODE_FILES:
        f = d / name
        if f.exists():
            h.update(name.encode() + f.read_bytes())
    return h.hexdigest()[:16]


def challenge(card_id: str, why: str, by: str = "agent", evidence: list[str] | None = None,
              root: Path = ROOT) -> Path:
    """Start a challenger: copy methods/<id>/ into learn/inbox/<id>/ as version + 1. Returns its folder."""
    from . import learn
    root = Path(root)
    src = root / "methods" / card_id
    if not (src / "card.yaml").exists():
        raise KeyError(f"no method card {card_id!r}")
    dst = _inbox(root) / card_id
    if dst.exists():
        raise ValueError(f"learn/inbox/{card_id} already holds a proposal; finish or reject it first")
    if not why.strip():
        raise ValueError("say why the card needs a new version (the benchmark case it fails, a review finding …)")
    card = yaml.safe_load((src / "card.yaml").read_text(encoding="utf-8"))
    if not card.get("benchmark"):
        raise ValueError(f"{card_id} has no benchmark yet: add cases first, so the arena has something to judge")
    old = M.version(card)
    card["version"] = old + 1
    champion_status = card.get("status")
    if champion_status == "verified":
        card["status"] = "contract"  # proposals are never verified; a winning challenger gets it back on accept
    card["default"] = False
    rv = learn._review_block("bioflow.arena", evidence or [f"methods/{card_id}/scores.json"], why,
                             kind="update", updates=card_id, by=by)
    rv.update({"champion_version": old, "champion_status": champion_status, "arena": "not run"})
    card["review"] = rv
    dst.mkdir(parents=True)
    for name in CODE_FILES:
        if (src / name).exists():
            shutil.copy2(src / name, dst / name)
    (dst / "card.yaml").write_text(yaml.safe_dump(card, sort_keys=False, allow_unicode=True, width=100),
                                   encoding="utf-8")
    errs = learn.check_card(dst)
    if errs:
        shutil.rmtree(dst)
        raise ValueError(f"{card_id}: " + "; ".join(errs))
    return dst


def _spec_key(s: dict) -> str:
    return json.dumps({k: s.get(k) for k in ("case", "tier", "params", "pass")}, sort_keys=True, default=str)


def changed_cases(champion: dict, challenger: dict) -> list[str]:
    """Champion cases the challenger dropped or changed (tier, params or pass rules)."""
    mine = {s.get("case"): s for s in bench.cases_of(challenger)}
    out = []
    for s in bench.cases_of(champion):
        c = mine.get(s.get("case"))
        if c is None:
            out.append(f"dropped case {s.get('case')}")
        elif _spec_key(c) != _spec_key(s):
            out.append(f"changed case {s.get('case')} (tier, params or pass rules must stay as they are)")
    return out


def _direction(rule: str) -> str:
    op, _ = bench.parse_rule(rule)
    return "up" if op in (">=", ">") else "down" if op in ("<=", "<") else "eq"


def _metric_moves(a: dict, b: dict) -> tuple[list[str], list[str]]:
    """Metrics that got better / worse from champion result `a` to challenger result `b`."""
    better, worse = [], []
    for m, ma in (a.get("metrics") or {}).items():
        mb = (b.get("metrics") or {}).get(m)
        if not mb or ma.get("value") is None or mb.get("value") is None:
            continue
        va, vb = float(ma["value"]), float(mb["value"])
        d = _direction(ma["rule"])
        if d == "eq":
            target = bench.parse_rule(ma["rule"])[1]
            gain = abs(va - target) - abs(vb - target)
        else:
            gain = (vb - va) if d == "up" else (va - vb)
        if gain > TOL:
            better.append(f"{m} {va:g}→{vb:g}")
        elif gain < -TOL:
            worse.append(f"{m} {va:g}→{vb:g}")
    return better, worse


def judge_case(a: dict, b: dict) -> str:
    """fixed | broke | better | worse | mixed | same | skipped (champion a, challenger b)."""
    if a.get("skipped") or b.get("skipped"):
        return "skipped"
    if not a.get("ok") and b.get("ok"):
        return "fixed"
    if a.get("ok") and not b.get("ok"):
        return "broke"
    better, worse = _metric_moves(a, b)
    if better and worse:
        return "mixed"
    return "better" if better else "worse" if worse else "same"


def verdict(rows: list[dict], problems: list[str]) -> tuple[str, list[str]]:
    if problems:
        return "invalid", problems
    reasons = []
    broke = [r["case"] for r in rows if r["change"] == "broke"]
    trap_fail = [r["case"] for r in rows if r["tier"] == "trap" and not r["challenger"].get("ok")
                 and not r["challenger"].get("skipped")]
    if broke:
        reasons.append("passed before, fails now: " + ", ".join(broke))
    if trap_fail:
        reasons.append("trap cases still fail: " + ", ".join(trap_fail))
    if broke or trap_fail:
        return "lose", reasons
    skipped = [r["case"] for r in rows if r["change"] == "skipped"]
    if skipped:
        return "incomplete", ["not run here: " + ", ".join(skipped)]
    gained = [r["case"] for r in rows if r["change"] in ("fixed", "better")]
    drift = [r["case"] for r in rows if r["change"] in ("worse", "mixed")]
    if drift:
        reasons.append("still passing but some metrics worse: " + ", ".join(drift))
    if not gained:
        return "no_gain", reasons + ["no case fixed or improved"]
    return "win", ["improved: " + ", ".join(gained)] + reasons


def _run_side(card_id: str, specs: list[dict], workdir: Path, log) -> list[dict]:
    from . import provenance
    cache: dict = {}  # separate per side, so the challenger never reuses the champion's intermediate objects
    card = M.get(card_id)
    out = []
    for s in specs:
        r = bench.run_case(card, s, workdir, cache)
        out.append(r)
        log(bench.line(r))
    scratch = workdir / "bench"
    if scratch.exists():
        provenance.finish_run(scratch)
    return out


def compare(card_id: str, tiers=bench.DEFAULT_TIERS, root: Path = ROOT, write: bool = True, log=print) -> dict:
    """Run the champion (methods/<id>) and the challenger (learn/inbox/<id>) on every benchmark case."""
    root = Path(root)
    d = _inbox(root) / card_id
    if not (d / "card.yaml").exists():
        raise KeyError(f"no challenger in learn/inbox/{card_id}; start one with `learn challenge {card_id}`")
    champion = M.get(card_id)
    challenger = yaml.safe_load((d / "card.yaml").read_text(encoding="utf-8"))
    challenger["_dir"] = d
    problems = changed_cases(champion, challenger)
    names = [s["case"] for s in bench.cases_of(champion)]
    specs = bench.cases_of(champion) + [s for s in bench.cases_of(challenger) if s.get("case") not in names]
    specs = [s for s in specs if s.get("tier") in tiers]
    if not specs:
        raise ValueError(f"no {'/'.join(tiers)} cases to compare for {card_id}")
    with tempfile.TemporaryDirectory(prefix="bioflow_arena_") as tmp:
        log(f"champion {card_id} v{M.version(champion)}")
        (Path(tmp) / "a").mkdir()
        (Path(tmp) / "b").mkdir()
        champ = _run_side(card_id, specs, Path(tmp) / "a", log)
        log(f"challenger {card_id} v{M.version(challenger)}")
        with M.override(card_id, d):
            chal = _run_side(card_id, specs, Path(tmp) / "b", log)
    rows = []
    for s, a, b in zip(specs, champ, chal):
        better, worse = _metric_moves(a, b)
        rows.append({"case": s["case"], "tier": s.get("tier"), "why": s.get("why", ""),
                     "new_case": s["case"] not in names, "change": judge_case(a, b),
                     "better": better, "worse": worse,
                     "champion": {k: a.get(k) for k in ("ok", "metrics", "error", "skipped")},
                     "challenger": {k: b.get(k) for k in ("ok", "metrics", "error", "skipped")}})
    v, reasons = verdict(rows, problems)
    res = {"card": card_id, "date": _now(), "tiers": list(tiers),
           "champion_version": M.version(champion), "challenger_version": M.version(challenger),
           "fingerprint": fingerprint(d), "verdict": v, "reasons": reasons, "problems": problems, "rows": rows,
           "challenger_results": [{k: v2 for k, v2 in r.items() if k != "trace"} for r in chal]}
    if write:
        (d / ARENA_FILE).write_text(json.dumps(res, indent=1, ensure_ascii=False) + "\n", encoding="utf-8")
        card = yaml.safe_load((d / "card.yaml").read_text(encoding="utf-8"))
        card.setdefault("review", {})["arena"] = f"{v} ({res['date'][:10]})"
        (d / "card.yaml").write_text(yaml.safe_dump(card, sort_keys=False, allow_unicode=True, width=100),
                                     encoding="utf-8")
    return res


def load(card_id: str, root: Path = ROOT) -> dict | None:
    f = _inbox(root) / card_id / ARENA_FILE
    if not f.exists():
        return None
    try:
        return json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None


def status(card_id: str, root: Path = ROOT) -> dict:
    """{'verdict', 'fresh', 'date', 'reasons'} of the challenger's last arena (fresh = code unchanged since)."""
    res = load(card_id, root)
    if not res:
        return {"verdict": "", "fresh": False, "date": "", "reasons": ["arena not run"]}
    fresh = res.get("fingerprint") == fingerprint(_inbox(root) / card_id)
    return {"verdict": res.get("verdict", ""), "fresh": fresh, "date": (res.get("date") or "")[:10],
            "reasons": res.get("reasons") or []}


def gate(card_id: str, root: Path = ROOT) -> list[str]:
    """Why a pending code change to a benchmarked card cannot be accepted yet ([] = it can)."""
    root = Path(root)
    champ_dir = root / "methods" / card_id
    d = _inbox(root) / card_id
    if not (champ_dir / "card.yaml").exists() or not (d / "card.yaml").exists():
        return []
    champ = yaml.safe_load((champ_dir / "card.yaml").read_text(encoding="utf-8")) or {}
    if not champ.get("benchmark"):
        return []
    prop = yaml.safe_load((d / "card.yaml").read_text(encoding="utf-8")) or {}
    changed = changed_cases(champ, prop)
    if changed:  # benchmark cases are only ever added (AGENTS.md hard rule)
        return changed
    if not any((d / n).exists() for n in CODE_FILES):
        return []
    st = status(card_id, root)
    if not st["verdict"]:
        return [f"run the arena first: python -m bioflow bench --arena {card_id}"]
    if not st["fresh"]:
        return [f"the challenger changed after the arena ran; run it again: python -m bioflow bench --arena {card_id}"]
    if st["verdict"] != "win":
        return [f"arena verdict {st['verdict']}: " + "; ".join(st["reasons"])]
    return []


def install(card_id: str, card: dict, src: Path, today: str, root: Path = ROOT) -> None:
    """Archive methods/<id>/ as history/v<N>/ and install the winning challenger from `src`."""
    root = Path(root)
    dst = root / "methods" / card_id
    old = yaml.safe_load((dst / "card.yaml").read_text(encoding="utf-8")) or {}
    n = M.version(old)
    hist = dst / "history" / f"v{n}"
    hist.mkdir(parents=True, exist_ok=True)
    for name in ("card.yaml", "scores.json", *CODE_FILES):
        if (dst / name).exists():
            shutil.copy2(dst / name, hist / name)
    res = load(card_id, root) or {}
    rv = card.get("review") or {}
    if rv.get("champion_status"):
        card["status"] = rv["champion_status"]  # the challenger beat the card on all its cases
    card["default"] = bool(old.get("default"))
    card["version"] = n + 1
    entry = {"version": n + 1, "date": today, "change": rv.get("why_new", ""),
             "arena": f"{res.get('verdict', '')}: " + "; ".join(res.get("reasons") or []),
             "previous": f"methods/{card_id}/history/v{n}/"}
    card["changelog"] = [entry] + list(old.get("changelog") or [])
    for name in CODE_FILES:
        if (src / name).exists():
            shutil.copy2(src / name, dst / name)
    (dst / "card.yaml").write_text(yaml.safe_dump(card, sort_keys=False, allow_unicode=True, width=100),
                                   encoding="utf-8")
    if res.get("challenger_results"):
        (dst / "scores.json").unlink(missing_ok=True)
        c = dict(card, _dir=dst)
        bench.save(c, res["challenger_results"], res.get("date") or _now())


def summary_md(res: dict) -> str:
    """Arena result as a short Markdown table (CLI and notebook)."""
    head = (f"## Arena {res['card']}: v{res['champion_version']} vs v{res['challenger_version']} → "
            f"**{res['verdict']}** ({VERDICT_ZH.get(res['verdict'], '')})")
    L = [head, ""] + [f"- {r}" for r in res.get("reasons") or []] + ["",
         "| case | tier | champion | challenger | change |", "|---|---|---|---|---|"]
    mark = lambda x: "skip" if x.get("skipped") else "pass" if x.get("ok") else "FAIL"  # noqa: E731
    for r in res["rows"]:
        moves = "; ".join(r["better"] + [f"worse {w}" for w in r["worse"]])
        L.append(f"| {r['case']}{' (new)' if r['new_case'] else ''} | {r['tier']} | {mark(r['champion'])} | "
                 f"{mark(r['challenger'])} | {r['change']}{' · ' + moves if moves else ''} |")
    return "\n".join(L) + "\n"
