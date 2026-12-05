"""出处 (origin) of one result file: what the notebook and the Antigravity file viewer show as five tabs.

- conversation  which agent conversation made it. BioFlow does not know conversations; the Antigravity
                plugin fills this tab from its tool log, using the run's start and end times given here.
- code          the script the run started from (a copy is kept in the run folder), or the BioFlow commit,
                plan and method-card steps with the parameters that differ from the card defaults, and the
                command that reruns it.
- log           the run's steps in order (card, dataset, status, time), its inputs with checksums, and
                where the figure's plot data came from. The plugin adds the commands the agent ran.
- env           Python, OS, accelerator, BioFlow version and commit, seed, core package versions.
- review        the figure check, the latest `bioflow review` items that name this file, the result gate
                of its dataset.

`python -m bioflow origin <project> <file> [--json]`. Read-only.
"""
from __future__ import annotations

import json
from datetime import datetime
from pathlib import Path

from . import provenance as pv

MAX_SCRIPT = 40_000


def _short(v, depth: int = 0):
    """A parameter value short enough to read: long lists and gene sets become a count."""
    if isinstance(v, dict):
        if depth or len(v) > 8:
            return f"{len(v)} 项" if not depth else {k: _short(x, 1) for k, x in list(v.items())[:8]}
        return {k: _short(x, depth + 1) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return list(v) if len(v) <= 6 and all(not isinstance(x, (list, dict)) for x in v) else f"{len(v)} 个"
    if isinstance(v, str) and len(v) > 120:
        return v[:117] + "…"
    return v


def _ts(iso) -> float | None:
    try:
        return datetime.fromisoformat(str(iso).replace("Z", "+00:00")).timestamp()
    except (TypeError, ValueError):
        return None


def _walk(node: dict, out: dict, depth: int = 0) -> None:
    """Collect runs, steps, inputs and the derivation chain from a trace node and what it came from."""
    if node.get("recorded"):
        rid = node["run"]["id"]
        out["runs"].setdefault(rid, node["run"])
        out["chain"].append({"path": node["path"], "kind": node.get("kind"), "run": rid, "depth": depth,
                             "note": node.get("note"), "dataset": node.get("dataset")})
        for s in node.get("steps") or []:
            key = (rid, s.get("id"))
            if key not in out["_seen"]:
                out["_seen"].add(key)
                out["steps"].append({**s, "run": rid})
        for i in node.get("inputs") or []:
            out["inputs"].setdefault((i.get("file"), i.get("sha256")), i)
    else:
        out["chain"].append({"path": node["path"], "kind": node.get("kind"), "run": None, "depth": depth,
                             "note": node.get("note")})
    for c in node.get("from") or []:
        _walk(c, out, depth + 1)


def _code(project: Path, run: dict) -> dict:
    d = project / pv.RUNS / run["id"]
    sc = run.get("script") or {}
    out = {"argv": run.get("argv") or [], "kind": run.get("kind"),
           "rerun": f"python -m bioflow repro rerun {project.name} {run['id']}" if (d / "plan.yaml").exists() else None,
           "plan": (d / "plan.yaml").read_text(encoding="utf-8")[:MAX_SCRIPT] if (d / "plan.yaml").exists() else None}
    if sc.get("copied") and (d / sc["copied"]).exists():
        txt = (d / sc["copied"]).read_text(encoding="utf-8", errors="replace")
        now = Path(sc.get("path", ""))
        out["script"] = {"name": Path(sc.get("path", sc["copied"])).name, "path": sc.get("path"),
                         "text": txt[:MAX_SCRIPT], "truncated": len(txt) > MAX_SCRIPT, "kept": True,
                         "changed_since": bool(now.is_file() and pv.sha256(now) != sc.get("sha256"))}
    else:
        argv0 = Path((run.get("argv") or [""])[0] or "")
        if argv0.suffix.lower() in (".py", ".r") and argv0.is_file() and "bioflow" not in argv0.parts[-2:-1]:
            txt = argv0.read_text(encoding="utf-8", errors="replace")
            out["script"] = {"name": argv0.name, "path": str(argv0), "text": txt[:MAX_SCRIPT],
                             "truncated": len(txt) > MAX_SCRIPT, "kept": False,
                             "note": "这次运行没有存脚本副本（旧版 BioFlow），显示的是脚本现在的样子，可能已改过"}
    return out


def _env(full: dict) -> dict:
    env = full.get("env") or {}
    return {"python": env.get("python"), "os": env.get("os"), "machine": env.get("machine"), "cpus": env.get("cpus"),
            "colab": env.get("colab"), "accelerator": env.get("accelerator") or {}, "code": env.get("code") or {},
            "seed": full.get("seed"), "seeded": full.get("seeded"), "packages": env.get("core") or {},
            "n_packages": env.get("n_packages"), "lock": ["requirements.txt", "freeze.txt"]}


def _review(project: Path, path: Path, datasets: set) -> dict:
    out = {"check": None, "items": [], "gate": []}
    chk = path.with_suffix(".check.json")
    if path.suffix.lower() in (".png", ".pdf", ".svg") and chk.exists():
        try:
            c = json.loads(chk.read_text(encoding="utf-8"))
            out["check"] = {"ok": c.get("ok"), "issues": c.get("issues") or [],
                            "stale": chk.stat().st_mtime + 5 < path.stat().st_mtime}
        except (OSError, ValueError):
            out["check"] = {"error": "检查结果读不了"}
    try:
        from . import review
        lr = review.latest(project) or {}
        out["review_time"] = lr.get("time")
        out["items"] = [i for i in lr.get("items") or []
                        if path.name in (i.get("msg") or "") or path.name in (i.get("where") or "")
                        or (i.get("section") == "gate" and any(str(d) in (i.get("msg") or "") for d in datasets if d))]
    except Exception:  # noqa: BLE001
        pass
    try:
        from . import gate
        out["gate"] = [{"dataset": g.get("dataset"), "status": g.get("status") or gate.status_of(g.get("issues") or []),
                        "issues": [{"level": i.get("level"), "zh": i.get("zh") or i.get("en")} for i in g.get("issues") or []]}
                       for g in gate.load_all(project) if not datasets or g.get("dataset") in datasets]
    except Exception:  # noqa: BLE001
        pass
    return out


def origin(project, path) -> dict:
    project = Path(project)
    p = Path(path)
    p = p if p.is_absolute() else project / p
    node = pv.trace(project, p)
    acc = {"runs": {}, "steps": [], "inputs": {}, "chain": [], "_seen": set()}
    _walk(node, acc)
    out = {"project": project.name, "path": str(p), "rel": node["path"], "exists": node.get("exists"),
           "recorded": node.get("recorded"), "note": node.get("note"), "sha256": node.get("sha256")}
    datasets = {s.get("dataset") for s in acc["steps"]} | {c.get("dataset") for c in acc["chain"]}
    datasets.discard(None)
    out["review"] = _review(project, p, datasets)
    if not node.get("recorded"):
        out.update(runs=[], code={}, env={}, log={"steps": [], "inputs": [], "chain": acc["chain"]})
        return out
    runs = []
    for rid in acc["runs"]:
        try:
            full = pv.load_run(project, rid)
        except KeyError:
            continue
        runs.append({"id": rid, "kind": full.get("kind"), "status": full.get("status"), "started": full.get("started"),
                     "ended": full.get("ended"), "t_start": _ts(full.get("started")), "t_end": _ts(full.get("ended")),
                     "runtime_min": full.get("runtime_min"), "colab": (full.get("env") or {}).get("colab"),
                     "_full": full})
    main = next((r for r in runs if r["id"] == node["run"]["id"]), runs[0] if runs else None)
    out["runs"] = [{k: v for k, v in r.items() if k != "_full"} for r in runs]
    out["code"] = _code(project, main["_full"]) if main else {}
    out["env"] = _env(main["_full"]) if main else {}
    out["log"] = {
        "steps": [{"run": s["run"], "id": s.get("id"), "dataset": s.get("dataset"), "card": s.get("card"),
                   "slot": s.get("slot"), "status": s.get("status"), "started": s.get("started"),
                   "seconds": s.get("seconds"), "note": s.get("note"), "changed": {k: _short(v) for k, v in (s.get("changed") or {}).items()},
                   "card_status": (s.get("card_version") or {}).get("status")} for s in acc["steps"]],
        "inputs": [{"dataset": i.get("dataset"), "file": i.get("file"), "sha256": (i.get("sha256") or "")[:16],
                    "url": i.get("url")} for i in acc["inputs"].values()],
        "chain": acc["chain"],
    }
    return out


def text(o: dict) -> str:
    L = [f"出处 · {o['rel']}" + ("" if o.get("exists", True) else "（文件已不存在）")]
    if not o.get("recorded"):
        L.append(f"  {o.get('note')}")
    for r in o.get("runs") or []:
        L.append(f"[运行] {r['id']} · {r.get('kind')} · {r.get('status')} · {r.get('started')} → {r.get('ended')}")
    c = o.get("code") or {}
    if c.get("script"):
        s = c["script"]
        L.append(f"[代码] {s['name']}（{'运行时存的副本' if s.get('kept') else '现在的文件'}"
                 f"{'，之后改过' if s.get('changed_since') else ''}，{len(s['text'])} 字）")
    elif c:
        L.append(f"[代码] {' '.join(c.get('argv') or [])[:200]}")
    if c.get("rerun"):
        L.append(f"  重跑：{c['rerun']}")
    for s in (o.get("log") or {}).get("steps") or []:
        ch = ", ".join(f"{k}={v}" for k, v in (s.get("changed") or {}).items())
        L.append(f"[步骤] {s.get('dataset') or ''} {s.get('card')} · {s.get('status')} · {s.get('seconds')} 秒"
                 + (f" · 改过默认值 {ch}" if ch else ""))
    e = o.get("env") or {}
    if e:
        code = e.get("code") or {}
        L.append(f"[环境] Python {e.get('python')} · {e.get('os')} · bioflow {code.get('bioflow')} "
                 f"{str(code.get('commit') or '')[:8]} · 种子 {e.get('seed')} · 核心包 {len(e.get('packages') or {})} 个")
    rv = o.get("review") or {}
    if rv.get("check"):
        L.append(f"[审稿] 图检查 {'通过' if rv['check'].get('ok') else '没过'}" +
                 (f"：{rv['check']['issues'][0]}" if rv["check"].get("issues") else ""))
    for i in rv.get("items") or []:
        L.append(f"[审稿] {i.get('level')} {i.get('msg')}")
    return "\n".join(L)
