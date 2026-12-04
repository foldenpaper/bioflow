"""The notebook's 环境 (Environment) pane: what objects a Colab kernel holds, without moving them.

Two sources, both a few KB:

- **live**: `snapshot()` sends `_envprobe.py` as one cell (`colab exec`); the kernel prints one JSON line
  with every user variable (name, type, shape, memory; for AnnData cells × genes, obs/var columns, layers,
  obsm/obsp/uns keys). Stored in `<projects>/_runs/env/<session>.json`. `colab_monitor run` takes one
  after every script (also after a failure); the page's 刷新 button and
  `python -m bioflow.colab_monitor env <session>` take one on demand.
- **per step**: `methods.run` describes the AnnData each card returns into the run's `steps.jsonl`
  (`object`), so every step leaves a record even though recipes keep their AnnData in local variables.

`panel()` joins them for the page: each live AnnData gets the step that made it (same cells, genes and
obs columns) and its archive on Drive (a stored `data/processed/<dataset>/<stage>_<sig>.h5ad` with the same
shape; the local Drive mirror is only stat'ed, never read).
"""
from __future__ import annotations

import json
import re
from datetime import datetime, timezone
from pathlib import Path

from . import _envprobe

PROBE = Path(_envprobe.__file__)
_SESSION = re.compile(r"^[A-Za-z0-9_.-]{1,64}$")


def env_dir(base) -> Path:
    return Path(base) / "_runs" / "env"


def cell() -> str:
    """The cell sent to the kernel: runs the probe in its own namespace, so nothing is left behind."""
    src = PROBE.read_text(encoding="utf-8") + (
        "\nimport json as _json\nprint(MARK + _json.dumps(snapshot(_NS), ensure_ascii=False, default=str))\n")
    return ("exec(compile(" + repr(src) + ", '<bioflow-env>', 'exec'), "
            "{'__name__': '_bioflow_env', '_NS': globals()})\n")


def parse(output: str) -> dict:
    for line in reversed(output.splitlines()):
        i = line.find(_envprobe.MARK)
        if i >= 0:
            return json.loads(line[i + len(_envprobe.MARK):])
    raise ValueError("no environment line in the kernel output: " + output.strip()[-200:])


def _registered_project(base, session: str) -> str | None:
    try:
        return json.loads((Path(base) / "_runs" / f"{session}.json").read_text(encoding="utf-8")).get("project")
    except (OSError, ValueError):
        return None


def snapshot(base, session: str, project: str | None = None, source: str = "manual",
             timeout: int = 90) -> dict:
    """Ask the kernel of `session` for its inventory and store it."""
    if not _SESSION.match(session or ""):
        raise ValueError(f"bad session name {session!r}")
    from . import drive_sync as ds
    snap = parse(ds._exec_code(session, cell(), "environment snapshot", timeout=timeout))
    return save(base, session, snap, project=project, source=source)


def save(base, session: str, snap: dict, project: str | None = None, source: str = "manual") -> dict:
    snap = dict(snap, session=session, source=source,
                taken=datetime.now(timezone.utc).isoformat(timespec="seconds"))
    snap["project"] = project or snap.get("project") or _registered_project(base, session)
    d = env_dir(base)
    d.mkdir(parents=True, exist_ok=True)
    (d / f"{session}.json").write_text(json.dumps(snap, ensure_ascii=False, indent=1), encoding="utf-8")
    return snap


def load(base) -> list[dict]:
    out = []
    d = env_dir(base)
    for f in sorted(d.glob("*.json")) if d.exists() else []:
        try:
            out.append(json.loads(f.read_text(encoding="utf-8")))
        except ValueError:
            continue
    return sorted(out, key=lambda s: s.get("taken") or "", reverse=True)


def describe_step(obj) -> dict | None:
    """Small record of what a method card returned, for steps.jsonl (None for non-AnnData)."""
    if not hasattr(obj, "n_obs"):
        return None
    try:
        r = _envprobe.describe("adata", obj)
    except Exception:  # noqa: BLE001
        return None
    if not r or r.get("kind") != "anndata":
        return None
    r.pop("name", None)
    return r


def step_objects(proj, n_runs: int = 3) -> list[dict]:
    """The object each method step returned, newest run first (from results/runs/<id>/steps.jsonl)."""
    from . import provenance as pv
    out = []
    try:
        runs = pv.list_runs(proj, limit=n_runs)
    except Exception:  # noqa: BLE001
        return out
    for run in runs:
        for st in pv._jsonl(Path(proj) / pv.RUNS / run["id"] / "steps.jsonl"):
            if st.get("status") != "done" or not st.get("object"):
                continue
            out.append({"run": run["id"], "run_started": run.get("started"), "step": st.get("id"),
                        "slot": st.get("slot"), "card": st.get("card"), "dataset": st.get("dataset"),
                        "ended": st.get("ended"), "object": st["object"]})
    return out


def _same(a: dict, b: dict) -> bool:
    return a.get("n_obs") == b.get("n_obs") and a.get("n_vars") == b.get("n_vars")


def _origin(v: dict, steps: list[dict]) -> dict | None:
    """The newest step whose returned object looks like this live AnnData."""
    best = None
    for s in steps:
        o = s["object"]
        if not _same(v, o):
            continue
        score = (set(o.get("obs") or []) == set(v.get("obs") or [])) * 2 \
            + (set(o.get("layers") or []) == set(v.get("layers") or []))
        if best is None or score > best[0] or (score == best[0] and (s.get("ended") or "") > (best[1].get("ended") or "")):
            best = (score, s)
    if not best:
        return None
    s = best[1]
    return {k: s.get(k) for k in ("run", "step", "slot", "card", "dataset", "ended")} | {"exact": best[0] == 3}


def _archive(v: dict, stored: list[dict]) -> dict | None:
    hits = [s for s in stored if _same(v, s) and (not v.get("dataset") or not s.get("dataset")
                                                  or v["dataset"] == s["dataset"])]
    if not hits:
        return None
    s = max(hits, key=lambda s: s.get("time") or "")
    return {k: s.get(k) for k in ("path", "size_mb", "stage", "time", "dataset")}


def panel(base, proj: Path | None = None) -> dict:
    """Everything the 环境 pane shows: live snapshots (enriched), per-step objects, stored archives."""
    from . import shared
    from .project import program_of, topic_id
    tid = topic_id(proj) if proj is not None else None
    steps = step_objects(proj) if proj is not None else []
    stored_by_prog: dict[str, list] = {}

    def stored_for(project_id: str | None) -> list[dict]:
        if not project_id:
            return []
        prog = project_id.split("/")[0]
        if prog not in stored_by_prog:
            try:
                stored_by_prog[prog] = shared.index(Path(base) / prog)
            except Exception:  # noqa: BLE001
                stored_by_prog[prog] = []
        return stored_by_prog[prog]

    live = []
    for snap in load(base):
        if tid and snap.get("project") not in (tid, None):
            continue
        st = steps if (tid and snap.get("project") == tid) else []
        if not st and snap.get("project"):
            try:
                from .project import resolve_topic
                st = step_objects(resolve_topic(base, snap["project"]))
            except Exception:  # noqa: BLE001
                st = []
        stored = stored_for(snap.get("project"))
        for v in snap.get("vars", []):
            if v.get("kind") == "anndata":
                v["origin"] = _origin(v, st)
                v["archive"] = _archive(v, stored)
        live.append(snap)
    stored = []
    if proj is not None:
        try:
            stored = shared.index(program_of(proj))
        except Exception:  # noqa: BLE001
            stored = []
    return {"live": live, "steps": steps[:40], "stored": stored}
