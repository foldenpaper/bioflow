"""Shared processed data of a program: compute the preprocessing once, reuse it in every topic.

A recipe's first steps (download, QC, doublets, normalisation, integration, annotation) depend
only on the samples and on those steps' cards and parameters, not on the topic's question. After
them the recipe stores the AnnData in the program folder:

    <program>/data/processed/<dataset>/<stage>_<sig>.h5ad
    <program>/data/processed/<dataset>/<stage>_<sig>.json     who made it, from which settings
    <program>/data/processed/<dataset>/<stage>_<sig>/         the tables, plot data and progress
                                                              rows those steps wrote

`sig` hashes exactly those settings, so a topic that keeps them gets the object back (its
progress shows the steps as reused, its tables and plot data are copied in), and a topic that
changes one (another QC threshold, scVI instead of Harmony) gets a different signature: it
computes and stores its own version and every other topic keeps using theirs.
"""
from __future__ import annotations

import hashlib
import json
import shutil
from pathlib import Path

from . import notebook as nb
from .project import program_of, topic_id

PREFIX_STEPS = ("00", "01", "02", "03")  # progress rows the shared prefix fills


def signature(settings: dict) -> str:
    raw = json.dumps(settings, sort_keys=True, ensure_ascii=False, default=str)
    return hashlib.sha1(raw.encode("utf-8")).hexdigest()[:10]


def _dir(project, ds: str) -> Path:
    return program_of(project) / "data" / "processed" / ds


def _paths(project, ds: str, stage: str, sig: str):
    d = _dir(project, ds)
    return d / f"{stage}_{sig}.h5ad", d / f"{stage}_{sig}.json", d / f"{stage}_{sig}"


def _copy_tree(src: Path, dst: Path, since: float = 0) -> list[str]:
    """Copy the files of src (only those written at or after `since`) into dst."""
    if not src.exists():
        return []
    out = []
    for p in sorted(src.rglob("*")):
        if p.is_file() and p.stat().st_mtime >= since:
            t = dst / p.relative_to(src)
            t.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(p, t)
            out.append(str(p.relative_to(src)))
    return out


def store(project, ds: str, stage: str, sig: str, adata, settings: dict, since: float = 0) -> Path | None:
    """Save the object and a snapshot of what the prefix steps wrote (files written at or after
    `since`, the time the dataset started). Never raises: a run that cannot write the shared copy
    (disk, an unserialisable .uns entry) still finishes."""
    project = Path(project)
    h5, meta_f, snap = _paths(project, ds, stage, sig)
    try:
        h5.parent.mkdir(parents=True, exist_ok=True)
        adata.write_h5ad(h5)
        if snap.exists():
            shutil.rmtree(snap)
        tables = _copy_tree(project / "results" / "tables" / ds, snap / "tables", since)
        plot = _copy_tree(project / "results" / "figures" / "plot_data" / ds, snap / "plot_data", since)
        rows = [r for r in nb.read_progress(project)["datasets"].get(ds, []) if r["step"][:2] in PREFIX_STEPS]
        params = []
        f = project / "results" / "run_params.jsonl"
        if f.exists():
            for line in f.read_text(encoding="utf-8").splitlines():
                try:
                    r = json.loads(line)
                except ValueError:
                    continue
                if r.get("dataset") == ds and str(r.get("slot", ""))[:2] in PREFIX_STEPS:
                    params.append(r)
        old = json.loads(meta_f.read_text(encoding="utf-8")) if meta_f.exists() else {}
        meta_f.write_text(json.dumps({
            "dataset": ds, "stage": stage, "sig": sig, "producer": topic_id(project), "time": nb.now(),
            "n_obs": int(adata.n_obs), "n_vars": int(adata.n_vars), "settings": settings,
            "rows": rows, "run_params": params[-20:], "tables": tables, "plot_data": plot,
            "used_by": sorted(set(old.get("used_by", [])) | {topic_id(project)}),
            "provenance": _prov_snapshot(project, ds, tables, plot),
        }, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
        return h5
    except Exception as e:  # noqa: BLE001
        print(f"[bioflow.shared] shared copy not written for {ds}: {e}")
        return None


def _prov_snapshot(project, ds: str, tables: list[str], plot: list[str]) -> dict:
    """Steps, inputs and output records of the files in the snapshot (bioflow.provenance)."""
    from . import provenance
    p = provenance.export_dataset(project, ds)
    keep = {f"results/tables/{ds}/{t}" for t in tables} | {f"results/figures/plot_data/{ds}/{t}" for t in plot}
    if p:
        p["outputs"] = {k: v for k, v in p.get("outputs", {}).items() if k in keep}
    return p


def restore(project, ds: str, stage: str, sig: str):
    """The stored AnnData for these settings, or None. On a hit the topic's tables, plot data,
    progress rows and run parameters are filled from the snapshot and the reuse is recorded."""
    project = Path(project)
    h5, meta_f, snap = _paths(project, ds, stage, sig)
    if not (h5.exists() and meta_f.exists()):
        return None
    import anndata as ad

    from . import decisions

    meta = json.loads(meta_f.read_text(encoding="utf-8"))
    adata = ad.read_h5ad(h5)
    _copy_tree(snap / "tables", project / "results" / "tables" / ds)
    _copy_tree(snap / "plot_data", project / "results" / "figures" / "plot_data" / ds)
    me = topic_id(project)
    src = meta.get("producer", "?")
    tag = "复用共用数据" if src != me else "复用已存结果"
    for r in meta.get("rows", []):
        nb.set_step(project, ds, r["step"], r["status"], method=r.get("method") or None,
                    note=f"{tag}（{src} · {sig}）" + (f"：{r['note']}" if r.get("note") else ""),
                    append_method=False)
    if meta.get("run_params"):
        f = project / "results" / "run_params.jsonl"
        f.parent.mkdir(parents=True, exist_ok=True)
        with f.open("a", encoding="utf-8") as fh:
            for r in meta["run_params"]:
                fh.write(json.dumps({**r, "time": nb.now(), "shared_from": src, "sig": sig},
                                    ensure_ascii=False, default=str) + "\n")
    from . import provenance
    provenance.import_dataset(project, ds, meta.get("provenance") or {}, src, sig)
    meta["used_by"] = sorted(set(meta.get("used_by", [])) | {me})
    meta["last_used"] = nb.now()
    meta_f.write_text(json.dumps(meta, ensure_ascii=False, indent=2, default=str), encoding="utf-8")
    decisions.auto(project, f"{ds}:reuse:{stage}", f"Reused shared {stage} data ({sig})",
                   f"made by {src} on {meta.get('time')}; same samples, cards and parameters for steps "
                   + ", ".join(PREFIX_STEPS), dataset=ds, step="00", chosen=sig)
    return adata


def index(program) -> list[dict]:
    """Every stored object of a program, for the notebook."""
    out = []
    root = Path(program) / "data" / "processed"
    if not root.exists():
        return out
    for meta_f in sorted(root.glob("*/*.json")):
        try:
            m = json.loads(meta_f.read_text(encoding="utf-8"))
        except ValueError:
            continue
        h5 = meta_f.with_suffix(".h5ad")
        out.append({k: m.get(k) for k in ("dataset", "stage", "sig", "producer", "time", "last_used",
                                          "n_obs", "n_vars", "used_by")}
                   | {"size_mb": round(h5.stat().st_size / 1e6, 1) if h5.exists() else None,
                      "path": str(h5.relative_to(program)),
                      "steps": [f"{r['step'][:2]} {r.get('method') or ''}".strip() for r in m.get("rows", [])]})
    return sorted(out, key=lambda m: (m["dataset"] or "", m.get("time") or ""))
