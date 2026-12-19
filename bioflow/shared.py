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
import re
import shutil
import tempfile
import time
from pathlib import Path

from . import notebook as nb
from .project import program_of, topic_id
from .state_files import write_text

PREFIX_STEPS = ("00", "01", "02", "03", "06")  # progress rows the shared prefix fills
STAGE_SLOTS = {
    "loaded": ("00",),
    "qc": ("00", "01"),
    "doublets": ("00", "01"),
    "normalized": ("00", "01"),
    "integrated": ("00", "01", "02"),
    "annotated": ("00", "01", "02", "03", "06"),
}
_REUSE_PREFIX = re.compile(r"^(?:复用共用数据|复用已存结果)（[^）]*）：?")


def signature(settings: dict) -> str:
    raw = json.dumps(settings, sort_keys=True, ensure_ascii=False, default=str)
    return hashlib.sha1(raw.encode("utf-8")).hexdigest()[:10]


def _dir(project, ds: str) -> Path:
    return program_of(project) / "data" / "processed" / ds


def _paths(project, ds: str, stage: str, sig: str, base_dir: Path | None = None):
    d = base_dir if base_dir is not None else _dir(project, ds)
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


def store(
    project,
    ds: str,
    stage: str,
    sig: str,
    adata,
    settings: dict,
    since: float = 0,
    *,
    base_dir: Path | None = None,
    allowed_steps: tuple[str, ...] = PREFIX_STEPS,
) -> Path | None:
    """Save the object and a snapshot of what the prefix steps wrote (files written at or after
    `since`, the time the dataset started). Never raises: a run that cannot write the shared copy
    (disk, an unserialisable .uns entry) still finishes."""
    project = Path(project)
    h5, meta_f, snap = _paths(project, ds, stage, sig, base_dir=base_dir)
    try:
        h5.parent.mkdir(parents=True, exist_ok=True)
        adata.write_h5ad(h5)
        if snap.exists():
            shutil.rmtree(snap)
        tables = _copy_tree(project / "results" / "tables" / ds, snap / "tables", since)
        plot = _copy_tree(project / "results" / "figures" / "plot_data" / ds, snap / "plot_data", since)
        rows = [
            r
            for r in nb.read_progress(project)["datasets"].get(ds, [])
            if r["step"][:2] in allowed_steps and r.get("status") != "failed"
        ]
        params = []
        f = project / "results" / "run_params.jsonl"
        if f.exists():
            for line in f.read_text(encoding="utf-8").splitlines():
                try:
                    r = json.loads(line)
                except ValueError:
                    continue
                if r.get("dataset") == ds and str(r.get("slot", ""))[:2] in allowed_steps:
                    params.append(r)
        try:
            old = json.loads(meta_f.read_text(encoding="utf-8")) if meta_f.exists() else {}
        except ValueError:
            old = {}
        if not isinstance(old, dict):
            old = {}
        from .provenance import redact_secrets, sha256
        write_text(meta_f, json.dumps({
            "sha256": sha256(h5),
            "dataset": ds, "stage": stage, "sig": sig, "producer": topic_id(project), "time": nb.now(),
            "n_obs": int(adata.n_obs), "n_vars": int(adata.n_vars),
            "settings": redact_secrets(settings),
            "rows": redact_secrets(rows),
            "run_params": redact_secrets(params[-20:]),
            "tables": tables, "plot_data": plot,
            "used_by": sorted(set(old.get("used_by", [])) | {topic_id(project)}),
            "provenance": redact_secrets(_prov_snapshot(project, ds, tables, plot)),
        }, ensure_ascii=False, indent=2, default=str))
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


def restore(project, ds: str, stage: str, sig: str, *, base_dir: Path | None = None, min_schema: int | None = None):
    """The stored AnnData for these settings, or None. On a hit the topic's tables, plot data,
    progress rows and run parameters are filled from the snapshot and the reuse is recorded."""
    project = Path(project)
    h5, meta_f, snap = _paths(project, ds, stage, sig, base_dir=base_dir)
    if not (h5.exists() and meta_f.exists()):
        return None
    import anndata as ad

    from . import decisions

    from .provenance import sha256
    try:
        meta = json.loads(meta_f.read_text(encoding="utf-8"))
        if not isinstance(meta, dict) or meta.get("sig") != sig or meta.get("dataset") != ds:
            return None
        if min_schema is not None:
            meta_settings = meta.get("settings") if isinstance(meta.get("settings"), dict) else {}
            schema_ver = meta_settings.get("schema", 0)
            if isinstance(schema_ver, bool) or not isinstance(schema_ver, (int, float)) or schema_ver < min_schema:
                return None
        if meta.get("sha256") != sha256(h5):
            return None
        for group in ("tables", "plot_data"):
            if any(not (snap / group / rel).is_file() for rel in meta.get(group, [])):
                return None
        adata = ad.read_h5ad(h5)
    except (OSError, ValueError, KeyError, TypeError):
        return None
    _copy_tree(snap / "tables", project / "results" / "tables" / ds)
    _copy_tree(snap / "plot_data", project / "results" / "figures" / "plot_data" / ds)
    me = topic_id(project)
    src = meta.get("producer", "?")
    tag = "复用共用数据" if src != me else "复用已存结果"
    for r in meta.get("rows", []):
        clean_note = _REUSE_PREFIX.sub("", str(r.get("note") or "")).strip()
        nb.set_step(project, ds, r["step"], r["status"], method=r.get("method") or None,
                    note=f"{tag}（{src} · {sig}）" + (f"：{clean_note}" if clean_note else ""),
                    append_method=False)
    if meta.get("run_params"):
        f = project / "results" / "run_params.jsonl"
        f.parent.mkdir(parents=True, exist_ok=True)
        existing = set(f.read_text(encoding="utf-8").splitlines()) if f.exists() else set()
        with f.open("a", encoding="utf-8") as fh:
            for r in meta["run_params"]:
                rec_line = json.dumps(
                    {k: v for k, v in r.items() if k != "time"} | {"shared_from": src, "sig": sig},
                    sort_keys=True, ensure_ascii=False, default=str,
                )
                if rec_line not in existing:
                    fh.write(json.dumps({**r, "time": nb.now(), "shared_from": src, "sig": sig},
                                        ensure_ascii=False, default=str) + "\n")
    from . import provenance
    provenance.import_dataset(project, ds, meta.get("provenance") or {}, src, sig)
    meta["used_by"] = sorted(set(meta.get("used_by", [])) | {me})
    meta["last_used"] = nb.now()
    write_text(meta_f, json.dumps(meta, ensure_ascii=False, indent=2, default=str))
    if stage.startswith("checkpoints/"):
        short_stage = stage.rsplit("/", 1)[-1]
        decisions.auto(
            project, f"{ds}:reuse:{stage}", f"Restored {short_stage} checkpoint ({sig})",
            f"made by {src} on {meta.get('time')}; cumulative inputs and settings matched up to {short_stage}",
            dataset=ds, step="00", chosen=sig,
        )
    else:
        decisions.auto(
            project, f"{ds}:reuse:{stage}", f"Reused shared {stage} data ({sig})",
            f"made by {src} on {meta.get('time')}; same samples, cards and parameters for steps "
            + ", ".join(PREFIX_STEPS[:4]), dataset=ds, step="00", chosen=sig,
        )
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


class Checkpoints:
    """Track cumulative stage signatures and recover the deepest complete snapshot."""

    def __init__(self, project, dataset: str, stages: list, settings: dict, save: bool = False,
                 resume: bool = False, *, share: bool = True):
        from filelock import FileLock

        self.project = Path(project)
        self.ds = dataset
        if Path(dataset).name != dataset or dataset in {".", ".."}:
            raise ValueError("invalid checkpoint dataset")
        self.signatures: dict[str, str] = {}
        previous = signature(settings)
        for stage, inputs in stages:
            previous = signature({"previous": previous, "inputs": inputs, "stage": stage})
            self.signatures[stage] = previous
        self.stage_order = list(self.signatures)
        self.schema = settings.get("schema") if isinstance(settings, dict) else None
        self.save = save
        self.start = time.time() - 1.0
        self.inherited: dict[str, list[str]] = {}
        self.restored = None
        self.skip: set[str] = set()
        self.base_dir = (
            _dir(project, dataset)
            if share
            else (self.project / "results" / "checkpoints" / dataset / "store")
        )
        self.root = self.base_dir / "checkpoints"
        self.root.mkdir(parents=True, exist_ok=True)
        self.lock = FileLock(str(self.root / ".lock"))
        if resume:
            with self.lock:
                for stage, sig in reversed(list(self.signatures.items())):
                    try:
                        meta_file = _paths(project, dataset, "checkpoints/" + stage, sig,
                                           base_dir=self.base_dir)[1]
                        if not meta_file.is_file():
                            continue
                        metadata = json.loads(meta_file.read_text(encoding="utf-8"))
                        data = restore(project, dataset, "checkpoints/" + stage, sig,
                                       base_dir=self.base_dir, min_schema=self.schema)
                    except (OSError, ValueError, KeyError) as exc:
                        import warnings
                        warnings.warn(f"Invalid {stage} checkpoint: {exc}")
                        continue
                    if data is not None:
                        self.inherited = {key: list(metadata.get(key, [])) for key in ("tables", "plot_data")}
                        if metadata.get("sparse"):
                            from scipy import sparse
                            if not sparse.issparse(data.X):
                                if data.n_obs * data.n_vars > 50_000_000:
                                    from . import decisions
                                    decisions.auto(
                                        project, f"{dataset}:checkpoint:dense",
                                        "Restored CSR sparse format from checkpoint",
                                        f"{data.n_obs:,} × {data.n_vars:,} matrix converted back to CSR",
                                        dataset=dataset, step="00",
                                    )
                                data.X = sparse.csr_matrix(data.X)
                        self.restored = data
                        self.skip = set(self.stage_order[:self.stage_order.index(stage) + 1])
                        self._pin(stage, sig)
                        break

    def _pin(self, stage: str, sig: str, clear_downstream: bool = False) -> None:
        folder = self.project / "results" / "checkpoints" / self.ds
        folder.mkdir(parents=True, exist_ok=True)
        with tempfile.NamedTemporaryFile(mode="w", encoding="utf-8", dir=folder, delete=False) as f:
            f.write(sig)
        Path(f.name).replace(folder / stage)
        if clear_downstream and stage in self.stage_order:
            for later in self.stage_order[self.stage_order.index(stage) + 1:]:
                (folder / later).unlink(missing_ok=True)

    def run(self, stage: str, fn):
        if stage in self.skip:
            return self.restored
        result = fn()
        if self.save:
            sig = self.signatures[stage]
            with self.lock:
                name = "checkpoints/" + stage
                h5, meta, _ = _paths(self.project, self.ds, name, sig, base_dir=self.base_dir)
                if not (meta.exists() and h5.exists()):
                    from scipy import sparse
                    slots = STAGE_SLOTS.get(stage, PREFIX_STEPS)
                    with tempfile.TemporaryDirectory(dir=self.root) as temp:
                        tmp_stage = f"checkpoints/{Path(temp).name}/{stage}"
                        cp_settings = {"stage": stage}
                        if self.schema is not None:
                            cp_settings["schema"] = self.schema
                        written = store(
                            self.project, self.ds, tmp_stage, sig, result, cp_settings,
                            since=self.start, base_dir=self.base_dir, allowed_steps=slots,
                        )
                        if written is None:
                            return result
                        tmp_h5, tmp_meta, tmp_snap = _paths(
                            self.project, self.ds, tmp_stage, sig, base_dir=self.base_dir
                        )
                        info = json.loads(tmp_meta.read_text(encoding="utf-8"))
                        info.update(stage=stage, sparse=sparse.issparse(result.X))
                        for key, subdir in (("tables", "tables"), ("plot_data", "figures/plot_data")):
                            for rel in self.inherited.get(key, []):
                                dest = tmp_snap / key / rel
                                source = self.project / "results" / subdir / self.ds / rel
                                if not dest.exists() and source.is_file():
                                    dest.parent.mkdir(parents=True, exist_ok=True)
                                    shutil.copy2(source, dest)
                                    if rel not in info[key]:
                                        info[key].append(rel)
                        from .provenance import redact_secrets
                        info["provenance"] = redact_secrets(_prov_snapshot(self.project, self.ds, info["tables"], info["plot_data"]))
                        tmp_meta.write_text(json.dumps(info, ensure_ascii=False, default=str), encoding="utf-8")
                        tmp_h5.replace(h5)
                        snap = h5.with_suffix("")
                        if snap.exists():
                            shutil.rmtree(snap)
                        if tmp_snap.exists():
                            tmp_snap.rename(snap)
                        tmp_meta.replace(meta)
                self._pin(stage, sig, clear_downstream=True)
        return result


def cache(project, prune: bool = False, keep_latest: int = 1) -> list[dict]:
    """List or prune stage snapshots not pinned by any active topic (plus orphaned .h5ad files)."""
    from filelock import FileLock

    if keep_latest < 0:
        raise ValueError("keep-latest must be nonnegative")
    program = program_of(Path(project).resolve())
    topics = [program, *(program / "topics").glob("*")]
    folders: list[tuple[Path, str, list[Path]]] = []
    for f in sorted((program / "data" / "processed").glob("*/checkpoints")):
        if not f.is_symlink() and f.resolve().is_relative_to(program):
            folders.append((f, f.parent.name, topics))
    for t in topics:
        for f in sorted((t / "results" / "checkpoints").glob("*/store/checkpoints")):
            if not f.is_symlink() and f.resolve().is_relative_to(program):
                ds_name = f.parent.parent.name
                folders.append((f, ds_name, [t]))

    records = []
    for folder, ds_name, pin_topics in folders:
        with FileLock(str(folder / ".lock")):
            seen: dict[str, int] = {}
            for file in sorted(folder.glob("*.h5ad"), key=lambda p: p.stat().st_mtime, reverse=True):
                meta_json = file.with_suffix(".json")
                if not meta_json.is_file():
                    if prune:
                        size = file.stat().st_size
                        file.unlink(missing_ok=True)
                        sidecars = file.with_suffix("")
                        if sidecars.is_dir() and not sidecars.is_symlink():
                            shutil.rmtree(sidecars)
                        records.append({"path": str(file), "bytes": size, "protected": False, "removed": True})
                    continue
                stage, sep, sig = file.stem.rpartition("_")
                if not sep or not stage:
                    continue
                pins = [p / "results" / "checkpoints" / ds_name / stage for p in pin_topics]
                protected = any(p.is_file() and p.read_text(encoding="utf-8").strip() == sig for p in pins)
                count = seen.get(stage, 0)
                seen[stage] = count + 1
                remove = prune and not protected and count >= keep_latest
                records.append({"path": str(file), "bytes": file.stat().st_size, "protected": protected, "removed": remove})
                if remove:
                    meta_json.unlink(missing_ok=True)
                    file.unlink(missing_ok=True)
                    sidecars = file.with_suffix("")
                    if sidecars.is_dir() and not sidecars.is_symlink():
                        shutil.rmtree(sidecars)
    return records
