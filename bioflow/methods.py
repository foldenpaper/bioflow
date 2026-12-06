"""Method cards: methods/<id>/card.yaml (metadata) + methods/<id>/run.py (code).

run.py exposes run(adata, project=None, **params) -> AnnData. Before it is called,
the card's structured `requires` is checked against the AnnData.
"""
from __future__ import annotations

import importlib.util
from contextlib import contextmanager
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parent.parent
CARDS = ROOT / "methods"

SLOTS = {
    "01_qc_preprocessing": "QC, ambient RNA, doublets, normalization",
    "02_integration": "Batch correction and data integration",
    "03_annotation": "Clustering and cell type annotation",
    "04_differential": "Condition-level differential expression and composition",
    "05_cell_communication": "Ligand-receptor and cell-cell communication",
    "06_spatial_domain": "Spatial domains, niches, spatially variable genes",
    "07_spatial_deconvolution": "Mapping cell types onto spots",
    "08_trajectory": "Trajectory, pseudotime, RNA velocity",
    "09_figures": "Publication figures and statistical visual summaries",
    # steps shared by every omics layer (the modality is in each card's `modalities`)
    "11_enrichment": "Gene set enrichment, pathway and transcription-factor activity",
    "12_composition": "Cell-type composition of bulk samples (deconvolution)",
    "13_targets": "Candidate target ranking from combined evidence (hypotheses, not validation)",
    "23_multiomics": "Multi-omics and multimodal integration",
    "24_docking": "Molecular docking and structure-based screening",
}
STATUSES = {
    "draft": "idea only, no code",
    "contract": "run.py written against the real API, not yet run here",
    "verified": "passes a toy-data test in tests/ (see receipts)",
}
REQUIRED = ["id", "title", "slot", "modalities", "status", "language", "when_to_use",
            "when_not_to_use", "requires", "inputs", "outputs", "source"]


# card id -> folder that stands in for methods/<id>/ (a challenger in the arena, bioflow.arena)
_OVERRIDES: dict[str, Path] = {}


def _read_card(d: Path) -> dict:
    c = yaml.safe_load((d / "card.yaml").read_text(encoding="utf-8"))
    c["_dir"] = d
    return c


def load_cards() -> list[dict]:
    cards = []
    for f in sorted(CARDS.glob("*/card.yaml")):
        c = _read_card(f.parent)
        if c.get("id") in _OVERRIDES:
            c = _read_card(_OVERRIDES[c["id"]])
        cards.append(c)
    return cards


@contextmanager
def override(card_id: str, card_dir):
    """Within the block, `get(card_id)` and `run(card_id, ...)` use the card in `card_dir` instead of
    methods/<id>/ (used to run a challenger version through the same benchmark cases)."""
    prev = _OVERRIDES.get(card_id)
    _OVERRIDES[card_id] = Path(card_dir)
    try:
        yield _read_card(Path(card_dir))
    finally:
        if prev is None:
            _OVERRIDES.pop(card_id, None)
        else:
            _OVERRIDES[card_id] = prev


def version(card: dict) -> int:
    """A card's version number (cards without the field are version 1)."""
    try:
        return max(1, int(card.get("version") or 1))
    except (TypeError, ValueError):
        return 1


def get(card_id: str) -> dict:
    for c in load_cards():
        if c["id"] == card_id:
            return c
    raise KeyError(f"no method card {card_id!r}")


def validate(card: dict) -> list[str]:
    errs = [f"missing field: {k}" for k in REQUIRED if k not in card]
    if card.get("slot") not in SLOTS:
        errs.append(f"unknown slot: {card.get('slot')}")
    status = card.get("status")
    if status not in STATUSES:
        errs.append(f"unknown status: {status}")
    src = card.get("source") or {}
    if not (src.get("doi") or src.get("pmid") or src.get("repo")):
        errs.append("source needs a doi, pmid or repo")
    d = card.get("_dir")
    if d is not None:
        if d.name != card.get("id"):
            errs.append("folder name must equal id")
        runner = d / ("run.R" if card.get("language") == "r" else "run.py")
        if status in ("contract", "verified") and not runner.exists():
            errs.append(f"status {status} needs {runner.name}")
    if status == "verified" and not (card.get("receipts") or {}).get("test"):
        errs.append("verified cards need receipts.test")
    if card.get("benchmark"):
        from . import bench
        errs += bench.check_card(card)
        if card.get("default") and d is not None and bench.summary(card)["grade"] == "fail":
            errs.append("default card failed its latest benchmark: " + ", ".join(bench.summary(card)["failed"]))
    return errs


def check_all() -> dict[str, list[str]]:
    cards = load_cards()
    problems = {c.get("id", str(c["_dir"])): validate(c) for c in cards}
    ids = [c.get("id") for c in cards]
    for dup in {i for i in ids if ids.count(i) > 1}:
        problems.setdefault(dup, []).append("duplicate id")
    return {k: v for k, v in problems.items() if v}


def search(modality: str | None = None, slot: str | None = None, keyword: str | None = None,
           status: str | None = None) -> list[dict]:
    out = []
    for c in load_cards():
        if modality and modality not in c["modalities"]:
            continue
        if slot and c["slot"] != slot:
            continue
        if status and c["status"] != status:
            continue
        if keyword and keyword.lower() not in yaml.safe_dump({k: v for k, v in c.items()
                                                              if k != "_dir"}).lower():
            continue
        out.append(c)
    return sorted(out, key=lambda c: (c["slot"], not c.get("default", False), c["id"]))


def _is_integer_counts(X) -> bool:
    data = X.data if hasattr(X, "data") and not isinstance(X, np.ndarray) else np.asarray(X)
    sample = np.asarray(data).ravel()[:100000]
    return sample.size > 0 and np.all(sample >= 0) and np.allclose(sample, np.round(sample))


def check_requires(card: dict, adata, params: dict | None = None) -> list[str]:
    """Return unmet requirements of a card for this AnnData (empty list = OK)."""
    r = card.get("requires") or {}
    params = params or {}
    missing = []
    if r.get("raw_counts") and not _is_integer_counts(adata.X):
        missing.append(".X must hold raw integer counts")
    for layer in r.get("layers", []):
        if layer not in adata.layers:
            missing.append(f"layers['{layer}'] missing")
    aliases = {"cell_type": "group_key"}  # cards that group by any label take group_key
    for key in r.get("obs", []):
        col = params.get(f"{key}_key", params.get(aliases.get(key, ""), key))
        if col not in adata.obs:
            missing.append(f"obs['{col}'] missing")
    for key in r.get("obsm", []):
        if key not in adata.obsm:
            missing.append(f"obsm['{key}'] missing")
    n = r.get("min_reps_per_group", 0)
    if n:
        s, c = params.get("sample_key", "sample"), params.get("condition_key", "condition")
        if s in adata.obs and c in adata.obs:
            reps = adata.obs.groupby(c, observed=True)[s].nunique()
            if params.get("treated") is not None and params.get("reference") is not None:
                reps = reps.loc[reps.index.astype(str).isin([str(params["treated"]), str(params["reference"])])]
            low = reps[reps < n]
            if len(low):
                missing.append(f"needs >= {n} biological replicates per group; got {low.to_dict()}")
    if r.get("min_samples") and "sample" in adata.obs and adata.obs["sample"].nunique() < r["min_samples"]:
        missing.append(f"needs >= {r['min_samples']} samples")
    return missing


def require_contrast(adata, condition_key: str, treated, reference) -> tuple[str, str]:
    """Validate explicit two-group contrast levels against adata.obs[condition_key]."""
    if condition_key not in adata.obs:
        raise ValueError(f"obs['{condition_key}'] missing")
    levels = sorted(adata.obs[condition_key].astype(str).unique())
    if treated is None or reference is None or not str(treated).strip() or not str(reference).strip():
        raise ValueError(
            f"treated and reference are required for contrast on obs['{condition_key}'] "
            f"(available levels: {levels})"
        )
    t, r = str(treated), str(reference)
    if t == r:
        raise ValueError(f"treated and reference must differ (both {t!r})")
    missing = [x for x in (t, r) if x not in levels]
    if missing:
        raise ValueError(
            f"contrast level(s) {missing} not found in obs['{condition_key}'] "
            f"(available levels: {levels})"
        )
    return t, r


def run(card_id: str, adata, project=None, force: bool = False, dataset: str | None = None,
        note: str | None = None, **params):
    """Check requirements, then call methods/<id>/run.py::run.

    With a project, the step is recorded in <project>/progress.md (the project notebook):
    `dataset` names the row (default: adata.uns['dataset'], or the only dataset in
    datasets.yaml); `note` is an optional remark. When `dataset` is given (or set in
    adata.uns), tables and plot data go to results/tables/<dataset>/ and
    results/figures/plot_data/<dataset>/.
    """
    card = get(card_id)
    if dataset is None and hasattr(adata, "uns"):
        dataset = adata.uns.get("dataset")
    if card["status"] == "draft":
        raise RuntimeError(f"{card_id} is a draft card without code")
    missing = check_requires(card, adata, params)
    if missing and not force:
        raise ValueError(f"{card_id} requirements not met: " + "; ".join(missing))
    is_r = card.get("language") == "r"
    if is_r:
        missing_r = check_r(card)
        if missing_r:
            raise RuntimeError(f"{card_id}: " + "; ".join(missing_r))
        mod = None
    else:
        spec = importlib.util.spec_from_file_location(f"bioflow_method_{card_id}", card["_dir"] / "run.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
    from . import notebook, provenance
    from .project import output_group
    used = {**((card.get("defaults") or {}) if is_r else getattr(mod, "DEFAULTS", {})), **params}  # exact thresholds
    sid = provenance.begin_step(project, card, dataset, used) if project is not None else None
    try:
        with output_group(dataset), provenance.dataset(dataset):
            out = run_r(card, adata, project=project, **used) if is_r else mod.run(adata, project=project, **params)
    except Exception as e:
        notebook.record_method_run(project, card, dataset, "failed", f"{type(e).__name__}: {e}"[:160])
        if project is not None:
            provenance.end_step(project, sid, "failed", f"{type(e).__name__}: {e}"[:300])
        raise
    auto = note is None
    if auto and hasattr(out, "n_obs"):
        note = f"{out.n_obs:,} × {out.n_vars:,}"
    notebook.record_method_run(project, card, dataset, "done", note or "", auto_note=auto, params=used)
    if project is not None:  # every table and plot-data file this step wrote, with its checksum
        from .envinspect import describe_step  # what the step returned, for the notebook's 环境 pane
        provenance.end_step(project, sid, "done", note or "",
                            shape=[int(out.n_obs), int(out.n_vars)] if hasattr(out, "n_obs") else None,
                            obj=describe_step(out))
    return out


# ---------------------------------------------------------------- R cards (language: r)
R_RUNNER = Path(__file__).with_name("r_runner.R")


def rscript_bin() -> str | None:
    import os
    import shutil
    return os.environ.get("BIOFLOW_RSCRIPT") or shutil.which("Rscript")


def check_r(card: dict) -> list[str]:
    """Rscript on PATH and the card's R packages (requires.r_packages) plus Matrix and jsonlite."""
    import subprocess
    exe = rscript_bin()
    if not exe:
        return ["Rscript not found: install R (Colab: !apt-get -qq install r-base-core r-cran-matrix r-cran-jsonlite)"]
    if not (card["_dir"] / "run.R").exists():
        return [f"{card['id']} has no run.R"]
    pkgs = ["Matrix", "jsonlite", *((card.get("requires") or {}).get("r_packages") or [])]
    expr = "cat(Filter(function(p) !requireNamespace(p, quietly=TRUE), c(%s)), sep='\\n')" % \
        ",".join(f"'{p}'" for p in pkgs)
    r = subprocess.run([exe, "--vanilla", "-e", expr], capture_output=True, text=True, timeout=120)
    miss = [x for x in r.stdout.split() if x]
    return [f"R packages missing: {', '.join(miss)}"] if miss else []


def run_r(card: dict, adata, project=None, timeout: int = 0, **params):
    """Run a card's run.R through bioflow/r_runner.R: AnnData -> X.mtx/obs.csv/var.csv/params.json -> R ->
    tables (results/tables/[<dataset>/]<name>.csv), new obs columns, uns[<card id>]. Returns the AnnData."""
    import json
    import subprocess
    import tempfile

    import pandas as pd
    import scipy.io
    import scipy.sparse as sp

    from .project import table_path
    layer = params.pop("layer", None) or (card.get("requires") or {}).get("layer")
    X = adata.layers[layer] if layer else adata.X
    with tempfile.TemporaryDirectory(prefix=f"bioflow_r_{card['id']}_") as tmp:
        w = Path(tmp)
        scipy.io.mmwrite(str(w / "X.mtx"), sp.csr_matrix(X))
        adata.obs.to_csv(w / "obs.csv")
        pd.DataFrame(index=adata.var_names).assign(**{c: adata.var[c] for c in adata.var.columns}).to_csv(w / "var.csv")
        (w / "params.json").write_text(json.dumps(params, default=str), encoding="utf-8")
        r = subprocess.run([rscript_bin(), "--vanilla", str(R_RUNNER), str(card["_dir"] / "run.R"), str(w)],
                           capture_output=True, text=True, timeout=timeout or None)
        if r.returncode:
            raise RuntimeError(f"{card['id']} run.R failed:\n" + (r.stderr or r.stdout)[-1500:])
        out = w / "out"
        if project is not None:
            for f in sorted((out / "tables").glob("*.csv")):
                pd.read_csv(f).to_csv(table_path(project, f.stem), index=False)
        tabs = {f.stem: pd.read_csv(f) for f in sorted((out / "tables").glob("*.csv"))}
        if (out / "obs.csv").exists():
            new = pd.read_csv(out / "obs.csv", index_col=0)
            new.index = new.index.astype(str)
            for c in new.columns:
                adata.obs[c] = new[c].reindex(adata.obs_names.astype(str)).to_numpy()
        uns = json.loads((out / "uns.json").read_text(encoding="utf-8")) if (out / "uns.json").exists() else {}
        rv = (out / "r_version.txt").read_text().strip() if (out / "r_version.txt").exists() else ""
    adata.uns[card["id"]] = {**uns, "tables": {k: v for k, v in tabs.items()}, "r_version": rv}
    return adata
