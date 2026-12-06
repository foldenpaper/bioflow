"""Spatial spot deconvolution via R spacexr::RCTD and/or platform-corrected linear CP10K WLS-NNLS.

Exposes BioFlow's standard card interface: run(adata, project=None, **params) -> AnnData.

Two backends:
- `backend="rctd"`: Native R `spacexr::create.RCTD` + `run.RCTD` + `normalize_weights`
  (Cable et al., Nature Biotechnology 2022; supports both classic dmcable/spacexr and
  Bioconductor spacexr APIs, sanitizes prohibited '/' in cell-type labels automatically).
- `backend="linear_wls_nnls"`: Strictly linear CP10K inverse-variance-weighted NNLS with
  RCTD-style composition-matched `fitBulk` platform-effect correction (2-step EM estimation of
  regularized per-gene capture ratio gamma_g = spatial_bulk / composition_matched_ref_bulk).
- `backend="auto"` (opt-in): uses `spacexr::RCTD` when R + `spacexr` are installed, otherwise falls back to
  `linear_wls_nnls` and records `backend_used` in `uns`. The default is `rctd`, which stops when spacexr is missing.
"""
from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import io as sp_io, optimize, sparse

DEFAULTS = dict(
    reference=None,
    cell_type_key="cell_type",
    backend="rctd",               # "rctd" (official spacexr) | "linear_wls_nnls" | "auto" (opt-in fallback)
    doublet_mode="full",          # "full" (Visium) | "doublet" (Slide-seq) | "multi"
    platform_correction=True,
    n_markers=40,
    min_fold=1.5,
    min_cells_per_type=25,
    umi_min=100,
    umi_min_sigma=300,
    counts_min=10,
    gamma_bounds=(0.2, 5.0),
    max_cores=4,
    exclude=("Unassigned",),
    exclude_prefixes=("mt-", "MT-", "Rpl", "Rps", "RPL", "RPS", "Hba-", "Hbb-", "HBA", "HBB"),
    exclude_genes=("Alb", "ALB", "Malat1", "MALAT1", "Neat1", "NEAT1", "Xist", "XIST", "Gm42418"),
    layer=None,
    ref_layer=None,
    seed=0,
)

_R_SPACEXR_CHECK = "cat(as.character(requireNamespace('spacexr', quietly = TRUE)))"

_R_RCTD_SCRIPT = r"""
suppressPackageStartupMessages({
  library(Matrix)
  library(spacexr)
})

args <- commandArgs(trailingOnly = TRUE)
in_dir <- args[1]
out_dir <- args[2]
doublet_mode <- args[3]
max_cores <- as.integer(args[4])
umi_min <- as.numeric(args[5])
umi_min_sigma <- as.numeric(args[6])
counts_min <- as.numeric(args[7])
cell_min_inst <- as.integer(args[8])
seed_val <- as.integer(args[9])

ref_counts <- as(readMM(file.path(in_dir, "ref_counts.mtx")), "CsparseMatrix")
ref_genes <- readLines(file.path(in_dir, "ref_genes.txt"), warn = FALSE)
ref_cells <- readLines(file.path(in_dir, "ref_cells.txt"), warn = FALSE)
ref_types_raw <- readLines(file.path(in_dir, "ref_types.txt"), warn = FALSE)
rownames(ref_counts) <- ref_genes
colnames(ref_counts) <- ref_cells
cell_types <- factor(ref_types_raw)
names(cell_types) <- ref_cells

sp_counts <- as(readMM(file.path(in_dir, "sp_counts.mtx")), "CsparseMatrix")
sp_genes <- readLines(file.path(in_dir, "sp_genes.txt"), warn = FALSE)
sp_spots <- readLines(file.path(in_dir, "sp_spots.txt"), warn = FALSE)
rownames(sp_counts) <- sp_genes
colnames(sp_counts) <- sp_spots

coords_df <- read.csv(file.path(in_dir, "sp_coords.csv"), row.names = 1, check.names = FALSE)
coords_df <- coords_df[sp_spots, c("x", "y"), drop = FALSE]

set.seed(seed_val)

if (exists("create.RCTD", where = asNamespace("spacexr"), inherits = FALSE)) {
  # Classic dmcable/spacexr API
  ref_obj <- spacexr::Reference(
    counts = ref_counts,
    cell_types = cell_types,
    min_UMI = max(1, min(100, min(Matrix::colSums(ref_counts))))
  )
  puck <- spacexr::SpatialRNA(
    coords = coords_df,
    counts = sp_counts
  )
  myRCTD <- spacexr::create.RCTD(
    spatialRNA = puck,
    reference = ref_obj,
    max_cores = max_cores,
    UMI_min = umi_min,
    UMI_min_sigma = umi_min_sigma,
    counts_MIN = counts_min,
    CELL_MIN_INSTANCE = cell_min_inst
  )
  myRCTD <- spacexr::run.RCTD(myRCTD, doublet_mode = doublet_mode)
  w_raw <- as.matrix(myRCTD@results$weights)
  w_norm <- as.matrix(spacexr::normalize_weights(myRCTD@results$weights))
  out_df <- as.data.frame(w_norm)
  out_df <- cbind(spot = rownames(out_df), out_df)
  write.csv(out_df, file.path(out_dir, "weights.csv"), row.names = FALSE)
  n_genes_reg <- length(myRCTD@internal_vars$gene_list_reg)
  n_genes_bulk <- length(myRCTD@internal_vars$gene_list_bulk)
} else if (exists("createRctd", where = asNamespace("spacexr"), inherits = FALSE)) {
  # Bioconductor 3.21+ spacexr refactored API
  suppressPackageStartupMessages({
    library(SingleCellExperiment)
    library(SpatialExperiment)
  })
  ref_sce <- SingleCellExperiment(
    assays = list(counts = ref_counts),
    colData = data.frame(cell_type = cell_types, row.names = ref_cells)
  )
  sp_spe <- SpatialExperiment(
    assays = list(counts = sp_counts),
    spatialCoords = as.matrix(coords_df)
  )
  rctd_data <- spacexr::createRctd(
    spatial_experiment = sp_spe,
    reference_experiment = ref_sce,
    cell_type_col = "cell_type",
    umi_min = umi_min,
    umi_min_sigma = umi_min_sigma,
    counts_min = counts_min,
    cell_min_instance = cell_min_inst
  )
  res_spe <- spacexr::runRctd(rctd_data, rctd_mode = doublet_mode, max_cores = max_cores)
  w_mat <- t(as.matrix(SummarizedExperiment::assay(res_spe, "weights")))
  rs <- rowSums(w_mat)
  rs[rs <= 0] <- 1
  w_norm <- w_mat / rs
  out_df <- as.data.frame(w_norm)
  out_df <- cbind(spot = rownames(out_df), out_df)
  write.csv(out_df, file.path(out_dir, "weights.csv"), row.names = FALSE)
  n_genes_reg <- nrow(res_spe)
  n_genes_bulk <- nrow(res_spe)
} else {
  stop("Installed 'spacexr' exposes neither create.RCTD nor createRctd.")
}

meta <- data.frame(
  n_genes_reg = n_genes_reg,
  n_genes_bulk = n_genes_bulk,
  doublet_mode = doublet_mode,
  pkg_version = paste0("spacexr ", as.character(packageVersion("spacexr")),
                       " (R ", R.version$major, ".", R.version$minor, ")"),
  stringsAsFactors = FALSE
)
write.csv(meta, file.path(out_dir, "meta.csv"), row.names = FALSE)
"""


def _save_table(df: pd.DataFrame, project, name: str) -> None:
    if project is None:
        return
    try:
        from bioflow.project import table_path
        df.to_csv(table_path(project, name), index=False)
    except Exception:
        out = Path(project) / "results" / "tables"
        out.mkdir(parents=True, exist_ok=True)
        df.to_csv(out / f"{name}.csv", index=False)


def _has_r_spacexr() -> bool:
    rscript = shutil.which("Rscript")
    if rscript is None:
        return False
    try:
        proc = subprocess.run(
            [rscript, "--vanilla", "-e", _R_SPACEXR_CHECK],
            capture_output=True,
            text=True,
            timeout=30,
        )
        return proc.returncode == 0 and proc.stdout.strip().endswith("TRUE")
    except Exception:
        return False


def _validate_integer_counts(X, label: str) -> sparse.csr_matrix:
    X_csr = X.tocsr().copy() if sparse.issparse(X) else sparse.csr_matrix(np.asarray(X, dtype=np.float64))
    if X_csr.nnz == 0:
        raise ValueError(f"rctd_deconvolution: {label} contains all zeros.")
    if np.any(X_csr.data < 0):
        raise ValueError(f"rctd_deconvolution requires non-negative raw integer counts in {label}.")
    sample = X_csr.data[: min(X_csr.nnz, 200000)]
    frac_nonint = float(np.mean(np.abs(sample - np.rint(sample)) > 1e-4))
    if frac_nonint > 1e-3:
        raise ValueError(
            f"rctd_deconvolution requires linear raw integer counts in {label} (never log1p), "
            f"but {100.0 * frac_nonint:.1f}% of sampled non-zero entries are non-integer."
        )
    X_csr.data = np.rint(X_csr.data).astype(np.float64)
    X_csr.eliminate_zeros()
    return X_csr


def _extract_counts(adata, layer: str | None, label: str) -> sparse.csr_matrix:
    if layer is not None:
        if layer not in adata.layers:
            raise ValueError(f"rctd_deconvolution: layer {layer!r} not found in {label}.")
        src = adata.layers[layer]
    elif "raw_counts" in adata.layers:
        src = adata.layers["raw_counts"]
    elif "counts" in adata.layers:
        src = adata.layers["counts"]
    else:
        src = adata.X
    return _validate_integer_counts(src, label)


def _run_r_rctd(
    sp_X: sparse.csr_matrix,
    sp_obs_names: list[str],
    sp_coords: np.ndarray,
    ref_X: sparse.csr_matrix,
    ref_obs_names: list[str],
    ref_types: np.ndarray,
    common_genes: list[str],
    p: dict,
) -> tuple[pd.DataFrame, dict]:
    rscript = shutil.which("Rscript")
    if rscript is None:
        raise RuntimeError("backend='rctd' requested but Rscript not found on PATH.")

    # Sanitize prohibited '/' in cell type names and restore cleanly afterwards
    uniq_types = list(dict.fromkeys(ref_types.tolist()))
    safe_map = {t: t.replace("/", "__SLASH__") for t in uniq_types}
    inv_map = {v: k for k, v in safe_map.items()}
    safe_types = [safe_map[t] for t in ref_types]

    with tempfile.TemporaryDirectory(prefix="bioflow_rctd_") as td:
        td_p = Path(td)
        in_d, out_d = td_p / "in", td_p / "out"
        in_d.mkdir()
        out_d.mkdir()

        sp_io.mmwrite(str(in_d / "ref_counts.mtx"), ref_X.T.tocsc().astype(np.int64))
        (in_d / "ref_genes.txt").write_text("\n".join(common_genes) + "\n", encoding="utf-8")
        (in_d / "ref_cells.txt").write_text("\n".join(ref_obs_names) + "\n", encoding="utf-8")
        (in_d / "ref_types.txt").write_text("\n".join(safe_types) + "\n", encoding="utf-8")

        sp_io.mmwrite(str(in_d / "sp_counts.mtx"), sp_X.T.tocsc().astype(np.int64))
        (in_d / "sp_genes.txt").write_text("\n".join(common_genes) + "\n", encoding="utf-8")
        (in_d / "sp_spots.txt").write_text("\n".join(sp_obs_names) + "\n", encoding="utf-8")
        coords_df = pd.DataFrame(
            {"x": sp_coords[:, 0].astype(float), "y": sp_coords[:, 1].astype(float)},
            index=sp_obs_names,
        )
        coords_df.to_csv(in_d / "sp_coords.csv")

        r_f = td_p / "run_rctd.R"
        r_f.write_text(_R_RCTD_SCRIPT, encoding="utf-8")
        proc = subprocess.run(
            [
                rscript, "--vanilla", str(r_f), str(in_d), str(out_d),
                str(p["doublet_mode"]), str(int(p["max_cores"])),
                str(float(p["umi_min"])), str(float(p["umi_min_sigma"])),
                str(float(p["counts_min"])), str(int(p["min_cells_per_type"])),
                str(int(p["seed"])),
            ],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"spacexr::RCTD failed (rc={proc.returncode}):\n"
                f"STDOUT:\n{proc.stdout[-800:]}\nSTDERR:\n{proc.stderr[-1500:]}"
            )
        w_df = pd.read_csv(out_d / "weights.csv").set_index("spot")
        meta = pd.read_csv(out_d / "meta.csv").iloc[0].to_dict()

    w_df.columns = [inv_map.get(c, c) for c in w_df.columns]
    # Reindex to all spatial spots (spots dropped below umi_min become NaN/0)
    w_full = w_df.reindex(sp_obs_names).fillna(0.0)
    info = {
        "backend_used": "spacexr::RCTD",
        "r_package": str(meta.get("pkg_version", "spacexr")),
        "doublet_mode": str(meta.get("doublet_mode", p["doublet_mode"])),
        "n_genes_reg": int(meta.get("n_genes_reg", 0)),
        "n_genes_bulk": int(meta.get("n_genes_bulk", 0)),
        "n_spots_fitted": int(len(w_df)),
        "cell_types": list(w_full.columns),
    }
    return w_full, info


def _run_linear_wls_nnls(
    sp_X: sparse.csr_matrix,
    sp_obs_names: list[str],
    ref_X: sparse.csr_matrix,
    ref_types: np.ndarray,
    common_genes: list[str],
    p: dict,
) -> tuple[pd.DataFrame, np.ndarray, dict]:
    """Strictly linear CP10K inverse-variance WLS-NNLS with RCTD-style composition-matched fitBulk platform correction."""
    types = list(dict.fromkeys(ref_types.tolist()))
    n_genes = len(common_genes)

    # 1. Build linear CP10K reference signature (G x K) from summed counts per cell type
    S_raw = np.zeros((n_genes, len(types)), dtype=np.float64)
    for k, ct in enumerate(types):
        m = ref_types == ct
        v = np.asarray(ref_X[m].sum(axis=0)).ravel().astype(np.float64)
        S_raw[:, k] = v / max(v.sum(), 1.0) * 1e4

    # Spatial pseudobulk CP10K across all QC-valid spots
    sp_tot = np.asarray(sp_X.sum(axis=1)).ravel().astype(np.float64)
    valid_spots = sp_tot >= max(1.0, float(p["umi_min"]))
    if not valid_spots.any():
        valid_spots = sp_tot > 0
    sp_bulk_counts = np.asarray(sp_X[valid_spots].sum(axis=0)).ravel().astype(np.float64)
    sp_bulk_cp10k = sp_bulk_counts / max(sp_bulk_counts.sum(), 1.0) * 1e4

    # Spatial gene detection filter (>= 1% of valid spots or >= counts_min total counts)
    sp_det = np.asarray((sp_X[valid_spots] > 0).mean(axis=0)).ravel()
    excl_pfx = tuple(p["exclude_prefixes"] or ())
    excl_set = set(p["exclude_genes"] or ())
    eligible = np.array([
        (sp_det[i] >= 0.01 or sp_bulk_counts[i] >= float(p["counts_min"]))
        and (g not in excl_set)
        and (not g.startswith(excl_pfx))
        for i, g in enumerate(common_genes)
    ], dtype=bool)

    # 2. Composition-matched 2-step fitBulk platform-effect estimation (Cable et al. 2022 Eq. 4)
    gamma = np.ones(n_genes, dtype=np.float64)
    S_adj = S_raw.copy()
    if p["platform_correction"]:
        g_lo, g_hi = float(p["gamma_bounds"][0]), float(p["gamma_bounds"][1])
        eps_bulk = 1.0
        # Use broadly expressed eligible genes for bulk composition estimation
        bulk_mask = eligible & (S_raw.max(axis=1) >= 0.5) & (sp_bulk_cp10k >= 0.1)
        if bulk_mask.sum() >= max(20, 2 * len(types)):
            w_bulk = np.full(len(types), 1.0 / len(types), dtype=np.float64)
            for _ in range(3):
                S_cur = S_raw * gamma[:, None]
                S_cur = S_cur / np.maximum(S_cur.sum(axis=0, keepdims=True), 1e-9) * 1e4
                # Stabilized bulk weights on eligible genes
                wt_b = 1.0 / np.sqrt(sp_bulk_cp10k[bulk_mask] + 2.0)
                w_fit, _ = optimize.nnls(S_cur[bulk_mask] * wt_b[:, None], sp_bulk_cp10k[bulk_mask] * wt_b)
                if w_fit.sum() > 0:
                    w_bulk = w_fit / w_fit.sum()
                pred_bulk = S_raw @ w_bulk
                # Regularized gene-specific platform ratio (shrinks to 1 for unexpressed / absent-type markers!)
                raw_ratio = (sp_bulk_cp10k + eps_bulk) / (pred_bulk + eps_bulk)
                # Shrinkage weight proportional to predicted bulk expression so absent-type markers stay at gamma ~ 1
                trust = pred_bulk / (pred_bulk + 2.0)
                gamma = np.clip(np.exp(trust * np.log(np.clip(raw_ratio, g_lo, g_hi))), g_lo, g_hi)
            S_adj = S_raw * gamma[:, None]
            S_adj = S_adj / np.maximum(S_adj.sum(axis=0, keepdims=True), 1e-9) * 1e4

    # 3. Lineage-specific marker selection on platform-corrected linear CP10K profiles
    n_markers = int(p["n_markers"])
    min_fold = float(p["min_fold"])
    selected_idx = set()
    for k in range(len(types)):
        others = np.delete(S_adj, k, axis=1).max(axis=1) + 0.5
        fold = (S_adj[:, k] + 0.5) / others
        order = np.argsort(fold)[::-1]
        picked = 0
        for gi in order:
            if not eligible[gi]:
                continue
            if S_adj[gi, k] >= 0.5 and fold[gi] >= min_fold:
                selected_idx.add(int(gi))
                picked += 1
            if picked >= n_markers:
                break
    if len(selected_idx) < 2 * len(types):
        # Relax fold if toy dataset has subtle markers
        for k in range(len(types)):
            others = np.delete(S_adj, k, axis=1).max(axis=1) + 0.5
            fold = (S_adj[:, k] + 0.5) / others
            for gi in np.argsort(fold)[::-1][:n_markers]:
                if eligible[gi]:
                    selected_idx.add(int(gi))
    sel = sorted(selected_idx)
    if len(sel) < len(types):
        raise ValueError(f"rctd_deconvolution: only {len(sel)} marker genes available for {len(types)} cell types.")

    S_sel = S_adj[sel, :]  # (M x K)
    Y_sel = sp_X[:, sel].toarray().astype(np.float64)
    Y_cp10k = Y_sel / np.maximum(sp_tot[:, None], 1.0) * 1e4

    # Inverse-variance (Poisson/log-stabilized) weights in strictly linear CP10K space
    mean_g = Y_cp10k[valid_spots].mean(axis=0)
    g_weights = 1.0 / np.sqrt(mean_g + 1.0)
    Sw = S_sel * g_weights[:, None]
    Yw = Y_cp10k * g_weights[None, :]

    W = np.zeros((len(sp_obs_names), len(types)), dtype=np.float64)
    r2 = np.full(len(sp_obs_names), np.nan, dtype=np.float64)
    for i in range(len(sp_obs_names)):
        if sp_tot[i] <= 0:
            continue
        yi = Yw[i]
        w, _ = optimize.nnls(Sw, yi)
        s = w.sum()
        if s > 0:
            W[i] = w / s
            yhat = Sw @ w
            ss_res = float(np.sum((yi - yhat) ** 2))
            ss_tot = float(np.sum((yi - yi.mean()) ** 2))
            r2[i] = 1.0 - ss_res / ss_tot if ss_tot > 1e-12 else np.nan

    w_df = pd.DataFrame(W, index=sp_obs_names, columns=types)
    info = {
        "backend_used": "linear_wls_nnls",
        "platform_correction": bool(p["platform_correction"]),
        "n_genes_selected": int(len(sel)),
        "median_spot_wls_r2": round(float(np.nanmedian(r2[valid_spots])), 4) if valid_spots.any() else None,
        "gamma_p05": round(float(np.percentile(gamma[sel], 5)), 4),
        "gamma_median": round(float(np.median(gamma[sel])), 4),
        "gamma_p95": round(float(np.percentile(gamma[sel], 95)), 4),
        "cell_types": types,
    }
    return w_df, r2, info


def run(adata, project=None, **params):
    """Run spatial spot deconvolution and store normalized proportions in obsm['cell_fractions']."""
    p = {**DEFAULTS, **params}
    ref = p["reference"]
    if ref is None:
        raise ValueError("rctd_deconvolution: `reference` annotated sc/snRNA AnnData is required.")
    ct_key = p["cell_type_key"]
    if ct_key not in ref.obs.columns:
        raise ValueError(f"rctd_deconvolution: reference.obs[{ct_key!r}] missing.")
    if "spatial" not in adata.obsm:
        raise ValueError("rctd_deconvolution: spatial coordinates missing in adata.obsm['spatial'].")

    sp_X_full = _extract_counts(adata, p["layer"], "spatial adata")
    ref_X_full = _extract_counts(ref, p["ref_layer"], "reference adata")

    # Filter excluded / ultra-rare cell types
    raw_types = ref.obs[ct_key].astype(str).to_numpy()
    excl_types = set(p["exclude"] or ())
    min_cells = int(p["min_cells_per_type"])
    vc = pd.Series(raw_types).value_counts()
    kept_types = [t for t, cnt in vc.items() if t not in excl_types and cnt >= min_cells]
    dropped_types = [t for t, cnt in vc.items() if t not in kept_types]
    if len(kept_types) < 2:
        raise ValueError(
            f"rctd_deconvolution: fewer than 2 reference cell types remain with >= {min_cells} cells "
            f"(kept={kept_types}, dropped={dropped_types})."
        )
    ref_mask = np.isin(raw_types, kept_types)
    ref_types = raw_types[ref_mask]
    ref_obs_names = ref.obs_names.astype(str).to_numpy()[ref_mask].tolist()

    # Intersect genes (case-insensitive fallback if needed)
    sp_genes = adata.var_names.astype(str).tolist()
    ref_genes = ref.var_names.astype(str).tolist()
    sp_g2i = {g: i for i, g in enumerate(sp_genes)}
    ref_g2i = {g: i for i, g in enumerate(ref_genes)}
    common = [g for g in sp_genes if g in ref_g2i]
    if len(common) < 20:
        ref_up = {g.upper(): i for i, g in enumerate(ref_genes)}
        common_pairs = [(g, sp_g2i[g], ref_up[g.upper()]) for g in sp_genes if g.upper() in ref_up]
        common = [x[0] for x in common_pairs]
        sp_idx = [x[1] for x in common_pairs]
        ref_idx = [x[2] for x in common_pairs]
    else:
        sp_idx = [sp_g2i[g] for g in common]
        ref_idx = [ref_g2i[g] for g in common]
    if len(common) < 20:
        raise ValueError(f"rctd_deconvolution: only {len(common)} shared genes between spatial and reference.")

    sp_X = sp_X_full[:, sp_idx].tocsr()
    ref_X = ref_X_full[ref_mask][:, ref_idx].tocsr()
    sp_obs_names = adata.obs_names.astype(str).tolist()
    sp_coords = np.asarray(adata.obsm["spatial"], dtype=np.float64)[:, :2]

    backend = str(p["backend"]).lower()
    if backend not in ("auto", "rctd", "linear_wls_nnls"):
        raise ValueError(f"rctd_deconvolution: unknown backend {backend!r}; use 'auto', 'rctd', or 'linear_wls_nnls'.")

    if backend == "rctd" and not _has_r_spacexr():
        raise RuntimeError("rctd_deconvolution: R package spacexr is not installed (see skills/colab_reference.md); "
                           "pass backend='linear_wls_nnls' or 'auto' to use the BioFlow approximation instead.")
    use_rctd = (backend == "rctd") or (backend == "auto" and _has_r_spacexr())

    adata = adata.copy()
    if use_rctd:
        w_df, info = _run_r_rctd(sp_X, sp_obs_names, sp_coords, ref_X, ref_obs_names, ref_types, common, p)
        r2_vec = None
    else:
        w_df, r2_vec, info = _run_linear_wls_nnls(sp_X, sp_obs_names, ref_X, ref_types, common, p)

    adata.obsm["cell_fractions"] = w_df
    for ct in w_df.columns:
        adata.obs[f"prop_{ct}"] = np.round(w_df[ct].to_numpy(dtype=np.float64), 6)
    if r2_vec is not None:
        adata.obs["deconv_wls_r2"] = np.round(r2_vec, 4)

    info["n_shared_genes"] = int(len(common))
    info["dropped_rare_types"] = dropped_types
    adata.uns["rctd_deconvolution"] = info

    out_tbl = w_df.reset_index().rename(columns={"index": "spot"})
    _save_table(out_tbl, project, "spatial_deconvolution")

    return adata
