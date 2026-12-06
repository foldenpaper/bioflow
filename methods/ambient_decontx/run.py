"""Bayesian ambient RNA decontamination via R decontX::decontX (or legacy celda::decontX).

Exposes BioFlow's standard card interface: run(adata, project=None, **params) -> AnnData.
Supports per-sample batching, cluster labels (`z`), and optional empty-droplet background
matrices (`background`, `bgBatch`), returning rounded non-negative integer counts for
downstream count-based models (PyDESeq2, scDblFinder).
"""
from __future__ import annotations

import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import io as sp_io, sparse

DEFAULTS = dict(
    sample_key="sample",
    condition_key="condition",
    cluster_key=None,
    batch_mode="auto",            # "auto" (guards against P1 asymmetric source clusters) | "per_sample" | "joint"
    max_contamination=0.5,
    filter_high_contam=False,
    background_matrix=None,
    background_batch=None,
    layer=None,
    round_counts=True,
    max_iter=500,
    seed=0,
    num_threads=4,
)

_R_DECONTX_SCRIPT = r"""
suppressPackageStartupMessages({
  library(Matrix)
})

pkg <- NULL
if (requireNamespace("decontX", quietly = TRUE)) {
  pkg <- "decontX"
  suppressPackageStartupMessages(library(decontX))
  decontx_fn <- decontX::decontX
} else if (requireNamespace("celda", quietly = TRUE)) {
  pkg <- "celda"
  suppressPackageStartupMessages(library(celda))
  decontx_fn <- celda::decontX
} else {
  stop("Neither R package 'decontX' nor 'celda' is installed.")
}

args <- commandArgs(trailingOnly = TRUE)
in_dir <- args[1]
out_dir <- args[2]
seed_val <- as.integer(args[3])
n_threads <- as.integer(args[4])
max_iter <- as.integer(args[5])

x <- readMM(file.path(in_dir, "counts.mtx"))
x <- as(x, "CsparseMatrix")
rownames(x) <- paste0("G", seq_len(nrow(x)))
colnames(x) <- paste0("C", seq_len(ncol(x)))

z <- NULL
z_file <- file.path(in_dir, "clusters.txt")
if (file.exists(z_file)) {
  z_raw <- readLines(z_file, warn = FALSE)
  if (length(z_raw) == ncol(x) && length(unique(z_raw)) >= 2L) {
    z <- as.character(z_raw)
  }
}

batch <- NULL
b_file <- file.path(in_dir, "batch.txt")
if (file.exists(b_file)) {
  b_raw <- readLines(b_file, warn = FALSE)
  if (length(b_raw) == ncol(x) && length(unique(b_raw)) >= 2L) {
    batch <- as.character(b_raw)
  }
}

bg <- NULL
bg_batch <- NULL
bg_file <- file.path(in_dir, "background.mtx")
if (file.exists(bg_file)) {
  bg <- readMM(bg_file)
  bg <- as(bg, "CsparseMatrix")
  rownames(bg) <- rownames(x)
  colnames(bg) <- paste0("BG", seq_len(ncol(bg)))
  bgb_file <- file.path(in_dir, "bg_batch.txt")
  if (file.exists(bgb_file) && !is.null(batch)) {
    bgb_raw <- readLines(bgb_file, warn = FALSE)
    if (length(bgb_raw) == ncol(bg)) {
      bg_batch <- as.character(bgb_raw)
    }
  }
}

set.seed(seed_val)
call_args <- list(
  x = x,
  z = z,
  batch = batch,
  background = bg,
  bgBatch = bg_batch,
  maxIter = max_iter,
  seed = seed_val,
  verbose = FALSE
)
# Only pass newer decontX arguments (added in decontX >= 1.12) when supported by the installed method
m_check <- tryCatch({
  m_fn <- methods::selectMethod(decontx_fn, signature = "ANY")
  btxt <- paste(c(names(formals(m_fn)), deparse(body(m_fn))), collapse = " ")
  list(
    has_emb = grepl("\\bembedding\\s*=", btxt),
    has_thr = grepl("\\bnumThreads\\s*=", btxt)
  )
}, error = function(e) list(has_emb = FALSE, has_thr = FALSE))
if (isTRUE(m_check$has_emb)) call_args$embedding <- FALSE
if (isTRUE(m_check$has_thr)) call_args$numThreads <- n_threads

res <- do.call(decontx_fn, call_args)

dmat <- as(res$decontXcounts, "CsparseMatrix")
writeMM(dmat, file.path(out_dir, "decont_counts.mtx"))

contam <- as.numeric(res$contamination)
write.table(
  data.frame(contamination = contam),
  file = file.path(out_dir, "contamination.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
ver_txt <- paste0(pkg, " ", as.character(packageVersion(pkg)), " (R ", R.version$major, ".", R.version$minor, ")")
writeLines(ver_txt, file.path(out_dir, "pkg_version.txt"))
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


def _validate_integer_counts(X, label: str = "expression matrix") -> sparse.csr_matrix:
    X_csr = X.tocsr().copy() if sparse.issparse(X) else sparse.csr_matrix(np.asarray(X, dtype=np.float64))
    if X_csr.nnz == 0:
        raise ValueError(f"ambient_decontx: {label} contains all zeros.")
    if np.any(X_csr.data < 0):
        raise ValueError(f"ambient_decontx requires non-negative raw integer counts in {label}.")
    sample = X_csr.data[: min(X_csr.nnz, 200000)]
    frac_nonint = float(np.mean(np.abs(sample - np.rint(sample)) > 1e-4))
    if frac_nonint > 1e-3:
        raise ValueError(
            f"ambient_decontx requires raw integer counts in {label}, "
            f"but {100.0 * frac_nonint:.1f}% of sampled non-zero entries are non-integer (e.g. log1p)."
        )
    X_csr.data = np.rint(X_csr.data).astype(np.float64)
    X_csr.eliminate_zeros()
    return X_csr


def run(adata, project=None, **params):
    """Run R decontX::decontX on raw integer counts and return updated AnnData."""
    p = {**DEFAULTS, **params}
    rscript = shutil.which("Rscript")
    if rscript is None:
        raise RuntimeError("ambient_decontx requires Rscript on PATH with R package 'decontX' or 'celda'.")

    if p["layer"] is not None:
        if p["layer"] not in adata.layers:
            raise ValueError(f"ambient_decontx: layer {p['layer']!r} not found in adata.layers.")
        X_src = adata.layers[p["layer"]]
    elif "raw_counts" in adata.layers:
        X_src = adata.layers["raw_counts"]
    elif "counts" in adata.layers:
        X_src = adata.layers["counts"]
    else:
        X_src = adata.X

    X_raw = _validate_integer_counts(X_src, "adata")
    adata = adata.copy()
    adata.layers["raw_counts"] = X_raw.astype(np.float32)

    bg_mat = p["background_matrix"]
    bg_batch = p["background_batch"]
    bg_csr = None
    if bg_mat is not None:
        bg_csr = _validate_integer_counts(bg_mat, "background_matrix")
        if bg_csr.shape[1] != adata.n_vars:
            raise ValueError(
                f"ambient_decontx: background_matrix n_vars ({bg_csr.shape[1]}) != adata.n_vars ({adata.n_vars})."
            )
        if bg_batch is not None and len(bg_batch) != bg_csr.shape[0]:
            raise ValueError(
                f"ambient_decontx: background_batch length ({len(bg_batch)}) != background_matrix n_obs ({bg_csr.shape[0]})."
            )

    sample_key = p["sample_key"]
    condition_key = p["condition_key"]
    cluster_key = p["cluster_key"]
    batch_mode = str(p.get("batch_mode", "auto")).lower()
    if batch_mode not in ("auto", "per_sample", "joint"):
        raise ValueError(f"ambient_decontx: invalid batch_mode {batch_mode!r}; use 'auto', 'per_sample', or 'joint'.")
    max_contam = float(p["max_contamination"])
    seed = int(p["seed"])
    num_threads = max(1, int(p["num_threads"]))
    max_iter = max(10, int(p["max_iter"]))

    # P1 Guardrail: when background_matrix is absent and multi-sample + clusters are supplied,
    # detect strongly asymmetric source clusters (e.g., >=20 cells in one sample, <10 in another)
    # where per-sample decontX(batch=sample) strips markers unevenly across samples and creates
    # spurious DE artifacts. Under batch_mode="auto", switch safely to joint shared-phi mode.
    use_batch = bool(sample_key is not None and sample_key in adata.obs.columns and adata.obs[sample_key].nunique() >= 2)
    batch_mode_used = "single_sample" if not use_batch else "per_sample"
    p1_asym_clusters: list[str] = []
    if use_batch:
        if batch_mode == "joint":
            use_batch = False
            batch_mode_used = "joint_explicit"
        elif batch_mode == "auto" and bg_csr is None and cluster_key is not None and cluster_key in adata.obs.columns:
            ct_tab = pd.crosstab(adata.obs[cluster_key].astype(str), adata.obs[sample_key].astype(str))
            for cl_name, row in ct_tab.iterrows():
                hi, lo = int(row.max()), int(row.min())
                if hi >= 20 and (lo < 10 or hi >= 10 * max(lo, 1)):
                    p1_asym_clusters.append(f"{cl_name}({lo}..{hi})")
            if p1_asym_clusters:
                import warnings
                warnings.warn(
                    "ambient_decontx P1 guard: asymmetric cluster presence across samples without "
                    f"empty-droplet background ({', '.join(p1_asym_clusters)}); running joint shared-profile "
                    "decontX (batch=NULL) to prevent differential stripping artifacts across samples."
                )
                use_batch = False
                batch_mode_used = "joint_auto_p1_guard"

    with tempfile.TemporaryDirectory(prefix="bioflow_decontx_") as td:
        td_p = Path(td)
        in_dir, out_dir = td_p / "in", td_p / "out"
        in_dir.mkdir()
        out_dir.mkdir()

        sp_io.mmwrite(str(in_dir / "counts.mtx"), X_raw.T.tocsc().astype(np.int64))

        if cluster_key is not None and cluster_key in adata.obs.columns:
            z_vals = adata.obs[cluster_key].astype(str).tolist()
            (in_dir / "clusters.txt").write_text("\n".join(z_vals) + "\n", encoding="utf-8")

        if use_batch:
            b_vals = adata.obs[sample_key].astype(str).tolist()
            (in_dir / "batch.txt").write_text("\n".join(b_vals) + "\n", encoding="utf-8")

        if bg_csr is not None:
            sp_io.mmwrite(str(in_dir / "background.mtx"), bg_csr.T.tocsc().astype(np.int64))
            if bg_batch is not None:
                (in_dir / "bg_batch.txt").write_text(
                    "\n".join(str(x) for x in bg_batch) + "\n", encoding="utf-8"
                )

        r_script = td_p / "run_decontx.R"
        r_script.write_text(_R_DECONTX_SCRIPT, encoding="utf-8")

        proc = subprocess.run(
            [rscript, "--vanilla", str(r_script), str(in_dir), str(out_dir), str(seed), str(num_threads), str(max_iter)],
            capture_output=True,
            text=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                f"ambient_decontx failed (rc={proc.returncode}):\n"
                f"STDOUT:\n{proc.stdout[-800:]}\nSTDERR:\n{proc.stderr[-1500:]}"
            )

        X_decont = sp_io.mmread(str(out_dir / "decont_counts.mtx")).T.tocsr()
        if p["round_counts"]:
            X_decont.data = np.rint(np.maximum(X_decont.data, 0.0)).astype(np.float32)
        else:
            X_decont.data = np.maximum(X_decont.data, 0.0).astype(np.float32)
        X_decont.eliminate_zeros()

        contam = pd.read_csv(out_dir / "contamination.tsv", sep="\t")["contamination"].to_numpy(dtype=np.float64)
        pkg_ver = (out_dir / "pkg_version.txt").read_text(encoding="utf-8").strip()

    if X_decont.shape != X_raw.shape or len(contam) != adata.n_obs:
        raise RuntimeError(
            f"ambient_decontx shape mismatch: counts={X_decont.shape} vs {X_raw.shape}, contam={len(contam)} vs {adata.n_obs}"
        )

    adata.layers["counts"] = X_decont
    adata.X = X_decont.copy()
    adata.obs["decontX_contamination"] = np.round(contam, 6)
    adata.obs["decontX_high_contam_flag"] = contam > max_contam

    summary_rows = []
    if sample_key is not None and sample_key in adata.obs.columns:
        groups = [(smp, (adata.obs[sample_key].astype(str) == smp).to_numpy())
                  for smp in adata.obs[sample_key].astype(str).unique()]
    else:
        groups = [("all", np.ones(adata.n_obs, dtype=bool))]

    for smp, mask in groups:
        c_sub = contam[mask]
        cond_val = (
            str(adata.obs.loc[mask, condition_key].iloc[0])
            if (condition_key is not None and condition_key in adata.obs.columns)
            else "NA"
        )
        summary_rows.append({
            "sample": smp,
            "condition": cond_val,
            "n_cells": int(mask.sum()),
            "median_contamination": round(float(np.median(c_sub)), 4),
            "mean_contamination": round(float(np.mean(c_sub)), 4),
            "p90_contamination": round(float(np.percentile(c_sub, 90)), 4),
            "n_high_contam": int((c_sub > max_contam).sum()),
            "pct_high_contam": round(100.0 * float(np.mean(c_sub > max_contam)), 2),
        })
    summary_df = pd.DataFrame(summary_rows)

    cond_medians = {}
    asymmetry_ratio = np.nan
    asymmetry_flag = False
    if condition_key is not None and condition_key in adata.obs.columns:
        for cond in adata.obs[condition_key].astype(str).unique():
            cm = (adata.obs[condition_key].astype(str) == cond).to_numpy()
            cond_medians[cond] = round(float(np.median(contam[cm])), 4)
        if len(cond_medians) >= 2:
            vals = list(cond_medians.values())
            lo, hi = max(min(vals), 1e-4), max(vals)
            asymmetry_ratio = round(float(hi / lo), 3)
            asymmetry_flag = bool(asymmetry_ratio > 2.0 and hi >= 0.05)

    adata.uns["ambient_decontx"] = {
        "r_package": pkg_ver,
        "used_background": bool(bg_csr is not None),
        "batch_mode_used": batch_mode_used,
        "p1_asymmetric_clusters": p1_asym_clusters,
        "rounded_counts": bool(p["round_counts"]),
        "max_contamination": max_contam,
        "condition_medians": cond_medians,
        "asymmetry_ratio": None if not np.isfinite(asymmetry_ratio) else asymmetry_ratio,
        "asymmetry_flag_gt2x": asymmetry_flag,
        "sample_summary": summary_df,
    }
    _save_table(summary_df, project, "decontx_summary")

    if p["filter_high_contam"]:
        adata = adata[~adata.obs["decontX_high_contam_flag"].to_numpy()].copy()

    return adata
