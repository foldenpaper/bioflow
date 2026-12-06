"""Raw unfiltered droplet cell calling via R DropletUtils::emptyDrops (Lun et al., Genome Biology 2019).

Exposes BioFlow's standard card interface: run(adata, project=None, **params) -> AnnData.
Computes barcodeRanks knee/inflection, runs Dirichlet-multinomial emptyDrops per sample with
safe knee retention (`retain='auto'`), refuses already-filtered matrices lacking empty droplets,
and records the empirical ambient profile for downstream decontamination (`ambient_decontx`).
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
    lower=100,
    fdr_threshold=0.001,
    niters=10000,
    retain="auto",
    min_retain_umi=500,
    min_knee_to_lower_ratio=5.0,
    min_bg_barcodes=50,
    test_ambient=False,
    ignore=None,
    filter_cells=True,
    save_ambient_profile=True,
    sample_key="sample",
    seed=0,
    num_threads=4,
)

_R_EMPTYDROPS_SCRIPT = r"""
suppressPackageStartupMessages({
  library(Matrix)
  library(DropletUtils)
  library(BiocParallel)
})

args <- commandArgs(trailingOnly = TRUE)
in_dir <- args[1]
out_dir <- args[2]
lower_val <- as.numeric(args[3])
niters_val <- as.integer(args[4])
retain_arg <- args[5]
min_retain_umi <- as.numeric(args[6])
min_knee_ratio <- as.numeric(args[7])
test_amb <- tolower(args[8]) == "true"
ignore_arg <- args[9]
seed_val <- as.integer(args[10])
n_cores <- as.integer(args[11])

m <- readMM(file.path(in_dir, "counts.mtx"))
m <- as(m, "CsparseMatrix")
tot <- Matrix::colSums(m)

knee <- NA_real_
inflection <- NA_real_
if (sum(tot > lower_val) >= 5L) {
  br <- tryCatch(DropletUtils::barcodeRanks(m, lower = lower_val), error = function(e) NULL)
  if (!is.null(br)) {
    knee <- as.numeric(S4Vectors::metadata(br)$knee)
    inflection <- as.numeric(S4Vectors::metadata(br)$inflection)
  }
}

retain_used <- Inf
retain_mode <- retain_arg
if (retain_arg == "auto") {
  min_knee_needed <- max(min_retain_umi, min_knee_ratio * lower_val)
  if (is.finite(knee) && knee >= min_knee_needed) {
    retain_used <- knee
  } else {
    retain_used <- Inf
  }
} else if (retain_arg == "NULL") {
  retain_used <- NULL
} else if (tolower(retain_arg) == "inf") {
  retain_used <- Inf
} else {
  retain_used <- as.numeric(retain_arg)
}

ignore_val <- if (ignore_arg == "NULL") NULL else as.numeric(ignore_arg)
bp <- if (n_cores > 1L) MulticoreParam(workers = n_cores) else SerialParam()

set.seed(seed_val)
ed <- DropletUtils::emptyDrops(
  m,
  lower = lower_val,
  niters = niters_val,
  test.ambient = test_amb,
  ignore = ignore_val,
  retain = retain_used,
  BPPARAM = bp
)

# Capture exact retain actually recorded by emptyDrops
ret_meta <- S4Vectors::metadata(ed)$retain
ret_out <- if (is.null(ret_meta) || !is.finite(ret_meta)) -1 else as.numeric(ret_meta)

res_df <- data.frame(
  total = as.numeric(ed$Total),
  logprob = as.numeric(ed$LogProb),
  pvalue = as.numeric(ed$PValue),
  fdr = as.numeric(ed$FDR),
  limited = as.logical(ed$Limited),
  stringsAsFactors = FALSE
)
write.table(res_df, file.path(out_dir, "emptydrops.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)

meta_df <- data.frame(
  knee = ifelse(is.finite(knee), knee, -1),
  inflection = ifelse(is.finite(inflection), inflection, -1),
  retain_used = ret_out,
  lower = lower_val,
  niters = niters_val,
  stringsAsFactors = FALSE
)
write.table(meta_df, file.path(out_dir, "meta.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
ver_txt <- paste0("DropletUtils ", as.character(packageVersion("DropletUtils")),
                  " (R ", R.version$major, ".", R.version$minor, ")")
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


def _validate_integer_counts(X) -> sparse.csr_matrix:
    X_csr = X.tocsr().copy() if sparse.issparse(X) else sparse.csr_matrix(np.asarray(X, dtype=np.float64))
    if X_csr.nnz == 0:
        raise ValueError("cell_calling_emptydrops: count matrix contains all zeros.")
    if np.any(X_csr.data < 0):
        raise ValueError("cell_calling_emptydrops requires non-negative raw integer counts.")
    sample = X_csr.data[: min(X_csr.nnz, 200000)]
    frac_nonint = float(np.mean(np.abs(sample - np.rint(sample)) > 1e-4))
    if frac_nonint > 1e-3:
        raise ValueError(
            f"cell_calling_emptydrops requires raw integer counts, "
            f"but {100.0 * frac_nonint:.1f}% of sampled non-zero entries are non-integer."
        )
    X_csr.data = np.rint(X_csr.data).astype(np.float64)
    X_csr.eliminate_zeros()
    return X_csr


def run(adata, project=None, **params):
    """Run R DropletUtils::emptyDrops per sample on unfiltered raw barcode counts."""
    p = {**DEFAULTS, **params}
    rscript = shutil.which("Rscript")
    if rscript is None:
        raise RuntimeError("cell_calling_emptydrops requires Rscript on PATH with Bioconductor 'DropletUtils'.")

    X_csr = _validate_integer_counts(adata.X)
    adata = adata.copy()

    lower = float(p["lower"])
    fdr_thresh = float(p["fdr_threshold"])
    niters = int(p["niters"])
    retain = p["retain"]
    retain_arg = "NULL" if retain is None else ("Inf" if retain == float("inf") else str(retain))
    min_retain_umi = float(p["min_retain_umi"])
    min_knee_ratio = float(p["min_knee_to_lower_ratio"])
    min_bg = int(p["min_bg_barcodes"])
    test_amb = "true" if p["test_ambient"] else "false"
    ignore_arg = "NULL" if p["ignore"] is None else str(float(p["ignore"]))
    sample_key = p["sample_key"]
    seed = int(p["seed"])
    num_threads = max(1, int(p["num_threads"]))

    if sample_key is not None and sample_key in adata.obs.columns:
        samples = adata.obs[sample_key].astype(str).unique().tolist()
    else:
        samples = [None]

    n_obs = adata.n_obs
    totals_all = np.asarray(X_csr.sum(axis=1)).ravel().astype(np.float64)
    logprob_all = np.full(n_obs, np.nan, dtype=np.float64)
    pval_all = np.full(n_obs, np.nan, dtype=np.float64)
    fdr_all = np.full(n_obs, np.nan, dtype=np.float64)
    limited_all = np.zeros(n_obs, dtype=bool)
    is_cell_all = np.zeros(n_obs, dtype=bool)

    summary_rows = []
    ambient_profiles = {}
    pkg_ver = ""

    for smp in samples:
        if smp is None:
            idx = np.arange(n_obs)
            smp_label = "all"
        else:
            idx = np.flatnonzero((adata.obs[sample_key].astype(str) == smp).to_numpy())
            smp_label = str(smp)

        sub_tot = totals_all[idx]
        n_bg = int(np.sum((sub_tot > 0) & (sub_tot <= lower)))
        if n_bg < min_bg:
            raise ValueError(
                f"cell_calling_emptydrops refused sample {smp_label!r}: only {n_bg} barcodes have "
                f"0 < UMI <= {lower:g} (min_bg_barcodes={min_bg}). "
                "Input looks like an already-filtered matrix lacking empty droplets."
            )

        # Exclude strictly 0-UMI barcodes when writing MatrixMarket (mathematically identical for emptyDrops)
        nz_local = np.flatnonzero(sub_tot > 0)
        nz_global = idx[nz_local]
        sub_X = X_csr[nz_global]

        # Record empirical ambient profile from empty droplets (0 < UMI <= lower)
        if p["save_ambient_profile"]:
            bg_mask_local = (sub_tot > 0) & (sub_tot <= lower)
            bg_sum = np.asarray(X_csr[idx[bg_mask_local]].sum(axis=0)).ravel().astype(np.float64)
            ambient_profiles[smp_label] = bg_sum / max(bg_sum.sum(), 1.0)

        # If no barcodes exceed `lower` at all (degenerate empty library), skip R and call 0 cells
        if int(np.sum(sub_tot > lower)) == 0:
            summary_rows.append({
                "sample": smp_label,
                "n_barcodes_total": int(len(idx)),
                "n_barcodes_nonzero": int(len(nz_global)),
                "n_bg_le_lower": n_bg,
                "knee": np.nan,
                "inflection": np.nan,
                "retain_used": np.nan,
                "n_called_cells": 0,
                "n_called_below_knee": 0,
                "n_limited_nonsig": 0,
            })
            continue

        with tempfile.TemporaryDirectory(prefix="bioflow_ed_") as td:
            td_p = Path(td)
            in_d, out_d = td_p / "in", td_p / "out"
            in_d.mkdir()
            out_d.mkdir()
            sp_io.mmwrite(str(in_d / "counts.mtx"), sub_X.T.tocsc().astype(np.int64))
            r_f = td_p / "run_ed.R"
            r_f.write_text(_R_EMPTYDROPS_SCRIPT, encoding="utf-8")
            proc = subprocess.run(
                [rscript, "--vanilla", str(r_f), str(in_d), str(out_d),
                 str(lower), str(niters), retain_arg, str(min_retain_umi),
                 str(min_knee_ratio), test_amb, ignore_arg, str(seed), str(num_threads)],
                capture_output=True,
                text=True,
            )
            if proc.returncode != 0:
                raise RuntimeError(
                    f"cell_calling_emptydrops failed on {smp_label} (rc={proc.returncode}):\n"
                    f"STDOUT:\n{proc.stdout[-800:]}\nSTDERR:\n{proc.stderr[-1500:]}"
                )
            res = pd.read_csv(out_d / "emptydrops.tsv", sep="\t")
            meta = pd.read_csv(out_d / "meta.tsv", sep="\t").iloc[0]
            pkg_ver = (out_d / "pkg_version.txt").read_text(encoding="utf-8").strip()

        lp = res["logprob"].to_numpy(dtype=np.float64)
        pv = res["pvalue"].to_numpy(dtype=np.float64)
        fdr = res["fdr"].to_numpy(dtype=np.float64)
        lim = res["limited"].fillna(False).to_numpy(dtype=bool)
        called = np.isfinite(fdr) & (fdr <= fdr_thresh)

        logprob_all[nz_global] = lp
        pval_all[nz_global] = pv
        fdr_all[nz_global] = fdr
        limited_all[nz_global] = lim
        is_cell_all[nz_global] = called

        knee_val = np.nan if float(meta["knee"]) < 0 else float(meta["knee"])
        infl_val = np.nan if float(meta["inflection"]) < 0 else float(meta["inflection"])
        ret_val = np.nan if float(meta["retain_used"]) < 0 else float(meta["retain_used"])
        n_below_knee = int(np.sum(called & (sub_tot[nz_local] < knee_val))) if np.isfinite(knee_val) else int(np.sum(called))
        n_lim_nonsig = int(np.sum(lim & (~called)))

        summary_rows.append({
            "sample": smp_label,
            "n_barcodes_total": int(len(idx)),
            "n_barcodes_nonzero": int(len(nz_global)),
            "n_bg_le_lower": n_bg,
            "knee": round(knee_val, 1) if np.isfinite(knee_val) else np.nan,
            "inflection": round(infl_val, 1) if np.isfinite(infl_val) else np.nan,
            "retain_used": round(ret_val, 1) if np.isfinite(ret_val) else np.nan,
            "n_called_cells": int(np.sum(called)),
            "n_called_below_knee": n_below_knee,
            "n_limited_nonsig": n_lim_nonsig,
        })

    adata.obs["emptydrops_total"] = totals_all.astype(np.int64)
    adata.obs["emptydrops_logprob"] = logprob_all
    adata.obs["emptydrops_pvalue"] = pval_all
    adata.obs["emptydrops_fdr"] = fdr_all
    adata.obs["emptydrops_limited"] = limited_all
    adata.obs["emptydrops_is_cell"] = is_cell_all

    summary_df = pd.DataFrame(summary_rows)
    adata.uns["cell_calling_emptydrops"] = {
        "r_package": pkg_ver,
        "lower": lower,
        "fdr_threshold": fdr_thresh,
        "niters": niters,
        "retain_param": retain_arg,
        "sample_summary": summary_df,
        "ambient_profiles": ambient_profiles,
    }
    _save_table(summary_df, project, "emptydrops_summary")

    if p["filter_cells"]:
        adata = adata[is_cell_all].copy()

    return adata
