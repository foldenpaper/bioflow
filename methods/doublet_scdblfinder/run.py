"""Per-sample doublet detection via R scDblFinder::scDblFinder (Germain et al., F1000Research 2022).

Exposes BioFlow's standard card interface: run(adata, project=None, **params) -> AnnData.
Populates both BioFlow-standard columns (`doublet_score`, `predicted_doublet`) and
scDblFinder provenance columns (`scDblFinder_score`, `scDblFinder_class`).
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
    cluster_key=None,
    dbr=None,
    dbr_per_1k=0.008,
    dbr_sd=None,
    remove=True,
    layer=None,
    min_cluster_size=10,
    seed=0,
)

_R_SCDBLFINDER_SCRIPT = r"""
suppressPackageStartupMessages({
  library(Matrix)
  library(SingleCellExperiment)
  library(scDblFinder)
  library(BiocParallel)
})

args <- commandArgs(trailingOnly = TRUE)
in_dir <- args[1]
out_dir <- args[2]
seed_val <- as.integer(args[3])
dbr_arg <- args[4]
dbr_per_1k <- as.numeric(args[5])
dbr_sd_arg <- args[6]
min_cl_size <- as.integer(args[7])

x <- readMM(file.path(in_dir, "counts.mtx"))
x <- as(x, "CsparseMatrix")
rownames(x) <- paste0("G", seq_len(nrow(x)))
colnames(x) <- paste0("C", seq_len(ncol(x)))

z <- NULL
z_file <- file.path(in_dir, "clusters.txt")
if (file.exists(z_file)) {
  z_raw <- readLines(z_file, warn = FALSE)
  if (length(z_raw) == ncol(x)) {
    tab <- table(z_raw)
    small <- names(tab)[tab < min_cl_size]
    if (length(small) > 0L && (length(tab) - length(small)) >= 2L) {
      largest <- names(tab)[which.max(tab)]
      z_raw[z_raw %in% small] <- largest
    }
    if (length(unique(z_raw)) >= 2L) {
      z <- as.character(z_raw)
    }
  }
}

dbr_val <- if (dbr_arg == "NULL") NULL else as.numeric(dbr_arg)
dbr_sd_val <- if (dbr_sd_arg == "NULL") NULL else as.numeric(dbr_sd_arg)

sce <- SingleCellExperiment(assays = list(counts = x))
set.seed(seed_val)
sce <- scDblFinder::scDblFinder(
  sce,
  clusters = z,
  dbr = dbr_val,
  dbr.per1k = dbr_per_1k,
  dbr.sd = dbr_sd_val,
  verbose = FALSE,
  BPPARAM = SerialParam()
)

df <- data.frame(
  scDblFinder_score = as.numeric(sce$scDblFinder.score),
  scDblFinder_class = as.character(sce$scDblFinder.class),
  stringsAsFactors = FALSE
)
write.table(df, file.path(out_dir, "scdblfinder.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
eff_dbr <- if (!is.null(dbr_val)) dbr_val else (dbr_per_1k * ncol(x) / 1000.0)
thr_val <- tryCatch(as.numeric(S4Vectors::metadata(sce)$scDblFinder.threshold)[1], error = function(e) NA_real_)
if (length(thr_val) == 0L || !is.finite(thr_val)) thr_val <- NA_real_
meta_df <- data.frame(dbr_used = eff_dbr, score_threshold = thr_val, stringsAsFactors = FALSE)
write.table(meta_df, file.path(out_dir, "meta.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
ver_txt <- paste0("scDblFinder ", as.character(packageVersion("scDblFinder")),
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
        raise ValueError("doublet_scdblfinder: count matrix contains all zeros.")
    if np.any(X_csr.data < 0):
        raise ValueError("doublet_scdblfinder requires non-negative raw integer counts.")
    sample = X_csr.data[: min(X_csr.nnz, 200000)]
    frac_nonint = float(np.mean(np.abs(sample - np.rint(sample)) > 1e-4))
    if frac_nonint > 1e-3:
        raise ValueError(
            f"doublet_scdblfinder requires raw integer counts, "
            f"but {100.0 * frac_nonint:.1f}% of sampled non-zero entries are non-integer."
        )
    X_csr.data = np.rint(X_csr.data).astype(np.float64)
    X_csr.eliminate_zeros()
    return X_csr


def run(adata, project=None, **params):
    """Run R scDblFinder::scDblFinder per sample on raw integer counts."""
    p = {**DEFAULTS, **params}
    rscript = shutil.which("Rscript")
    if rscript is None:
        raise RuntimeError("doublet_scdblfinder requires Rscript on PATH with Bioconductor 'scDblFinder'.")

    if p["layer"] is not None:
        if p["layer"] not in adata.layers:
            raise ValueError(f"doublet_scdblfinder: layer {p['layer']!r} not found.")
        X_src = adata.layers[p["layer"]]
    else:
        X_src = adata.X

    X_csr = _validate_integer_counts(X_src)
    adata = adata.copy()

    sample_key = p["sample_key"]
    cluster_key = p["cluster_key"]
    seed = int(p["seed"])
    dbr_arg = "NULL" if p["dbr"] is None else str(float(p["dbr"]))
    dbr_per_1k = float(p["dbr_per_1k"])
    dbr_sd_arg = "NULL" if p["dbr_sd"] is None else str(float(p["dbr_sd"]))
    min_cl = int(p["min_cluster_size"])

    if sample_key is not None and sample_key in adata.obs.columns:
        samples = adata.obs[sample_key].astype(str).unique().tolist()
    else:
        samples = [None]

    scores = np.zeros(adata.n_obs, dtype=np.float64)
    classes = np.full(adata.n_obs, "singlet", dtype=object)
    summary_rows = []
    pkg_ver = ""

    for smp in samples:
        if smp is None:
            idx = np.arange(adata.n_obs)
            smp_label = "all"
        else:
            idx = np.flatnonzero((adata.obs[sample_key].astype(str) == smp).to_numpy())
            smp_label = str(smp)

        if len(idx) < 30:
            summary_rows.append({
                "sample": smp_label,
                "n_cells": int(len(idx)),
                "n_doublets": 0,
                "doublet_rate": 0.0,
                "median_score": 0.0,
                "note": "skipped (<30 cells)",
            })
            continue

        sub_X = X_csr[idx]
        g_keep = np.asarray(sub_X.sum(axis=0)).ravel() > 0
        sub_X = sub_X[:, g_keep]

        with tempfile.TemporaryDirectory(prefix="bioflow_scdbl_") as td:
            td_p = Path(td)
            in_d, out_d = td_p / "in", td_p / "out"
            in_d.mkdir()
            out_d.mkdir()
            sp_io.mmwrite(str(in_d / "counts.mtx"), sub_X.T.tocsc().astype(np.int64))
            if cluster_key is not None and cluster_key in adata.obs.columns:
                z = adata.obs[cluster_key].astype(str).to_numpy()[idx].tolist()
                (in_d / "clusters.txt").write_text("\n".join(z) + "\n", encoding="utf-8")

            r_f = td_p / "run_scdbl.R"
            r_f.write_text(_R_SCDBLFINDER_SCRIPT, encoding="utf-8")
            proc = subprocess.run(
                [rscript, "--vanilla", str(r_f), str(in_d), str(out_d),
                 str(seed), dbr_arg, str(dbr_per_1k), dbr_sd_arg, str(min_cl)],
                capture_output=True,
                text=True,
            )
            if proc.returncode != 0:
                raise RuntimeError(
                    f"doublet_scdblfinder failed on {smp_label} (rc={proc.returncode}):\n"
                    f"STDOUT:\n{proc.stdout[-800:]}\nSTDERR:\n{proc.stderr[-1500:]}"
                )
            res = pd.read_csv(out_d / "scdblfinder.tsv", sep="\t")
            meta_r = pd.read_csv(out_d / "meta.tsv", sep="\t").iloc[0]
            pkg_ver = (out_d / "pkg_version.txt").read_text(encoding="utf-8").strip()

        s_vec = res["scDblFinder_score"].to_numpy(dtype=np.float64)
        c_vec = res["scDblFinder_class"].astype(str).to_numpy(dtype=object)
        scores[idx] = s_vec
        classes[idx] = c_vec
        n_dbl = int(np.sum(c_vec == "doublet"))
        dbr_used = float(meta_r["dbr_used"])
        thr_used = float(meta_r["score_threshold"]) if pd.notna(meta_r["score_threshold"]) else np.nan
        summary_rows.append({
            "sample": smp_label,
            "n_cells": int(len(idx)),
            "dbr_used": round(dbr_used, 5),
            "score_threshold": round(thr_used, 5) if np.isfinite(thr_used) else np.nan,
            "n_doublets": n_dbl,
            "doublet_rate": round(float(n_dbl / len(idx)), 5),
            "median_score": round(float(np.median(s_vec)), 5),
            "note": "",
        })

    is_dbl = classes == "doublet"
    adata.obs["scDblFinder_score"] = np.round(scores, 6)
    adata.obs["scDblFinder_class"] = pd.Categorical(classes, categories=["singlet", "doublet"])
    adata.obs["doublet_score"] = np.round(scores, 6)
    adata.obs["predicted_doublet"] = is_dbl.astype(bool)

    summary_df = pd.DataFrame(summary_rows)
    adata.uns["doublet_scdblfinder"] = {
        "r_package": pkg_ver,
        "dbr": p["dbr"],
        "dbr_per_1k": dbr_per_1k,
        "dbr_sd": p["dbr_sd"],
        "remove": bool(p["remove"]),
        "sample_summary": summary_df,
    }
    _save_table(summary_df, project, "doublet_summary")

    if p["remove"]:
        adata = adata[~is_dbl].copy()

    return adata
