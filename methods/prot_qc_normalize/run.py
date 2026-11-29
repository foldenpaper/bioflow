"""Label-free protein intensities: log2, valid-value filter, median centering, sample QC."""
from __future__ import annotations

import numpy as np

from bioflow import omics

DEFAULTS = dict(sample_key="sample", condition_key="condition", min_valid=0.7, log="auto",
                normalize="median")


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    adata = adata.copy()
    adata.obs_names = adata.obs[p["sample_key"]].astype(str).values
    X = np.asarray(adata.X, dtype=float).copy()
    X[X <= 0] = np.nan  # MaxQuant / DIA-NN write 0 for not quantified
    logged = p["log"] is True or (p["log"] == "auto" and np.nanmax(X) > 100)
    L = np.log2(X) if logged else X
    before = adata.n_vars
    keep = omics.valid_filter(L, adata.obs[p["condition_key"]].astype(str).values, p["min_valid"])
    adata = adata[:, keep].copy()
    L = L[:, keep]
    if p["normalize"] == "median":  # equal median per sample (loading differences)
        med = np.nanmedian(L, axis=1, keepdims=True)
        L = L - med + np.nanmedian(med)
    adata.X = L
    adata.layers["log2"] = L.copy()
    info = omics.sample_qc(adata, L, project, p["condition_key"], p["sample_key"])
    adata.uns["omics_qc"] = {"features_before": int(before), "features_after": int(adata.n_vars),
                             "pct_missing": round(float(100 * np.isnan(L).mean()), 1),
                             "log_transformed": bool(logged), **info}
    return adata
