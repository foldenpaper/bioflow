"""Untargeted metabolomics: pooled-QC RSD filter, 80 % rule, PQN, log2, sample QC; QC injections dropped."""
from __future__ import annotations

import numpy as np

from bioflow import omics

DEFAULTS = dict(sample_key="sample", condition_key="condition", type_key="sample_type", qc_label="QC",
                max_rsd=0.3, min_valid=0.8, normalize="pqn", log=True)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    adata = adata.copy()
    adata.obs_names = adata.obs[p["sample_key"]].astype(str).values
    X = np.asarray(adata.X, dtype=float).copy()
    X[X <= 0] = np.nan
    before = adata.n_vars
    is_qc = (adata.obs[p["type_key"]].astype(str).values == p["qc_label"]) if p["type_key"] in adata.obs \
        else np.zeros(adata.n_obs, bool)
    rsd_removed = 0
    keep = np.ones(adata.n_vars, bool)
    if is_qc.sum() >= 3:  # features that pooled QC injections cannot measure reproducibly
        q = X[is_qc]
        rsd = np.nanstd(q, axis=0, ddof=1) / np.nanmean(q, axis=0)
        keep &= np.nan_to_num(rsd, nan=np.inf) <= p["max_rsd"]
        rsd_removed = int((~keep).sum())
    groups = adata.obs[p["condition_key"]].astype(str).values
    keep &= omics.valid_filter(X[~is_qc], groups[~is_qc], p["min_valid"])
    if p["normalize"] == "pqn":  # probabilistic quotient: dilution factor = median ratio to a reference
        ref = np.nanmedian(X[is_qc] if is_qc.sum() >= 3 else X[~is_qc], axis=0)
        ratio = X[:, keep] / ref[keep]
        X = X / np.nanmedian(ratio, axis=1, keepdims=True)
    elif p["normalize"] == "total":
        X = X / np.nansum(X[:, keep], axis=1, keepdims=True) * np.nanmedian(np.nansum(X[:, keep], axis=1))
    L = np.log2(X) if p["log"] else X
    adata.X = L
    adata = adata[~is_qc, keep].copy()
    L = np.asarray(adata.X)
    adata.layers["log2"] = L.copy()
    info = omics.sample_qc(adata, L, project, p["condition_key"], p["sample_key"])
    adata.uns["omics_qc"] = {"features_before": int(before), "features_after": int(adata.n_vars),
                             "rsd_removed": rsd_removed, "qc_injections": int(is_qc.sum()),
                             "pct_missing": round(float(100 * np.isnan(L).mean()), 1), **info}
    return adata
