"""Bulk sample QC: depth, detected genes, correlation to the other samples, PCA; edgeR-style gene filter.

Samples are flagged, never dropped here: the recipe turns flags into notify decisions.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(sample_key="sample", condition_key="condition", min_count=10, min_total_count=15,
                min_depth=1e6, depth_ratio=0.1, nmads=5.0, min_drop=0.03, n_top=500, n_pcs=5)


def _mad(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def run(adata, project=None, **params):
    import decoupler as dc

    p = {**DEFAULTS, **params}
    adata = adata.copy()
    adata.obs_names = adata.obs[p["sample_key"]].astype(str).values
    X = np.asarray(adata.X.toarray() if hasattr(adata.X, "toarray") else adata.X, dtype=float)
    lib = X.sum(axis=1)
    detected = (X > 0).sum(axis=1)
    before = adata.n_vars
    adata.X = X
    dc.pp.filter_by_expr(adata, group=p["condition_key"], min_count=p["min_count"],
                         min_total_count=p["min_total_count"])
    counts = np.asarray(adata.X, dtype=float)
    adata.layers["counts"] = counts.copy()
    cpm = counts / counts.sum(axis=1, keepdims=True) * 1e6
    logcpm = np.log2(cpm + 1)
    adata.layers["log_cpm"] = logcpm
    # PCA on the most variable genes (DESeq2 plotPCA uses ntop = 500)
    top = np.argsort(logcpm.var(axis=0))[::-1][: min(p["n_top"], adata.n_vars)]
    Z = logcpm[:, top] - logcpm[:, top].mean(axis=0)
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    k = min(p["n_pcs"], len(S))
    pcs = U[:, :k] * S[:k]
    var = S ** 2 / (S ** 2).sum()
    adata.obsm["X_pca"] = pcs
    # correlation of each sample to the others (Pearson on log CPM of all kept genes)
    R = np.corrcoef(logcpm)
    np.fill_diagonal(R, np.nan)
    mean_r = np.nanmedian(R, axis=1)
    drop = np.median(mean_r) - mean_r
    low_r = drop > max(p["nmads"] * _mad(mean_r), p["min_drop"])
    low_depth = (lib < p["min_depth"]) | (lib < p["depth_ratio"] * np.median(lib))
    flags = [", ".join(x for x, f in (("low correlation", a), ("low depth", b)) if f)
             for a, b in zip(low_r, low_depth)]
    adata.obs["lib_size"] = lib
    adata.obs["n_detected"] = detected
    adata.obs["median_r"] = mean_r
    adata.obs["qc_flag"] = flags
    adata.uns["bulk_qc"] = {"genes_before": int(before), "genes_after": int(adata.n_vars),
                            "pc_variance": [round(float(v), 4) for v in var[:k]]}
    if project is not None:
        q = pd.DataFrame({"sample": adata.obs_names, "condition": adata.obs[p["condition_key"]].astype(str).values,
                          "lib_size": lib.astype(int), "n_detected": detected, "median_r": mean_r.round(4),
                          "PC1": pcs[:, 0].round(3), "PC2": pcs[:, 1].round(3) if k > 1 else 0.0,
                          "flag": flags})
        q.to_csv(table_path(project, "qc_summary"), index=False)
        pc = pd.DataFrame({"sample": adata.obs_names,
                           "condition": adata.obs[p["condition_key"]].astype(str).values,
                           f"PC1 ({100 * var[0]:.0f}%)": pcs[:, 0],
                           f"PC2 ({100 * var[1]:.0f}%)" if k > 1 else "PC2": pcs[:, 1] if k > 1 else 0.0})
        if "batch" in adata.obs:
            pc["batch"] = adata.obs["batch"].astype(str).values
        save_plot_data(pc, project, "pca")
        order = np.argsort(adata.obs[p["condition_key"]].astype(str).values, kind="stable")
        Rf = np.corrcoef(logcpm)[np.ix_(order, order)]
        names = adata.obs_names[order]
        save_plot_data(pd.DataFrame(Rf, index=names, columns=names).round(4), project, "sample_correlation")
    return adata
