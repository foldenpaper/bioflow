"""Bulk sample QC: depth, detected genes, correlation to the other samples, PCA; gene filter.

The numbers come from the authors' R packages via official.R: edgeR::filterByExpr keeps genes, DESeq2's blind
VST feeds the PCA (as DESeq2::plotPCA, top n_top genes by variance) and the sample correlations.

Samples are flagged, never dropped here: the recipe turns flags into notify decisions.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow import methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(sample_key="sample", condition_key="condition", min_count=10, min_total_count=15,
                min_depth=1e6, depth_ratio=0.1, nmads=5.0, min_drop=0.03, n_top=500, n_pcs=5)


def _mad(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    adata = adata.copy()
    adata.obs_names = adata.obs[p["sample_key"]].astype(str).values
    X = np.asarray(adata.X.toarray() if hasattr(adata.X, "toarray") else adata.X, dtype=float)
    lib = X.sum(axis=1)
    detected = (X > 0).sum(axis=1)
    before = adata.n_vars
    samples = list(adata.obs_names)
    res = rcall.call(methods.get("bulk_qc_filter"),
                     {"counts": rcall.matrix(X.T, adata.var_names, samples, dense=True),
                      "samples": pd.DataFrame({"group": adata.obs[p["condition_key"]].astype(str).values},
                                              index=samples)},
                     {k: p[k] for k in ("min_count", "min_total_count", "n_top", "n_pcs")})
    keep = res["tables"]["keep"]["keep"].reindex(adata.var_names.astype(str)).fillna(False).astype(bool).to_numpy()
    adata = adata[:, keep].copy()
    adata.X = X[:, keep]
    counts = np.asarray(adata.X, dtype=float)
    adata.layers["counts"] = counts.copy()
    cpm = counts / counts.sum(axis=1, keepdims=True) * 1e6
    logcpm = np.log2(cpm + 1)
    adata.layers["log_cpm"] = logcpm
    vst = res["tables"]["vst"].reindex(index=samples, columns=adata.var_names.astype(str)).to_numpy(dtype=float)
    adata.layers["vst"] = vst
    pcs = res["tables"]["pcs"].reindex(samples).to_numpy(dtype=float)
    k = pcs.shape[1]
    var = np.asarray(res["values"]["pc_variance"], dtype=float)
    adata.obsm["X_pca"] = pcs
    # correlation of each sample to the others (Pearson on the DESeq2 VST of all kept genes)
    R = np.corrcoef(vst)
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
                            "versions": res["versions"], "pc_variance": [round(float(v), 4) for v in var[:k]]}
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
        Rf = np.corrcoef(vst)[np.ix_(order, order)]
        names = adata.obs_names[order]
        save_plot_data(pd.DataFrame(Rf, index=names, columns=names).round(4), project, "sample_correlation")
    return adata
