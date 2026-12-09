"""Bulk sample QC: depth, detected genes, correlation to the other samples, PCA; gene filter.

One big card with small cards (card.yaml `parts`), each switchable in plan.yaml (`parts: {rpca_outlier: false}`):
depth and filter always run; pca (DESeq2 plotPCA), correlation (stats::hclust clustered heatmap + low-correlation
flag), rpca_outlier (rrcov::PcaGrid robust PCA within each condition, Chen et al. 2020) and mito (scuttle
perCellQCMetrics subset percentages, reported only). Every number comes from an R package in official.R.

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
                min_depth=1e6, depth_ratio=0.1, nmads=5.0, min_drop=0.03, n_top=500, n_pcs=5,
                rpca_k=2, rpca_crit=0.975, rpca_min_group=4, parts=None)
BIOTYPE_COLS = ("gene_biotype", "gene_type", "biotype")
BIOTYPES = ("protein_coding", "lncRNA", "rRNA", "Mt_rRNA")


def _mad(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    card = methods.get("bulk_qc_filter")
    on = set(methods.parts_enabled(card, p["parts"]))
    for part in methods.parts(card):  # packages a switched-on part needs beyond the card's own
        miss = rcall.missing(part["r_packages"]) if part["id"] in on and part["r_packages"] else []
        if miss:
            raise rcall.RPackageMissing(f"bulk_qc_filter part {part['id']} needs R packages {', '.join(miss)}")
    adata = adata.copy()
    adata.obs_names = adata.obs[p["sample_key"]].astype(str).values
    X = np.asarray(adata.X.toarray() if hasattr(adata.X, "toarray") else adata.X, dtype=float)
    lib = X.sum(axis=1)
    detected = (X > 0).sum(axis=1)
    before = adata.n_vars
    genes = adata.var_names.astype(str)
    subsets = {}
    if "mito" in on:
        subsets["Mito"] = list(genes[genes.str.upper().str.startswith("MT-")])
        col = next((c for c in BIOTYPE_COLS if c in adata.var), None)
        if col:
            bt = adata.var[col].astype(str).to_numpy()
            subsets.update({b: list(genes[bt == b]) for b in BIOTYPES if (bt == b).any()})
    samples = list(adata.obs_names)
    res = rcall.call(methods.get("bulk_qc_filter"),
                     {"counts": rcall.matrix(X.T, adata.var_names, samples, dense=True),
                      "samples": pd.DataFrame({"group": adata.obs[p["condition_key"]].astype(str).values},
                                              index=samples)},
                     {**{k: p[k] for k in ("min_count", "min_total_count", "n_top", "n_pcs", "rpca_k", "rpca_crit",
                                            "rpca_min_group")},
                      "rpca": "rpca_outlier" in on, "subsets": subsets})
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
    low_r = (drop > max(p["nmads"] * _mad(mean_r), p["min_drop"])) if "correlation" in on else np.zeros(len(drop), bool)
    low_depth = (lib < p["min_depth"]) | (lib < p["depth_ratio"] * np.median(lib))
    rp = res["tables"].get("rpca")
    rpca_out = (rp["outlier"].reindex(samples).fillna(False).astype(bool).to_numpy() if rp is not None
                else np.zeros(len(samples), bool))
    frac = res["tables"].get("fractions")
    if frac is not None:
        frac = frac.reindex(samples)
    flags = [", ".join(x for x, f in (("low correlation", a), ("low depth", b), ("robust PCA outlier", c)) if f)
             for a, b, c in zip(low_r, low_depth, rpca_out)]
    adata.obs["lib_size"] = lib
    adata.obs["n_detected"] = detected
    adata.obs["median_r"] = mean_r
    adata.obs["qc_flag"] = flags
    if frac is not None:
        for c in frac.columns:
            adata.obs[c] = frac[c].to_numpy()
    adata.uns["bulk_qc"] = {"genes_before": int(before), "genes_after": int(adata.n_vars), "parts": sorted(on),
                            "versions": res["versions"], "pc_variance": [round(float(v), 4) for v in var[:k]]}
    if project is not None:
        q = pd.DataFrame({"sample": adata.obs_names, "condition": adata.obs[p["condition_key"]].astype(str).values,
                          "lib_size": lib.astype(int), "n_detected": detected, "median_r": mean_r.round(4),
                          "PC1": pcs[:, 0].round(3), "PC2": pcs[:, 1].round(3) if k > 1 else 0.0,
                          "flag": flags})
        if frac is not None:
            q = pd.concat([q.reset_index(drop=True), frac.reset_index(drop=True)], axis=1)
        q.to_csv(table_path(project, "qc_summary"), index=False)
        pc = pd.DataFrame({"sample": adata.obs_names,
                           "condition": adata.obs[p["condition_key"]].astype(str).values,
                           f"PC1 ({100 * var[0]:.0f}%)": pcs[:, 0],
                           f"PC2 ({100 * var[1]:.0f}%)" if k > 1 else "PC2": pcs[:, 1] if k > 1 else 0.0})
        if "batch" in adata.obs:
            pc["batch"] = adata.obs["batch"].astype(str).values
        if "pca" in on:
            save_plot_data(pc, project, "pca")
        if "correlation" in on:
            # samples in stats::hclust order (average linkage on 1 - r), as in a clustered heatmap
            Rall = np.corrcoef(vst)
            names = pd.Index([str(x) for x in res["values"]["hclust_order"]])
            order = [samples.index(n) for n in names]
            save_plot_data(pd.DataFrame(Rall[np.ix_(order, order)], index=names, columns=names).round(4),
                           project, "sample_correlation")
    return adata
