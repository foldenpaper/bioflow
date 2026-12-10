"""Bulk sample QC: depth, detected genes, PCA, sample-to-sample heatmap, robust PCA outliers; gene filter.

One big card with small cards (card.yaml `parts`), each switchable in plan.yaml (`parts: {rpca_outlier: true}`):
depth and filter always run; pca (DESeq2 plotPCA), correlation (the DESeq2 vignette's sample-to-sample heatmap:
dist on the blind VST, hclust complete), rpca_outlier (rrcov::PcaGrid with the protocol of Chen et al. 2020) and
mito (scuttle perCellQCMetrics subset percentages). Every number comes from an R package in official.R.

Depth, detected genes, median correlation and mito/biotype percentages are reported as numbers only; the only
sample flag is the robust PCA outlier call, when that part is on. Samples are flagged, never dropped here: the
recipe turns flags into notify decisions.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow import methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(sample_key="sample", condition_key="condition", min_count=10, min_total_count=15,
                n_top=500, n_pcs=5, rpca_k=2, rpca_crit=0.975, rpca_min_reads=10, rpca_transform="rlog",
                rpca_min_samples=6, tsne_perplexity=30, umap_neighbors=15, umap_min_dist=0.1, seed=0,
                n_cpus=None, parts=None)
CHROM_COLS = ("chromosome", "chrom", "chr", "seqnames", "seqname")
MITO_CHROMS = {"MT", "M", "CHRM", "CHRMT"}
BIOTYPE_COLS = ("gene_biotype", "gene_type", "biotype")
BIOTYPES = ("protein_coding", "lncRNA", "rRNA", "Mt_rRNA")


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
        mt = genes.str.upper().str.startswith("MT-")
        ccol = next((c for c in CHROM_COLS if c in adata.var), None)
        if ccol:  # Ensembl ids carry no MT- prefix: use the chromosome annotation (OSCA: seqnames == "MT")
            mt = mt | adata.var[ccol].astype(str).str.upper().isin(MITO_CHROMS).to_numpy()
        subsets["Mito"] = list(genes[mt])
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
                                            "rpca_min_reads", "rpca_transform", "rpca_min_samples")},
                      "tsne_perplexity": p["tsne_perplexity"], "umap_neighbors": p["umap_neighbors"],
                      "umap_min_dist": p["umap_min_dist"], "seed": p["seed"],
                      "n_cpus": methods.default_n_cpus(p["n_cpus"], n_features=10_000),
                      "rpca": "rpca_outlier" in on, "embed": "embedding" in on, "subsets": subsets})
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
    # median correlation of each sample to the others (Pearson on the DESeq2 VST of all kept genes): a number only
    R = np.corrcoef(vst)
    np.fill_diagonal(R, np.nan)
    mean_r = np.nanmedian(R, axis=1)
    rp = res["tables"].get("rpca")
    rpca_out = (rp["outlier"].reindex(samples).astype("boolean").fillna(False).to_numpy(dtype=bool)
                if rp is not None else np.zeros(len(samples), bool))
    order = [samples.index(str(x)) for x in res["values"]["hclust_order"]]
    frac = res["tables"].get("fractions")
    if frac is not None:
        frac = frac.reindex(samples)
    hub = (rp["hubert"].reindex(samples).astype("boolean").fillna(False).to_numpy(dtype=bool)
           if rp is not None and "hubert" in rp else np.zeros(len(samples), bool))
    # PcaGrid decides the flag; PcaHubert is reported beside it as a second opinion (Chen et al. 2020 ran both)
    flags = [("robust PCA outlier (PcaGrid and PcaHubert)" if h else "robust PCA outlier (PcaGrid only)") if f else ""
             for f, h in zip(rpca_out, hub)]
    adata.obs["lib_size"] = lib
    adata.obs["n_detected"] = detected
    adata.obs["median_r"] = mean_r
    adata.obs["qc_flag"] = flags
    adata.obs["heatmap_order"] = np.argsort(order)  # position in the sample-to-sample heatmap
    if rp is not None:
        adata.obs["rpca_outlier"] = rpca_out
        adata.obs["rpca_hubert"] = hub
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
        # per-sample numbers and the VST distribution, for the QC figure (reported, never flagged)
        cond = adata.obs[p["condition_key"]].astype(str).values
        qs = pd.DataFrame({"sample": adata.obs_names, "condition": cond, "lib_size": lib,
                           "n_detected": detected, "median_r": mean_r})
        if "batch" in adata.obs:
            qs["batch"] = adata.obs["batch"].astype(str).values
        if frac is not None:
            for c in frac.columns:
                qs[c] = frac[c].to_numpy()
        save_plot_data(qs, project, "qc_samples")
        qv = np.percentile(vst, [5, 25, 50, 75, 95], axis=1).T
        save_plot_data(pd.DataFrame({"sample": adata.obs_names, "condition": cond,
                                     **{k: qv[:, i] for i, k in enumerate(("q05", "q25", "q50", "q75", "q95"))}}),
                       project, "vst_distribution")
        dn = res["tables"]["density"].copy()
        dn["condition"] = dn["sample"].astype(str).map(dict(zip(samples, cond)))
        save_plot_data(dn, project, "vst_density")
        if frac is not None:
            bt = [c for c in frac.columns if c != "mito_percent"]
            if bt:
                long = frac[bt].clip(lower=0).copy()
                long["other_percent"] = (100 - long.sum(axis=1)).clip(lower=0)
                long = long.reset_index(names="sample").melt("sample", var_name="biotype", value_name="fraction")
                pretty = {"protein_coding": "Protein coding", "lncrna": "lncRNA", "rrna": "rRNA",
                          "mt_rrna": "Mt rRNA", "other": "Other"}
                long["biotype"] = long["biotype"].str.removesuffix("_percent").map(lambda b: pretty.get(b, b))
                long["fraction"] = long["fraction"] / 100
                long["condition"] = long["sample"].map(dict(zip(samples, cond)))
                save_plot_data(long, project, "biotypes")
        emb = res["tables"].get("embedding")
        if emb is not None:
            e = emb.reindex(samples).reset_index(drop=True)
            e.insert(0, "sample", samples)
            e["condition"] = cond
            if "batch" in adata.obs:
                e["batch"] = adata.obs["batch"].astype(str).values
            save_plot_data(e, project, "sample_embedding")
        if rp is not None and "sd" in rp and rp["sd"].notna().any():
            om = rp.reindex(samples)[["sd", "od", "cutoff_sd", "cutoff_od"]].copy()
            om.insert(0, "sample", samples)
            om["condition"] = cond
            om["outlier"] = rpca_out
            om["hubert"] = hub
            save_plot_data(om.reset_index(drop=True), project, "rpca_outlier_map")
        if "correlation" in on:
            # samples in the order of the DESeq2 vignette heatmap (dist on the blind VST, hclust complete)
            names = pd.Index([samples[i] for i in order])
            Rall = np.corrcoef(vst)
            save_plot_data(pd.DataFrame(Rall[np.ix_(order, order)], index=names, columns=names).round(4),
                           project, "sample_correlation")
            D = res["tables"]["dist"].reindex(index=names, columns=names)
            save_plot_data(D.round(4), project, "sample_distance")
            hc = res["tables"]["hclust"]
            save_plot_data(pd.DataFrame({"m1": hc["m1"].astype(int), "m2": hc["m2"].astype(int),
                                         "height": hc["height"].astype(float)}), project, "sample_tree")
            lab = res["tables"]["hclust_labels"]["label"].astype(str)
            save_plot_data(pd.DataFrame({"sample": lab, "condition": [dict(zip(samples, cond))[x] for x in lab]}),
                           project, "sample_tree_labels")
    return adata
