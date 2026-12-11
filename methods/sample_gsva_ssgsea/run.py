"""Sample-level gene set variation and single-sample GSEA (GSVA / ssGSEA).

GSVA (Hanzelmann et al., BMC Bioinformatics 2013) estimates gene-wise Gaussian
kernel CDF ranks across samples followed by a symmetric rank-weighted KS random
walk. ssGSEA (Barbie et al., Nature 2009) scores each sample independently via
alpha-weighted ECDF differences. The scores come from the authors' R package GSVA (official.R).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse

from bioflow import genes as G
from bioflow import methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    method="gsva",           # "gsva" | "ssgsea"
    gene_sets=None,          # {name: genes} or a resource name (hallmark, go_bp, reactome, library:<id>, .gmt)
    organism="human",
    kcdf="Gaussian",         # GSVA kernel: "Gaussian" for log-scale values, "Poisson" for counts
    tau=1.0,                 # GSVA random walk exponent (ssGSEA uses alpha=0.25)
    alpha=0.25,              # ssGSEA rank exponent
    mx_diff=True,
    ssgsea_norm=True,
    min_genes=2,
    max_genes=500,
    allow_sparse=False,
    n_cpus=None,             # workers for GSVA (BiocParallel); default: every core but one on big inputs
    condition_key="condition",
    treated=None,
    reference=None,
    layer=None,
    seed=0,
    parts=None,              # {"limma": false} switches off the limma lmFit / eBayes / topTable comparison
    covariates=None,         # limma part: extra design terms (batch, sex ...)
    limma_trend=False,       # limma part: eBayes(trend = TRUE)
    heatmap_sets=20,         # pathways in the heatmap plot data (most significant by limma)
)


def _dense_matrix(adata, layer: str | None) -> np.ndarray:
    X = adata.layers[layer] if layer is not None else adata.X
    arr = X.toarray() if sparse.issparse(X) else np.asarray(X)
    arr = np.asarray(arr, dtype=float)
    if not np.all(np.isfinite(arr)):
        raise ValueError("expression matrix contains non-finite values")
    return arr


def _resolve_sets(gene_sets, var_names, min_genes: int, max_genes: int, organism="human") -> list[tuple[str, np.ndarray]]:
    if isinstance(gene_sets, str):  # a resource name ("hallmark", "go_bp", "library:<id>", a .gmt path) as gsea_prerank
        from bioflow import enrich
        net = enrich.to_net(gene_sets, organism)
        gene_sets = {str(k): [str(x) for x in v] for k, v in net.groupby("source")["target"]}
    if not isinstance(gene_sets, dict) or not gene_sets:
        raise ValueError("gene_sets must be a non-empty dict mapping set name -> gene list")
    lookup = G.build_data_lookup(var_names)
    vmap = {str(v): i for i, v in enumerate(var_names)}
    resolved = []
    for name, gs in gene_sets.items():
        if not isinstance(gs, (list, tuple, set)):
            continue
        idxs, seen = [], set()
        for g in gs:
            sym = G.resolve_symbol(str(g), lookup)
            if sym is not None and sym in vmap:
                j = vmap[sym]
                if j not in seen:
                    seen.add(j)
                    idxs.append(j)
        if int(min_genes) <= len(idxs) <= int(max_genes):
            resolved.append((str(name), np.asarray(idxs, dtype=int)))
    if not resolved:
        raise ValueError("no gene sets matched [min_genes, max_genes] in adata.var_names")
    return resolved


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    method = str(p["method"]).lower()
    if method not in {"gsva", "ssgsea"}:
        raise ValueError(f"method must be 'gsva' or 'ssgsea', got {method!r}")

    X = _dense_matrix(adata, p["layer"])
    n_obs, n_vars = X.shape
    if n_vars < 4:
        raise ValueError("sample_gsva_ssgsea requires at least 4 genes")
    if method == "gsva" and n_obs < 3:
        raise ValueError("GSVA kernel ECDF requires at least 3 samples; use ssgsea for <3 samples")

    zero_frac = float((X == 0).mean())
    if not p["allow_sparse"] and zero_frac > 0.85 and n_obs > 100:
        raise ValueError(
            f"matrix looks like sparse scRNA-seq (zero_fraction={zero_frac:.2%}, n_obs={n_obs}); "
            "use sc_geneset_scoring (UCell/AUCell) or aggregate to pseudobulk first"
        )

    sets = _resolve_sets(p["gene_sets"], adata.var_names, p["min_genes"], p["max_genes"], p["organism"])
    set_names = [s[0] for s in sets]
    genes = [str(g) for g in adata.var_names]
    parts = methods.parts_enabled(methods.get("sample_gsva_ssgsea"), p.get("parts"))
    ckey = p["condition_key"]
    # limma part (on by default since v0.65.0, the GSVA vignette's test): runs when a contrast is given
    use_limma = "limma" in parts and p["treated"] is not None and p["reference"] is not None
    inp = {"X": rcall.matrix(X, adata.obs_names, genes, dense=True),
           "sets": {name: [genes[j] for j in idx] for name, idx in sets}}
    if use_limma:
        if ckey not in adata.obs.columns:
            raise ValueError(f"condition_key {ckey!r} not in adata.obs (needed for the limma comparison)")
        cols = [ckey] + list(p["covariates"] or [])
        miss = [c for c in cols if c not in adata.obs.columns]
        if miss:
            raise ValueError(f"part limma: columns not in adata.obs: {', '.join(miss)}")
        smp = adata.obs[cols].astype(str).rename(columns={ckey: "condition"})
        smp.index = [str(o) for o in adata.obs_names]
        n = smp["condition"].value_counts()
        if int(n.get(str(p["treated"]), 0)) < 2 or int(n.get(str(p["reference"]), 0)) < 2:
            raise ValueError("part limma needs >= 2 samples in both treated and reference")
        inp["samples"] = smp
    res = rcall.call(methods.get("sample_gsva_ssgsea"), inp,
                     {"limma": use_limma, "treated": str(p["treated"]), "reference": str(p["reference"]),
                      "covariates": list(p["covariates"] or []), "limma_trend": bool(p["limma_trend"]),
                      "method": method, "kcdf": p["kcdf"], "tau": float(p["tau"]), "mx_diff": bool(p["mx_diff"]),
                      "alpha": float(p["alpha"]), "ssgsea_norm": bool(p["ssgsea_norm"]),
                      "n_cpus": methods.default_n_cpus(p["n_cpus"], n_features=X.shape[0] * len(sets))})
    scores_df = res["tables"]["scores"].reindex(index=[str(o) for o in adata.obs_names], columns=set_names)
    scores_df.index = adata.obs_names
    mat = scores_df.to_numpy(dtype=float)
    adata.obsm["X_pathway"] = mat.astype(np.float32)

    de_df = pd.DataFrame()
    if use_limma:  # limma moderated t on the scores (GSVA vignette)
        tt = res["tables"]["limma"].rename_axis("pathway").reset_index()
        de_df = pd.DataFrame({"pathway": tt["pathway"].astype(str), "diff": tt["logFC"].astype(float),
                              "AveExpr": tt["AveExpr"].astype(float), "t_stat": tt["t"].astype(float),
                              "pval": tt["P.Value"].astype(float), "padj": tt["adj.P.Val"].astype(float),
                              "B": tt["B"].astype(float), "test": "limma"})

    adata.uns["sample_gsva_ssgsea"] = {
        "method": method,
        "methods": [method],
        "parts": [x for x in parts if x != "limma" or use_limma],  # parts that ran (limma needs a contrast)
        "test": "limma" if use_limma else None,
        "backend": "R GSVA " + res["versions"].get("GSVA", "?"),
        "scores": scores_df,
        "de": de_df,
    }

    if project is not None:
        scores_out = scores_df.copy()
        scores_out.index.name = "sample_id"
        if ckey in adata.obs.columns:
            scores_out[ckey] = adata.obs[ckey].values
        scores_out.reset_index().to_csv(table_path(project, "sample_pathway_scores"), index=False)
        if not de_df.empty:
            de_df.to_csv(table_path(project, "sample_pathway_de"), index=False)
        save_plot_data(scores_out.reset_index(), project, "sample_pathway_scores")
        if not de_df.empty:  # heatmap of the most changed pathways: row z-score, samples ordered by condition
            save_plot_data(de_df, project, "sample_pathway_de")
            top = de_df.head(int(p["heatmap_sets"]))["pathway"].tolist()
            sc = scores_df[top]
            order = (adata.obs.assign(_s=[str(o) for o in adata.obs_names]).sort_values(ckey, kind="stable")["_s"]
                     if ckey in adata.obs.columns else pd.Series([str(o) for o in adata.obs_names]))
            sc.index = [str(o) for o in adata.obs_names]
            z = ((sc - sc.mean()) / sc.std(ddof=1).replace(0, np.nan)).T[order.tolist()]
            save_plot_data(z.rename_axis("pathway").reset_index(), project, "sample_pathway_heatmap")
            save_plot_data(pd.DataFrame({"sample": [str(o) for o in adata.obs_names],
                                         "condition": adata.obs[ckey].astype(str).values}),
                           project, "sample_pathway_samples")

    return adata
