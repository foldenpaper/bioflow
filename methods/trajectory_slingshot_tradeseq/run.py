"""Slingshot simultaneous principal curves and tradeSeq GAM Wald tests (Street 2018; Van den Berge 2020),\ncomputed by the authors' Bioconductor packages slingshot and tradeSeq (official.R)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse
from statsmodels.stats.multitest import multipletests

from bioflow import methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    cluster_key="leiden",
    start_cluster=None,
    end_clusters=None,
    use_rep="X_pca",
    layer=None,
    n_dims=8,
    n_knots=5,
    genes=None,
    max_genes=300,
    max_iter=15,
    fdr_thresh=0.05,
    seed=0,
)


def _extract_embedding(adata, use_rep: str, n_dims: int, seed: int) -> np.ndarray:
    if use_rep in adata.obsm:
        Z = np.asarray(adata.obsm[use_rep], dtype=np.float64)
        return Z[:, : min(int(n_dims), Z.shape[1])]
    from sklearn.decomposition import PCA

    X = adata.X.toarray() if sparse.issparse(adata.X) else np.asarray(adata.X, dtype=np.float64)
    k = max(2, min(int(n_dims), X.shape[0] - 1, X.shape[1]))
    return PCA(n_components=k, random_state=int(seed)).fit_transform(X)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    ckey = p["cluster_key"]
    if ckey not in adata.obs.columns:
        raise ValueError(f"cluster_key {ckey!r} not found in adata.obs")
    if p["start_cluster"] is None:
        raise ValueError("start_cluster is required for trajectory_slingshot_tradeseq (never pick a trajectory root silently)")

    labels = adata.obs[ckey].astype(str).to_numpy()
    Z = _extract_embedding(adata, p["use_rep"], int(p["n_dims"]), int(p["seed"]))
    if str(p["start_cluster"]) not in set(labels):
        raise ValueError(f"start_cluster {p['start_cluster']!r} not found in cluster labels")
    if len(set(labels)) < 2:
        raise ValueError("Slingshot requires at least 2 clusters to reconstruct a lineage")

    # Select candidate genes for tradeSeq GAM fitting
    X = adata.layers[p["layer"]] if (p["layer"] and p["layer"] in adata.layers) else adata.X
    if p["layer"] is not None and p["layer"] not in adata.layers:
        raise ValueError(f"layer {p['layer']!r} not found")
    is_sp = sparse.issparse(X)
    if p["genes"] is not None:
        req = [str(g) for g in p["genes"] if str(g) in adata.var_names]
        if not req:
            raise ValueError("None of the requested genes were found in adata.var_names")
        gene_list = req
    else:
        Xd = X.toarray() if is_sp else np.asarray(X, dtype=np.float64)
        v = np.var(Xd, axis=0)
        top_idx = np.argsort(-v)[: min(int(p["max_genes"]), adata.n_vars)]
        gene_list = [str(adata.var_names[i]) for i in top_idx]

    g_idx = adata.var_names.get_indexer(gene_list)
    Yg = X[:, g_idx].toarray().astype(np.float64) if is_sp else np.asarray(X[:, g_idx], dtype=np.float64)
    vals = Yg[np.isfinite(Yg)]
    is_counts = bool(vals.size and np.all(vals >= 0) and np.allclose(vals, np.round(vals)))
    res = rcall.call(methods.get("trajectory_slingshot_tradeseq"),
                     {"Z": pd.DataFrame(Z, index=adata.obs_names.astype(str)),
                      "labels": labels.tolist(), "Y": rcall.matrix(Yg, adata.obs_names, gene_list)},
                     {"start_cluster": str(p["start_cluster"]),
                      "end_clusters": [str(e) for e in p["end_clusters"]] if p["end_clusters"] else None,
                      "n_knots": int(p["n_knots"]), "is_counts": is_counts, "seed": int(p["seed"])})
    tb = res["tables"]
    cells = adata.obs_names.astype(str)
    pt = tb["pseudotime"].reindex(cells)
    lin_names = [f"Lineage_{m+1}" for m in range(pt.shape[1])]
    t_mat = pt.to_numpy(dtype=float)
    w_mat = tb["weights"].reindex(cells).to_numpy(dtype=float)
    lineages = [list(v) if isinstance(v, list) else [v] for v in res["values"]["lineages"].values()] \
        if isinstance(res["values"]["lineages"], dict) else [list(v) for v in res["values"]["lineages"]]

    def _test_table(df):
        if df is None or df.empty:
            return pd.DataFrame(columns=["gene", "waldStat", "df", "pvalue", "padj", "significant"])
        d = df.rename_axis("gene").reset_index()
        d["pvalue"] = d["pvalue"].fillna(1.0)
        d["padj"] = multipletests(d["pvalue"], method="fdr_bh")[1]
        d["significant"] = d["padj"] < float(p["fdr_thresh"])
        return d.sort_values(["padj", "waldStat"], ascending=[True, False]).reset_index(drop=True)
    assoc_df = _test_table(tb.get("association"))
    pat_df = _test_table(tb.get("pattern"))

    adata.obsm["slingshot_pseudotime"] = pd.DataFrame(t_mat, index=adata.obs_names, columns=lin_names)
    adata.obsm["slingshot_weights"] = pd.DataFrame(w_mat, index=adata.obs_names, columns=lin_names)
    # Weighted mean pseudotime across lineages
    with np.errstate(invalid="ignore"):
        w_valid = np.where(np.isfinite(t_mat), w_mat, 0.0)
        t_fill = np.where(np.isfinite(t_mat), t_mat, 0.0)
        mean_t = np.sum(w_valid * t_fill, axis=1) / np.maximum(np.sum(w_valid, axis=1), 1e-12)
    adata.obs["slingshot_pseudotime_mean"] = mean_t

    adata.uns["slingshot_tradeseq"] = {
        "cluster_key": ckey,
        "start_cluster": str(p["start_cluster"]),
        "lineages": {lin_names[m]: lineages[m] for m in range(len(lineages))},
        "association_test": assoc_df,
        "pattern_test": pat_df,
        "backend": "R " + ", ".join(f"{k} {v}" for k, v in res["versions"].items()),
        "gam_family": res["values"].get("family"),
    }

    if project is not None:
        assoc_df.to_csv(table_path(project, "tradeseq_association"), index=False)
        pat_df.to_csv(table_path(project, "tradeseq_pattern"), index=False)
        save_plot_data(assoc_df, project, "tradeseq_association")

    return adata
