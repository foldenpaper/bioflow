"""Sample-level gene set variation and single-sample GSEA (GSVA / ssGSEA).

GSVA (Hanzelmann et al., BMC Bioinformatics 2013) estimates gene-wise Gaussian
kernel CDF ranks across samples followed by a symmetric rank-weighted KS random
walk. ssGSEA (Barbie et al., Nature 2009) scores each sample independently via
alpha-weighted ECDF differences.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse, stats
from statsmodels.stats.multitest import multipletests

from bioflow import genes as G
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    method="gsva",           # "gsva" | "ssgsea"
    gene_sets=None,
    tau=1.0,                 # GSVA random walk exponent (ssGSEA uses alpha=0.25)
    alpha=0.25,              # ssGSEA rank exponent
    mx_diff=True,
    ssgsea_norm=True,
    min_genes=2,
    max_genes=500,
    allow_sparse=False,
    condition_key="condition",
    treated=None,
    reference=None,
    layer=None,
    seed=0,
)


def _dense_matrix(adata, layer: str | None) -> np.ndarray:
    X = adata.layers[layer] if layer is not None else adata.X
    arr = X.toarray() if sparse.issparse(X) else np.asarray(X)
    arr = np.asarray(arr, dtype=float)
    if not np.all(np.isfinite(arr)):
        raise ValueError("expression matrix contains non-finite values")
    return arr


def _resolve_sets(gene_sets, var_names, min_genes: int, max_genes: int) -> list[tuple[str, np.ndarray]]:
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


def _gsva_scores(X: np.ndarray, sets: list[tuple[str, np.ndarray]], tau: float, mx_diff: bool) -> np.ndarray:
    n_samples, n_genes = X.shape
    # Gaussian kernel ECDF per gene across samples (samples x genes)
    sd = np.std(X, axis=0, ddof=1)
    bw = np.where(sd > 1e-8, sd / 4.0, 1e-8)
    ecdf = np.empty_like(X, dtype=float)
    for j in range(n_genes):
        if sd[j] <= 1e-8:
            ecdf[:, j] = 0.5
        else:
            diff = (X[:, j : j + 1] - X[:, j][None, :]) / bw[j]
            ecdf[:, j] = stats.norm.cdf(diff).mean(axis=1)

    scores = np.zeros((n_samples, len(sets)), dtype=float)
    half_g = n_genes / 2.0
    for i in range(n_samples):
        order = np.argsort(-ecdf[i], kind="mergesort")
        rank_pos = np.empty(n_genes, dtype=float)
        rank_pos[order] = np.arange(1, n_genes + 1, dtype=float)
        weights = np.abs(half_g - rank_pos) ** float(tau)
        w_ord = weights[order]
        inv_pos = np.empty(n_genes, dtype=int)
        inv_pos[order] = np.arange(n_genes)

        for s_i, (_, idx) in enumerate(sets):
            in_set = np.zeros(n_genes, dtype=bool)
            in_set[inv_pos[idx]] = True
            n_in = int(in_set.sum())
            n_out = n_genes - n_in
            if n_in == 0 or n_out == 0:
                continue
            w_in = np.where(in_set, w_ord, 0.0)
            sum_w = float(w_in.sum())
            step_in = w_in / sum_w if sum_w > 0 else np.where(in_set, 1.0 / n_in, 0.0)
            step_out = np.where(~in_set, 1.0 / n_out, 0.0)
            walk = np.cumsum(step_in - step_out)
            pos_max = max(0.0, float(walk.max()))
            neg_min = min(0.0, float(walk.min()))
            if mx_diff:
                scores[i, s_i] = pos_max + neg_min
            else:
                scores[i, s_i] = pos_max if abs(pos_max) >= abs(neg_min) else neg_min
    return scores


def _ssgsea_scores(X: np.ndarray, sets: list[tuple[str, np.ndarray]], alpha: float, norm: bool) -> np.ndarray:
    n_samples, n_genes = X.shape
    scores = np.zeros((n_samples, len(sets)), dtype=float)
    for i in range(n_samples):
        # Ascending rank so highest expression has rank n_genes
        ranks = stats.rankdata(X[i], method="average")
        order = np.argsort(-ranks, kind="mergesort")
        w_ord = (ranks[order]) ** float(alpha)
        inv_pos = np.empty(n_genes, dtype=int)
        inv_pos[order] = np.arange(n_genes)
        for s_i, (_, idx) in enumerate(sets):
            in_set = np.zeros(n_genes, dtype=bool)
            in_set[inv_pos[idx]] = True
            n_in = int(in_set.sum())
            n_out = n_genes - n_in
            if n_in == 0 or n_out == 0:
                continue
            w_in = np.where(in_set, w_ord, 0.0)
            p_in = np.cumsum(w_in) / max(float(w_in.sum()), 1e-12)
            p_out = np.cumsum((~in_set).astype(float)) / n_out
            scores[i, s_i] = float(np.sum(p_in - p_out))
    if norm and scores.size > 0:
        span = float(scores.max() - scores.min())
        if span > 1e-12:
            scores = scores / span
    return scores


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

    sets = _resolve_sets(p["gene_sets"], adata.var_names, p["min_genes"], p["max_genes"])
    if method == "gsva":
        mat = _gsva_scores(X, sets, float(p["tau"]), bool(p["mx_diff"]))
    else:
        mat = _ssgsea_scores(X, sets, float(p["alpha"]), bool(p["ssgsea_norm"]))

    set_names = [s[0] for s in sets]
    scores_df = pd.DataFrame(mat, index=adata.obs_names, columns=set_names)
    adata.obsm["X_pathway"] = mat.astype(np.float32)

    de_df = pd.DataFrame()
    ckey = p["condition_key"]
    if p["treated"] is not None and p["reference"] is not None and ckey in adata.obs.columns:
        cond = adata.obs[ckey].astype(str).to_numpy()
        m_tr = cond == str(p["treated"])
        m_ref = cond == str(p["reference"])
        if int(m_tr.sum()) >= 2 and int(m_ref.sum()) >= 2:
            rows = []
            for j, name in enumerate(set_names):
                v_tr = mat[m_tr, j]
                v_ref = mat[m_ref, j]
                t_stat, pval = stats.ttest_ind(v_tr, v_ref, equal_var=False)
                rows.append({
                    "pathway": name,
                    "mean_treated": float(np.mean(v_tr)),
                    "mean_reference": float(np.mean(v_ref)),
                    "diff": float(np.mean(v_tr) - np.mean(v_ref)),
                    "t_stat": float(t_stat) if np.isfinite(t_stat) else 0.0,
                    "pval": float(pval) if np.isfinite(pval) else 1.0,
                })
            de_df = pd.DataFrame(rows)
            de_df["padj"] = multipletests(de_df["pval"], method="fdr_bh")[1]
            de_df = de_df.sort_values("padj")

    adata.uns["sample_gsva_ssgsea"] = {
        "method": method,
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

    return adata
