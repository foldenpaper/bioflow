"""Slingshot simultaneous principal curves and tradeSeq GAM Wald tests (Street 2018; Van den Berge 2020)."""
from __future__ import annotations

import numpy as np
import pandas as pd
import statsmodels.api as sm
from patsy import bs
from scipy import sparse
from scipy.interpolate import UnivariateSpline
from scipy.sparse.csgraph import minimum_spanning_tree
from scipy.spatial.distance import cdist
from scipy.stats import chi2
from statsmodels.stats.multitest import multipletests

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


def _build_mst_lineages(Z: np.ndarray, labels: np.ndarray, start_cl: str, end_clusters: list[str] | None) -> list[list[str]]:
    clusters = list(dict.fromkeys(labels))
    if start_cl not in clusters:
        raise ValueError(f"start_cluster {start_cl!r} not found in cluster labels")
    if len(clusters) < 2:
        raise ValueError("Slingshot requires at least 2 clusters to reconstruct a lineage")

    centroids = np.vstack([Z[labels == c].mean(axis=0) for c in clusters])
    D = cdist(centroids, centroids)
    # Full graph -> MST -> undirected adjacency list
    mst = minimum_spanning_tree(D).toarray()
    adj_mat = mst + mst.T
    c_to_i = {c: i for i, c in enumerate(clusters)}
    i_to_c = {i: c for i, c in enumerate(clusters)}
    adj = {i: [j for j in range(len(clusters)) if adj_mat[i, j] > 0] for i in range(len(clusters))}

    start_i = c_to_i[start_cl]
    # BFS tree from start_i
    parent = {start_i: None}
    children = {i: [] for i in range(len(clusters))}
    queue = [start_i]
    while queue:
        u = queue.pop(0)
        for v in adj[u]:
            if v not in parent:
                parent[v] = u
                children[u].append(v)
                queue.append(v)

    # Enumerate paths from start_i to leaf nodes (or specified end_clusters)
    leaves = [i for i in parent if i != start_i and len(children[i]) == 0]
    if end_clusters:
        end_set = {c_to_i[c] for c in end_clusters if c in c_to_i and c != start_cl}
        targets = [i for i in end_set if i in parent] or leaves
    else:
        targets = leaves
    if not targets:
        targets = [i for i in parent if i != start_i]

    lineages = []
    for t in targets:
        path = []
        cur = t
        while cur is not None:
            path.append(i_to_c[cur])
            cur = parent[cur]
        lineages.append(list(reversed(path)))
    # Order longer lineages deterministically
    lineages.sort(key=lambda pth: (-len(pth), tuple(pth)))
    return lineages


def _project_onto_curve(Z: np.ndarray, curve: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Project cells Z (n x d) onto piecewise-linear curve (m x d), returning arc-length t & squared dist d2."""
    segs = curve[1:] - curve[:-1]                  # (m-1, d)
    seg_len = np.linalg.norm(segs, axis=1)
    seg_len2 = np.maximum(seg_len ** 2, 1e-18)
    cum_arc = np.concatenate([[0.0], np.cumsum(seg_len)])

    n = Z.shape[0]
    best_d2 = np.full(n, np.inf, dtype=np.float64)
    best_t = np.zeros(n, dtype=np.float64)

    for s_i in range(len(segs)):
        v = segs[s_i]
        diff = Z - curve[s_i][None, :]
        alpha = np.clip((diff @ v) / seg_len2[s_i], 0.0, 1.0)
        proj = curve[s_i][None, :] + alpha[:, None] * v[None, :]
        d2 = np.sum((Z - proj) ** 2, axis=1)
        t_cand = cum_arc[s_i] + alpha * seg_len[s_i]
        better = d2 < best_d2
        best_d2[better] = d2[better]
        best_t[better] = t_cand[better]
    return best_t, best_d2


def _fit_simultaneous_curves(
    Z: np.ndarray,
    labels: np.ndarray,
    lineages: list[list[str]],
    max_iter: int = 15,
    n_grid: int = 80,
) -> tuple[np.ndarray, np.ndarray]:
    """Fit Slingshot simultaneous principal curves across lineages."""
    n, d = Z.shape
    M = len(lineages)
    centroids = {c: Z[labels == c].mean(axis=0) for c in set(labels)}

    curves: list[np.ndarray] = []
    for path in lineages:
        pts = np.vstack([centroids[c] for c in path])
        # Interpolate initial dense piecewise curve along cluster centroids
        diffs = np.linalg.norm(pts[1:] - pts[:-1], axis=1)
        arc = np.concatenate([[0.0], np.cumsum(diffs)])
        s_grid = np.linspace(0.0, max(arc[-1], 1e-6), n_grid)
        c_init = np.column_stack([np.interp(s_grid, arc, pts[:, dim]) for dim in range(d)])
        curves.append(c_init)

    t_mat = np.full((n, M), np.nan, dtype=np.float64)
    w_mat = np.zeros((n, M), dtype=np.float64)

    for _ in range(int(max_iter)):
        d2_mat = np.full((n, M), np.inf, dtype=np.float64)
        t_raw = np.zeros((n, M), dtype=np.float64)
        for m in range(M):
            tm, d2m = _project_onto_curve(Z, curves[m])
            t_raw[:, m] = tm
            d2_mat[:, m] = d2m

        # Posterior lineage assignment weights using Gaussian distance kernel + cluster lineage mask
        d2_scale = np.maximum(np.median(np.min(d2_mat, axis=1)), 1e-4)
        logits = -0.5 * (d2_mat - np.min(d2_mat, axis=1, keepdims=True)) / d2_scale
        w_new = np.exp(np.clip(logits, -30.0, 0.0))
        for m, path in enumerate(lineages):
            in_lin = np.isin(labels, path)
            w_new[:, m] = np.where(in_lin, np.maximum(w_new[:, m], 0.05), w_new[:, m] * 0.25)
        w_sum = np.maximum(w_new.sum(axis=1, keepdims=True), 1e-12)
        w_new /= w_sum
        w_mat = w_new
        t_mat = t_raw

        # Update each curve with weighted smoothing splines along normalized arc length
        old_curves = [c.copy() for c in curves]
        for m, path in enumerate(lineages):
            in_lin = np.isin(labels, path) | (w_mat[:, m] > 0.2)
            idx = np.where(in_lin)[0]
            if len(idx) < 8:
                continue
            tm = t_raw[idx, m]
            wm = np.sqrt(np.maximum(w_mat[idx, m], 1e-3))
            order = np.argsort(tm, kind="mergesort")
            t_s = tm[order]
            w_s = wm[order]
            Z_s = Z[idx[order]]
            # Deduplicate strictly non-decreasing knots for UnivariateSpline
            t_min, t_max = float(t_s[0]), float(t_s[-1])
            if t_max - t_min <= 1e-8:
                continue
            u_s = (t_s - t_min) / (t_max - t_min)
            # Small jitter strictly preserving monotonic order for tied projections
            u_s = np.maximum.accumulate(u_s + np.linspace(0.0, 1e-7, len(u_s)))
            u_grid = np.linspace(u_s[0], u_s[-1], n_grid)
            new_c = np.empty((n_grid, d), dtype=np.float64)
            s_smooth = float(len(u_s)) * 0.6
            for dim in range(d):
                try:
                    sp = UnivariateSpline(u_s, Z_s[:, dim], w=w_s, k=min(3, len(u_s) - 1), s=s_smooth)
                    new_c[:, dim] = sp(u_grid)
                except Exception:
                    new_c[:, dim] = curves[m][:, dim]
            # Anchor start near start cluster centroid if orientation flipped
            start_cen = centroids[path[0]]
            if np.linalg.norm(new_c[-1] - start_cen) < np.linalg.norm(new_c[0] - start_cen):
                new_c = new_c[::-1]
            curves[m] = new_c

        max_shift = max(float(np.max(np.abs(a - b))) for a, b in zip(curves, old_curves))
        if max_shift < 1e-3:
            break

    # Final projection & normalize each lineage pseudotime to [0, 1]
    t_out = np.full((n, M), np.nan, dtype=np.float64)
    for m, path in enumerate(lineages):
        tm, _ = _project_onto_curve(Z, curves[m])
        in_lin = np.isin(labels, path) | (w_mat[:, m] > 0.15)
        span_t = max(float(np.max(tm)), 1e-9)
        tm_norm = tm / span_t
        t_out[in_lin, m] = tm_norm[in_lin]
    return t_out, w_mat


def _fit_tradeseq_tests(
    Y: np.ndarray,
    genes: list[str],
    t_mat: np.ndarray,
    w_mat: np.ndarray,
    n_knots: int,
    fdr_thresh: float,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Fit weighted natural/B-spline OLS GAMs and compute Wald associationTest & patternTest."""
    n, M = t_mat.shape
    df_sp = max(3, int(n_knots) - 1)

    assoc_rows = []
    # Precompute spline design matrices per lineage
    lin_B = []
    lin_masks = []
    lin_t_scaled = []
    for m in range(M):
        mask = np.isfinite(t_mat[:, m]) & (w_mat[:, m] > 0.05)
        tm = np.clip(t_mat[mask, m], 0.0, 1.0)
        if len(tm) >= df_sp + 4 and float(np.ptp(tm)) > 1e-4:
            B_m = np.asarray(bs(tm, df=df_sp, degree=3, include_intercept=False), dtype=np.float64)
            t_sc = (tm - tm.min()) / max(float(tm.max() - tm.min()), 1e-9)
        else:
            B_m, t_sc = None, tm
        lin_B.append(B_m)
        lin_masks.append(mask)
        lin_t_scaled.append(t_sc)

    # 1. Per-lineage + global associationTest
    for g_idx, gene in enumerate(genes):
        y_all = Y[:, g_idx]
        max_wald = 0.0
        best_p = 1.0
        best_lin = 0
        best_lfc = 0.0
        for m in range(M):
            B_m = lin_B[m]
            if B_m is None:
                continue
            mask = lin_masks[m]
            yg = y_all[mask]
            wg = w_mat[mask, m]
            X_des = np.column_stack([np.ones(len(yg)), B_m])
            try:
                fit = sm.WLS(yg, X_des, weights=wg).fit()
                R = np.zeros((B_m.shape[1], X_des.shape[1]))
                R[:, 1:] = np.eye(B_m.shape[1])
                wt = fit.wald_test(R, scalar=True)
                stat = float(wt.statistic) * B_m.shape[1]
                pval = float(chi2.sf(max(stat, 0.0), df=B_m.shape[1]))
                # Compare end decile vs start decile expression
                ts = lin_t_scaled[m]
                early = float(np.mean(yg[ts <= 0.15])) if np.any(ts <= 0.15) else float(yg[0])
                late = float(np.mean(yg[ts >= 0.85])) if np.any(ts >= 0.85) else float(yg[-1])
                if stat > max_wald:
                    max_wald = stat
                    best_p = pval
                    best_lin = m + 1
                    best_lfc = late - early
            except Exception:
                continue

        n_tested = sum(1 for B_m in lin_B if B_m is not None)
        if n_tested > 1:
            best_p = min(1.0, float(n_tested) * best_p)

        assoc_rows.append({
            "gene": gene,
            "best_lineage": f"Lineage_{best_lin}" if best_lin > 0 else "None",
            "waldStat": round(max_wald, 4),
            "df": df_sp,
            "logFC": round(best_lfc, 4),
            "pvalue": best_p,
            "padj": 1.0,
        })

    assoc_df = pd.DataFrame(assoc_rows)
    if not assoc_df.empty:
        assoc_df["padj"] = multipletests(assoc_df["pvalue"], method="fdr_bh")[1]
        assoc_df["significant"] = assoc_df["padj"] < float(fdr_thresh)
        assoc_df = assoc_df.sort_values(["padj", "waldStat"], ascending=[True, False]).reset_index(drop=True)

    # 2. Between-lineage patternTest (dynamic profile differences over shared [0, 1] pseudotime)
    pat_rows = []
    if M >= 2:
        # Stack cells onto dominant lineage or weighted multi-lineage observations for common spline basis
        valid_blocks_t, valid_blocks_w, valid_blocks_m, valid_blocks_idx = [], [], [], []
        for m in range(M):
            mask = lin_masks[m]
            if int(mask.sum()) >= df_sp + 4:
                ts = lin_t_scaled[m]
                valid_blocks_t.append(ts)
                valid_blocks_w.append(w_mat[mask, m])
                valid_blocks_m.append(np.full(len(ts), m, dtype=int))
                valid_blocks_idx.append(np.where(mask)[0])
        if len(valid_blocks_t) >= 2:
            t_cat = np.concatenate(valid_blocks_t)
            w_cat = np.concatenate(valid_blocks_w)
            m_cat = np.concatenate(valid_blocks_m)
            cell_idx = np.concatenate(valid_blocks_idx)
            B_shared = np.asarray(bs(t_cat, df=df_sp, degree=3, include_intercept=False), dtype=np.float64)
            # Design: [1 (lin 0 baseline), m_indicators (1..M-1 offsets), B_lin0, (I_lin_k * B_shared for k=1..M-1)]
            # Wait: test equality of ENTIRE fitted curves or non-intercept shape differences across lineages!
            # TradeSeq patternTest compares smoothed spline trajectories across lineages at common pseudotime points.
            cols = [np.ones(len(t_cat))]
            for m in range(M):
                ind = (m_cat == m).astype(np.float64)
                if m > 0:
                    cols.append(ind)
                cols.append(ind[:, None] * B_shared)
            X_pat = np.column_stack(cols)
            # Columns for lineage m spline coefficients start at offset: M + m * df_sp
            R_rows = []
            for m in range(1, M):
                for j in range(df_sp):
                    row = np.zeros(X_pat.shape[1], dtype=np.float64)
                    row[M + j] = 1.0
                    row[M + m * df_sp + j] = -1.0
                    R_rows.append(row)
            R_pat = np.vstack(R_rows)

            for g_idx, gene in enumerate(genes):
                y_cat = Y[cell_idx, g_idx]
                try:
                    fit = sm.WLS(y_cat, X_pat, weights=w_cat).fit()
                    wt = fit.wald_test(R_pat, scalar=True)
                    stat = float(wt.statistic) * R_pat.shape[0]
                    pval = float(chi2.sf(max(stat, 0.0), df=R_pat.shape[0]))
                    # Effect: max mean difference at trajectory ends across lineages
                    end_means = [
                        float(np.mean(y_cat[(m_cat == m) & (t_cat >= 0.75)]))
                        for m in range(M)
                        if np.any((m_cat == m) & (t_cat >= 0.75))
                    ]
                    end_spread = float(max(end_means) - min(end_means)) if len(end_means) >= 2 else 0.0
                except Exception:
                    stat, pval, end_spread = 0.0, 1.0, 0.0
                pat_rows.append({
                    "gene": gene,
                    "waldStat": round(stat, 4),
                    "df": int(R_pat.shape[0]),
                    "end_spread": round(end_spread, 4),
                    "pvalue": pval,
                    "padj": 1.0,
                })

    pat_df = pd.DataFrame(pat_rows) if pat_rows else pd.DataFrame(
        columns=["gene", "waldStat", "df", "end_spread", "pvalue", "padj", "significant"]
    )
    if not pat_df.empty:
        pat_df["padj"] = multipletests(pat_df["pvalue"], method="fdr_bh")[1]
        pat_df["significant"] = pat_df["padj"] < float(fdr_thresh)
        pat_df = pat_df.sort_values(["padj", "waldStat"], ascending=[True, False]).reset_index(drop=True)

    return assoc_df, pat_df


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    ckey = p["cluster_key"]
    if ckey not in adata.obs.columns:
        raise ValueError(f"cluster_key {ckey!r} not found in adata.obs")
    if p["start_cluster"] is None:
        raise ValueError("start_cluster is required for trajectory_slingshot_tradeseq (never pick a trajectory root silently)")

    labels = adata.obs[ckey].astype(str).to_numpy()
    Z = _extract_embedding(adata, p["use_rep"], int(p["n_dims"]), int(p["seed"]))
    lineages = _build_mst_lineages(Z, labels, str(p["start_cluster"]), p["end_clusters"])
    t_mat, w_mat = _fit_simultaneous_curves(Z, labels, lineages, max_iter=int(p["max_iter"]))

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
    assoc_df, pat_df = _fit_tradeseq_tests(Yg, gene_list, t_mat, w_mat, int(p["n_knots"]), float(p["fdr_thresh"]))

    lin_names = [f"Lineage_{m+1}" for m in range(len(lineages))]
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
    }

    if project is not None:
        assoc_df.to_csv(table_path(project, "tradeseq_association"), index=False)
        pat_df.to_csv(table_path(project, "tradeseq_pattern"), index=False)
        save_plot_data(assoc_df, project, "tradeseq_association")

    return adata
