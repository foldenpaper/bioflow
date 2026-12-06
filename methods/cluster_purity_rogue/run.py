"""Entropy-based single-cell cluster purity via ROGUE (Liu et al., Nat Commun 2020).

Implements the PaulingLiu/ROGUE S-E workflow:
- Gene mean expression E_g = ln(mean(x_g) + r) and expression entropy S_g = mean(ln(x_g + 1))
- 3-pass iterative degree-2 tricube LOESS S-E fit excluding high-ds tail (pv <= 0.1) before final fit
- ent.toli outlier-cell trimming (removing top remove_outlier_n cells per significant gene)
- One-sided z-test + BH FDR and ROGUE = 1 - sum(|ds|) / (sum(|ds|) + K)
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.interpolate import PchipInterpolator
from statsmodels.stats.multitest import multipletests

from bioflow import methods
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    cluster_key="cell_type",
    platform="UMI",          # "UMI" (K=45) | "full-length" (K=500)
    k_const=None,
    span=0.5,
    r=1.0,
    remove_outlier_n=2,
    fdr_thresh=0.05,
    purity_threshold=0.90,
    min_cells=15,
    layer=None,
    seed=0,
)


def _get_raw_counts(adata, layer: str | None):
    if layer is not None:
        if layer not in adata.layers:
            raise ValueError(f"layer {layer!r} not found")
        X = adata.layers[layer]
    else:
        X = adata.X
    if not methods._is_integer_counts(X):
        raise ValueError("ROGUE requires raw non-negative integer counts (got non-integer/normalized values)")
    return X


def _loess_deg2_predict(x_fit: np.ndarray, y_fit: np.ndarray, x_eval: np.ndarray, span: float = 0.5) -> np.ndarray:
    """Local quadratic tricube LOESS matching R stats::loess(y ~ x, span=span, degree=2)."""
    x_fit = np.asarray(x_fit, dtype=float)
    y_fit = np.asarray(y_fit, dtype=float)
    x_eval = np.asarray(x_eval, dtype=float)
    n = len(x_fit)
    if n < 6:
        return np.full(len(x_eval), np.nan, dtype=float)
    k = max(4, min(n, int(np.ceil(float(span) * n))))
    xmin, xmax = float(x_fit.min()), float(x_fit.max())
    grid = np.unique(np.concatenate([np.quantile(x_fit, np.linspace(0.0, 1.0, 160)), np.linspace(xmin, xmax, 80)]))
    g_pred = np.empty(len(grid), dtype=float)
    for i, x0 in enumerate(grid):
        d = np.abs(x_fit - x0)
        idx = np.argpartition(d, k - 1)[:k]
        h = float(np.max(d[idx]))
        if h <= 1e-12:
            g_pred[i] = float(np.mean(y_fit[idx]))
            continue
        u = d[idx] / h
        w = (1.0 - u ** 3) ** 3
        dx = x_fit[idx] - x0
        sw = np.sqrt(w)
        A = np.column_stack([sw, sw * dx, sw * dx * dx])
        b = sw * y_fit[idx]
        coef, *_ = np.linalg.lstsq(A, b, rcond=None)
        g_pred[i] = float(coef[0])
    if len(grid) >= 4:
        interp = PchipInterpolator(grid, g_pred, extrapolate=False)
        return interp(x_eval)
    return np.interp(x_eval, grid, g_pred, left=np.nan, right=np.nan)


def _entropy_fit(mean_expr: np.ndarray, entropy: np.ndarray, span: float = 0.5) -> dict | None:
    """Three-pass iterative LOESS S-E fit and one-sided z-test (PaulingLiu/ROGUE entropy_fit)."""
    keep = np.isfinite(mean_expr) & (entropy > 0.0)
    idx_orig = np.where(keep)[0]
    xm = mean_expr[idx_orig]
    ym = entropy[idx_orig]
    if len(xm) < 10:
        return None

    # Pass 1
    prd1 = _loess_deg2_predict(xm, ym, xm, span=span)
    fin1 = np.isfinite(prd1)
    if int(fin1.sum()) < 10:
        return None
    ds1 = prd1[fin1] - ym[fin1]
    sd1 = float(np.std(ds1, ddof=1))
    if sd1 <= 1e-12:
        return None
    pv1 = stats.norm.sf(ds1, loc=float(np.mean(ds1)), scale=sd1)
    tmp1 = np.where(fin1)[0][pv1 > 0.1]
    if len(tmp1) < 10:
        tmp1 = np.where(fin1)[0]

    # Pass 2
    prd2 = _loess_deg2_predict(xm[tmp1], ym[tmp1], xm, span=span)
    fin2 = np.isfinite(prd2)
    if int(fin2.sum()) < 10:
        return None
    ds2 = prd2[fin2] - ym[fin2]
    sd2 = float(np.std(ds2, ddof=1))
    if sd2 <= 1e-12:
        return None
    pv2 = stats.norm.sf(ds2, loc=float(np.mean(ds2)), scale=sd2)
    tmp2 = np.where(fin2)[0][pv2 > 0.1]
    if len(tmp2) < 10:
        tmp2 = np.where(fin2)[0]

    # Pass 3
    prd3 = _loess_deg2_predict(xm[tmp2], ym[tmp2], xm, span=span)
    fin3 = np.isfinite(prd3)
    if int(fin3.sum()) < 10:
        return None
    idx_f = idx_orig[fin3]
    xm_f, ym_f, fit_f = xm[fin3], ym[fin3], prd3[fin3]
    ds_f = fit_f - ym_f
    sd3 = float(np.std(ds_f, ddof=1))
    if sd3 <= 1e-12:
        return None
    pvals = stats.norm.sf(ds_f, loc=float(np.mean(ds_f)), scale=sd3)
    padj = multipletests(pvals, method="fdr_bh")[1]
    return {
        "idx": idx_f,
        "mean_expr": xm_f,
        "entropy": ym_f,
        "fit": fit_f,
        "ds": ds_f,
        "pval": pvals,
        "padj": padj,
    }


def _cluster_rogue(
    X_sub: np.ndarray,
    k_const: float,
    span: float,
    fdr_thresh: float,
    r: float = 1.0,
    remove_outlier_n: int = 2,
) -> tuple[float, int, float]:
    n_cells = X_sub.shape[0]
    mean_expr = np.log(X_sub.mean(axis=0) + float(r))
    entropy = np.log1p(X_sub).mean(axis=0)
    res = _entropy_fit(mean_expr, entropy, span=span)
    if res is None:
        return 1.0, 0, 0.0

    # ent.toli: trim top outlier cells in significant genes before refitting
    if remove_outlier_n > 0 and n_cells > remove_outlier_n + 2:
        sig_mask = res["padj"] < float(fdr_thresh)
        if np.any(sig_mask):
            me = res["mean_expr"].copy()
            en = res["entropy"].copy()
            mean_cut = float(np.min(me))
            for pos in np.where(sig_mask)[0]:
                g = res["idx"][pos]
                col = np.sort(X_sub[:, g])[::-1][remove_outlier_n:]
                me[pos] = np.log(col.mean() + float(r))
                en[pos] = np.log1p(col).mean()
            keep2 = me > mean_cut
            res2 = _entropy_fit(me[keep2], en[keep2], span=span)
            if res2 is not None:
                res = res2

    sig = (res["ds"] > 0) & (res["padj"] < float(fdr_thresh)) & (res["pval"] < float(fdr_thresh))
    sum_ds = float(np.sum(np.abs(res["ds"][sig]))) if np.any(sig) else 0.0
    rogue = 1.0 - sum_ds / (sum_ds + float(k_const))
    return float(np.clip(rogue, 0.0, 1.0)), int(sig.sum()), sum_ds


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    ckey = p["cluster_key"]
    if ckey not in adata.obs.columns:
        raise ValueError(f"cluster_key {ckey!r} not found in adata.obs")
    X = _get_raw_counts(adata, p["layer"])

    plat = str(p["platform"]).lower()
    if p["k_const"] is not None:
        k_const = float(p["k_const"])
    elif plat in {"umi", "10x", "droplet"}:
        k_const = 45.0
    elif plat in {"full-length", "full_length", "smart-seq2", "smartseq2"}:
        k_const = 500.0
    else:
        raise ValueError(f"platform must be 'UMI' or 'full-length', got {p['platform']!r}")

    labels = adata.obs[ckey].astype(str).to_numpy()
    clusters = list(dict.fromkeys(labels))
    is_sp = sparse.issparse(X)
    rows = []
    rogue_map = {}

    for cl in clusters:
        mask = labels == cl
        n_c = int(mask.sum())
        if n_c < int(p["min_cells"]):
            r_val, n_sig, sum_ds = np.nan, 0, 0.0
            pure_flag = True
        else:
            sub = X[mask].toarray() if is_sp else np.asarray(X[mask])
            r_val, n_sig, sum_ds = _cluster_rogue(
                sub.astype(float),
                k_const,
                float(p["span"]),
                float(p["fdr_thresh"]),
                r=float(p["r"]),
                remove_outlier_n=int(p["remove_outlier_n"]),
            )
            pure_flag = bool(r_val >= float(p["purity_threshold"]))
        rogue_map[cl] = r_val
        rows.append({
            "cluster": cl,
            "n_cells": n_c,
            "n_sig_genes": n_sig,
            "sum_ds": round(sum_ds, 4),
            "rogue": round(float(r_val), 4) if np.isfinite(r_val) else np.nan,
            "pure_flag": pure_flag,
            "recommend_split": not pure_flag,
        })

    res_df = pd.DataFrame(rows).sort_values("rogue", ascending=True, na_position="last")
    valid_vals = res_df["rogue"].dropna().to_numpy(dtype=float)
    med_rogue = float(np.median(valid_vals)) if len(valid_vals) else np.nan

    adata.obs["cluster_rogue"] = pd.Series(labels, index=adata.obs_names).map(rogue_map).to_numpy(dtype=float)
    adata.uns["rogue_purity"] = {
        "cluster_key": ckey,
        "platform": p["platform"],
        "k_const": k_const,
        "median_rogue": med_rogue,
        "summary": res_df,
    }

    if project is not None:
        res_df.to_csv(table_path(project, "cluster_purity_rogue"), index=False)
        save_plot_data(res_df, project, "cluster_purity_rogue")

    return adata
