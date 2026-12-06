"""Non-parametric spatially variable gene detection via SPARK-X (Zhu et al., Genome Biol 2021).

Builds 11 spatial coordinate kernel projections (1 linear + 5 Gaussian + 5 Cosine
transformations), projects out intercept and optional covariates per tissue section,
tests spatial covariance via exact F(d, df_resid) distribution, and combines the
11 kernel p-values (and multiple sections) using the Cauchy combination rule (ACAT).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse, stats
from statsmodels.stats.multitest import multipletests

from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    spatial_key="spatial",
    library_key=None,
    covariates=None,
    min_nonzero_spots=10,
    fdr_thresh=0.05,
    layer=None,
    seed=0,
)


def _resolve_library_key(adata, library_key: str | None) -> str | None:
    if library_key is not None:
        if library_key not in adata.obs.columns:
            raise ValueError(f"obs['{library_key}'] missing")
        return library_key
    for cand in ("library_id", "sample", "slide", "section"):
        if cand in adata.obs.columns and adata.obs[cand].nunique(dropna=False) > 1:
            return cand
    return None


def _build_covariates(obs: pd.DataFrame, covariates) -> np.ndarray:
    cols = [np.ones(len(obs), dtype=float)]
    for cov in covariates or []:
        if cov not in obs.columns:
            raise ValueError(f"covariate {cov!r} not in adata.obs")
        s = obs[cov]
        if pd.api.types.is_numeric_dtype(s):
            v = pd.to_numeric(s, errors="coerce").to_numpy(dtype=float)
            if not np.all(np.isfinite(v)):
                raise ValueError(f"covariate {cov!r} has NaN/inf")
            cols.append(v)
        else:
            dummies = pd.get_dummies(s.astype(str), drop_first=True, dtype=float)
            for dc in dummies.columns:
                cols.append(dummies[dc].to_numpy())
    return np.column_stack(cols)


def _sparkx_kernels(coords: np.ndarray) -> list[np.ndarray]:
    c = coords.astype(float)
    mu = c.mean(axis=0, keepdims=True)
    sd = c.std(axis=0, keepdims=True)
    sd = np.where(sd > 1e-8, sd, 1.0)
    z = (c - mu) / sd
    kernels = [z]
    for q in (0.2, 0.4, 0.6, 0.8, 1.0):
        lx = max(float(np.quantile(np.abs(z[:, 0]), q)), 1e-4)
        ly = max(float(np.quantile(np.abs(z[:, 1]), q)), 1e-4)
        kernels.append(np.column_stack([np.exp(-(z[:, 0] ** 2) / (2.0 * lx * lx)),
                                          np.exp(-(z[:, 1] ** 2) / (2.0 * ly * ly))]))
        kernels.append(np.column_stack([np.cos(2.0 * np.pi * z[:, 0] / lx),
                                          np.cos(2.0 * np.pi * z[:, 1] / ly)]))
    return kernels


def _acat_combine(pvals: np.ndarray) -> np.ndarray:
    # pvals shape: (n_genes, n_tests)
    p = np.clip(pvals, 1e-15, 1.0 - 1e-15)
    t_stat = np.mean(np.tan((0.5 - p) * np.pi), axis=1)
    combined = 0.5 - np.arctan(t_stat) / np.pi
    return np.clip(combined, 1e-15, 1.0)


def _run_section(Y: np.ndarray, coords: np.ndarray, Z_cov: np.ndarray, min_nz: int) -> np.ndarray:
    n_spots, n_genes = Y.shape
    nz = (Y > 0).sum(axis=0)
    valid = nz >= min_nz

    # Orthonormal basis for covariates
    Qz, _ = np.linalg.qr(Z_cov, mode="reduced")
    df_cov = Qz.shape[1]
    df_eff = n_spots - df_cov
    if df_eff <= 4:
        return np.ones(n_genes, dtype=float)

    Y_v = Y[:, valid]
    Y_res = Y_v - Qz @ (Qz.T @ Y_v)
    y_ss = np.sum(Y_res * Y_res, axis=0)
    nonzero_var = y_ss > 1e-12

    kernels = _sparkx_kernels(coords)
    p_mat = np.ones((Y_v.shape[1], len(kernels)), dtype=float)

    for k_i, S in enumerate(kernels):
        S_res = S - Qz @ (Qz.T @ S)
        # Orthonormalize spatial basis via SVD keeping non-degenerate dimensions
        u, svals, _ = np.linalg.svd(S_res, full_matrices=False)
        keep_dim = svals > 1e-7 * max(float(svals.max()), 1e-12)
        if not np.any(keep_dim):
            continue
        Qs = u[:, keep_dim]
        d = Qs.shape[1]
        df2 = df_eff - d
        if df2 <= 2:
            continue
        proj = Qs.T @ Y_res[:, nonzero_var]
        ss_reg = np.sum(proj * proj, axis=0)
        r2 = np.clip(ss_reg / y_ss[nonzero_var], 0.0, 1.0 - 1e-15)
        f_stat = (r2 / d) / ((1.0 - r2) / df2)
        p_mat[nonzero_var, k_i] = stats.f.sf(f_stat, dfn=d, dfd=df2)

    p_valid = _acat_combine(p_mat)
    p_out = np.ones(n_genes, dtype=float)
    p_out[valid] = p_valid
    return p_out


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    skey = p["spatial_key"]
    if skey not in adata.obsm:
        raise ValueError(f"obsm['{skey}'] coordinates are required")
    coords_all = np.asarray(adata.obsm[skey], dtype=float)
    if coords_all.ndim != 2 or coords_all.shape[0] != adata.n_obs or coords_all.shape[1] < 2:
        raise ValueError(f"obsm['{skey}'] must have shape (n_obs, >=2)")
    coords_2d = coords_all[:, :2]
    if not np.all(np.isfinite(coords_2d)):
        raise ValueError("spatial coordinates contain NaN/inf")

    X_raw = adata.layers[p["layer"]] if p["layer"] is not None else adata.X
    Y = (X_raw.toarray() if sparse.issparse(X_raw) else np.asarray(X_raw)).astype(float)
    if not np.all(np.isfinite(Y)):
        raise ValueError("expression matrix contains non-finite values")

    Z_all = _build_covariates(adata.obs, p["covariates"])
    lib_col = _resolve_library_key(adata, p["library_key"])
    min_nz = min(int(p["min_nonzero_spots"]), max(3, adata.n_obs // 10))

    if lib_col is None:
        pvals = _run_section(Y, coords_2d, Z_all, min_nz)
    else:
        sec_vals = adata.obs[lib_col].astype(str).to_numpy()
        sec_p = []
        for sec in dict.fromkeys(sec_vals):
            m = sec_vals == sec
            sec_p.append(_run_section(Y[m], coords_2d[m], Z_all[m], min(min_nz, max(3, int(m.sum()) // 10))))
        pvals = _acat_combine(np.column_stack(sec_p)) if len(sec_p) > 1 else sec_p[0]

    padj = multipletests(pvals, method="fdr_bh")[1]
    is_svg = padj < float(p["fdr_thresh"])

    adata.var["sparkx_pval"] = pvals
    adata.var["sparkx_padj"] = padj
    adata.var["sparkx_is_svg"] = is_svg

    res_df = pd.DataFrame({
        "gene": adata.var_names.astype(str),
        "pval": pvals,
        "padj": padj,
        "is_svg": is_svg,
        "mean_expr": np.mean(Y, axis=0),
        "var_expr": np.var(Y, axis=0),
    }).sort_values(["padj", "pval"])
    adata.uns["sparkx_svg"] = res_df

    if project is not None:
        res_df.to_csv(table_path(project, "sparkx_svg"), index=False)
        save_plot_data(res_df.head(500), project, "sparkx_svg")

    return adata
