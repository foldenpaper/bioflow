"""Non-parametric spatially variable gene detection via SPARK-X (Zhu et al., Genome Biol 2021).

The test is the authors' R package SPARK (sparkx, 11 kernels combined by ACAT; official.R), run per
tissue section with sections combined by ACAT; adjusted P values are Benjamini-Yekutieli, as in SPARK.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse

from bioflow import methods, rcall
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

    lib_col = _resolve_library_key(adata, p["library_key"])
    section = adata.obs[lib_col].astype(str).tolist() if lib_col else ["all"] * adata.n_obs
    cov = None
    if p["covariates"]:
        Z = _build_covariates(adata.obs, p["covariates"])  # intercept + covariates, projected out by sparkx (X_in)
        cov = pd.DataFrame(Z, index=adata.obs_names.astype(str))
    min_nz = min(int(p["min_nonzero_spots"]), max(3, adata.n_obs // 10))
    valid = (Y > 0).sum(axis=0) >= min_nz
    genes = adata.var_names.astype(str)
    res = rcall.call(methods.get("spatial_svg_sparkx"),
                     {"X": rcall.matrix(Y[:, valid], adata.obs_names, genes[valid]),
                      "coords": pd.DataFrame(coords_2d, index=adata.obs_names.astype(str), columns=["x", "y"]),
                      "section": section, **({"covariates": cov} if cov is not None else {})}, {})
    r = res["tables"]["res"].reindex(genes)
    pvals = r["pval"].fillna(1.0).to_numpy(dtype=float)
    padj = r["padj"].fillna(1.0).to_numpy(dtype=float)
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
    adata.uns["sparkx"] = {"backend": "R SPARK " + res["versions"].get("SPARK", "?"),
                           "adjust": "Benjamini-Yekutieli (as in SPARK)", "library_key": lib_col}

    if project is not None:
        res_df.to_csv(table_path(project, "sparkx_svg"), index=False)
        save_plot_data(res_df.head(500), project, "sparkx_svg")

    return adata
