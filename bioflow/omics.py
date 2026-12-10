"""Helpers shared by the proteomics and metabolomics cards: valid-value filter, sample QC
(PCA, correlation flags), limma-style moderated t (Smyth 2004), and their plot data."""
from __future__ import annotations

import keyword

import numpy as np
import pandas as pd
from scipy import special, stats

from .enrich import bh
from .figures import save_plot_data
from .project import table_path


def valid_filter(L: np.ndarray, groups, min_frac: float = 0.7) -> np.ndarray:
    """Keep features quantified in >= min_frac of the samples of at least one group."""
    groups = np.asarray(groups)
    keep = np.zeros(L.shape[1], bool)
    for g in pd.unique(groups):
        keep |= (~np.isnan(L[groups == g])).mean(axis=0) >= min_frac
    return keep


def _mad(x):
    return 1.4826 * np.median(np.abs(x - np.median(x)))


def sample_qc(adata, L: np.ndarray, project=None, condition_key="condition", sample_key="sample",
              n_top=500, nmads=5.0, min_drop=0.03, extra: dict | None = None) -> dict:
    """PCA on complete features (most variable n_top), correlation to the other samples, flags.

    Writes qc_summary.csv and plot data pca / sample_correlation. Returns uns-ready info."""
    complete = ~np.isnan(L).any(axis=0)
    Z = L[:, complete]
    top = np.argsort(Z.var(axis=0))[::-1][: min(n_top, Z.shape[1])]
    Z = Z[:, top] - Z[:, top].mean(axis=0)
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    k = min(5, len(S))
    pcs = U[:, :k] * S[:k]
    var = S ** 2 / (S ** 2).sum()
    adata.obsm["X_pca"] = pcs
    R = np.corrcoef(L[:, complete])
    Rn = R.copy()
    np.fill_diagonal(Rn, np.nan)
    med_r = np.nanmedian(Rn, axis=1)
    low = (np.median(med_r) - med_r) > max(nmads * _mad(med_r), min_drop)
    n_quant = (~np.isnan(L)).sum(axis=1)
    low_q = n_quant < 0.5 * np.median(n_quant)
    flags = [", ".join(x for x, f in (("low correlation", a), ("few features quantified", b)) if f)
             for a, b in zip(low, low_q)]
    adata.obs["n_quantified"] = n_quant
    adata.obs["median_r"] = med_r
    adata.obs["qc_flag"] = flags
    cond = adata.obs[condition_key].astype(str).values
    if project is not None:
        q = pd.DataFrame({"sample": adata.obs[sample_key].astype(str).values, "condition": cond,
                          "n_quantified": n_quant, "pct_missing": (100 * np.isnan(L).mean(axis=1)).round(1),
                          "median_r": med_r.round(4), "PC1": pcs[:, 0].round(3), "flag": flags,
                          **(extra or {})})
        q.to_csv(table_path(project, "qc_summary"), index=False)
        pc = pd.DataFrame({"sample": adata.obs[sample_key].astype(str).values, "condition": cond,
                           f"PC1 ({100 * var[0]:.0f}%)": pcs[:, 0], f"PC2 ({100 * var[1]:.0f}%)": pcs[:, 1]})
        save_plot_data(pc, project, "pca")
        order = np.argsort(cond, kind="stable")
        names = adata.obs[sample_key].astype(str).values[order]
        save_plot_data(pd.DataFrame(R[np.ix_(order, order)], index=names, columns=names).round(4),
                       project, "sample_correlation")
    return {"pc_variance": [round(float(v), 4) for v in var[:k]], "n_complete": int(complete.sum())}


# ---------------------------------------------------------------- moderated t (limma eBayes)

def _trigamma_inverse(x):
    """Newton iteration as in limma::trigammaInverse."""
    x = np.atleast_1d(np.asarray(x, float))
    y = np.where(x > 1e7, 1 / np.sqrt(x), np.where(x < 1e-6, 1 / x, 0.5 + 1 / x))
    for _ in range(50):
        tri = special.polygamma(1, y)
        dif = tri * (1 - tri / x) / special.polygamma(2, y)
        y = y + dif
        if np.max(-dif / y) < 1e-8:
            break
    return y


def fit_f_dist(s2: np.ndarray, df: np.ndarray) -> tuple[float, float]:
    """Prior df d0 and scale s0^2 from the feature-wise variances (Smyth 2004, limma fitFDist)."""
    ok = (s2 > 0) & np.isfinite(s2) & (df > 0)
    s2, df = s2[ok], df[ok]
    if len(s2) == 0:
        return np.nan, np.nan
    if len(s2) == 1:
        return np.inf, float(s2[0])
    z = np.log(s2)
    e = z - special.digamma(df / 2) + np.log(df / 2)
    emean = e.mean()
    evar = ((e - emean) ** 2).sum() / (len(e) - 1) - special.polygamma(1, df / 2).mean()
    if evar > 0:
        d0 = float(2 * _trigamma_inverse(evar)[0])
        s0 = float(np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2)))
    else:
        d0, s0 = np.inf, float(np.mean(s2))
    return d0, s0


def moderated_t(
    Y: np.ndarray,
    design: np.ndarray,
    coef: int,
    *,
    max_total_df: float | None = None,
) -> pd.DataFrame:
    """limma lmFit + eBayes (the authors' R package, through bioflow/r/limma_de.R).

    Y: samples x features (NaN allowed; limma fits such features on their observed samples).
    Returns log2FoldChange (the coefficient), moderated t, p, BH padj, AveExpr, df, s2_prior, d0.
    `max_total_df` caps the total degrees of freedom used for the p-value (BioFlow's guard for
    compositional data, where features are not independent); limma's t is unchanged."""
    from pathlib import Path

    from . import rcall
    Y = np.asarray(Y, dtype=float)
    design = np.asarray(design, dtype=float)
    n, m = Y.shape
    rows = [f"s{i}" for i in range(n)]
    feats = [f"f{j}" for j in range(m)]
    r_coef = design.shape[1] if coef == -1 else (coef % design.shape[1]) + 1
    Yz = np.where(np.isnan(Y), 0.0, Y)  # NaN goes through a separate mask (Matrix Market has no NA)
    res = rcall.run_script(Path(__file__).parent / "r" / "limma_de.R",
                           {"Y": rcall.matrix(Yz, rows, feats, dense=True),
                            "mask": np.isnan(Y).astype(int).tolist(),
                            "design": pd.DataFrame(design, index=rows,
                                                   columns=[f"c{i}" for i in range(design.shape[1])])},
                           {"coef": int(r_coef), "max_df": None if max_total_df is None else float(max_total_df)},
                           packages=("limma",), tag="limma")
    tt = res["tables"]["tt"].reindex(feats)
    s0 = float(tt["s2_prior"].iloc[0]) if len(tt) else float("nan")
    d0 = float(tt["df_prior"].iloc[0]) if len(tt) else float("nan")
    # p and BH padj straight from limma topTable (or, with max_df, from the capped df in limma_de.R)
    return pd.DataFrame({"log2FoldChange": tt["logFC"].to_numpy(dtype=float), "stat": tt["t"].to_numpy(dtype=float),
                         "pvalue": tt["P.Value"].to_numpy(dtype=float), "padj": tt["adj.P.Val"].to_numpy(dtype=float),
                         "AveExpr": np.nanmean(Y, axis=0), "df": tt["df_total"].to_numpy(dtype=float),
                         "s2_prior": s0, "d0": d0})


def de_outputs(adata, res: pd.DataFrame, project, sample_key="sample", condition_key="condition",
               layer=None, top=8, unit="log2 abundance") -> None:
    adata.uns["de"] = res
    if project is None:
        return
    res.to_csv(table_path(project, "de"), index=False)
    save_plot_data(res[["gene", "log2FoldChange", "padj"]].dropna(), project, "volcano")
    genes = list(res.dropna(subset=["padj"]).sort_values("padj")["gene"].head(top))
    M = adata.layers[layer] if layer else adata.X
    df = pd.DataFrame(np.asarray(M), index=adata.obs_names, columns=adata.var_names)[genes]
    long = df.assign(sample=adata.obs[sample_key].astype(str).values,
                     condition=adata.obs[condition_key].astype(str).values)
    save_plot_data(long.melt(id_vars=["sample", "condition"], var_name="gene", value_name="log_cpm"),
                   project, "top_genes")


def sample_design(obs: pd.DataFrame, sample: str, condition: str, treated: str, reference: str, covariates):
    """Build a sample-level design matrix and reject non-estimable or confounded contrasts."""
    if isinstance(covariates, str):
        raise ValueError("covariates must be a list of column names")
    covs = list(covariates or ())
    columns = [condition, *covs]
    if len(set(columns)) != len(columns) or sample in columns:
        raise ValueError("duplicate condition, sample or covariate column")
    missing = set([sample, *columns]) - set(obs.columns)
    if missing:
        raise ValueError(f"missing design columns: {sorted(missing)}")
    for name in columns:
        if not name.isidentifier() or keyword.iskeyword(name) or name in {"C", "I", "Q"}:
            raise ValueError(f"invalid formula variable name {name!r}")

    t_str, r_str = str(treated), str(reference)
    sub_obs = obs.loc[obs[condition].astype(str).isin([t_str, r_str]), [sample, *columns]].copy()
    if sub_obs.empty:
        raise ValueError(f"no samples match contrast {t_str!r} vs {r_str!r}")
    if sub_obs.isna().any().any():
        raise ValueError("design variables must be complete and constant within each sample")
    sub_obs[sample] = sub_obs[sample].astype(str)
    sub_obs = sub_obs.drop_duplicates()
    if sub_obs[sample].duplicated().any():
        raise ValueError("design variables must be complete and constant within each sample")

    meta = sub_obs.set_index(sample).copy()
    meta[condition] = meta[condition].astype(str)
    used: list[str] = []
    dropped: list[str] = []
    cov_blocks: list[np.ndarray] = []

    for name in covs:
        col = meta[name]
        if col.nunique(dropna=False) <= 1:
            dropped.append(name)
            continue
        is_cont = False
        if pd.api.types.is_numeric_dtype(col) and not pd.api.types.is_bool_dtype(col):
            num_vals = pd.to_numeric(col, errors="raise").astype(float)
            if not np.isfinite(num_vals).all():
                raise ValueError(f"non-finite covariate values in {name!r}")
            has_frac = not bool(np.all(num_vals == np.floor(num_vals)))
            is_cont = has_frac or col.nunique() >= max(len(meta) - 1, 3)
        if is_cont:
            vals = pd.to_numeric(col, errors="raise").astype(float)
            meta[name] = vals
            cov_blocks.append((vals.to_numpy() - float(vals.mean()))[:, None])
        else:
            if pd.api.types.is_float_dtype(col):
                # Preserve clean integer labels if pandas upcast ints due to NaN in excluded rows
                iv = col.to_numpy(dtype=float)
                meta[name] = pd.Series(iv.astype(int), index=meta.index).astype(str) if np.all(iv == np.floor(iv)) else col.astype(str)
            else:
                meta[name] = col.astype(str)
            dummies = pd.get_dummies(meta[[name]], drop_first=True, dtype=float)
            cov_blocks.append(dummies.to_numpy())
        used.append(name)

    cols_x = [np.ones((len(meta), 1), dtype=float), *cov_blocks, meta[condition].eq(t_str).to_numpy(float)[:, None]]
    X = np.hstack(cols_x)
    if np.linalg.matrix_rank(X) != X.shape[1]:
        raise ValueError(f"confounded or collinear design: {used} + {condition}")
    if len(X) <= X.shape[1]:
        raise ValueError("design has no residual degrees of freedom")
    return meta, X, "~" + " + ".join([*used, condition]), dropped
