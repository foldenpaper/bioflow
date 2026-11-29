"""Helpers shared by the proteomics and metabolomics cards: valid-value filter, sample QC
(PCA, correlation flags), limma-style moderated t (Smyth 2004), and their plot data."""
from __future__ import annotations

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
    """Prior df d0 and scale s0^2 from the gene-wise variances (Smyth 2004, limma fitFDist)."""
    ok = (s2 > 0) & np.isfinite(s2) & (df > 0)
    s2, df = s2[ok], df[ok]
    z = np.log(s2)
    e = z - special.digamma(df / 2) + np.log(df / 2)
    emean = e.mean()
    evar = ((e - emean) ** 2).sum() / (len(e) - 1) - special.polygamma(1, df / 2).mean()
    if evar > 0:
        d0 = float(2 * _trigamma_inverse(evar)[0])
        s0 = float(np.exp(emean + special.digamma(d0 / 2) - np.log(d0 / 2)))
    else:
        d0, s0 = np.inf, float(np.exp(emean))
    return d0, s0


def moderated_t(Y: np.ndarray, design: np.ndarray, coef: int) -> pd.DataFrame:
    """Y: samples x features (NaN allowed; such features are fit on their observed samples).

    Returns coef (log2 fold change), t, p, df_total, AveExpr per feature."""
    n, m = Y.shape
    beta = np.full(m, np.nan)
    s2 = np.full(m, np.nan)
    dfr = np.zeros(m)
    unscaled = np.full(m, np.nan)
    patterns = pd.Series([tuple(np.isnan(Y[:, j])) for j in range(m)])
    for pat, idx in patterns.groupby(patterns).groups.items():
        obs = ~np.asarray(pat)
        Xd = design[obs]
        if obs.sum() <= np.linalg.matrix_rank(Xd) or np.linalg.matrix_rank(Xd) < design.shape[1]:
            continue
        cols = np.asarray(list(idx))
        Yo = Y[np.ix_(obs, cols)]
        XtXi = np.linalg.pinv(Xd.T @ Xd)
        B = XtXi @ Xd.T @ Yo
        res = Yo - Xd @ B
        d = obs.sum() - design.shape[1]
        beta[cols] = B[coef]
        s2[cols] = (res ** 2).sum(axis=0) / d
        dfr[cols] = d
        unscaled[cols] = np.sqrt(XtXi[coef, coef])
    d0, s0 = fit_f_dist(s2, dfr)
    post = np.where(np.isinf(d0), s0, (d0 * s0 + dfr * s2) / (d0 + dfr))
    t = beta / (unscaled * np.sqrt(post))
    df_total = np.minimum(dfr + d0, dfr[dfr > 0].sum()) if np.isfinite(d0) else np.full(m, dfr[dfr > 0].sum())
    p = 2 * stats.t.sf(np.abs(t), df_total)
    return pd.DataFrame({"log2FoldChange": beta, "stat": t, "pvalue": p, "padj": bh(p),
                         "AveExpr": np.nanmean(Y, axis=0), "df": df_total, "s2_prior": s0, "d0": d0})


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
