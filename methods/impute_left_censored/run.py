"""Left-censored imputation of log2 values: MinProb (default) or half-minimum."""
from __future__ import annotations

import numpy as np

DEFAULTS = dict(method="minprob", q=0.01, width=0.3, seed=0)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    adata = adata.copy()
    L = np.asarray(adata.X, dtype=float).copy()
    miss = np.isnan(L)
    rng = np.random.default_rng(p["seed"])
    if p["method"] == "minprob":  # per sample: N(q-quantile, width x sd of the feature-wise sd)
        sd = np.nanmedian(np.nanstd(L, axis=0))
        for i in range(L.shape[0]):
            m = miss[i]
            if m.any():
                L[i, m] = rng.normal(np.nanquantile(L[i], p["q"]), p["width"] * sd, m.sum())
    elif p["method"] == "halfmin":  # per feature: half of the lowest observed value (log2: minus 1)
        mins = np.nanmin(L, axis=0)
        L = np.where(miss, (mins - 1)[None, :], L)
    else:
        raise ValueError("method must be minprob or halfmin")
    adata.layers["imputed"] = miss
    adata.X = L
    adata.uns["imputation"] = {"method": p["method"], "pct_imputed": round(float(100 * miss.mean()), 2)}
    return adata
