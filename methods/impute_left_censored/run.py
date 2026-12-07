"""Left-censored imputation of log2 values: MinProb with imputeLCMD (default) or half-minimum.

MinProb is imputeLCMD::impute.MinProb run in R via official.R (tune.sigma = `width`, its default 1).
Half-minimum is plain arithmetic (lowest observed value per feature minus 1 on the log2 scale).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow import methods, rcall

DEFAULTS = dict(method="minprob", q=0.01, width=1.0, seed=0)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    adata = adata.copy()
    L = np.asarray(adata.X, dtype=float).copy()
    miss = np.isnan(L)
    if p["method"] == "minprob":
        feats = [f"f{j}" for j in range(L.shape[1])]
        samples = [str(s) for s in adata.obs_names]
        res = rcall.call(methods.get("impute_left_censored"),
                         {"X": pd.DataFrame(L.T, index=feats, columns=samples)},
                         {"q": float(p["q"]), "tune_sigma": float(p["width"]), "seed": int(p["seed"])})
        L = res["tables"]["imputed"].reindex(index=feats, columns=samples).to_numpy(dtype=float).T
    elif p["method"] == "halfmin":  # per feature: half of the lowest observed value (log2: minus 1)
        mins = np.nanmin(L, axis=0)
        L = np.where(miss, (mins - 1)[None, :], L)
    else:
        raise ValueError("method must be minprob or halfmin")
    adata.layers["imputed"] = miss
    adata.X = L
    adata.uns["imputation"] = {"method": p["method"], "pct_imputed": round(float(100 * miss.mean()), 2)}
    return adata
