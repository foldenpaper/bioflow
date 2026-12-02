"""Linear model per feature + empirical-Bayes moderated t (limma eBayes), treated vs reference."""
from __future__ import annotations

import numpy as np

from bioflow.methods import require_contrast

DEFAULTS = dict(sample_key="sample", condition_key="condition", treated=None, reference=None,
                covariates=(), exclude_samples=(), top_genes=8)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    p["treated"], p["reference"] = require_contrast(adata, p["condition_key"], p["treated"], p["reference"])
    from bioflow import omics
    cond = adata.obs[p["condition_key"]].astype(str)
    keep = cond.isin([p["treated"], p["reference"]]) & \
        ~adata.obs[p["sample_key"]].astype(str).isin(set(map(str, p["exclude_samples"] or ())))
    sub = adata[keep.values].copy()
    if p["exclude_samples"]:
        require_contrast(sub, p["condition_key"], p["treated"], p["reference"])
    meta, design, formula, _dropped = omics.sample_design(
        sub.obs, p["sample_key"], p["condition_key"], p["treated"], p["reference"], p["covariates"]
    )
    sample_to_obs = dict(zip(sub.obs[p["sample_key"]].astype(str), sub.obs_names, strict=True))
    sub = sub[[sample_to_obs[s] for s in meta.index]].copy()
    cond = sub.obs[p["condition_key"]].astype(str)
    res = omics.moderated_t(np.asarray(sub.X, dtype=float), design, coef=-1)
    res.insert(0, "gene", sub.var_names.astype(str))
    reps = cond.value_counts()
    res["n_samples_treated"] = int(reps.get(p["treated"], 0))
    res["n_samples_reference"] = int(reps.get(p["reference"], 0))
    if "imputed" in sub.layers:  # how much of each hit rests on imputed values
        imp = np.asarray(sub.layers["imputed"], dtype=bool)
        res["pct_imputed_treated"] = (100 * imp[(cond == p["treated"]).values].mean(0)).round(0)
        res["pct_imputed_reference"] = (100 * imp[(cond == p["reference"]).values].mean(0)).round(0)
    omics.de_outputs(sub, res, project, p["sample_key"], p["condition_key"], top=p["top_genes"])
    adata.uns["de"] = res
    adata.uns["de_design"] = f"{formula} (limma moderated t)"
    return adata
