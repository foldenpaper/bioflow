"""Linear model per feature + empirical-Bayes moderated t (limma eBayes), treated vs reference."""
from __future__ import annotations

import numpy as np
import pandas as pd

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
    cond = sub.obs[p["condition_key"]].astype(str)
    cols = [np.ones(sub.n_obs), (cond == p["treated"]).astype(float).values]
    used = []
    for c in p["covariates"] or ():
        if c not in sub.obs or sub.obs[c].nunique() < 2:
            continue
        lv = sub.obs[c].astype(str)
        if not all(set(cond[lv == x]) == {p["treated"], p["reference"]} for x in lv.unique()):
            continue  # nested in the condition: would be confounded
        for x in sorted(lv.unique())[1:]:
            cols.append((lv == x).astype(float).values)
        used.append(c)
    design = np.column_stack(cols)
    res = omics.moderated_t(np.asarray(sub.X, dtype=float), design, coef=1)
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
    adata.uns["de_design"] = "~" + " + ".join([*used, p["condition_key"]]) + " (limma moderated t)"
    return adata
