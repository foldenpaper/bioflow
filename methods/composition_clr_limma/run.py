"""Sample-level centered log ratios (depth-invariant multiplicative replacement) + limma moderated t."""

from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow.figures import save_plot_data
from bioflow.methods import require_contrast
from bioflow.omics import moderated_t, sample_design
from bioflow.project import table_path

DEFAULTS = dict(
    sample_key="sample",
    condition_key="condition",
    group_key="cell_type",
    covariates=(),
    treated=None,
    reference=None,
    min_reps=2,
    exclude=("Unassigned",),
)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    sample, condition, group_key = p["sample_key"], p["condition_key"], p["group_key"]
    t, r = require_contrast(adata, condition, p["treated"], p["reference"])
    meta, design, formula, dropped = sample_design(adata.obs, sample, condition, t, r, p["covariates"])
    reps = meta[condition].value_counts()
    if p["min_reps"] < 2 or min(int(reps.get(t, 0)), int(reps.get(r, 0))) < p["min_reps"]:
        raise ValueError("at least two biological replicates per condition required")

    excl = {str(x) for x in (p["exclude"] or ())}
    obs_sample = adata.obs[sample].astype(str)
    obs_use = adata.obs.loc[
        obs_sample.isin(meta.index) & ~adata.obs[group_key].astype(str).isin(excl)
    ]
    counts = pd.crosstab(obs_use[sample].astype(str), obs_use[group_key].astype(str)).reindex(
        index=meta.index, fill_value=0
    )
    counts = counts.loc[:, counts.sum(axis=0) > 0]
    totals = counts.sum(axis=1)
    if counts.shape[1] < 2 or totals.eq(0).any():
        raise ValueError("composition needs observed cells in each sample and at least two populations")

    frac = counts.div(totals, axis=0)
    delta = min(0.5 / float(totals.max()), 0.5 / float(counts.shape[1]))
    zero_mask = counts.eq(0)
    n_zeros = zero_mask.sum(axis=1)
    adj = frac.mul(1.0 - n_zeros * delta, axis=0).where(~zero_mask, delta)
    logs = np.log2(adj)
    clr = logs.sub(logs.mean(axis=1), axis=0)

    simplex_df_cap = float((counts.shape[1] - 1) * max(1, design.shape[0] - design.shape[1]))
    result = moderated_t(clr.to_numpy(), design, coef=-1, max_total_df=simplex_df_cap).rename(
        columns={"log2FoldChange": "log2fc_clr"}
    )
    result = result[["log2fc_clr", "stat", "pvalue", "padj"]]
    result.insert(0, "cell_type", counts.columns.astype(str))
    for label, level in (("reference", r), ("treated", t)):
        result[f"mean_frac_{label}"] = frac.loc[meta[condition] == level].mean().values
        result[f"n_samples_{label}"] = int(reps[level])
    result["method"] = "CLR limma moderated t"
    adata.uns["composition_test"] = result
    adata.uns["composition_design"] = {"formula": formula, "dropped_constant": dropped}
    if project is not None:
        result.to_csv(table_path(project, "composition_test"), index=False)
        save_plot_data(result[["cell_type", "log2fc_clr", "padj"]], project, "composition_test")
    return adata
