"""Pseudobulk (sum per sample x cell type) + PyDESeq2 Wald test, one table per cell type.

The statistical unit is the sample (animal/donor), never the cell. Cell types with fewer
than min_reps samples per group after filtering are skipped and listed in de_skipped.csv.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow.figures import save_plot_data
from bioflow.methods import require_contrast
from bioflow.project import table_path

DEFAULTS = dict(sample_key="sample", group_key="cell_type", condition_key="condition",
                treated=None, reference=None, min_cells=10, min_counts=1000, min_reps=2,
                min_count=10, min_total_count=15, alpha=0.05, top_genes=12,
                exclude=("Unassigned",))


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    p["treated"], p["reference"] = require_contrast(adata, p["condition_key"], p["treated"], p["reference"])
    if "counts" not in adata.layers:
        raise ValueError("layers['counts'] with raw counts is required")
    import decoupler as dc
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats

    pdata = dc.pp.pseudobulk(adata, sample_col=p["sample_key"], groups_col=p["group_key"],
                             layer="counts", mode="sum")
    dc.pp.filter_samples(pdata, min_cells=p["min_cells"], min_counts=p["min_counts"])
    results, skipped = {}, []
    for ct in sorted(pdata.obs[p["group_key"]].unique()):
        if ct in set(p["exclude"] or ()):
            continue
        sub = pdata[pdata.obs[p["group_key"]] == ct].copy()
        reps = sub.obs[p["condition_key"]].value_counts()
        if reps.get(p["treated"], 0) < p["min_reps"] or reps.get(p["reference"], 0) < p["min_reps"]:
            skipped.append({"cell_type": ct, **{f"n_{k}": int(v) for k, v in reps.items()}})
            continue
        dc.pp.filter_by_expr(sub, group=p["condition_key"], min_count=p["min_count"],
                             min_total_count=p["min_total_count"])
        counts = pd.DataFrame(np.asarray(sub.X, dtype=int), index=sub.obs_names, columns=sub.var_names)
        meta = sub.obs[[p["condition_key"]]].astype(str)
        dds = DeseqDataSet(counts=counts, metadata=meta, design=f"~{p['condition_key']}",
                           refit_cooks=True, inference=DefaultInference(n_cpus=1), quiet=True)
        dds.deseq2()
        st = DeseqStats(dds, contrast=[p["condition_key"], p["treated"], p["reference"]],
                        alpha=p["alpha"], quiet=True)
        st.summary()
        res = st.results_df.rename_axis("gene").reset_index()
        res.insert(1, "cell_type", ct)
        res["n_samples_treated"] = int(reps[p["treated"]])
        res["n_samples_reference"] = int(reps[p["reference"]])
        results[ct] = res
        if project is not None:
            safe = str(ct).replace(" ", "_").replace("/", "_")
            res.to_csv(table_path(project, f"de_{safe}"), index=False)
            save_plot_data(res[["gene", "log2FoldChange", "padj"]].dropna(), project, f"volcano_{safe}")
            top = res.dropna(subset=["padj"]).nsmallest(p["top_genes"], "padj")["gene"]
            lib = counts.sum(axis=1)
            logcpm = np.log2(counts[top].div(lib, axis=0) * 1e6 + 1)
            long = logcpm.assign(sample=sub.obs[p["sample_key"]].values,
                                 condition=sub.obs[p["condition_key"]].astype(str).values)
            long = long.melt(id_vars=["sample", "condition"], var_name="gene", value_name="log_cpm")
            save_plot_data(long, project, f"pseudobulk_{safe}")
    if project is not None and skipped:
        pd.DataFrame(skipped).to_csv(table_path(project, "de_skipped"), index=False)
    adata.uns["pseudobulk_de"] = {k: v for k, v in results.items()}
    return adata
