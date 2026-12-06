"""Pseudobulk (sum per sample x cell type) + PyDESeq2 Wald test, one table per cell type.

The statistical unit is the sample (animal/donor), never the cell. Cell types with fewer
than min_reps samples per group or non-estimable cell-type designs after filtering are skipped
and listed in de_skipped.csv.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow.figures import save_plot_data
from bioflow.methods import default_n_cpus, require_contrast
from bioflow.omics import sample_design
from bioflow.project import table_path

DEFAULTS = dict(sample_key="sample", group_key="cell_type", condition_key="condition",
                treated=None, reference=None, min_cells=10, min_counts=1000, min_reps=2,
                min_count=10, min_total_count=15, alpha=0.05, top_genes=12,
                covariates=(), exclude=("Unassigned",), n_cpus=None, shrink_lfc=True)


def run(adata, project=None, **params):
    import warnings
    p = {**DEFAULTS, **params}
    p["treated"], p["reference"] = require_contrast(adata, p["condition_key"], p["treated"], p["reference"])
    if "counts" not in adata.layers:
        raise ValueError("layers['counts'] with raw counts is required")
    import decoupler as dc
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats

    sample, condition = p["sample_key"], p["condition_key"]
    contrast = [p["treated"], p["reference"]]
    meta, _, _, _ = sample_design(adata.obs, sample, condition, *contrast, p["covariates"])
    selected = adata[adata.obs[sample].astype(str).isin(meta.index)].copy()
    pdata = dc.pp.pseudobulk(selected, sample_col=sample, groups_col=p["group_key"],
                             layer="counts", mode="sum")
    dc.pp.filter_samples(pdata, min_cells=p["min_cells"], min_counts=p["min_counts"])
    designs, results, skipped = {}, {}, []
    for ct in sorted(pdata.obs[p["group_key"]].unique()):
        if ct in set(p["exclude"] or ()):
            continue
        sub = pdata[pdata.obs[p["group_key"]] == ct].copy()
        reps = sub.obs[condition].astype(str).value_counts()
        if reps.get(p["treated"], 0) < p["min_reps"] or reps.get(p["reference"], 0) < p["min_reps"]:
            skipped.append({"cell_type": ct, **{f"n_{k}": int(v) for k, v in reps.items()}})
            continue
        sub_samples = sub.obs[sample].astype(str)
        metadata = meta.loc[sub_samples].reset_index()
        metadata.index = sub.obs_names
        try:
            typed_meta, _, formula, dropped = sample_design(metadata, sample, condition, *contrast, p["covariates"])
        except ValueError as err:
            skipped.append({"cell_type": ct, **{f"n_{k}": int(v) for k, v in reps.items()}, "reason": str(err)})
            continue
        typed_meta = typed_meta.loc[sub_samples].copy()
        typed_meta.index = sub.obs_names
        typed_meta[condition] = pd.Categorical(
            typed_meta[condition].astype(str), categories=[str(p["reference"]), str(p["treated"])]
        )
        dc.pp.filter_by_expr(sub, group=condition, min_count=p["min_count"],
                             min_total_count=p["min_total_count"])
        counts = pd.DataFrame(np.asarray(sub.X, dtype=int), index=sub.obs_names, columns=sub.var_names)
        designs[str(ct)] = {"formula": formula, "dropped_constant": dropped}
        workers = default_n_cpus(p["n_cpus"], n_features=counts.shape[1])
        dds = DeseqDataSet(counts=counts, metadata=typed_meta, design=formula,
                           refit_cooks=True, inference=DefaultInference(n_cpus=workers), quiet=True)
        dds.deseq2()
        st = DeseqStats(dds, contrast=[condition, p["treated"], p["reference"]],
                        alpha=p["alpha"], quiet=True)
        st.summary()
        raw_df = st.results_df.copy()
        res = raw_df.rename_axis("gene").reset_index()
        if p.get("shrink_lfc", True):
            try:
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore")
                    st.lfc_shrink()
                res["log2FC_shrunk"] = st.results_df["log2FoldChange"].reindex(raw_df.index).to_numpy()
                res["lfcSE_shrunk"] = st.results_df["lfcSE"].reindex(raw_df.index).to_numpy()
            except Exception:
                pass
        res.insert(1, "cell_type", ct)
        res["n_samples_treated"] = int(reps[p["treated"]])
        res["n_samples_reference"] = int(reps[p["reference"]])
        res["design"] = formula
        results[ct] = res
        if project is not None:
            safe = str(ct).replace(" ", "_").replace("/", "_")
            res.to_csv(table_path(project, f"de_{safe}"), index=False)
            save_plot_data(res[["gene", "log2FoldChange", "padj"]].dropna(), project, f"volcano_{safe}")
            top = res.dropna(subset=["padj"]).nsmallest(p["top_genes"], "padj")["gene"]
            lib = counts.sum(axis=1)
            logcpm = np.log2(counts[top].div(lib, axis=0) * 1e6 + 1)
            long = logcpm.assign(sample=sub.obs[sample].values,
                                 condition=sub.obs[condition].astype(str).values)
            long = long.melt(id_vars=["sample", "condition"], var_name="gene", value_name="log_cpm")
            save_plot_data(long, project, f"pseudobulk_{safe}")
    if project is not None and skipped:
        pd.DataFrame(skipped).to_csv(table_path(project, "de_skipped"), index=False)
    adata.uns["pseudobulk_design"] = designs
    adata.uns["de_design"] = "; ".join(sorted({v["formula"] for v in designs.values()}))
    if project is not None and designs:
        pd.DataFrame.from_dict(designs, orient="index").rename_axis("cell_type").to_csv(table_path(project, "de_design"))
    adata.uns["pseudobulk_de"] = {k: v for k, v in results.items()}
    return adata
