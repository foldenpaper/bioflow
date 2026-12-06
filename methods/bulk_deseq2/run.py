"""PyDESeq2 Wald test, treated vs reference, optional covariates (e.g. batch) in the design."""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow.figures import save_plot_data
from bioflow.methods import default_n_cpus, require_contrast
from bioflow.project import table_path

DEFAULTS = dict(sample_key="sample", condition_key="condition", treated=None, reference=None,
                covariates=(), alpha=0.05, top_genes=8, exclude_samples=(), n_cpus=None, shrink_lfc=True)


def write_outputs(adata, res, project, p, name="de"):
    """Shared by the bulk DE cards: table, volcano data, top genes per sample."""
    adata.uns["bulk_de"] = res
    if project is None:
        return
    res.to_csv(table_path(project, name), index=False)
    save_plot_data(res[["gene", "log2FoldChange", "padj"]].dropna(), project, "volcano")
    sig = res.dropna(subset=["padj"]).sort_values("padj")
    top = list(sig["gene"].head(p["top_genes"]))
    lc = pd.DataFrame(adata.layers["log_cpm"] if "log_cpm" in adata.layers else
                      np.log2(adata.layers["counts"] / adata.layers["counts"].sum(1, keepdims=True) * 1e6 + 1),
                      index=adata.obs_names, columns=adata.var_names)[top]
    long = lc.assign(sample=adata.obs[p["sample_key"]].astype(str).values,
                     condition=adata.obs[p["condition_key"]].astype(str).values)
    save_plot_data(long.melt(id_vars=["sample", "condition"], var_name="gene", value_name="log_cpm"),
                   project, "top_genes")


def subset(adata, p):
    keep = ~adata.obs[p["sample_key"]].astype(str).isin(set(map(str, p["exclude_samples"] or ())))
    keep &= adata.obs[p["condition_key"]].astype(str).isin([p["treated"], p["reference"]])
    return adata[keep.values].copy()


def run(adata, project=None, **params):
    import warnings
    p = {**DEFAULTS, **params}
    p["treated"], p["reference"] = require_contrast(adata, p["condition_key"], p["treated"], p["reference"])
    sub = subset(adata, p)
    if p["exclude_samples"]:
        require_contrast(sub, p["condition_key"], p["treated"], p["reference"])
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.default_inference import DefaultInference
    from pydeseq2.ds import DeseqStats

    counts = pd.DataFrame(np.asarray(sub.layers["counts"]).round().astype(int), index=sub.obs_names,
                          columns=sub.var_names)
    from bioflow.omics import sample_design

    typed_meta, _, design, _dropped = sample_design(
        sub.obs, p["sample_key"], p["condition_key"], p["treated"], p["reference"], p["covariates"]
    )
    meta = typed_meta.loc[sub.obs[p["sample_key"]].astype(str).values].copy()
    meta.index = sub.obs_names
    meta[p["condition_key"]] = pd.Categorical(
        meta[p["condition_key"]].astype(str), categories=[str(p["reference"]), str(p["treated"])]
    )
    workers = default_n_cpus(p["n_cpus"], n_features=counts.shape[1])
    dds = DeseqDataSet(counts=counts, metadata=meta, design=design, refit_cooks=True,
                       inference=DefaultInference(n_cpus=workers), quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=[p["condition_key"], p["treated"], p["reference"]], alpha=p["alpha"],
                    quiet=True)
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
    reps = sub.obs[p["condition_key"]].astype(str).value_counts()
    res["n_samples_treated"] = int(reps.get(p["treated"], 0))
    res["n_samples_reference"] = int(reps.get(p["reference"], 0))
    res.attrs["design"] = design
    sub.uns["design"] = design
    write_outputs(sub, res, project, p)
    adata.uns["bulk_de"] = res
    adata.uns["de_design"] = design
    return adata
