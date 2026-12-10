"""limma-voom differential expression with the authors' R packages (Law et al. 2014), via official.R.

filterByExpr, TMM, voom / voomWithQualityWeights, lmFit, eBayes / treat and topTable run in limma and edgeR; this
file only checks inputs, builds the design and writes the standardized BioFlow DE table (same columns as the
DESeq2 and edgeR cards, so bulk_de_consensus can line the three up). Genes that filterByExpr drops stay in the
table with NA statistics.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

from bioflow import methods, rcall
from bioflow.methods import require_contrast
from bioflow.omics import sample_design

DEFAULTS = dict(
    sample_key="sample",
    condition_key="condition",
    treated=None,
    reference=None,
    covariates=(),
    quality_weights=False,
    robust=False,
    treat_lfc=0.0,
    filter=True,
    alpha=0.05,
    top_genes=8,
    exclude_samples=(),
)


def _load_bulk_helpers():
    p = Path(__file__).resolve().parent.parent / "bulk_deseq2" / "run.py"
    spec = importlib.util.spec_from_file_location("bioflow_bulk_helpers", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    p["treated"], p["reference"] = require_contrast(adata, p["condition_key"], p["treated"], p["reference"])
    bulk_mod = _load_bulk_helpers()
    sub = bulk_mod.subset(adata, p)
    if p["exclude_samples"]:
        require_contrast(sub, p["condition_key"], p["treated"], p["reference"])

    counts_sg = np.asarray(sub.layers["counts"] if "counts" in sub.layers else sub.X)
    if np.any(counts_sg < 0) or not np.allclose(counts_sg, np.round(counts_sg)):
        raise ValueError("limma-voom needs raw integer counts in layers['counts'] (voom models the count "
                         "mean-variance trend itself); for log-scale values use limma_moderated_t")
    sample_ids = sub.obs[p["sample_key"]].astype(str).to_numpy()
    typed_meta, X_design, formula, _dropped = sample_design(
        sub.obs, p["sample_key"], p["condition_key"], p["treated"], p["reference"], p["covariates"]
    )
    row_pos = typed_meta.index.get_indexer(sample_ids)
    design = pd.DataFrame(np.asarray(X_design[row_pos], dtype=float), index=sub.obs_names.astype(str),
                          columns=[f"x{i}" for i in range(X_design.shape[1])])
    genes = sub.var_names.astype(str)
    res = rcall.call(methods.get("bulk_limma_voom"),
                     {"counts": rcall.matrix(counts_sg.T.round(), genes, design.index, dense=True), "design": design},
                     {"filter": bool(p["filter"]), "quality_weights": bool(p["quality_weights"]),
                      "robust": bool(p["robust"]), "treat_lfc": float(p["treat_lfc"] or 0.0)})
    q = res["tables"]["tt"].reindex(genes)
    tab = pd.DataFrame({"gene": genes, "log2FoldChange": q["logFC"].to_numpy(dtype=float),
                        "AveExpr": q["AveExpr"].to_numpy(dtype=float), "stat": q["t"].to_numpy(dtype=float),
                        "pvalue": q["P.Value"].to_numpy(dtype=float)})
    tab["padj"] = q["adj.P.Val"].to_numpy(dtype=float)  # limma topTable BH over the genes filterByExpr kept
    tab.attrs["backend"] = f"limma {res['versions'].get('limma', '?')} voom (R {res['R']})"
    info = {"n_filtered": res["values"].get("n_filtered"), "df_prior": res["values"].get("df_prior"),
            "sample_weights": res["values"].get("sample_weights"), "versions": res["versions"],
            "treat_lfc": float(p["treat_lfc"] or 0.0)}

    reps = sub.obs[p["condition_key"]].astype(str).value_counts()
    tab["n_samples_treated"] = int(reps.get(p["treated"], 0))
    tab["n_samples_reference"] = int(reps.get(p["reference"], 0))
    tab.attrs["design"] = formula
    sub.uns["design"] = formula
    bulk_mod.write_outputs(sub, tab, project, p, name="de_limma_voom")
    adata.uns["bulk_de"] = tab
    adata.uns["limma_voom"] = info
    adata.uns["de_design"] = formula
    return adata
