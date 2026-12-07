"""edgeR quasi-likelihood F-test with the authors' R package (Chen, Lun & Smyth 2016), via official.R.

TMM, filterByExpr, estimateDisp, glmQLFit(robust) and glmQLFTest run in edgeR; this file only checks inputs,
builds the design and writes the standardized BioFlow DE table and volcano plot_data. Genes that filterByExpr
drops are kept in the table with NA statistics so every tested gene list matches the input.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

from bioflow import enrich, methods, rcall
from bioflow.methods import require_contrast
from bioflow.omics import sample_design

DEFAULTS = dict(
    sample_key="sample",
    condition_key="condition",
    treated=None,
    reference=None,
    covariates=(),
    robust=True,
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

    counts_sg = np.asarray(sub.layers["counts"])
    if np.any(counts_sg < 0) or not np.allclose(counts_sg, np.round(counts_sg)):
        raise ValueError("layers['counts'] must contain non-negative integer counts")
    sample_ids = sub.obs[p["sample_key"]].astype(str).to_numpy()
    typed_meta, X_design, formula, _dropped = sample_design(
        sub.obs, p["sample_key"], p["condition_key"], p["treated"], p["reference"], p["covariates"]
    )
    row_pos = typed_meta.index.get_indexer(sample_ids)
    design = pd.DataFrame(np.asarray(X_design[row_pos], dtype=float), index=sub.obs_names.astype(str),
                          columns=[f"x{i}" for i in range(X_design.shape[1])])
    genes = sub.var_names.astype(str)
    res = rcall.call(methods.get("bulk_edger_qlf"),
                     {"counts": rcall.matrix(counts_sg.T.round(), genes, design.index, dense=True), "design": design},
                     {"robust": bool(p["robust"]), "filter": bool(p["filter"])})
    q = res["tables"]["qlf"].reindex(genes)
    tab = pd.DataFrame({"gene": genes, "log2FoldChange": q["logFC"].to_numpy(dtype=float),
                        "logCPM": q["logCPM"].to_numpy(dtype=float), "qlf_F": q["F"].to_numpy(dtype=float),
                        "pvalue": q["PValue"].to_numpy(dtype=float)})
    tab["stat"] = np.sign(tab["log2FoldChange"]) * np.sqrt(np.maximum(tab["qlf_F"], 0.0))
    tested = tab["pvalue"].notna().to_numpy()
    padj = np.full(len(tab), np.nan)
    padj[tested] = enrich.bh(tab.loc[tested, "pvalue"].to_numpy(dtype=float))
    tab["padj"] = padj
    tab.attrs["backend"] = f"edgeR {res['versions'].get('edgeR', '?')} (R {res['R']})"
    sub.uns["edger"] = {"common_dispersion": res["values"].get("common_dispersion"),
                        "n_filtered": res["values"].get("n_filtered"), "versions": res["versions"]}

    reps = sub.obs[p["condition_key"]].astype(str).value_counts()
    tab["n_samples_treated"] = int(reps.get(p["treated"], 0))
    tab["n_samples_reference"] = int(reps.get(p["reference"], 0))
    tab.attrs["design"] = formula
    sub.uns["design"] = formula
    bulk_mod.write_outputs(sub, tab, project, p)
    adata.uns["bulk_de"] = tab
    adata.uns["de_design"] = formula
    return adata
