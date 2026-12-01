"""Gene-wise Wilcoxon rank-sum on CPM, BH-adjusted; output columns match bulk_deseq2."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

from bioflow.enrich import bh
from bioflow.methods import require_contrast

DEFAULTS = dict(sample_key="sample", condition_key="condition", treated=None, reference=None,
                top_genes=8, exclude_samples=(), layer="counts", normalize="cpm")


def _deseq_helpers():
    f = Path(__file__).resolve().parent.parent / "bulk_deseq2" / "run.py"
    spec = importlib.util.spec_from_file_location("bioflow_bulk_deseq2_helpers", f)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    p["treated"], p["reference"] = require_contrast(adata, p["condition_key"], p["treated"], p["reference"])
    h = _deseq_helpers()
    sub = h.subset(adata, p)
    if p["exclude_samples"]:
        require_contrast(sub, p["condition_key"], p["treated"], p["reference"])
    from scipy.stats import mannwhitneyu, norm

    counts = p["layer"] in sub.layers
    X = np.asarray(sub.layers[p["layer"]] if counts else sub.X, dtype=float)
    if not counts:  # proteomics / metabolomics: log2 abundances in .X
        p["normalize"] = None
    if p["normalize"] == "cpm":
        X = X / X.sum(axis=1, keepdims=True) * 1e6
    cond = sub.obs[p["condition_key"]].astype(str).values
    a, b = X[cond == p["treated"]], X[cond == p["reference"]]
    u, pv = mannwhitneyu(a, b, axis=0, alternative="two-sided", method="asymptotic")
    z = norm.isf(pv / 2) * np.sign(u - len(a) * len(b) / 2)
    if p["normalize"] == "cpm":
        lfc = np.log2((a.mean(0) + 0.5) / (b.mean(0) + 0.5))
    else:  # already log scale (proteomics, metabolomics)
        lfc = a.mean(0) - b.mean(0)
    res = pd.DataFrame({"gene": sub.var_names, "baseMean": X.mean(0), "log2FoldChange": lfc,
                        "stat": z, "pvalue": pv, "padj": bh(pv),
                        "n_samples_treated": len(a), "n_samples_reference": len(b)})
    if counts:
        h.write_outputs(sub, res, project, p)
        adata.uns["bulk_de"] = res
    else:
        from bioflow import omics
        omics.de_outputs(sub, res, project, p["sample_key"], p["condition_key"], top=p["top_genes"])
        adata.uns["de"] = res
    adata.uns["de_design"] = "Wilcoxon rank-sum, two-sided"
    return adata
