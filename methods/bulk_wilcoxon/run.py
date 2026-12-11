"""Gene-wise Wilcoxon rank-sum DE for large cohorts, run in R as Li et al. 2022 published it (official.R):
edgeR filterByExpr + TMM CPM, stats::wilcox.test, p.adjust(BH). Output columns match bulk_deseq2; genes that
filterByExpr drops stay in the table with NA statistics. stat = signed normal score of the two-sided P value
(sign of W - n1 n2 / 2), so GSEA can rank by it."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

from bioflow import methods, rcall
from bioflow.methods import require_contrast

DEFAULTS = dict(sample_key="sample", condition_key="condition", treated=None, reference=None,
                top_genes=8, exclude_samples=(), layer="counts", filter=True)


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
    from scipy.stats import norm

    counts = p["layer"] in sub.layers
    X = np.asarray(sub.layers[p["layer"]] if counts else sub.X, dtype=float)  # log2 abundances when not counts
    genes = sub.var_names.astype(str)
    samples = pd.DataFrame({"condition": sub.obs[p["condition_key"]].astype(str).to_numpy()},
                           index=sub.obs_names.astype(str))
    res = rcall.call(methods.get("bulk_wilcoxon"),
                     {"values": rcall.matrix(X.T, genes, samples.index, dense=True), "samples": samples},
                     {"treated": p["treated"], "reference": p["reference"], "counts": bool(counts),
                      "filter": bool(p["filter"])})
    q = res["tables"]["res"].reindex(genes)
    n1, n2 = int(res["values"]["n1"]), int(res["values"]["n2"])
    pv = q["pvalue"].to_numpy(dtype=float)
    # in-house numerics (declared in verify.yaml): the P value as a signed normal score, for ranking only
    z = norm.isf(pv / 2) * np.sign(q["W"].to_numpy(dtype=float) - n1 * n2 / 2)
    tab = pd.DataFrame({"gene": genes, "baseMean": q["baseMean"].to_numpy(dtype=float),
                        "log2FoldChange": q["log2FoldChange"].to_numpy(dtype=float), "stat": z, "pvalue": pv,
                        "padj": q["padj"].to_numpy(dtype=float),  # R p.adjust(fdr) over the genes kept
                        "n_samples_treated": n1, "n_samples_reference": n2})
    tab.attrs["backend"] = f"R stats wilcox.test + edgeR {res['versions'].get('edgeR', '?')} (R {res['R']})"
    if counts:
        h.write_outputs(sub, tab, project, p)
        adata.uns["bulk_de"] = tab
    else:
        from bioflow import omics
        omics.de_outputs(sub, tab, project, p["sample_key"], p["condition_key"], top=p["top_genes"])
        adata.uns["de"] = tab
    adata.uns["wilcoxon"] = {"n_filtered": res["values"].get("n_filtered"), "versions": res["versions"]}
    adata.uns["de_design"] = "Wilcoxon rank-sum, two-sided (Li et al. 2022: TMM CPM, BH)"
    return adata
