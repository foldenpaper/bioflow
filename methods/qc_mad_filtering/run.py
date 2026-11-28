"""Adaptive per-sample MAD QC for sc/snRNA-seq. Expects raw counts in .X."""
from __future__ import annotations

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import median_abs_deviation

from bioflow.project import table_path

DEFAULTS = dict(sample_key="sample", nmads=5, nmads_mt=3, max_pct_mt=8.0, min_cells_per_gene=3,
                mt_prefixes=("MT-", "mt-"))


def _outlier(x: pd.Series, n: float) -> pd.Series:
    med, mad = np.median(x), median_abs_deviation(x)
    return (x < med - n * mad) | (x > med + n * mad)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    adata.var["mt"] = adata.var_names.str.startswith(tuple(p["mt_prefixes"]))
    if not adata.var["mt"].any():  # prefixes are case-sensitive and match nothing silently
        import warnings
        warnings.warn(f"no mitochondrial genes match {p['mt_prefixes']}; mt filter does nothing")
    # ribosomal and hemoglobin fractions are recorded (not filtered), as in the scverse QC skill
    up = adata.var_names.str.upper()
    adata.var["ribo"] = up.str.startswith(("RPS", "RPL"))
    adata.var["hb"] = up.str.contains(r"^HB[^(P|E|S)]", regex=True)
    sc.pp.calculate_qc_metrics(adata, qc_vars=["mt", "ribo", "hb"], percent_top=[20], log1p=True,
                               inplace=True)
    flags = []
    for _, idx in adata.obs.groupby(p["sample_key"], observed=True).groups.items():
        o = adata.obs.loc[idx]
        flags.append(_outlier(o.log1p_total_counts, p["nmads"])
                     | _outlier(o.log1p_n_genes_by_counts, p["nmads"])
                     | _outlier(o.pct_counts_in_top_20_genes, p["nmads"])
                     | _outlier(o.pct_counts_mt, p["nmads_mt"])
                     | (o.pct_counts_mt > p["max_pct_mt"]))
    adata.obs["qc_outlier"] = pd.concat(flags).reindex(adata.obs_names).astype(bool)
    summary = (adata.obs.groupby(p["sample_key"], observed=True)["qc_outlier"]
               .agg(n_cells_before="size", n_removed="sum").reset_index())
    summary["n_cells_after"] = summary.n_cells_before - summary.n_removed
    if project is not None:
        summary.to_csv(table_path(project, "qc_summary"), index=False)
    adata = adata[~adata.obs.qc_outlier].copy()
    sc.pp.filter_genes(adata, min_cells=p["min_cells_per_gene"])
    adata.layers["counts"] = adata.X.copy()
    adata.uns["qc_summary"] = summary
    return adata
