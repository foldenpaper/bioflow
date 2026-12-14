"""Adaptive per-sample MAD QC for sc/snRNA-seq. Expects raw counts in .X."""
from __future__ import annotations

import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import median_abs_deviation

from bioflow import provenance
from bioflow.project import table_path

DEFAULTS = dict(sample_key="sample", nmads=5, nmads_mt=3, max_pct_mt="auto", min_cells_per_gene=3,
                mt_prefixes=("MT-", "mt-"), auto_mt_floor=10.0, auto_mt_ceiling=50.0,
                warn_removed_frac=0.3)
# max_pct_mt="auto" (default since v0.17.1): cap = median + 3 MAD of mt % over all cells, clipped to
# [floor, ceiling]; pass a number (e.g. 5.0 for nuclei) only when the tissue is known. A fixed 8 % cap
# removed every healthy cell of an mt-rich tissue in the sc_qc_mt_rich_tissue benchmark.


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
    cap = p["max_pct_mt"]
    if cap == "auto":  # tissues differ (colon epithelium, hepatocytes sit at 20-50 %): read the data
        mt = adata.obs.pct_counts_mt
        cap = float(np.clip(np.median(mt) + 3 * median_abs_deviation(mt), p["auto_mt_floor"],
                            p["auto_mt_ceiling"]))
        provenance.note_runtime_param("max_pct_mt", round(cap, 4), source="data:median_plus_3mad", project=project)
    flags = []
    for _, idx in adata.obs.groupby(p["sample_key"], observed=True).groups.items():
        o = adata.obs.loc[idx]
        flags.append(_outlier(o.log1p_total_counts, p["nmads"])
                     | _outlier(o.log1p_n_genes_by_counts, p["nmads"])
                     | _outlier(o.pct_counts_in_top_20_genes, p["nmads"])
                     | _outlier(o.pct_counts_mt, p["nmads_mt"])
                     | (o.pct_counts_mt > cap))
    adata.obs["qc_outlier"] = pd.concat(flags).reindex(adata.obs_names).astype(bool)
    summary = (adata.obs.groupby(p["sample_key"], observed=True)["qc_outlier"]
               .agg(n_cells_before="size", n_removed="sum").reset_index())
    summary["n_cells_after"] = summary.n_cells_before - summary.n_removed
    summary["median_pct_mt"] = (adata.obs.groupby(p["sample_key"], observed=True)["pct_counts_mt"]
                                .median().round(1).values)
    summary["max_pct_mt_used"] = round(cap, 1)
    big_loss = summary.n_removed > p["warn_removed_frac"] * summary.n_cells_before
    # auto cap pinned at the ceiling: the tissue is mt-rich or the sample is stressed; a sample whose
    # own median sits near the cap is the one to question, not the threshold
    high_mt = (p["max_pct_mt"] == "auto") & (cap >= p["auto_mt_ceiling"]) & \
        (summary.median_pct_mt > 0.6 * cap)
    summary["flag"] = np.select([big_loss & high_mt, big_loss, high_mt],
                                ["check: large loss, high mt", "check: large loss", "check: high mt"], "")
    if (summary["flag"] != "").any():
        import warnings
        warnings.warn("QC removes more than "
                      f"{p['warn_removed_frac']:.0%} of cells in {list(summary.loc[summary.flag != '', p['sample_key']])}; "
                      "check the mt distribution and thresholds before going on")
    if project is not None:
        summary.to_csv(table_path(project, "qc_summary"), index=False)
    adata = adata[~adata.obs.qc_outlier].copy()
    sc.pp.filter_genes(adata, min_cells=p["min_cells_per_gene"])
    adata.layers["counts"] = adata.X.copy()
    adata.uns["qc_summary"] = summary
    return adata
