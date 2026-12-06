"""Scrublet doublet detection per sample (benchmark in card.yaml).

v2: small samples get fewer principal components and more simulated doublets. Scrublet's defaults
(30 PCs, 2 simulated doublets per cell) suit samples of thousands of cells; with a few hundred cells
30 PCs fit noise and 2x simulated doublets give a sparse reference, so the doublet scores of real
doublets and singlets overlap. From 1,000 cells per sample up the defaults are used unchanged.
"""
from __future__ import annotations

import numpy as np
import scanpy as sc

DEFAULTS = dict(sample_key="sample", remove=True, seed=0, n_prin_comps="auto", sim_doublet_ratio="auto")
SMALL_SAMPLE = 1000  # cells per sample below which the small-sample settings apply


def settings(n_cells: int, n_prin_comps="auto", sim_doublet_ratio="auto") -> dict:
    """Scrublet settings for a sample of `n_cells` cells (median over samples)."""
    small = n_cells < SMALL_SAMPLE
    if n_prin_comps == "auto":
        n_prin_comps = int(np.clip(n_cells // 30, 10, 30)) if small else 30
    if sim_doublet_ratio == "auto":
        sim_doublet_ratio = 5.0 if small else 2.0
    return {"n_prin_comps": int(n_prin_comps), "sim_doublet_ratio": float(sim_doublet_ratio)}


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    per_sample = adata.obs[p["sample_key"]].value_counts()
    used = settings(int(per_sample.median()), p["n_prin_comps"], p["sim_doublet_ratio"])
    sc.pp.scrublet(adata, batch_key=p["sample_key"], random_state=p["seed"], **used)
    adata.uns["doublet_scrublet"] = {**used, "median_cells_per_sample": int(per_sample.median())}
    if p["remove"]:
        adata = adata[~adata.obs.predicted_doublet].copy()
    return adata
