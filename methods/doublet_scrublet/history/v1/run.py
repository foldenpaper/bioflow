"""Scrublet doublet detection per sample (status: contract; benchmark in card.yaml)."""
from __future__ import annotations

import scanpy as sc

DEFAULTS = dict(sample_key="sample", remove=True, seed=0)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    sc.pp.scrublet(adata, batch_key=p["sample_key"], random_state=p["seed"])
    if p["remove"]:
        adata = adata[~adata.obs.predicted_doublet].copy()
    return adata
