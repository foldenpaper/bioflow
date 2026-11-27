"""Harmony integration on PCA (status: contract). Needs `pip install harmonypy`."""
from __future__ import annotations

import scanpy as sc

DEFAULTS = dict(batch_key="sample", seed=0)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    sc.external.pp.harmony_integrate(adata, key=p["batch_key"], random_state=p["seed"])
    sc.pp.neighbors(adata, use_rep="X_pca_harmony", random_state=p["seed"])
    sc.tl.umap(adata, random_state=p["seed"])
    return adata
