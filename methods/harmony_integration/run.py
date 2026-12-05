"""Harmony integration on PCA. scanpy >= 1.13 has its own `sc.pp.harmony_integrate`;
older scanpy calls harmonypy through `sc.external.pp.harmony_integrate` (`pip install harmonypy`)."""
from __future__ import annotations

import scanpy as sc

DEFAULTS = dict(batch_key="sample", seed=0)


def _harmony(adata, key: str, seed: int) -> None:
    if hasattr(sc.pp, "harmony_integrate"):  # scanpy >= 1.13: rng, writes obsm via out=
        from anndata.acc import A
        sc.pp.harmony_integrate(adata, A.obs[key], use=A.obsm["X_pca"], out=A.obsm["X_pca_harmony"], rng=seed)
    else:
        sc.external.pp.harmony_integrate(adata, key=key, random_state=seed)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    _harmony(adata, p["batch_key"], p["seed"])
    sc.pp.neighbors(adata, use_rep="X_pca_harmony", random_state=p["seed"])
    sc.tl.umap(adata, random_state=p["seed"])
    return adata
