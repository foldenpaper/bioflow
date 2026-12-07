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
        # same call as sc.external.pp.harmony_integrate, which transposes Z_corr; harmonypy >= 2 already
        # returns it cells x PCs, so orient it by shape instead
        import harmonypy
        import numpy as np
        z = np.asarray(harmonypy.run_harmony(adata.obsm["X_pca"].astype(np.float64), adata.obs, key,
                                             random_state=seed).Z_corr)
        adata.obsm["X_pca_harmony"] = z if z.shape[0] == adata.n_obs else z.T


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    _harmony(adata, p["batch_key"], p["seed"])
    sc.pp.neighbors(adata, use_rep="X_pca_harmony", random_state=p["seed"])
    sc.tl.umap(adata, random_state=p["seed"])
    return adata
