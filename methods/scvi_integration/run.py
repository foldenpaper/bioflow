"""scVI integration (status: contract). Needs `pip install scvi-tools`, GPU runtime recommended."""
from __future__ import annotations

import scanpy as sc

DEFAULTS = dict(batch_key="sample", n_latent=30, max_epochs=None, seed=0)


def run(adata, project=None, **params):
    import scvi
    p = {**DEFAULTS, **params}
    scvi.settings.seed = p["seed"]
    bdata = adata[:, adata.var.highly_variable].copy()
    scvi.model.SCVI.setup_anndata(bdata, layer="counts", batch_key=p["batch_key"])
    model = scvi.model.SCVI(bdata, n_latent=p["n_latent"])
    model.train(max_epochs=p["max_epochs"])
    adata.obsm["X_scVI"] = model.get_latent_representation()
    sc.pp.neighbors(adata, use_rep="X_scVI", random_state=p["seed"])
    sc.tl.umap(adata, random_state=p["seed"])
    return adata
