"""scVI integration (status: contract). Needs `pip install scvi-tools` (`scvi-tools[tpu]` on Colab TPU)."""
from __future__ import annotations

import scanpy as sc

from bioflow.methods import detect_accelerator, tpu_xla_ready

DEFAULTS = dict(batch_key="sample", n_latent=30, max_epochs=None, accelerator=None, seed=0)


def _resolve_scvi_accelerator(requested: str | None = None) -> str:
    if requested:
        return str(requested)
    kind = detect_accelerator()
    if kind == "cuda":
        return "gpu"
    if kind == "tpu" and tpu_xla_ready():
        return "tpu"
    if kind == "mps":
        return "mps"
    return "cpu"


def run(adata, project=None, **params):
    import scvi
    p = {**DEFAULTS, **params}
    scvi.settings.seed = p["seed"]
    accel = _resolve_scvi_accelerator(p["accelerator"])
    bdata = adata[:, adata.var.highly_variable].copy()
    scvi.model.SCVI.setup_anndata(bdata, layer="counts", batch_key=p["batch_key"])
    model = scvi.model.SCVI(bdata, n_latent=p["n_latent"])
    model.train(max_epochs=p["max_epochs"], accelerator=accel)
    adata.obsm["X_scVI"] = model.get_latent_representation()
    adata.uns["scvi_accelerator"] = accel
    sc.pp.neighbors(adata, use_rep="X_scVI", random_state=p["seed"])
    sc.tl.umap(adata, random_state=p["seed"])
    return adata
