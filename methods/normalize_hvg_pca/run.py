"""Log normalization, HVG selection (seurat_v3 on raw counts) and PCA."""
from __future__ import annotations

import scanpy as sc

DEFAULTS = dict(target_sum=1e4, n_top_genes=2000, batch_key="sample", n_comps=30, seed=0)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    if "counts" not in adata.layers:
        raise ValueError("layers['counts'] with raw counts is required (run QC first)")
    n_top = min(p["n_top_genes"], adata.n_vars - 1)
    sc.pp.highly_variable_genes(adata, n_top_genes=n_top, flavor="seurat_v3", layer="counts",
                                batch_key=p["batch_key"] if p["batch_key"] in adata.obs else None)
    sc.pp.normalize_total(adata, target_sum=p["target_sum"])
    sc.pp.log1p(adata)
    n_comps = min(p["n_comps"], int(adata.var.highly_variable.sum()) - 1, adata.n_obs - 1)
    sc.tl.pca(adata, n_comps=n_comps, mask_var="highly_variable", random_state=p["seed"])
    return adata
