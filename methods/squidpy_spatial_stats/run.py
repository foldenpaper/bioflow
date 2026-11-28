"""Spatial neighbors, Moran's I spatially variable genes and cluster neighborhood enrichment."""
from __future__ import annotations

import inspect

import pandas as pd
import squidpy as sq

from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(coord_type="grid", n_neighs=6, cluster_key="leiden", n_perms=100, seed=0,
                genes=None, library_key=None)


def _seed(func, seed):
    """squidpy >= 1.8 renames `seed` to `rng`; pass whichever the installed version accepts."""
    params = inspect.signature(func).parameters
    return {"rng": seed} if "rng" in params else {"seed": seed}


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    if "spatial" not in adata.obsm:
        raise ValueError("obsm['spatial'] coordinates are required")
    # library_key keeps several sections apart: no neighbor edges across sections
    lib = p["library_key"]
    if lib is None and "library_id" in adata.obs and adata.obs["library_id"].nunique() > 1:
        lib = "library_id"
    kw = {"library_key": lib} if lib else {}
    if lib:
        adata.obs[lib] = adata.obs[lib].astype("category")
    sq.gr.spatial_neighbors(adata, coord_type=p["coord_type"], n_neighs=p["n_neighs"], **kw)
    genes = p["genes"]
    if genes is None:
        genes = (adata.var_names[adata.var.highly_variable].tolist()
                 if "highly_variable" in adata.var else adata.var_names.tolist())
    sq.gr.spatial_autocorr(adata, mode="moran", genes=genes, n_perms=p["n_perms"],
                           n_jobs=1, **_seed(sq.gr.spatial_autocorr, p["seed"]))
    sq.gr.nhood_enrichment(adata, cluster_key=p["cluster_key"], n_perms=p["n_perms"],
                           n_jobs=1, show_progress_bar=False, **_seed(sq.gr.nhood_enrichment, p["seed"]))
    if project is not None:
        adata.uns["moranI"].rename_axis("gene").reset_index().to_csv(
            table_path(project, "spatial_moran"), index=False)
        cats = adata.obs[p["cluster_key"]].cat.categories
        z = pd.DataFrame(adata.uns[f"{p['cluster_key']}_nhood_enrichment"]["zscore"], index=cats, columns=cats)
        z.to_csv(table_path(project, "nhood_enrichment_z"))
        save_plot_data(z, project, "nhood_enrichment_z")
        xy = pd.DataFrame(adata.obsm["spatial"], columns=["x", "y"], index=adata.obs_names)
        xy[p["cluster_key"]] = adata.obs[p["cluster_key"]].values
        for c in ("sample", "condition"):
            if c in adata.obs:
                xy[c] = adata.obs[c].values
        save_plot_data(xy, project, "spatial_clusters")
    return adata
