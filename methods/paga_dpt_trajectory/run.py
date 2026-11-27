"""PAGA + diffusion pseudotime within one lineage (status: contract).
root_group: the cluster label (in groups_key) that holds the biologically defined start."""
from __future__ import annotations

import numpy as np
import scanpy as sc

DEFAULTS = dict(groups_key="leiden", root_group=None)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    if p["root_group"] is None:
        raise ValueError("root_group is required; state how it was chosen in the report")
    sc.tl.paga(adata, groups=p["groups_key"])
    sc.pl.paga(adata, plot=False)
    sc.tl.umap(adata, init_pos="paga")
    sc.tl.diffmap(adata)
    adata.uns["iroot"] = int(np.flatnonzero(adata.obs[p["groups_key"]] == p["root_group"])[0])
    sc.tl.dpt(adata)
    return adata
