"""LIANA consensus ligand-receptor ranking (status: contract). Needs `pip install liana`.
Use resource_name='mouseconsensus' for mouse data."""
from __future__ import annotations

from bioflow.project import table_path

DEFAULTS = dict(groupby="cell_type", resource_name="consensus", expr_prop=0.1, seed=0)


def run(adata, project=None, **params):
    import liana as li
    p = {**DEFAULTS, **params}
    li.mt.rank_aggregate(adata, groupby=p["groupby"], resource_name=p["resource_name"],
                         expr_prop=p["expr_prop"], use_raw=False, verbose=False, seed=p["seed"])
    if project is not None:
        adata.uns["liana_res"].to_csv(table_path(project, "liana"), index=False)
    return adata
