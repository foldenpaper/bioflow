"""LIANA consensus ligand-receptor ranking. Needs `pip install liana`.
Pass resource_name (e.g. 'consensus' or 'mouseconsensus'), organism ('human'/'mouse'),
or resource: a DataFrame with ligand and receptor columns (a custom or curated list)."""
from __future__ import annotations

from bioflow.project import table_path

DEFAULTS = dict(groupby="cell_type", resource_name=None, organism=None, resource=None, expr_prop=0.1, seed=0)


def _resolve_resource(resource_name, organism) -> str:
    if resource_name is not None and str(resource_name).strip() and str(resource_name).strip().lower() != "auto":
        return str(resource_name).strip()
    if organism is not None and str(organism).strip():
        base = str(organism).strip().lower().split("(")[0].strip()
        if base in ("human", "homo sapiens"):
            return "consensus"
        if base in ("mouse", "mus musculus"):
            return "mouseconsensus"
        raise ValueError(f"no built-in LIANA resource for organism {organism!r}; pass resource_name explicitly")
    raise ValueError("pass resource_name (e.g. 'consensus' or 'mouseconsensus') or organism ('human'/'mouse')")


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    if p["resource"] is not None:
        src = dict(resource=p["resource"][["ligand", "receptor"]])
    else:  # refuse before importing liana, so a missing resource is reported even without the package
        src = dict(resource_name=_resolve_resource(p["resource_name"], p["organism"]))
    import liana as li
    li.mt.rank_aggregate(adata, groupby=p["groupby"], **src,
                         expr_prop=p["expr_prop"], use_raw=False, verbose=False, seed=p["seed"])
    if project is not None:
        adata.uns["liana_res"].to_csv(table_path(project, "liana"), index=False)
    return adata
