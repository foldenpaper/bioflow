"""CellTypist annotation (status: contract). Needs `pip install celltypist`.
Input: log1p of counts normalized to 10,000."""
from __future__ import annotations

DEFAULTS = dict(model="Immune_All_Low.pkl", majority_voting=True)


def run(adata, project=None, **params):
    import celltypist
    from celltypist import models
    p = {**DEFAULTS, **params}
    models.download_models(model=[p["model"]])
    pred = celltypist.annotate(adata, model=p["model"], majority_voting=p["majority_voting"])
    return pred.to_adata()
