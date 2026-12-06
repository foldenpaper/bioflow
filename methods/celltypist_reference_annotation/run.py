"""CellTypist annotation (status: contract). Needs `pip install celltypist`.
Input: log1p of counts normalized to 10,000."""
from __future__ import annotations

DEFAULTS = dict(model=None, majority_voting=True)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    if not p["model"]:
        raise ValueError(
            "model is required: pass a tissue- and species-matched CellTypist model name "
            "(e.g. 'Immune_All_Low.pkl')"
        )
    from bioflow import methods
    if methods._is_integer_counts(adata.X):
        raise ValueError(
            "CellTypist expects log1p_1e4 normalized expression in .X (run normalize_total + log1p first); "
            "got raw integer counts"
        )
    import celltypist
    from celltypist import models
    models.download_models(model=[p["model"]])
    pred = celltypist.annotate(adata, model=p["model"], majority_voting=p["majority_voting"])
    return pred.to_adata()
