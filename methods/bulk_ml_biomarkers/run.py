"""Diagnostic biomarker genes for two groups: LASSO (glmnet), random forest, SVM-RFE (caret) and ROC (pROC),
all in R through official.R. This file picks the candidate genes, applies the selection rules (LASSO non-zero
coefficients, top random-forest importance, caret's chosen predictors), takes the consensus and writes outputs.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow import methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    layer="vst", genes=None, condition_key="condition", treated=None, reference=None, parts=None,
    padj_cut=0.05, lfc_cut=1.0, max_genes=200, seed=123, nfolds=10, alpha=1.0, lambda_="lambda.min",
    type_measure="deviance", ntree=500, rf_top=10, rf_by="MeanDecreaseGini", rfe_sizes=(2, 4, 6, 8, 10, 15, 20),
    min_per_group=5,
)
SELECTORS = ("lasso", "rf", "svm_rfe")


def _candidates(adata, p, treated: str | None = None, reference: str | None = None) -> list[str]:
    if p["genes"]:
        genes = [str(g) for g in p["genes"]]
        missing = [g for g in genes if g not in set(adata.var_names.astype(str))]
        if missing:
            raise ValueError(f"genes not in the data: {missing[:5]}")
        return genes
    de = adata.uns.get("bulk_de")
    if isinstance(de, dict):
        key = f"{treated}_vs_{reference}"
        de = de.get(key) if key in de else (next(iter(de.values())) if len(de) == 1 else None)
    if not isinstance(de, pd.DataFrame):
        raise ValueError("give genes=[...] or run a DE card first (uns['bulk_de'])")
    de = de.dropna(subset=["padj"])
    de = de[(de["padj"] < float(p["padj_cut"])) & (de["log2FoldChange"].abs() >= float(p["lfc_cut"]))]
    de = de.sort_values("padj").head(int(p["max_genes"]))
    return [g for g in de["gene"].astype(str) if g in set(adata.var_names.astype(str))]


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    if "lambda" in params:
        p["lambda_"] = params["lambda"]
    card = methods.get("bulk_ml_biomarkers")
    on = methods.parts_enabled(card, p["parts"])
    ck = p["condition_key"]
    cond = adata.obs[ck].astype(str)
    levels = list(pd.unique(cond))
    treated, reference = p["treated"], p["reference"]
    if treated is None or reference is None:
        if len(levels) != 2:
            raise ValueError(f"give treated= and reference= ({ck} has levels {levels})")
        if treated is None and reference is None:
            reference, treated = levels
        elif treated is None:
            treated = next(x for x in levels if x != reference)
        else:
            reference = next(x for x in levels if x != treated)
    keep = cond.isin([treated, reference]).to_numpy()
    a = adata[keep]
    n = a.obs[ck].astype(str).value_counts()
    if min(n.get(treated, 0), n.get(reference, 0)) < int(p["min_per_group"]):
        raise ValueError(f"needs at least {p['min_per_group']} samples per group for cross-validated selection; "
                         f"got {dict(n)}")
    genes = _candidates(a, p, treated=treated, reference=reference)
    if len(genes) < 2:
        raise ValueError(f"only {len(genes)} candidate genes")
    if p["layer"] in a.layers:
        X = np.asarray(a[:, genes].layers[p["layer"]], dtype=float)
    elif p["layer"] == "vst" and "log_cpm" in a.layers:
        X = np.asarray(a[:, genes].layers["log_cpm"], dtype=float)
    else:
        raise ValueError(f"layer {p['layer']!r} not found (run bulk_qc_filter for layers['vst'])")
    samples = a.obs_names.astype(str)
    inp = {"expr": rcall.matrix(X.T, genes, samples, dense=True),
           "samples": pd.DataFrame({"group": a.obs[ck].astype(str).to_numpy()}, index=samples)}
    base = {"treated": treated, "reference": reference, "seed": int(p["seed"]), "nfolds": int(p["nfolds"]),
            "alpha": float(p["alpha"]), "lambda": str(p["lambda_"]), "type_measure": p["type_measure"],
            "ntree": int(p["ntree"]), "rfe_sizes": [int(s) for s in p["rfe_sizes"]], "roc_genes": []}
    sel_parts = [x for x in on if x in SELECTORS]
    res = rcall.call(card, inp, {**base, "parts": sel_parts}) if sel_parts else {"tables": {}, "values": {}}
    tb, chosen = dict(res["tables"]), {}
    if "lasso" in tb:
        las = tb["lasso"].reset_index(drop=True)
        chosen["lasso"] = las.loc[las["coef"] != 0, "gene"].astype(str).tolist()
    if "rf" in tb:
        rf = tb["rf"].reset_index(drop=True).sort_values(p["rf_by"], ascending=False)
        tb["rf"] = rf
        chosen["rf"] = rf["gene"].astype(str).head(int(p["rf_top"])).tolist()
    if "svm_rfe" in tb:
        chosen["svm_rfe"] = tb["svm_rfe"]["gene"].astype(str).tolist()
    if chosen:
        consensus = [g for g in genes if all(g in set(v) for v in chosen.values())]
    else:
        consensus = list(genes)   # roc only: every given gene
    sets = pd.DataFrame([(g, k) for k, v in chosen.items() for g in v], columns=["gene", "method"])
    if "roc" in on and consensus:
        r2 = rcall.call(card, inp, {**base, "parts": ["roc"], "roc_genes": consensus})
        tb.update(r2["tables"])
        res.setdefault("versions", {}).update(r2.get("versions") or {})
    vv = res.get("values") or {}
    if "lasso_cv" in tb:   # chosen lambdas travel with the CV curve so the figure can mark them
        tb["lasso_cv"] = tb["lasso_cv"].assign(lambda_min=vv.get("lambda_min"), lambda_1se=vv.get("lambda_1se"),
                                               lambda_used=vv.get("lambda"))
    out = {}
    for k in ("lasso", "lasso_cv", "lasso_path", "rf", "svm_rfe_curve", "roc", "roc_curves"):
        if k in tb:
            t = tb[k].reset_index(drop=True)
            adata.uns[f"ml_{k}"] = t
            out[f"ml_{k}"] = t
    adata.uns["ml_selected"] = sets
    out["ml_selected"] = sets
    expr = pd.DataFrame(X[:, [genes.index(g) for g in consensus]], index=samples, columns=consensus)
    expr = expr.rename_axis("sample").reset_index().melt(id_vars="sample", var_name="gene", value_name="expression")
    expr["condition"] = expr["sample"].map(dict(zip(samples, a.obs[ck].astype(str))))
    out["ml_consensus_expression"] = expr
    v = res.get("values") or {}
    adata.uns["ml_biomarkers"] = {"parts": on, "treated": treated, "reference": reference, "n_candidates": len(genes),
                                  "selected": {k: len(x) for k, x in chosen.items()}, "consensus": consensus,
                                  "lambda": v.get("lambda"), "rf_oob_error": v.get("rf_oob_error"),
                                  "backend": ", ".join(f"{k} {x}" for k, x in (res.get("versions") or {}).items())}
    if project is not None:
        for name, t in out.items():
            t.to_csv(table_path(project, name), index=False)
            save_plot_data(t, project, name)
    return adata
