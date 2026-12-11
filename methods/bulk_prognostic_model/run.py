"""Prognostic gene signature for a survival cohort: LASSO-Cox (glmnet), risk score and high / low groups (survival),
time-dependent ROC (timeROC) and a nomogram with calibration (rms), all in R through official.R. This file picks
the candidate genes, checks the cohort, chooses the evaluation times and writes outputs."""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow import methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    layer=None, genes=None, time_col="time", event_col="event", parts=None, covariates=(), score_col=None,
    cox_padj_cut=0.05, max_genes=200, seed=123, nfolds=10, alpha=1.0, lambda_="lambda.min", type_measure="deviance",
    cutoff=None, times=None, cal_m=None, cal_b=200, min_events=10,
)


def _candidates(adata, p) -> list[str]:
    names = set(adata.var_names.astype(str))
    if p["genes"]:
        genes = [str(g) for g in p["genes"]]
        missing = [g for g in genes if g not in names]
        if missing:
            raise ValueError(f"genes not in the data: {missing[:5]}")
        return genes
    cox = adata.uns.get("survival_cox")
    if cox is None:
        raise ValueError("give genes=[...] or run survival_cox_km first (uns['survival_cox'])")
    cox = pd.DataFrame(cox)
    cox = cox[cox["padj"] < float(p["cox_padj_cut"])].sort_values("padj").head(int(p["max_genes"]))
    return [g for g in cox["feature"].astype(str) if g in names]


def _expression(a, genes, layer):
    if layer is None:
        layer = "vst" if "vst" in a.layers else None
    if layer is not None and layer not in a.layers:
        raise ValueError(f"layer {layer!r} not found")
    M = a[:, genes].layers[layer] if layer else a[:, genes].X
    M = M.toarray() if hasattr(M, "toarray") else M
    return np.asarray(M, dtype=float)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    if "lambda" in params:
        p["lambda_"] = params["lambda"]
    card = methods.get("bulk_prognostic_model")
    on = methods.parts_enabled(card, p["parts"])
    for c in (p["time_col"], p["event_col"]):
        if c not in adata.obs.columns:
            raise ValueError(f"obs['{c}'] missing (give time_col= and event_col=)")
    tt = pd.to_numeric(adata.obs[p["time_col"]], errors="coerce")
    ee = pd.to_numeric(adata.obs[p["event_col"]], errors="coerce")
    ok = (tt.notna() & ee.notna() & (tt >= 0)).to_numpy()
    a = adata[ok]
    tt, ee = tt[ok].to_numpy(dtype=float), ee[ok].to_numpy(dtype=int)
    if not set(np.unique(ee)) <= {0, 1}:
        raise ValueError("event must be 0 (censored) or 1 (event)")
    if int(ee.sum()) < int(p["min_events"]):
        raise ValueError(f"only {int(ee.sum())} events; needs at least {p['min_events']} events for a prognostic model")
    samples = a.obs_names.astype(str)
    sam = pd.DataFrame({"time": tt, "event": ee}, index=samples)
    genes = []
    if "lasso_cox" in on:
        genes = _candidates(a, p)
        if len(genes) < 2:
            raise ValueError(f"only {len(genes)} candidate genes")
    elif p["score_col"]:
        sam["risk_score"] = pd.to_numeric(a.obs[p["score_col"]], errors="coerce").to_numpy()
    else:
        raise ValueError("lasso_cox is off: give score_col= (an obs column holding a risk score)")
    times = p["times"]
    if times is None:   # quartiles of the observed follow-up, as in timeROC's help example (reported)
        times = [float(x) for x in np.quantile(tt[ee == 1] if ee.sum() else tt, [0.25, 0.5, 0.75])]
    times = [float(t) for t in times]
    inp = {"samples": sam}
    if genes:
        inp["expr"] = rcall.matrix(_expression(a, genes, p["layer"]).T, genes, samples, dense=True)
    cov = list(p["covariates"] or [])
    if cov:
        miss = [c for c in cov if c not in a.obs.columns]
        if miss:
            raise ValueError(f"covariates not in obs: {miss}")
        inp["covariates"] = a.obs[cov].copy().set_axis(samples)
    n_events = int(ee.sum())
    cal_m = int(p["cal_m"]) if p["cal_m"] else max(10, len(samples) // 4)
    res = rcall.call(card, inp, {"parts": on, "seed": int(p["seed"]), "nfolds": int(p["nfolds"]),
                                 "alpha": float(p["alpha"]), "lambda": str(p["lambda_"]),
                                 "type_measure": p["type_measure"], "cutoff": p["cutoff"], "times": times,
                                 "cal_m": cal_m, "cal_b": int(p["cal_b"])})
    tb, v = dict(res["tables"]), res.get("values") or {}
    if "lasso_cv" in tb:
        tb["lasso_cv"] = tb["lasso_cv"].assign(lambda_min=v.get("lambda_min"), lambda_1se=v.get("lambda_1se"),
                                               lambda_used=v.get("lambda"))
    out = {}
    for k in ("lasso", "lasso_cv", "lasso_path", "risk", "km", "timeroc", "timeroc_curves", "nomogram_points",
              "nomogram_total", "cph", "calibration"):
        if k in tb:
            t = tb[k].reset_index(drop=True)
            adata.uns[f"pm_{k}"] = t
            out[f"pm_{k}"] = t
    signature = []
    if "lasso" in tb:
        las = tb["lasso"]
        signature = las.loc[las["coef"] != 0, "gene"].astype(str).tolist()
    adata.uns["prognostic_model"] = {
        "parts": on, "n_samples": len(samples), "n_events": n_events, "n_candidates": len(genes),
        "signature": signature, "times": times, "cutoff": v.get("cutoff"), "lambda": v.get("lambda"),
        "logrank_pvalue": v.get("logrank_pvalue"), "hr_high": v.get("hr_high"), "hr_ci_low": v.get("hr_ci_low"),
        "hr_ci_high": v.get("hr_ci_high"), "c_index": v.get("c_index"), "c_index_se": v.get("c_index_se"),
        "backend": ", ".join(f"{k} {x}" for k, x in (res.get("versions") or {}).items())}
    summ = pd.DataFrame([{k: adata.uns["prognostic_model"][k] for k in
                          ("n_samples", "n_events", "cutoff", "logrank_pvalue", "hr_high", "hr_ci_low", "hr_ci_high",
                           "c_index")}])
    out["pm_summary"] = summ
    if project is not None:
        for name, t in out.items():
            t.to_csv(table_path(project, name), index=False)
            save_plot_data(t, project, name)
    return adata
