"""Clinical survival analysis: Kaplan-Meier curves, Mantel-Cox log-rank test, and multivariable
Cox proportional-hazards regression (Efron ties) with proportional-hazards time-interaction diagnostics.

Statistical unit is the patient/donor (never cells). Continuous gene/signature predictors are tested
on a continuous 1-SD scale (never optimal-cutpoint p-hacked) with Benjamini-Hochberg FDR correction.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from scipy import sparse

from bioflow import enrich, genes as G
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    time_col=None,
    event_col=None,
    patient_key=None,
    group_col=None,
    reference=None,
    features=None,
    covariates=(),
    ties="efron",
    min_events=5,
    alpha=0.05,
    top_features=15,
)


def _extract_time_event(obs: pd.DataFrame, time_col: str | None, event_col: str | None, min_events: int):
    if not time_col or not event_col:
        raise ValueError("time_col and event_col are required in obs (never guessed implicitly)")
    for c in (time_col, event_col):
        if c not in obs.columns:
            raise ValueError(f"obs['{c}'] missing")
    t = pd.to_numeric(obs[time_col], errors="coerce")
    raw_e = obs[event_col]
    if raw_e.dtype == bool:
        e = raw_e.astype(int)
    else:
        mapped = raw_e.replace({"Dead": 1, "Alive": 0, "DECEASED": 1, "LIVING": 0, "TRUE": 1, "FALSE": 0, "true": 1, "false": 0})
        e = pd.to_numeric(mapped, errors="coerce")
    valid = t.notna() & e.notna()
    if int(valid.sum()) < 6:
        raise ValueError(f"too few complete survival records ({int(valid.sum())})")
    t_v = t.loc[valid].to_numpy(dtype=float)
    e_v = e.loc[valid].to_numpy(dtype=float)
    if np.any(~np.isfinite(t_v)) or np.any(t_v < 0):
        raise ValueError("survival times must be finite and non-negative")
    if not set(np.unique(e_v)).issubset({0.0, 1.0}):
        raise ValueError("event_col must be binary (0 = censored, 1 = event)")
    e_int = e_v.astype(int)
    n_events = int(e_int.sum())
    if n_events < int(min_events):
        raise ValueError(f"needs >= {int(min_events)} observed events for Cox/KM estimation; got {n_events}")
    return valid.to_numpy(dtype=bool), t_v, e_int


def _covariate_matrix(obs_sub: pd.DataFrame, covariates) -> tuple[np.ndarray, list[str]]:
    blocks: list[np.ndarray] = []
    names: list[str] = []
    for cov in covariates or ():
        if cov not in obs_sub.columns:
            raise ValueError(f"covariate obs['{cov}'] missing")
        col = obs_sub[cov]
        if col.isna().any():
            raise ValueError(f"covariate obs['{cov}'] contains missing values")
        if col.nunique() <= 1:
            continue
        if pd.api.types.is_numeric_dtype(col) and not pd.api.types.is_bool_dtype(col) and col.nunique() > 2:
            v = pd.to_numeric(col, errors="raise").to_numpy(dtype=float)
            sd = float(np.std(v, ddof=1))
            blocks.append(((v - float(np.mean(v))) / (sd if sd > 1e-12 else 1.0))[:, None])
            names.append(str(cov))
        else:
            d = pd.get_dummies(col.astype(str), prefix=str(cov), drop_first=True, dtype=float)
            blocks.append(d.to_numpy(dtype=float))
            names.extend(list(d.columns))
    if not blocks:
        return np.empty((len(obs_sub), 0), dtype=float), []
    return np.hstack(blocks), names


def _fit_cox_single(time: np.ndarray, event: np.ndarray, x: np.ndarray, cov_mat: np.ndarray, ties: str) -> dict:
    from statsmodels.duration.hazard_regression import PHReg

    exog = np.column_stack([x, cov_mat]) if cov_mat.shape[1] else x[:, None]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        res = PHReg(time, exog, status=event, ties=ties).fit(disp=False)
    beta = float(res.params[0])
    se = float(res.bse[0])
    z = float(res.tvalues[0]) if np.isfinite(res.tvalues[0]) else (beta / se if se > 0 else 0.0)
    pval = float(res.pvalues[0])
    ci_low = float(np.exp(np.clip(beta - 1.96 * se, -50, 50)))
    ci_high = float(np.exp(np.clip(beta + 1.96 * se, -50, 50)))
    hr = float(np.exp(np.clip(beta, -50, 50)))

    # Proportional-hazards diagnostic: test time-interaction x * log(time + 1)
    ph_pval = np.nan
    try:
        lt = np.log1p(time)
        lt = lt - float(np.mean(lt))
        inter = x * lt
        if np.std(inter) > 1e-10:
            exog_ph = np.column_stack([x, inter, cov_mat]) if cov_mat.shape[1] else np.column_stack([x, inter])
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                res_ph = PHReg(time, exog_ph, status=event, ties=ties).fit(disp=False)
            ph_pval = float(res_ph.pvalues[1])
    except Exception:
        ph_pval = np.nan

    return {
        "log_hr": beta,
        "hr": hr,
        "se": se,
        "ci_low": ci_low,
        "ci_high": ci_high,
        "z": z,
        "pvalue": pval,
        "ph_pvalue": ph_pval,
        "ph_violated": bool(np.isfinite(ph_pval) and ph_pval < 0.05),
    }


def _km_curves(time: np.ndarray, event: np.ndarray, labels: np.ndarray) -> pd.DataFrame:
    from statsmodels.duration.survfunc import SurvfuncRight

    rows = []
    for grp in pd.unique(labels):
        m = labels == grp
        if int(m.sum()) < 2:
            continue
        sf = SurvfuncRight(time[m], event[m])
        rows.append({"group": str(grp), "time": 0.0, "survival": 1.0, "ci_low": 1.0, "ci_high": 1.0,
                     "n_at_risk": int(m.sum()), "n_events": 0})
        lcb, ucb = sf.simultaneous_cb() if len(sf.surv_times) >= 3 else (np.full_like(sf.surv_prob, np.nan), np.full_like(sf.surv_prob, np.nan))
        for t_i, s_i, nr_i, ne_i, lo_i, hi_i in zip(
            sf.surv_times, sf.surv_prob, sf.n_risk, sf.n_events, lcb, ucb
        ):
            rows.append({
                "group": str(grp),
                "time": float(t_i),
                "survival": float(s_i),
                "ci_low": float(np.clip(lo_i, 0.0, 1.0)) if np.isfinite(lo_i) else np.nan,
                "ci_high": float(np.clip(hi_i, 0.0, 1.0)) if np.isfinite(hi_i) else np.nan,
                "n_at_risk": int(nr_i),
                "n_events": int(ne_i),
            })
    return pd.DataFrame(rows)


def run(adata, project=None, **params):
    from statsmodels.duration.survfunc import survdiff

    p = {**DEFAULTS, **params}
    if p["patient_key"]:
        if p["patient_key"] not in adata.obs.columns:
            raise ValueError(f"obs['{p['patient_key']}'] missing")
        if adata.obs[p["patient_key"]].duplicated().any():
            raise ValueError(
                f"duplicate entries in obs['{p['patient_key']}']: aggregate to one row per patient/donor "
                "before survival analysis (no pseudoreplication)"
            )
    valid_mask, time, event = _extract_time_event(adata.obs, p["time_col"], p["event_col"], int(p["min_events"]))
    sub = adata[valid_mask].copy()
    cov_mat, cov_names = _covariate_matrix(sub.obs, p["covariates"])

    cox_rows: list[dict] = []
    km_df = pd.DataFrame()
    logrank_p = np.nan

    if p["group_col"] is not None:
        gcol = p["group_col"]
        if gcol not in sub.obs.columns:
            raise ValueError(f"obs['{gcol}'] missing")
        gvals = sub.obs[gcol].astype(str).to_numpy()
        levels = list(dict.fromkeys(gvals))
        if len(levels) < 2:
            raise ValueError(f"obs['{gcol}'] needs at least 2 groups")
        ref = str(p["reference"]) if p["reference"] is not None else sorted(levels)[0]
        if ref not in set(levels):
            raise ValueError(f"reference {ref!r} not found in obs['{gcol}'] (levels: {levels})")
        km_df = _km_curves(time, event, gvals)
        try:
            _, logrank_p = survdiff(time, event, gvals)
            logrank_p = float(logrank_p)
        except Exception:
            logrank_p = np.nan
        for lv in [x for x in sorted(levels) if x != ref]:
            keep = np.isin(gvals, [ref, lv])
            if int(event[keep].sum()) < int(p["min_events"]):
                continue
            x_bin = (gvals[keep] == lv).astype(float)
            stats_d = _fit_cox_single(time[keep], event[keep], x_bin, cov_mat[keep], str(p["ties"]))
            cox_rows.append({
                "feature": f"{gcol}:{lv}_vs_{ref}",
                "kind": "group",
                "scale": f"{lv} vs {ref}",
                "n_samples": int(keep.sum()),
                "n_events": int(event[keep].sum()),
                "logrank_pvalue": logrank_p if len(levels) == 2 else np.nan,
                **stats_d,
            })

    feats = p["features"]
    if feats is None and p["group_col"] is None:
        if sub.n_vars == 0:
            raise ValueError("pass group_col and/or features for survival_cox_km")
        feats = list(sub.var_names)
    if feats:
        lookup = G.build_data_lookup(sub.var_names)
        X_mat = sub.X.toarray() if sparse.issparse(sub.X) else np.asarray(sub.X, dtype=float)
        var_pos = {str(g): idx for idx, g in enumerate(sub.var_names)}
        for f_name in feats:
            fn = str(f_name)
            if fn in sub.obs.columns and pd.api.types.is_numeric_dtype(sub.obs[fn]):
                vec = pd.to_numeric(sub.obs[fn], errors="coerce").to_numpy(dtype=float)
            else:
                resolved = fn if fn in var_pos else G.resolve_symbol(fn, lookup)
                if resolved is None or resolved not in var_pos:
                    continue
                vec = np.asarray(X_mat[:, var_pos[resolved]], dtype=float).ravel()
            ok = np.isfinite(vec)
            if int(ok.sum()) < 6 or int(event[ok].sum()) < int(p["min_events"]):
                continue
            sd = float(np.std(vec[ok], ddof=1))
            if sd <= 1e-10:
                continue
            z_vec = (vec[ok] - float(np.mean(vec[ok]))) / sd
            try:
                stats_d = _fit_cox_single(time[ok], event[ok], z_vec, cov_mat[ok], str(p["ties"]))
            except Exception:
                continue
            cox_rows.append({
                "feature": fn,
                "kind": "continuous_1sd",
                "scale": "per 1 SD",
                "n_samples": int(ok.sum()),
                "n_events": int(event[ok].sum()),
                "logrank_pvalue": np.nan,
                **stats_d,
            })

    if not cox_rows:
        raise ValueError("no estimable survival contrasts or continuous features")

    cox_df = pd.DataFrame(cox_rows)
    cox_df["padj"] = enrich.bh(cox_df["pvalue"].to_numpy(dtype=float))
    cox_df["covariates"] = "+".join(cov_names) if cov_names else "unadjusted"
    cox_df = cox_df.sort_values(["padj", "pvalue"]).reset_index(drop=True)

    if km_df.empty and len(cox_df):
        top_feat = str(cox_df.iloc[0]["feature"])
        if top_feat in sub.obs.columns and pd.api.types.is_numeric_dtype(sub.obs[top_feat]):
            v_top = pd.to_numeric(sub.obs[top_feat], errors="coerce").to_numpy(dtype=float)
        else:
            lookup = G.build_data_lookup(sub.var_names)
            resolved = top_feat if top_feat in set(sub.var_names) else G.resolve_symbol(top_feat, lookup)
            X_mat = sub.X.toarray() if sparse.issparse(sub.X) else np.asarray(sub.X, dtype=float)
            v_top = np.asarray(X_mat[:, list(sub.var_names).index(resolved)], dtype=float).ravel()
        med = float(np.nanmedian(v_top))
        strata = np.where(v_top >= med, f"{top_feat} >= median", f"{top_feat} < median")
        km_df = _km_curves(time, event, strata)

    adata.uns["survival_cox"] = cox_df
    adata.uns["survival_km"] = km_df
    if project is not None:
        cox_df.to_csv(table_path(project, "survival_cox"), index=False)
        if not km_df.empty:
            km_df.to_csv(table_path(project, "survival_km"), index=False)
            save_plot_data(km_df, project, "survival_km")
        hr_plot = cox_df.head(int(p["top_features"]))[["feature", "hr", "ci_low", "ci_high", "pvalue", "padj", "ph_violated"]]
        save_plot_data(hr_plot, project, "survival_hr")
    return adata
