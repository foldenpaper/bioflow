"""Clinical survival analysis with Therneau's R package survival (via official.R): Kaplan-Meier curves
(survfit, log-log CI), log-rank test (survdiff), multivariable Cox regression (coxph, Efron ties) and the
Grambsch-Therneau proportional-hazards test (cox.zph). This file only builds predictors and writes tables.

Statistical unit is the patient/donor (never cells). Continuous gene/signature predictors are tested
on a continuous 1-SD scale (never optimal-cutpoint p-hacked) with Benjamini-Hochberg FDR correction.
"""
from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from scipy import sparse

from bioflow import genes as G, methods, rcall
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


def _r(inputs: dict, ties: str) -> dict:
    return rcall.call(methods.get("survival_cox_km"), inputs, {"ties": ties})


def _cov_frame(cov_mat: np.ndarray, rows) -> pd.DataFrame | None:
    if not cov_mat.shape[1]:
        return None
    return pd.DataFrame(cov_mat, index=rows, columns=[f"c{i}" for i in range(cov_mat.shape[1])])


def _km_curves(time: np.ndarray, event: np.ndarray, labels: np.ndarray, ties: str = "efron"):
    """KM curves and the log-rank p over the groups (groups with < 2 records dropped)."""
    labels = np.asarray(labels).astype(str)
    keep = np.isin(labels, [g for g, n in pd.Series(labels).value_counts().items() if n >= 2])
    if len(set(labels[keep])) < 2:
        return pd.DataFrame(), np.nan
    res = _r({"surv": pd.DataFrame({"time": time[keep], "event": event[keep], "group": labels[keep]})}, ties)
    km = res["tables"]["km"].reset_index(drop=True)
    km["group"] = km["group"].astype(str)
    return km, float(res["values"].get("logrank_pvalue", np.nan))


def run(adata, project=None, **params):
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

    tests: list[tuple[np.ndarray, dict]] = []
    km_df = pd.DataFrame()
    logrank_p = km_p = np.nan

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
        km_df, logrank_p = _km_curves(time, event, gvals, str(p["ties"]))
        km_p = logrank_p
        for lv in [x for x in sorted(levels) if x != ref]:
            keep = np.isin(gvals, [ref, lv])
            if int(event[keep].sum()) < int(p["min_events"]):
                continue
            x_bin = np.where(keep, (gvals == lv).astype(float), np.nan)
            tests.append((x_bin, {
                "feature": f"{gcol}:{lv}_vs_{ref}",
                "kind": "group",
                "scale": f"{lv} vs {ref}",
                "n_samples": int(keep.sum()),
                "n_events": int(event[keep].sum()),
                "logrank_pvalue": logrank_p if len(levels) == 2 else np.nan,
            }))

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
            z_full = np.full(len(vec), np.nan)
            z_full[ok] = (vec[ok] - float(np.mean(vec[ok]))) / sd
            tests.append((z_full, {
                "feature": fn,
                "kind": "continuous_1sd",
                "scale": "per 1 SD",
                "n_samples": int(ok.sum()),
                "n_events": int(event[ok].sum()),
                "logrank_pvalue": np.nan,
            }))

    cox_rows: list[dict] = []
    if tests:
        rows = sub.obs_names.astype(str)
        T = pd.DataFrame({f"t{i}": x for i, (x, _) in enumerate(tests)}, index=rows)
        inputs = {"surv": pd.DataFrame({"time": time, "event": event}, index=rows), "tests": T}
        cf = _cov_frame(cov_mat, rows)
        if cf is not None:
            inputs["covariates"] = cf
        cox = _r(inputs, str(p["ties"]))["tables"].get("cox", pd.DataFrame())
        for i, (_, meta) in enumerate(tests):
            if f"t{i}" not in cox.index:
                continue
            r = cox.loc[f"t{i}"]
            ph = float(r["ph_pvalue"]) if pd.notna(r["ph_pvalue"]) else np.nan
            cox_rows.append({**meta, "log_hr": float(r["log_hr"]), "hr": float(r["hr"]), "se": float(r["se"]),
                             "ci_low": float(r["ci_low"]), "ci_high": float(r["ci_high"]), "z": float(r["z"]),
                             "pvalue": float(r["pvalue"]), "padj": float(r["padj"]), "ph_pvalue": ph,
                             "ph_violated": bool(np.isfinite(ph) and ph < 0.05)})

    if not cox_rows:
        raise ValueError("no estimable survival contrasts or continuous features")

    cox_df = pd.DataFrame(cox_rows)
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
        km_df, km_p = _km_curves(time, event, strata, str(p["ties"]))

    adata.uns["survival_cox"] = cox_df
    adata.uns["survival_km"] = km_df
    if project is not None:
        cox_df.to_csv(table_path(project, "survival_cox"), index=False)
        if not km_df.empty:
            km_df.to_csv(table_path(project, "survival_km"), index=False)
            save_plot_data(km_df, project, "survival_km")
            save_plot_data(pd.DataFrame([{"logrank_pvalue": km_p}]), project, "survival_km_logrank")
        hr_plot = cox_df.head(int(p["top_features"]))[["feature", "hr", "ci_low", "ci_high", "pvalue", "padj", "ph_violated"]]
        save_plot_data(hr_plot, project, "survival_hr")
    return adata
