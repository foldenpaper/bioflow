"""Faceted multi-signature & multi-method group boxplot (Liu et al. 2024 Fig. 1e style).

Computes clean non-regression group statistics (Wilcoxon rank-sum / Welch t-test + AUROC)
on explicit signature score columns in `adata.obs`, persists provenance-tracked `plot_data`
and tables, and renders publication figures via `bioflow.plots.faceted_group_boxplot`.

A figure helper, not a method card (moved out of methods/ on 2026-12-05): call
`bioflow.plots.faceted_boxplot(adata, project, group_key=..., score_cols=[...])`.
Source layout: Liu Y et al., Nat Commun 15, 7713 (2024), Fig. 1e (doi 10.1038/s41467-024-52153-4).
"""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, ttest_ind

from . import enrich, plots, provenance
from .figures import save_plot_data
from .project import grouped, table_path

DEFAULTS = dict(
    group_key=None,
    score_cols=None,
    method_scores=None,
    row_key=None,
    group_order=None,
    group_labels=None,
    row_order=None,
    reference=None,
    feature_labels=None,
    test="wilcoxon",
    ylabel=None,
    title=None,
    figure_name=None,
    palette_key=None,
    box_width=0.34,
    figsize=None,
    ref_line=None,
    show_auroc=False,
    prefix="faceted_boxplot",
    save_plot=True,
)


def _normalize_score_specs(obs_cols: pd.Index, score_cols, method_scores, title: str | None, ylabel: str | None):
    """Resolve explicit `score_cols` (single method) or `method_scores` (1+ methods) against obs."""
    if method_scores is not None:
        if not isinstance(method_scores, dict) or not method_scores:
            raise ValueError("method_scores must be a non-empty dict {method_name: [cols] | {feature: col}}")
        specs = []
        base_features = None
        for m_name, m_spec in method_scores.items():
            m_str = str(m_name).strip()
            if not m_str:
                raise ValueError("method_scores keys cannot be empty")
            if isinstance(m_spec, (list, tuple)):
                if not m_spec:
                    raise ValueError(f"method_scores[{m_str!r}] cannot be empty")
                cols_map = {str(c): str(c) for c in m_spec}
            elif isinstance(m_spec, dict):
                if not m_spec:
                    raise ValueError(f"method_scores[{m_str!r}] cannot be empty")
                cols_map = {str(k): str(v) for k, v in m_spec.items()}
            else:
                raise ValueError(f"method_scores[{m_str!r}] must be a list or {{feature: col}} dict")

            if base_features is None:
                base_features = list(cols_map.keys())
            elif set(cols_map.keys()) != set(base_features):
                raise ValueError(
                    f"method_scores[{m_str!r}] features {list(cols_map.keys())} do not match {base_features}"
                )
            y_lbl = ylabel if (len(method_scores) == 1 and ylabel) else ("Score" if len(method_scores) > 1 else f"{m_str} score")
            specs.append({"method": m_str, "cols": {f: cols_map[f] for f in base_features}, "ylabel": y_lbl})
        return specs, base_features

    if score_cols is None:
        raise ValueError("Pass either score_cols or method_scores explicitly (missing required score columns)")
    if isinstance(score_cols, (list, tuple)):
        if not score_cols:
            raise ValueError("score_cols cannot be empty")
        cols_map = {str(c): str(c) for c in score_cols}
    elif isinstance(score_cols, dict):
        if not score_cols:
            raise ValueError("score_cols cannot be empty")
        cols_map = {str(k): str(v) for k, v in score_cols.items()}
    else:
        raise ValueError("score_cols must be a non-empty list/tuple or {feature: col} dict")

    m_label = str(title).strip() if title else "Score"
    y_lbl = ylabel or (f"{m_label} score" if title else "Score")
    features = list(cols_map.keys())
    return [{"method": m_label, "cols": cols_map, "ylabel": y_lbl}], features


def _compute_stats(
    scores_df: pd.DataFrame,
    specs: list[dict],
    features: list[str],
    group_key: str,
    groups: list[str],
    ref_group: str,
    row_key: str | None,
    rows: list[str],
    test: str,
) -> pd.DataFrame:
    """Compute non-regression Wilcoxon/Welch-t + AUROC stats across strata and features."""
    other_groups = [g for g in groups if g != ref_group]
    row_list = list(rows) + (["combined"] if row_key is not None and len(rows) > 1 else [])
    out_rows = []

    for spec in specs:
        m_name = spec["method"]
        m_cols = spec["cols"]
        for r_val in row_list:
            sub = scores_df if (row_key is None or r_val == "combined") else scores_df[scores_df[row_key].astype(str) == r_val]
            g_arr = sub[group_key].astype(str).to_numpy()
            for feat in features:
                col = m_cols[feat]
                vals = sub[col].to_numpy(dtype=np.float64)
                v_ref = vals[g_arr == ref_group]
                v_ref = v_ref[np.isfinite(v_ref)]
                for trt in other_groups:
                    v_trt = vals[g_arr == trt]
                    v_trt = v_trt[np.isfinite(v_trt)]
                    n1, n0 = int(v_trt.size), int(v_ref.size)
                    if n1 < 1 or n0 < 1:
                        raise ValueError(
                            f"Need >= 1 finite observation in both {trt!r} and {ref_group!r} "
                            f"(row={r_val!r}, feature={feat!r})"
                        )
                    med1, med0 = float(np.median(v_trt)), float(np.median(v_ref))
                    iqr1 = float(np.subtract(*np.percentile(v_trt, [75, 25])))
                    iqr0 = float(np.subtract(*np.percentile(v_ref, [75, 25])))
                    mean1, mean0 = float(np.mean(v_trt)), float(np.mean(v_ref))
                    var1 = float(np.var(v_trt, ddof=1)) if n1 > 1 else 0.0
                    var0 = float(np.var(v_ref, ddof=1)) if n0 > 1 else 0.0
                    denom = max(n1 + n0 - 2, 1)
                    pooled = float(np.sqrt(((max(n1 - 1, 0)) * var1 + (max(n0 - 1, 0)) * var0) / denom))
                    cohens_d = float((mean1 - mean0) / pooled) if pooled > 0 else 0.0

                    mw = mannwhitneyu(v_trt, v_ref, alternative="two-sided")
                    u_stat = float(mw.statistic)
                    auroc = float(u_stat / (n1 * n0))
                    if test == "wilcoxon":
                        pval = float(mw.pvalue)
                    else:
                        if n1 >= 2 and n0 >= 2 and (var1 > 0 or var0 > 0):
                            tres = ttest_ind(v_trt, v_ref, equal_var=False, alternative="two-sided")
                            pval = float(tres.pvalue) if np.isfinite(tres.pvalue) else 1.0
                        else:
                            pval = 1.0

                    out_rows.append({
                        "method": m_name,
                        "row": r_val,
                        "feature": feat,
                        "treated": trt,
                        "reference": ref_group,
                        "test": test,
                        "n_treated": n1,
                        "n_reference": n0,
                        "median_treated": med1,
                        "median_reference": med0,
                        "iqr_treated": iqr1,
                        "iqr_reference": iqr0,
                        "delta_median": float(med1 - med0),
                        "cohens_d": cohens_d,
                        "u_stat": u_stat,
                        "auroc": auroc,
                        "pvalue": pval,
                    })

    stats_df = pd.DataFrame(out_rows)
    stats_df["fdr_bh"] = np.nan
    for (_, _, _), idx in stats_df.groupby(["method", "row", "treated"]).groups.items():
        stats_df.loc[idx, "fdr_bh"] = enrich.bh(stats_df.loc[idx, "pvalue"].to_numpy())
    return stats_df


def run(adata, project=None, **params):
    """Validate inputs, compute non-regression group statistics, write plot_data, and render boxed facets."""
    p = {**DEFAULTS, **params}

    group_key = p["group_key"]
    if not group_key or not isinstance(group_key, str):
        raise ValueError("group_key is required (name of grouping column in adata.obs)")
    if group_key not in adata.obs.columns:
        raise ValueError(f"group_key {group_key!r} not found in adata.obs")

    test = str(p["test"]).lower()
    if test not in ("wilcoxon", "ttest"):
        raise ValueError(f"test must be 'wilcoxon' or 'ttest', got {p['test']!r}")

    specs, features = _normalize_score_specs(
        adata.obs.columns, p["score_cols"], p["method_scores"], p["title"], p["ylabel"]
    )
    all_score_cols = []
    for spec in specs:
        for feat in features:
            col = spec["cols"][feat]
            if col not in adata.obs.columns:
                raise ValueError(f"Score column {col!r} not found in adata.obs")
            arr = pd.to_numeric(adata.obs[col], errors="coerce").to_numpy(dtype=float)
            if not np.isfinite(arr).any():
                raise ValueError(f"Score column {col!r} contains no finite numeric values")
            if col not in all_score_cols:
                all_score_cols.append(col)

    row_key = p["row_key"]
    if row_key is not None:
        if row_key not in adata.obs.columns:
            raise ValueError(f"row_key {row_key!r} not found in adata.obs")
        raw_rows = list(dict.fromkeys(adata.obs[row_key].dropna().astype(str)))
        rows = [str(r) for r in p["row_order"] if str(r) in raw_rows] if p["row_order"] else raw_rows
        if not rows:
            raise ValueError(f"row_key {row_key!r} has no non-null categories")
    else:
        rows = ["_all"]

    raw_groups = list(dict.fromkeys(adata.obs[group_key].dropna().astype(str)))
    if p["group_order"] is not None:
        groups = [str(g) for g in p["group_order"] if str(g) in raw_groups]
    else:
        groups = raw_groups
        if p["reference"] is not None and str(p["reference"]) in groups:
            ref_s = str(p["reference"])
            groups = [ref_s] + [g for g in groups if g != ref_s]
    if p["reference"] is not None and str(p["reference"]) not in groups:
        raise ValueError(f"reference {p['reference']!r} not found in obs[{group_key!r}] ({groups})")
    if len(groups) < 2:
        raise ValueError(f"group_key {group_key!r} must contain at least 2 groups, found {groups}")
    ref_group = str(p["reference"]) if p["reference"] is not None else groups[0]

    keep_cols = [group_key] + ([row_key] if row_key is not None else []) + all_score_cols
    scores_df = adata.obs[keep_cols].copy()
    scores_df[group_key] = scores_df[group_key].astype(str)
    if row_key is not None:
        scores_df[row_key] = scores_df[row_key].astype(str)
    for col in all_score_cols:
        scores_df[col] = pd.to_numeric(scores_df[col], errors="coerce").astype(np.float64)

    stats_df = _compute_stats(
        scores_df, specs, features, group_key, groups, ref_group, row_key, rows, test
    )

    prefix = str(p["prefix"] or "faceted_boxplot")
    fig_name = str(p["figure_name"] or prefix)
    saved_paths: list[str] = []
    check_ok: bool | None = None
    check_issues: list[str] = []

    if project is not None:
        proj_p = Path(project)
        tp = table_path(proj_p, f"{prefix}_stats")
        tp.parent.mkdir(parents=True, exist_ok=True)
        stats_df.to_csv(tp, index=False)
        provenance.record_output(proj_p, tp, kind="table")

        scores_pd_name = grouped(f"{prefix}_scores")
        stats_pd_name = grouped(f"{prefix}_stats")
        save_plot_data(scores_df, proj_p, f"{prefix}_scores")
        save_plot_data(stats_df, proj_p, f"{prefix}_stats")

        if p["save_plot"]:
            fig = plots.faceted_group_boxplot(
                proj_p,
                scores_pd_name,
                stats_pd_name,
                group_key=group_key,
                method_specs=specs,
                features=features,
                feature_labels=p["feature_labels"],
                row_key=row_key,
                row_order=rows if row_key is not None else None,
                group_order=groups,
                group_labels=p["group_labels"],
                reference=ref_group,
                palette_key=p["palette_key"],
                ylabel=p["ylabel"],
                title=p["title"],
                box_width=float(p["box_width"]),
                figsize=p["figsize"],
                ref_line=p["ref_line"],
                show_auroc=bool(p["show_auroc"]),
                name=fig_name,
                check=True,
            )
            saved_paths = [str(x) for x in getattr(fig, "_bioflow_saved_paths", [])]
            plt.close(fig)
            chk_file = proj_p / "results" / "figures" / f"{fig_name}.check.json"
            if chk_file.exists():
                chk = json.loads(chk_file.read_text(encoding="utf-8"))
                check_ok = bool(chk.get("ok"))
                check_issues = list(chk.get("issues") or [])

    adata.uns[prefix] = {
        "stats": stats_df,
        "plot_data": scores_df,
        "figure": saved_paths,
        "check_ok": check_ok,
        "check_issues": check_issues,
    }
    return adata
