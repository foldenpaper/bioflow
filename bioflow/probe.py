"""Phase-0 fatal-flaw probe: catch replicate collapse, donor imbalance, ambient/mt crisis, and
missing biological anchors BEFORE spending heavy Tier-2 Colab compute.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from . import plan as plan_mod, rules


def _item(id_: str, level: str, msg: str, dataset: str = "", fix: str = "") -> dict:
    return {"id": id_, "level": level, "dataset": dataset, "msg": msg, "fix": fix}


def _overall_status(checks: list[dict]) -> str:
    levels = {c["level"] for c in checks}
    if "block" in levels:
        return "block"
    if "warn" in levels:
        return "warn"
    return "pass"


def probe_plan(plan: dict, project=None) -> dict:
    """Fast zero-download fatal-flaw scan on plan.yaml before execution."""
    checks: list[dict] = []
    try:
        blocks = plan_mod.contrast_blocks(plan)
    except ValueError as exc:
        return {
            "status": "block",
            "n_datasets": 0,
            "checks": [_item("invalid_plan", "block", str(exc), fix="Fix dataset contrast blocks in plan.yaml")],
        }

    for d in blocks:
        ds = d.get("id", "?")
        p = d.get("params") or {}
        c = d.get("contrast") or {}
        ckey = c.get("key", "condition")
        active = [s for s in d.get("samples") or [] if not s.get("excluded")]
        conds = [s.get(ckey, (s.get("covariates") or {}).get(ckey)) for s in active]
        de_card = rules.card_for(d.get("steps"), "de", "pseudobulk_deseq2" if p.get("de") is not None else None)
        for k in ("reference", "treated"):
            lv = c.get(k)
            if lv in (None, "TODO"):
                checks.append(_item("missing_contrast", "block", f"{ds}: contrast.{k} is not set", ds,
                                    "Set reference and treated contrast levels in plan.yaml"))
            else:
                n = conds.count(lv)
                if de_card and n < 2:
                    checks.append(_item("replicate_collapse", "block",
                                        f"{ds}: only {n} active biological replicate(s) for '{lv}'", ds,
                                        "Add replicates (>= 2) or set de step card to null"))

        if (d.get("features") or {}).get("batch_confounded"):
            checks.append(_item("batch_confounded", "warn",
                                f"{ds}: batch coincides completely with condition", ds,
                                "Do not apply blind batch integration; report caveat or find matched batches"))

        for blk in ("annotation", "domains"):
            if blk not in p:
                continue
            markers = (p.get(blk) or {}).get("markers")
            empty_dict = isinstance(markers, dict) and not any(v for v in markers.values())
            todo_str = isinstance(markers, str) and markers.strip().upper().startswith("TODO")
            if markers is None or empty_dict or todo_str:
                checks.append(_item("missing_markers", "block",
                                    f"{ds}: params.{blk}.markers is missing or TODO", ds,
                                    f"Provide tissue marker dict or library:<id> for params.{blk}.markers"))

    if not plan.get("hypothesis") and not plan.get("predictions"):
        checks.append(_item("missing_predictions", "warn",
                            "Neither plan.hypothesis nor plan.predictions is set (no pre-run falsification rule)",
                            fix="Add falsifiable quantitative predictions before launching heavy computation"))

    return {"status": _overall_status(checks), "n_datasets": len(blocks), "checks": checks}


def _row_sums_and_top20(X) -> tuple[np.ndarray, np.ndarray]:
    """Return (total_counts, top20_share) per row for dense or sparse matrices without requiring scipy."""
    n_obs = X.shape[0]
    if n_obs == 0:
        return np.zeros(0, dtype=float), np.zeros(0, dtype=float)
    totals = np.asarray(X.sum(axis=1)).ravel().astype(float)
    k = min(20, X.shape[1]) if len(X.shape) > 1 else 0
    if k == 0:
        return totals, np.zeros(n_obs, dtype=float)
    if hasattr(X, "toarray"):
        top_sums = np.zeros(n_obs, dtype=float)
        chunk = 512
        for start in range(0, n_obs, chunk):
            arr = np.asarray(X[start:start + chunk].toarray(), dtype=float)
            top_sums[start:start + chunk] = np.sort(arr, axis=1)[:, -k:].sum(axis=1)
    else:
        arr = np.asarray(X, dtype=float)
        top_sums = np.sort(arr, axis=1)[:, -k:].sum(axis=1)
    share = np.divide(top_sums, totals, out=np.zeros_like(totals), where=totals > 0)
    return totals, share


def _col_stats(X, idx: int) -> tuple[float, float]:
    """Return (total_sum, positive_fraction) for feature column `idx`."""
    col = X[:, idx]
    if hasattr(col, "toarray"):
        arr = np.asarray(col.toarray(), dtype=float).ravel()
    else:
        arr = np.asarray(col, dtype=float).ravel()
    if arr.size == 0:
        return 0.0, 0.0
    return float(arr.sum()), float((arr > 0).mean())


def probe_adata(
    adata,
    d: dict,
    *,
    anchors: dict | None = None,
    min_cells_per_sample: int = 20,
    max_donor_share: float = 0.80,
    max_mt_median: float = 20.0,
    max_top20_share: float = 0.55,
) -> dict:
    """Fast Phase-0 AnnData check on cell balance, ambient/mt stress, and sanity anchors."""
    ds = d.get("id", "?")
    checks: list[dict] = []
    n_obs = int(adata.n_obs if hasattr(adata, "n_obs") else adata.shape[0])
    if n_obs == 0:
        return {
            "status": "block",
            "dataset": ds,
            "n_cells": 0,
            "checks": [_item("empty_adata", "block", f"{ds}: AnnData has 0 cells", ds)],
            "metrics": {},
        }

    obs = adata.obs
    samples = obs["sample"].astype(str) if "sample" in obs.columns else pd.Series(["sample_0"] * n_obs, index=obs.index)
    sample_cond = {str(s.get("sample")): s.get("condition") for s in d.get("samples") or [] if s.get("sample")}
    if "condition" in obs.columns:
        conds = obs["condition"].astype(str)
    else:
        conds = samples.map(lambda x: str(sample_cond.get(x, "all")))

    counts_df = pd.DataFrame({"sample": samples.values, "condition": conds.values})
    per_sample = counts_df.groupby("sample").size()
    low_samples = [f"{s} ({int(n)})" for s, n in per_sample.items() if n < min_cells_per_sample]
    if low_samples:
        checks.append(_item("low_cell_sample", "warn",
                            f"{ds}: sample(s) below {min_cells_per_sample} cells: {', '.join(low_samples[:5])}",
                            ds, "Inspect low-count samples before pseudobulk DE"))

    donor_shares: dict[str, float] = {}
    for cond_val, sub in counts_df.groupby("condition"):
        sc = sub.groupby("sample").size()
        if len(sc) >= 2 and len(sub) > 0:
            share = float(sc.max()) / float(len(sub))
            donor_shares[str(cond_val)] = round(share, 4)
            if share > max_donor_share:
                top_s = str(sc.idxmax())
                checks.append(_item("single_donor_dominance", "warn",
                                    f"{ds}: in group '{cond_val}', sample '{top_s}' contributes {share:.0%} of cells",
                                    ds, "Verify condition signal is not driven by a single donor"))

    totals, top20 = _row_sums_and_top20(adata.X)
    var_names = [str(v) for v in adata.var_names]
    mt_idx = [i for i, v in enumerate(var_names) if v.upper().startswith("MT-")]
    if mt_idx:
        mt_slice = adata.X[:, mt_idx]
        mt_sums = np.asarray(mt_slice.sum(axis=1)).ravel().astype(float)
        pct_mt = 100.0 * np.divide(mt_sums, totals, out=np.zeros_like(totals), where=totals > 0)
    else:
        pct_mt = np.zeros(n_obs, dtype=float)

    cell_metrics = pd.DataFrame({"sample": samples.values, "pct_mt": pct_mt, "top20": top20})
    med_mt = cell_metrics.groupby("sample")["pct_mt"].median()
    med_top20 = cell_metrics.groupby("sample")["top20"].median()
    max_med_mt = float(med_mt.max()) if len(med_mt) else 0.0
    max_med_top20 = float(med_top20.max()) if len(med_top20) else 0.0
    if max_med_mt > max_mt_median or max_med_top20 > max_top20_share:
        checks.append(_item("ambient_or_mt_crisis", "warn",
                            f"{ds}: high stress/ambient proxy (max sample median %mt={max_med_mt:.1f}%, "
                            f"top-20 share={max_med_top20:.1%})",
                            ds, "Run ambient_decontx and strict qc_mad_filtering before scVI/Harmony integration"))

    anc = anchors if anchors is not None else ((d.get("params") or {}).get("probe") or {}).get("anchors")
    if isinstance(anc, dict):
        vmap = {v.upper(): i for i, v in enumerate(var_names)}
        pos = [str(g) for g in anc.get("positive") or [] if str(g).strip()]
        if pos:
            pos_expr = [g for g in pos if vmap.get(g.upper()) is not None and _col_stats(adata.X, vmap[g.upper()])[0] > 0]
            if not pos_expr:
                checks.append(_item("sanity_anchor_missing", "block",
                                    f"{ds}: none of the positive tissue/cell anchors ({', '.join(pos[:5])}) are expressed",
                                    ds, "Check organism gene symbols, raw/normalized layer, or wrong-tissue dataset"))
        neg = [str(g) for g in anc.get("negative") or [] if str(g).strip()]
        bad_neg = []
        for g in neg:
            gi = vmap.get(g.upper())
            if gi is not None:
                _, frac = _col_stats(adata.X, gi)
                if frac > 0.50:
                    bad_neg.append(f"{g} ({frac:.0%})")
        if bad_neg:
            checks.append(_item("sanity_anchor_negative_high", "warn",
                                f"{ds}: negative contaminant anchor(s) widely expressed: {', '.join(bad_neg)}",
                                ds, "Check tissue contamination or sample identity swap"))

    return {
        "status": _overall_status(checks),
        "dataset": ds,
        "n_cells": n_obs,
        "checks": checks,
        "metrics": {
            "max_sample_median_pct_mt": round(max_med_mt, 2),
            "max_sample_median_top20_share": round(max_med_top20, 4),
            "max_donor_share_by_condition": donor_shares,
        },
    }


def probe_bulk_counts(counts_df: pd.DataFrame, d: dict, *, anchors: dict | None = None) -> dict:
    """Fast Phase-0 sanity check on bulk counts matrix before PyDESeq2."""
    ds = d.get("id", "?")
    checks: list[dict] = []
    if counts_df is None or counts_df.empty:
        return {
            "status": "block",
            "dataset": ds,
            "n_genes": 0,
            "checks": [_item("empty_counts", "block", f"{ds}: bulk counts table is empty", ds)],
        }

    gene_col = next((c for c in counts_df.columns if str(c).lower() in ("gene", "gene_symbol", "symbol")), None)
    if gene_col:
        genes = [str(g) for g in counts_df[gene_col].astype(str)]
        num_df = counts_df.drop(columns=[gene_col]).apply(pd.to_numeric, errors="coerce")
    else:
        genes = [str(g) for g in counts_df.index]
        num_df = counts_df.apply(pd.to_numeric, errors="coerce")

    planned = {str(s.get("sample")) for s in d.get("samples") or [] if not s.get("excluded") and s.get("sample")}
    if planned:
        overlap = planned & {str(c) for c in num_df.columns}
        if not overlap:
            checks.append(_item("sample_id_mismatch", "block",
                                f"{ds}: 0 planned sample IDs match bulk counts columns", ds,
                                "Verify sample column naming in counts matrix vs sample sheet"))
        elif len(overlap) < len(planned):
            missing = sorted(planned - overlap)
            checks.append(_item("missing_sample_columns", "warn",
                                f"{ds}: {len(missing)} planned sample(s) missing in counts columns: {', '.join(missing[:4])}",
                                ds))

    if len(num_df.columns) > 0:
        row_var = num_df.var(axis=1, skipna=True).fillna(0.0)
        if float(row_var.max()) <= 0.0:
            checks.append(_item("zero_variance_counts", "block",
                                f"{ds}: all features have zero variance across samples", ds))

    anc = anchors if anchors is not None else ((d.get("params") or {}).get("probe") or {}).get("anchors")
    if isinstance(anc, dict) and anc.get("positive"):
        gmap = {g.upper(): i for i, g in enumerate(genes)}
        pos = [str(g) for g in anc["positive"] if str(g).strip()]
        ok = False
        for g in pos:
            ri = gmap.get(g.upper())
            if ri is not None and float(num_df.iloc[ri].fillna(0.0).sum()) > 0:
                ok = True
                break
        if pos and not ok:
            checks.append(_item("sanity_anchor_missing", "block",
                                f"{ds}: none of the positive anchors ({', '.join(pos[:5])}) detected in counts",
                                ds, "Check gene identifier format (Ensembl vs symbol) or species"))

    return {"status": _overall_status(checks), "dataset": ds, "n_genes": int(len(genes)), "checks": checks}


def format_text(res: dict) -> str:
    lines = [f"[probe] status={res.get('status', '?')} ({len(res.get('checks') or [])} finding(s))"]
    for c in res.get("checks") or []:
        fix = f" -> {c['fix']}" if c.get("fix") else ""
        lines.append(f"  - [{c['level']}] {c['id']}: {c['msg']}{fix}")
    return "\n".join(lines)
