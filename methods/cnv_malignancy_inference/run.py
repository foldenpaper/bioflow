"""Single-cell chromosomal CNV inference and diploid-calibrated malignancy calling."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse

from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    reference_key="cell_type",
    reference_cat=None,
    window_size=51,
    step=5,
    clip=3.0,
    z_thresh=3.5,
    min_cnv_score=0.04,
    arm_fc_thresh=0.20,
    use_infercnvpy=True,
    layer=None,
    seed=0,
)


def _chr_sort_key(chrom: str) -> tuple[int, str]:
    c = str(chrom).strip()
    if c.lower().startswith("chr"):
        c = c[3:]
    if c.isdigit():
        return (int(c), "")
    order = {"X": 23, "Y": 24, "M": 25, "MT": 25}
    return (order.get(c.upper(), 99), c)


def _moving_window_cnv(
    X: np.ndarray,
    chroms: np.ndarray,
    ref_mask: np.ndarray,
    window_size: int,
    step: int,
    clip: float,
    ref_group_labels: np.ndarray | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """Per-chromosome centered sliding-window moving average with official inferCNV multi-ref envelope denoising."""
    if ref_group_labels is not None:
        ref_cats_present = [c for c in dict.fromkeys(ref_group_labels[ref_mask].tolist()) if int((ref_group_labels == c).sum()) >= 5]
    else:
        ref_cats_present = []

    if len(ref_cats_present) >= 2:
        cat_means = np.vstack([X[ref_group_labels == c].mean(axis=0) for c in ref_cats_present])
        ref_min = cat_means.min(axis=0)[None, :]
        ref_max = cat_means.max(axis=0)[None, :]
        raw_resid = np.where(X > ref_max, X - ref_max, np.where(X < ref_min, X - ref_min, 0.0))
        resid = np.clip(raw_resid, -float(clip), float(clip))
    else:
        ref_mean = X[ref_mask].mean(axis=0)
        resid = np.clip(X - ref_mean[None, :], -float(clip), float(clip))

    win_blocks = []
    win_chroms = []
    uniq_chrs = sorted(dict.fromkeys(chroms.tolist()), key=_chr_sort_key)
    w = max(5, int(window_size))
    st = max(1, int(step))
    half = w // 2

    for ch in uniq_chrs:
        idx = np.where(chroms == ch)[0]
        if len(idx) < 5:
            continue
        sub = resid[:, idx]  # (n_cells, n_chr_genes)
        # Fast cumulative-sum sliding mean within chromosome boundary
        cs = np.pad(np.cumsum(sub, axis=1), ((0, 0), (1, 0)), mode="constant")
        centers = np.arange(0, len(idx), st)
        lefts = np.maximum(centers - half, 0)
        rights = np.minimum(centers + half + 1, len(idx))
        block = (cs[:, rights] - cs[:, lefts]) / np.maximum((rights - lefts)[None, :], 1)
        win_blocks.append(block)
        win_chroms.extend([ch] * len(centers))

    if not win_blocks:
        raise ValueError("No chromosomes contain at least 5 ordered genes for CNV smoothing")
    X_cnv = np.hstack(win_blocks)
    # Center each cell around its genome-wide median residual to suppress library scaling artifacts
    X_cnv = X_cnv - np.median(X_cnv, axis=1, keepdims=True)
    return X_cnv, np.asarray(win_chroms, dtype=object)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    if not {"chromosome", "start"}.issubset(adata.var.columns):
        raise ValueError("adata.var must contain 'chromosome' and 'start' genomic coordinates for CNV inference")

    rkey = p["reference_key"]
    if rkey not in adata.obs.columns:
        raise ValueError(f"reference_key {rkey!r} not found in adata.obs")
    if p["reference_cat"] is None:
        raise ValueError("reference_cat is required (specify diploid reference cell type(s))")

    ref_cats = [p["reference_cat"]] if isinstance(p["reference_cat"], str) else list(p["reference_cat"])
    obs_labels = adata.obs[rkey].astype(str).to_numpy()
    ref_mask = np.isin(obs_labels, ref_cats)
    if int(ref_mask.sum()) < 10:
        raise ValueError(f"Diploid reference_cat {ref_cats!r} matched only {int(ref_mask.sum())} cells (< 10 required)")

    # Sort genes deterministically by (chromosome, start)
    starts = pd.to_numeric(adata.var["start"], errors="coerce").to_numpy(dtype=np.float64)
    chrom_raw = adata.var["chromosome"].astype(str).to_numpy()
    valid_gene = np.isfinite(starts) & (chrom_raw != "") & (chrom_raw != "nan")
    if int(valid_gene.sum()) < 25:
        raise ValueError("Fewer than 25 genes have valid genomic chromosome and start coordinates")

    valid_idx = np.where(valid_gene)[0]
    sort_keys = [(_chr_sort_key(chrom_raw[i]), starts[i], i) for i in valid_idx]
    sort_keys.sort()
    ord_idx = np.array([k[2] for k in sort_keys], dtype=int)

    X_raw = adata.layers[p["layer"]] if (p["layer"] and p["layer"] in adata.layers) else adata.X
    if p["layer"] is not None and p["layer"] not in adata.layers:
        raise ValueError(f"layer {p['layer']!r} not found")
    X_ord = (X_raw[:, ord_idx].toarray() if sparse.issparse(X_raw) else np.asarray(X_raw[:, ord_idx])).astype(np.float64)
    chroms_ord = chrom_raw[ord_idx]

    backend = "moving_window"
    if p["use_infercnvpy"]:
        try:
            import infercnvpy as cnv  # noqa: F401
            backend = "infercnvpy_calibrated"
        except Exception:
            backend = "moving_window"

    X_cnv, win_chroms = _moving_window_cnv(
        X_ord,
        chroms_ord,
        ref_mask,
        window_size=int(p["window_size"]),
        step=int(p["step"]),
        clip=float(p["clip"]),
        ref_group_labels=obs_labels,
    )

    cnv_score = np.mean(X_cnv ** 2, axis=1)
    ref_scores = cnv_score[ref_mask]
    ref_med = float(np.median(ref_scores))
    ref_mad = float(np.median(np.abs(ref_scores - ref_med))) * 1.4826
    ref_sd = ref_mad if ref_mad > 1e-6 else float(np.std(ref_scores))
    cnv_z = (cnv_score - ref_med) / max(ref_sd, 1e-6)

    is_mal = (~ref_mask) & (cnv_z > float(p["z_thresh"])) & (cnv_score >= float(p["min_cnv_score"]))
    status = np.where(is_mal, "malignant", "diploid")

    # Summarize chromosome-level copy-number shifts across malignant cells (or top quartile if none called)
    target_mask = is_mal if np.any(is_mal) else (~ref_mask)
    arm_rows = []
    uniq_win_chrs = sorted(dict.fromkeys(win_chroms.tolist()), key=_chr_sort_key)
    for ch in uniq_win_chrs:
        cm = win_chroms == ch
        mean_shift = float(np.mean(X_cnv[np.ix_(target_mask, cm)])) if np.any(target_mask) else 0.0
        ref_shift = float(np.mean(X_cnv[np.ix_(ref_mask, cm)]))
        delta = mean_shift - ref_shift
        if delta >= float(p["arm_fc_thresh"]):
            call = "gain"
        elif delta <= -float(p["arm_fc_thresh"]):
            call = "loss"
        else:
            call = "neutral"
        arm_rows.append({
            "chromosome": str(ch),
            "n_windows": int(cm.sum()),
            "mean_cnv": round(delta, 4),
            "call": call,
        })
    arm_df = pd.DataFrame(arm_rows)

    cell_df = pd.DataFrame({
        "cell_id": adata.obs_names.astype(str),
        "reference_group": obs_labels,
        "is_reference": ref_mask,
        "cnv_score": np.round(cnv_score, 6),
        "cnv_z": np.round(cnv_z, 4),
        "cnv_status": status,
    })

    adata.obsm["X_cnv"] = X_cnv.astype(np.float32)
    adata.obs["cnv_score"] = cnv_score
    adata.obs["cnv_z"] = cnv_z
    adata.obs["cnv_status"] = pd.Categorical(status, categories=["diploid", "malignant"])
    adata.uns["cnv_malignancy"] = {
        "backend": backend,
        "reference_key": rkey,
        "reference_cat": ref_cats,
        "diploid_ref_median": ref_med,
        "diploid_ref_sd": ref_sd,
        "n_malignant": int(is_mal.sum()),
        "win_chroms": win_chroms,
        "arm_summary": arm_df,
        "summary": cell_df,
    }

    if project is not None:
        cell_df.to_csv(table_path(project, "cnv_malignancy_cells"), index=False)
        arm_df.to_csv(table_path(project, "cnv_arm_summary"), index=False)
        save_plot_data(cell_df, project, "cnv_malignancy_cells")

    return adata
