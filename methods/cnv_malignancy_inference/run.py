"""Single-cell CNV inference with infercnvpy (inferCNV algorithm) and diploid-calibrated malignancy calling.

infercnvpy.tl.infercnv computes the smoothed copy-number profile (X_cnv) against the diploid reference cells;
BioFlow then scores each cell (mean squared CNV signal), calibrates it against the reference cells (robust z)
and summarises chromosome-level gains and losses. Those two steps are BioFlow's own and are documented as such."""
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
    dynamic_threshold=1.5,
    exclude_chromosomes=("chrX", "chrY"),
    z_thresh=3.5,
    min_cnv_score=0.04,
    arm_fc_thresh=0.20,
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


def _infercnvpy(adata, ord_idx, chroms_ord, starts, p, ref_cats):
    """Run infercnvpy on the coordinate-sorted genes; returns (X_cnv dense, chromosome of each window)."""
    import anndata as ad
    import infercnvpy as cnv

    X = adata.layers[p["layer"]] if (p["layer"] and p["layer"] in adata.layers) else adata.X
    sub = ad.AnnData(X=X[:, ord_idx], obs=adata.obs[[p["reference_key"]]].copy())
    chrom = np.array([c if str(c).lower().startswith("chr") else f"chr{c}" for c in chroms_ord], dtype=object)
    st = starts[ord_idx]
    end = pd.to_numeric(adata.var["end"], errors="coerce").to_numpy(dtype=float)[ord_idx] \
        if "end" in adata.var.columns else st + 1
    sub.var = pd.DataFrame({"chromosome": chrom, "start": st.astype(np.int64), "end": np.asarray(end).astype(np.int64)},
                           index=adata.var_names[ord_idx])
    cnv.tl.infercnv(sub, reference_key=p["reference_key"], reference_cat=list(ref_cats),
                    window_size=int(p["window_size"]), step=int(p["step"]), lfc_clip=float(p["clip"]),
                    dynamic_threshold=p["dynamic_threshold"],
                    exclude_chromosomes=list(p["exclude_chromosomes"]) if p["exclude_chromosomes"] else None)
    X_cnv = sub.obsm["X_cnv"]
    X_cnv = np.asarray(X_cnv.toarray() if sparse.issparse(X_cnv) else X_cnv, dtype=np.float64)
    pos = sorted(sub.uns["cnv"]["chr_pos"].items(), key=lambda kv: kv[1])
    win_chroms = np.empty(X_cnv.shape[1], dtype=object)
    for i, (ch, start) in enumerate(pos):
        stop = pos[i + 1][1] if i + 1 < len(pos) else X_cnv.shape[1]
        win_chroms[start:stop] = ch
    return X_cnv, win_chroms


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

    if p["layer"] is not None and p["layer"] not in adata.layers:
        raise ValueError(f"layer {p['layer']!r} not found")
    backend = "infercnvpy"
    X_cnv, win_chroms = _infercnvpy(adata, ord_idx, chrom_raw[ord_idx], starts, p, ref_cats)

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
        "infercnvpy_version": __import__("infercnvpy").__version__,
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
