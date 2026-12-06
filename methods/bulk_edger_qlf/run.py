"""InMoose edgeR quasi-likelihood F-test (Colange et al., BMC Bioinformatics 2025; Chen et al., 2016).

Fits Cox-Reid common NB dispersion + robust empirical Bayes quasi-likelihood GLM (`glmQLFit` / `glmQLFTest`)
on raw integer counts (genes x samples internally), writing standardized BioFlow DE tables and volcano plot_data.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd

from bioflow import enrich
from bioflow.methods import require_contrast
from bioflow.omics import sample_design

DEFAULTS = dict(
    sample_key="sample",
    condition_key="condition",
    treated=None,
    reference=None,
    covariates=(),
    robust=True,
    alpha=0.05,
    top_genes=8,
    exclude_samples=(),
)


def _load_bulk_helpers():
    p = Path(__file__).resolve().parent.parent / "bulk_deseq2" / "run.py"
    spec = importlib.util.spec_from_file_location("bioflow_bulk_helpers", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _tmm_norm_factors(counts_gs: np.ndarray) -> np.ndarray:
    """Trimmed Mean of M-values (Robinson & Oshlack 2010) library scale factors."""
    lib = counts_gs.sum(axis=0).astype(float)
    if np.any(lib <= 0) or counts_gs.shape[1] < 2:
        return np.ones(counts_gs.shape[1], dtype=float)
    rel = counts_gs / lib[None, :]
    q75 = np.percentile(rel, 75, axis=0)
    ref_idx = int(np.argmin(np.abs(q75 - np.mean(q75))))
    ref = counts_gs[:, ref_idx].astype(float)
    ref_lib = lib[ref_idx]
    factors = np.ones(counts_gs.shape[1], dtype=float)
    for j in range(counts_gs.shape[1]):
        if j == ref_idx:
            continue
        y = counts_gs[:, j].astype(float)
        keep = (y > 0) & (ref > 0)
        if int(keep.sum()) < 10:
            continue
        m_vals = np.log2((y[keep] / lib[j]) / (ref[keep] / ref_lib))
        a_vals = 0.5 * np.log2((y[keep] / lib[j]) * (ref[keep] / ref_lib))
        v_vals = (lib[j] - y[keep]) / (lib[j] * y[keep]) + (ref_lib - ref[keep]) / (ref_lib * ref[keep])
        lo_m, hi_m = np.percentile(m_vals, [30, 70])
        lo_a, hi_a = np.percentile(a_vals, [5, 95])
        trim = (m_vals >= lo_m) & (m_vals <= hi_m) & (a_vals >= lo_a) & (a_vals <= hi_a) & np.isfinite(v_vals) & (v_vals > 0)
        if int(trim.sum()) >= 3:
            w = 1.0 / v_vals[trim]
            factors[j] = float(2.0 ** (np.sum(w * m_vals[trim]) / np.sum(w)))
    geom = float(np.exp(np.mean(np.log(np.maximum(factors, 1e-8)))))
    return factors / (geom if geom > 0 else 1.0)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    p["treated"], p["reference"] = require_contrast(adata, p["condition_key"], p["treated"], p["reference"])
    bulk_mod = _load_bulk_helpers()
    sub = bulk_mod.subset(adata, p)
    if p["exclude_samples"]:
        require_contrast(sub, p["condition_key"], p["treated"], p["reference"])

    from inmoose.edgepy import DGEList, estimateGLMCommonDisp, glmQLFit, glmQLFTest

    counts_sg = np.asarray(sub.layers["counts"]).round().astype(int)
    if np.any(counts_sg < 0):
        raise ValueError("layers['counts'] must contain non-negative integer counts")
    sample_ids = sub.obs[p["sample_key"]].astype(str).to_numpy()
    typed_meta, X_design, formula, _dropped = sample_design(
        sub.obs, p["sample_key"], p["condition_key"], p["treated"], p["reference"], p["covariates"]
    )
    row_pos = typed_meta.index.get_indexer(sample_ids)
    design_mat = np.asarray(X_design[row_pos], dtype=float)

    # edgepy expects genes x samples
    counts_gs = pd.DataFrame(counts_sg.T, index=sub.var_names.astype(str), columns=sub.obs_names.astype(str))
    nf = _tmm_norm_factors(counts_gs.to_numpy(dtype=float))
    dge = DGEList(counts=counts_gs, norm_factors=nf)
    common_disp = estimateGLMCommonDisp(dge, design=design_mat)
    disp_val = getattr(common_disp, "common_dispersion", common_disp)
    fit = glmQLFit(dge, design=design_mat, dispersion=disp_val, robust=bool(p["robust"]))

    contrast_vec = np.zeros(design_mat.shape[1], dtype=float)
    contrast_vec[-1] = 1.0
    lrt = glmQLFTest(fit, contrast=contrast_vec)
    tab = pd.DataFrame(lrt).copy()
    if "gene" not in tab.columns:
        tab.index = sub.var_names.astype(str)
        tab = tab.rename_axis("gene").reset_index()

    col_map = {"logFC": "log2FoldChange", "PValue": "pvalue", "F": "qlf_F"}
    tab = tab.rename(columns={k: v for k, v in col_map.items() if k in tab.columns})
    if "qlf_F" not in tab.columns and "stat" in tab.columns:
        tab["qlf_F"] = pd.to_numeric(tab["stat"], errors="coerce")
    lfc = pd.to_numeric(tab["log2FoldChange"], errors="coerce").to_numpy(dtype=float)
    f_val = np.maximum(pd.to_numeric(tab.get("qlf_F", 0.0), errors="coerce").to_numpy(dtype=float), 0.0)
    tab["stat"] = np.sign(lfc) * np.sqrt(f_val)
    tab["pvalue"] = pd.to_numeric(tab["pvalue"], errors="coerce")
    tab["padj"] = enrich.bh(tab["pvalue"].to_numpy(dtype=float))

    reps = sub.obs[p["condition_key"]].astype(str).value_counts()
    tab["n_samples_treated"] = int(reps.get(p["treated"], 0))
    tab["n_samples_reference"] = int(reps.get(p["reference"], 0))
    tab.attrs["design"] = formula
    sub.uns["design"] = formula
    bulk_mod.write_outputs(sub, tab, project, p)
    adata.uns["bulk_de"] = tab
    adata.uns["de_design"] = formula
    return adata
