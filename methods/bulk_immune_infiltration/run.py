"""Immune and stromal infiltration of bulk samples with the authors' packages, via official.R.

Parts: mcpcounter (MCPcounter for human, mMCPcounter for mouse; on by default); estimate, quantiseq and epic (off
by default; quanTIseq and EPIC are human only, EPIC is installed by the user under its academic licence); cibersort
(off by default:
CIBERSORT.R and LM22 come with a license from cibersort.stanford.edu and are never stored in this repository;
point cibersort_r / cibersort_mat or BIOFLOW_CIBERSORT_R / BIOFLOW_CIBERSORT_MAT at the user's own copies).
This file picks the expression (TPM layer if present, else CPM from raw counts), guesses the species, and writes
long tables for box plots. Scores and the group test come from R.
"""
from __future__ import annotations

import os

import numpy as np
import pandas as pd

from bioflow import methods, rcall
from bioflow.species import guess_species

DEFAULTS = dict(
    sample_key="sample",
    condition_key="condition",
    treated=None,
    reference=None,
    species="auto",           # auto | human | mouse
    layer=None,               # expression layer on a linear scale (TPM preferred); None: 'tpm', else CPM from counts
    gene_symbol_key=None,     # var column with gene symbols when var_names are Ensembl ids
    mouse_genome="GCRm39",    # mMCPcounter genomeVersion
    parts=None,
    cibersort_r=None,
    cibersort_mat=None,
    perm=100,                 # CIBERSORT permutations for its p value (0 = none)
    absolute=False,
    estimate_platform="illumina",  # ESTIMATE platform: illumina for RNA-seq; purity is only given for affymetrix
    is_tumor=False,           # quanTIseq is_tumordata (drops genes aberrantly expressed in tumours)
    epic_reference="TRef",    # EPIC reference profiles: TRef (tumour-infiltrating) or BRef (blood)
    xcell_rnaseq=True,        # xCell: RNA-seq spillover / transformation parameters (False for arrays)
)

HUMAN_ONLY = ("quantiseq", "epic", "xcell", "ssgsea28")
def expression(adata, p) -> tuple[np.ndarray, str]:
    """Linear-scale expression (samples x genes) and its description."""
    if p["layer"]:
        return np.asarray(adata.layers[p["layer"]], dtype=float), p["layer"]
    if "tpm" in adata.layers:
        return np.asarray(adata.layers["tpm"], dtype=float), "tpm"
    if "counts" in adata.layers:
        c = np.asarray(adata.layers["counts"], dtype=float)
        return c / c.sum(1, keepdims=True) * 1e6, "cpm (from layers['counts'])"
    return np.asarray(adata.X, dtype=float), "X"


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    card = methods.get("bulk_immune_infiltration")
    on = methods.parts_enabled(card, p["parts"])
    X, source = expression(adata, p)
    if np.nanmin(X) < 0 or np.nanmax(X) < 30:
        raise ValueError("bulk_immune_infiltration needs linear-scale expression (TPM or CPM, not log values): "
                         f"{source} has range {np.nanmin(X):.3g}..{np.nanmax(X):.3g}")
    symbols = (adata.var[p["gene_symbol_key"]] if p["gene_symbol_key"] else adata.var_names).astype(str)
    species = guess_species(symbols) if p["species"] == "auto" else p["species"]
    ex = pd.DataFrame(X.T, index=symbols.to_numpy())
    ex = ex[~ex.index.duplicated()]   # first occurrence of a duplicated symbol, as immunedeconv's examples
    samples = adata.obs[p["sample_key"]].astype(str).to_numpy() if p["sample_key"] in adata.obs else \
        adata.obs_names.astype(str).to_numpy()
    ex.columns = samples
    cib_r = p["cibersort_r"] or os.environ.get("BIOFLOW_CIBERSORT_R")
    cib_m = p["cibersort_mat"] or os.environ.get("BIOFLOW_CIBERSORT_MAT")
    if "cibersort" in on:
        if not (cib_r and cib_m and os.path.exists(cib_r) and os.path.exists(cib_m)):
            raise ValueError("cibersort part: CIBERSORT.R and its signature matrix (LM22.txt) are licensed "
                             "(cibersort.stanford.edu) and not shipped; set cibersort_r / cibersort_mat or "
                             "BIOFLOW_CIBERSORT_R / BIOFLOW_CIBERSORT_MAT")
        if species == "mouse" and not p["cibersort_mat"]:
            raise ValueError("cibersort part on mouse data: LM22 is a human signature; give a mouse signature "
                             "matrix (e.g. ImmuCC) as cibersort_mat explicitly")
    bad = [x for x in HUMAN_ONLY if x in on and species != "human"]
    if bad:
        raise ValueError(f"parts {bad} use human signatures (quanTIseq TIL10, EPIC TRef/BRef); switch them off "
                         "for mouse data (mMCPcounter is the mouse option)")
    if "epic" in on and rcall.missing(["EPIC"]):
        raise ValueError("epic part: the EPIC R package (github GfellerLab/EPIC) is licensed for academic "
                         "non-commercial use only; BioFlow does not install it. Install it yourself after reading "
                         "its licence, or switch the part off")
    inp = {"expr": ex}
    if "ssgsea28" in on:
        from bioflow.enrich import charoentong_immune_sets
        inp["sets"] = charoentong_immune_sets()[["set", "gene"]]
    test = bool(p["treated"] and p["reference"])
    if test:
        methods.require_contrast(adata, p["condition_key"], p["treated"], p["reference"])
        inp["groups"] = adata.obs[p["condition_key"]].astype(str).to_list()
    res = rcall.call(card, inp, {
        "mcpcounter": "mcpcounter" in on, "cibersort": "cibersort" in on, "species": species,
        "mouse_genome": p["mouse_genome"], "cibersort_r": cib_r, "cibersort_mat": cib_m,
        "perm": int(p["perm"]), "absolute": bool(p["absolute"]),
        "estimate": "estimate" in on, "quantiseq": "quantiseq" in on, "epic": "epic" in on,
        "estimate_platform": p["estimate_platform"], "is_tumor": bool(p["is_tumor"]),
        "epic_reference": p["epic_reference"],
        "xcell": "xcell" in on, "ssgsea28": "ssgsea28" in on, "xcell_rnaseq": bool(p["xcell_rnaseq"]),
        "treated": str(p["treated"]) if test else None, "reference": str(p["reference"]) if test else None})
    long = []
    for m in ("mcpcounter", "cibersort", "estimate", "quantiseq", "epic", "xcell", "ssgsea28"):
        t = res["tables"].get(m)
        if t is None:
            continue
        t.columns = [str(c) for c in t.columns]
        lt = t.rename_axis("cell_type").reset_index().melt(id_vars="cell_type", var_name="sample", value_name="score")
        lt.insert(0, "method", m)
        long.append(lt)
    scores = pd.concat(long, ignore_index=True)
    cond = dict(zip(samples, adata.obs[p["condition_key"]].astype(str))) if p["condition_key"] in adata.obs else {}
    scores["condition"] = scores["sample"].map(cond)
    scores["id"] = scores["method"] + "|" + scores["sample"] + "|" + scores["cell_type"]
    adata.uns["immune_scores"] = scores
    adata.uns["immune_infiltration"] = {
        "parts": on, "species": species, "expression": source,
        "mcpcounter_package": ("mMCPcounter" if species == "mouse" else "MCPcounter") if "mcpcounter" in on else None,
        "versions": res["versions"], **(res.get("values") or {})}
    if "test" in res["tables"]:
        adata.uns["immune_test"] = res["tables"]["test"].reset_index(drop=True)
    if project is not None:
        from bioflow.figures import save_plot_data
        from bioflow.project import table_path
        scores.to_csv(table_path(project, "immune_scores"), index=False)
        if "immune_test" in adata.uns:
            adata.uns["immune_test"].to_csv(table_path(project, "immune_test"), index=False)
        save_plot_data(scores[["method", "cell_type", "sample", "condition", "score"]], project, "immune_scores")
        if "immune_test" in adata.uns:
            save_plot_data(adata.uns["immune_test"], project, "immune_test")
        # heatmap of the score methods (cell types x samples, row z-score for display, samples by condition)
        order = sorted(samples, key=lambda x: (cond.get(x, ""), list(samples).index(x)))
        for m in ("mcpcounter", "estimate", "xcell", "ssgsea28"):
            sub = scores[scores["method"] == m]
            if sub.empty:
                continue
            M = sub.pivot(index="cell_type", columns="sample", values="score")[order]
            summary = {"estimate": {"TumorPurity"},   # summary rows stay out of the cell-type heatmaps
                       "xcell": {"ImmuneScore", "StromaScore", "MicroenvironmentScore"}}.get(m, set())
            M = M.drop(index=[r for r in M.index if r in summary])
            if m == "xcell":   # 64 types: the heatmap shows the 25 that vary most across samples (display only)
                M = M.loc[M.var(axis=1).sort_values(ascending=False).index[:25]]
            z = M.sub(M.mean(axis=1), axis=0).div(M.std(axis=1, ddof=1).replace(0, np.nan), axis=0)
            save_plot_data(z.rename_axis("cell_type").reset_index(), project, f"immune_{m}_heatmap")
        if cond:
            save_plot_data(pd.DataFrame({"sample": list(samples), "condition": [cond[x] for x in samples]}),
                           project, "immune_samples")
    return adata
