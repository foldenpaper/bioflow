"""Immune and stromal infiltration of bulk samples with the authors' packages, via official.R.

Parts: mcpcounter (MCPcounter for human, mMCPcounter for mouse; on by default) and cibersort (off by default:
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
)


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
    inp = {"expr": ex}
    test = bool(p["treated"] and p["reference"])
    if test:
        methods.require_contrast(adata, p["condition_key"], p["treated"], p["reference"])
        inp["groups"] = adata.obs[p["condition_key"]].astype(str).to_list()
    res = rcall.call(card, inp, {
        "mcpcounter": "mcpcounter" in on, "cibersort": "cibersort" in on, "species": species,
        "mouse_genome": p["mouse_genome"], "cibersort_r": cib_r, "cibersort_mat": cib_m,
        "perm": int(p["perm"]), "absolute": bool(p["absolute"]),
        "treated": str(p["treated"]) if test else None, "reference": str(p["reference"]) if test else None})
    long = []
    for m in ("mcpcounter", "cibersort"):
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
    return adata
