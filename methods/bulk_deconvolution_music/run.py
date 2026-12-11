"""Bulk cell-type composition with the R package MuSiC (via official.R) on a multi-subject sc reference.

MuSiC's weighted NNLS (Est.prop.weighted) gives one fraction vector per bulk sample; this file only checks the
inputs, passes the raw counts as they are (MuSiC matches the genes itself and computes each cell's relative
abundance over all of its genes) and writes the same outputs as bulk_deconvolution_nnls.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse

from bioflow import methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(reference=None, cell_type_key="cell_type", ref_sample_key="sample", sample_key="sample",
                condition_key="condition", exclude=("Unassigned",), min_ref_subjects=2,
                cell_types=None)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    ref = p["reference"]
    if ref is None or isinstance(ref, pd.DataFrame):
        raise ValueError("reference must be an annotated single-cell AnnData with raw counts (MuSiC needs cells "
                         "and subjects, not a signature table)")
    for k in (p["cell_type_key"], p["ref_sample_key"]):
        if k not in ref.obs.columns:
            raise ValueError(f"reference obs[{k!r}] missing")
    keep_cells = ~ref.obs[p["cell_type_key"]].astype(str).isin(set(p["exclude"] or ()))
    ref = ref[keep_cells.to_numpy()]
    n_subj = ref.obs[p["ref_sample_key"]].astype(str).nunique()
    if n_subj < int(p["min_ref_subjects"]):
        raise ValueError(f"MuSiC needs a reference with >= {p['min_ref_subjects']} subjects; got {n_subj}")
    if "counts" not in adata.layers:
        raise ValueError("bulk layers['counts'] (raw counts) required")
    upper = {str(g).upper(): str(g) for g in adata.var_names}
    bulk_set = set(adata.var_names.astype(str))
    n_exact = sum(str(g) in bulk_set for g in ref.var_names)
    n_ci = sum(str(g).upper() in upper for g in ref.var_names)
    if n_exact >= 0.9 * n_ci:   # same naming: genes match exactly, as music_prop matches them
        ref_names = [str(g) for g in ref.var_names]
    else:                       # different case conventions (e.g. TP53 vs Tp53): use the bulk's spelling
        ref_names = [upper.get(str(g).upper(), str(g)) for g in ref.var_names]
    first = list(dict.fromkeys(ref_names))
    pos = {}
    for i, g in enumerate(ref_names):
        pos.setdefault(g, i)
    shared = [g for g in first if g in set(adata.var_names.astype(str))]
    if len(shared) < 50:
        raise ValueError(f"only {len(shared)} genes shared between bulk and reference")
    R = ref.layers["counts"] if "counts" in ref.layers else ref.X
    R = sparse.csr_matrix(R)[:, [pos[g] for g in first]]
    bulk_genes = list(dict.fromkeys(adata.var_names.astype(str)))
    B = np.asarray(adata[:, bulk_genes].layers["counts"], dtype=float)
    cells = [f"c{i}" for i in range(ref.n_obs)]
    bulk_ids = [str(s) for s in adata.obs_names]
    res = rcall.call(methods.get("bulk_deconvolution_music"),
                     {"bulk": rcall.matrix(B.T, bulk_genes, bulk_ids, dense=True),
                      "sc": rcall.matrix(R.T.tocsr(), first, cells),
                      "cells": pd.DataFrame({"cell_type": ref.obs[p["cell_type_key"]].astype(str).values,
                                             "sample": ref.obs[p["ref_sample_key"]].astype(str).values},
                                            index=cells)},
                     {"cell_types": list(p["cell_types"] or [])})
    F = res["tables"]["weighted"].reindex(bulk_ids)
    F.index = adata.obs_names
    adata.obsm["cell_fractions"] = F
    adata.uns["deconvolution"] = {"n_genes": int(res["values"].get("n_genes", len(shared))),
                                  "cell_types": list(F.columns), "backend": f"MuSiC {res['versions'].get('MuSiC', '?')}"}
    if project is not None:
        long = F.assign(sample=adata.obs[p["sample_key"]].astype(str).values,
                        condition=adata.obs[p["condition_key"]].astype(str).values)
        long = long.melt(id_vars=["sample", "condition"], var_name="cell_type", value_name="fraction")
        long.to_csv(table_path(project, "deconvolution"), index=False)
        save_plot_data(long, project, "deconvolution")
    return adata
