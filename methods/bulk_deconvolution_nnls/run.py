"""Signature matrix from an annotated sc reference, then NNLS per bulk sample (CPM, linear scale)."""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(reference=None, cell_type_key="cell_type", sample_key="sample", condition_key="condition",
                n_markers=50, min_fold=2.0, exclude=("Unassigned",))


def signature(ref, cell_type_key="cell_type", exclude=("Unassigned",)) -> pd.DataFrame:
    """Mean CPM profile per cell type (genes x cell types) from raw counts."""
    if isinstance(ref, pd.DataFrame):
        return ref
    X = ref.layers["counts"] if "counts" in ref.layers else ref.X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    X = X / np.maximum(X.sum(axis=1, keepdims=True), 1) * 1e6
    lab = ref.obs[cell_type_key].astype(str).values
    types = [t for t in pd.unique(lab) if t not in set(exclude or ())]
    return pd.DataFrame({t: X[lab == t].mean(axis=0) for t in types}, index=ref.var_names.astype(str))


def markers(sig: pd.DataFrame, n=50, min_fold=2.0, min_quantile=0.5) -> list[str]:
    """Top genes per cell type by fold over the next-highest type, among genes the type expresses
    above its median (rare genes give noisy folds that do not transfer to bulk)."""
    out = []
    v = sig.values + 1.0
    for j, t in enumerate(sig.columns):
        others = np.delete(v, j, axis=1).max(axis=1)
        fold = np.where(v[:, j] >= np.quantile(v[:, j], min_quantile), v[:, j] / others, 0)
        idx = np.argsort(fold)[::-1]
        out += [sig.index[i] for i in idx[:n] if fold[i] >= min_fold]
    return list(dict.fromkeys(out))


def run(adata, project=None, **params):
    from scipy.optimize import nnls

    p = {**DEFAULTS, **params}
    if p["reference"] is None:
        raise ValueError("reference (annotated sc AnnData or genes x cell types table) is required")
    sig = signature(p["reference"], p["cell_type_key"], p["exclude"])
    genes = [g for g in markers(sig, p["n_markers"], p["min_fold"]) if g in set(adata.var_names)]
    if len(genes) < 5 * sig.shape[1]:
        upper = {g.upper(): g for g in adata.var_names}  # same genes, different case conventions
        sig.index = [upper.get(str(g).upper(), g) for g in sig.index]
        genes = [g for g in markers(sig, p["n_markers"], p["min_fold"]) if g in set(adata.var_names)]
    if len(genes) < 2 * sig.shape[1]:
        raise ValueError(f"only {len(genes)} signature genes are in the bulk data; reference does not match")
    C = np.asarray(adata.layers["counts"], dtype=float)
    cpm = pd.DataFrame(C / C.sum(axis=1, keepdims=True) * 1e6, index=adata.obs_names, columns=adata.var_names)
    S = sig.loc[genes].values
    B = cpm[genes].values
    scale = S.mean(axis=1, keepdims=True) + 1e-9  # equal weight per gene
    frac, resid = [], []
    for b in B:
        w, r = nnls(S / scale, b / scale[:, 0])
        frac.append(w / w.sum() if w.sum() > 0 else w)
        resid.append(r)
    F = pd.DataFrame(frac, index=adata.obs_names, columns=sig.columns)
    adata.obsm["cell_fractions"] = F
    adata.uns["deconvolution"] = {"n_genes": len(genes), "cell_types": list(sig.columns)}
    if project is not None:
        long = F.assign(sample=adata.obs[p["sample_key"]].astype(str).values,
                        condition=adata.obs[p["condition_key"]].astype(str).values)
        long = long.melt(id_vars=["sample", "condition"], var_name="cell_type", value_name="fraction")
        long.to_csv(table_path(project, "deconvolution"), index=False)
        sig.loc[genes].round(3).to_csv(table_path(project, "deconvolution_signature"))
        save_plot_data(long, project, "deconvolution")
    return adata
