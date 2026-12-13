"""Batch effect in bulk RNA-seq: ComBat-seq corrected counts (sva), variance partition (variancePartition) and PCA
(DESeq2 plotPCA) before and after, all in R through official.R. This file checks the design (batch and condition
not confounded), builds the model terms, stores the corrected counts as extra layers and writes outputs. The
original layers are never replaced: differential expression should keep the batch in its design."""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow import methods, rcall
from bioflow.figures import save_plot_data
from bioflow.methods import default_n_cpus
from bioflow.project import table_path

DEFAULTS = dict(
    batch_key="batch", condition_key="condition", covariates=(), keep_condition=True, shrink=False, parts=None,
    ntop=500, max_genes_varpart=None, n_cpus=None,
)


def _dense(M):
    M = M.toarray() if hasattr(M, "toarray") else M
    return np.asarray(M, dtype=float)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    card = methods.get("bulk_batch_correction")
    on = methods.parts_enabled(card, p["parts"])
    bk, ck = p["batch_key"], p["condition_key"]
    for c in (bk, ck):
        if c not in adata.obs.columns:
            raise ValueError(f"obs['{c}'] missing (give batch_key= / condition_key=)")
    batch, cond = adata.obs[bk].astype(str), adata.obs[ck].astype(str)
    if batch.nunique() < 2:
        raise ValueError(f"obs['{bk}'] has one level: nothing to correct")
    if "combat_seq" in on and (batch.value_counts() < 2).any():
        single = list(batch.value_counts()[lambda s: s < 2].index)
        raise ValueError(f"ComBat-seq requires at least 2 samples per batch; single-sample batches: {single}")
    tab = pd.crosstab(batch, cond)
    seen_b, seen_c = {tab.index[0]}, set()
    queue = [tab.index[0]]
    while queue:
        b0 = queue.pop()
        for c0 in tab.columns[tab.loc[b0] > 0]:
            if c0 not in seen_c:
                seen_c.add(c0)
                for b1 in tab.index[tab[c0] > 0]:
                    if b1 not in seen_b:
                        seen_b.add(b1)
                        queue.append(b1)
    disconnected = len(seen_b) < tab.shape[0] or (cond.nunique() > 1 and len(seen_c) < tab.shape[1])
    if ((tab > 0).sum(axis=1) == 1).all() or ((tab > 0).sum(axis=0) == 1).all() or disconnected:
        raise ValueError(f"batch and condition are confounded (each batch or block holds distinct conditions): "
                         f"no method can separate them\n{tab}")
    if "vst" not in adata.layers:
        raise ValueError("layers['vst'] missing (run bulk_qc_filter first)")
    genes, samples = adata.var_names.astype(str), adata.obs_names.astype(str)
    cov = [c for c in (p["covariates"] or []) if c not in (bk, ck)]
    miss = [c for c in cov if c not in adata.obs.columns]
    if miss:
        raise ValueError(f"covariates not in obs: {miss}")
    sam = pd.DataFrame({"batch": batch.to_numpy(), "condition": cond.to_numpy()}, index=samples)
    for k, v in ((ck, cond), (bk, batch)):   # variance partition reports the variables under their obs names
        if k not in sam:
            sam[k] = v.to_numpy()
    fixed, rand = [], [ck, bk]
    for c in cov:
        x = adata.obs[c]
        sam[c] = x.to_numpy()
        (fixed if pd.api.types.is_numeric_dtype(x) else rand).append(c)
    levels = {}   # factor levels for R: the categories of a categorical column, else sorted (R's factor())
    for r in rand:
        x = adata.obs[r]
        levels[r] = [str(c) for c in x.cat.categories if (x == c).any()] if isinstance(x.dtype, pd.CategoricalDtype) \
            else sorted(set(x.astype(str)))
    inp = {"samples": sam, "vst": rcall.matrix(_dense(adata.layers["vst"]).T, genes, samples, dense=True)}
    if "combat_seq" in on:
        if "counts" not in adata.layers:
            raise ValueError("layers['counts'] (raw counts) missing: ComBat-seq corrects counts")
        inp["counts"] = rcall.matrix(_dense(adata.layers["counts"]).T, genes, samples, dense=True)
    max_vp = int(p["max_genes_varpart"]) if p["max_genes_varpart"] is not None else None
    res = rcall.call(card, inp, {"parts": on, "keep_condition": bool(p["keep_condition"]), "shrink": bool(p["shrink"]),
                                 "random": rand, "fixed": fixed, "levels": levels, "ntop": int(p["ntop"]),
                                 "max_genes_varpart": max_vp, "n_cpus": int(p["n_cpus"] or default_n_cpus())})
    tb = res["tables"]
    out = {}
    if "counts_corrected" in tb:
        adata.layers["counts_combatseq"] = tb["counts_corrected"].reindex(index=genes, columns=samples).to_numpy().T
        adata.layers["vst_combatseq"] = tb["vst_corrected"].reindex(index=genes, columns=samples).to_numpy().T
    if "varpart" in tb:
        vp = tb["varpart"].reset_index(drop=True)
        adata.uns["batch_varpart"] = vp
        out["batch_varpart"] = vp
        summ = vp.groupby(["data", "variable"], sort=False)["fraction"].median().rename("median_fraction")
        out["batch_varpart_summary"] = summ.reset_index()
    if "pca" in tb:
        pca = tb["pca"].reset_index(drop=True)
        adata.uns["batch_pca"] = pca
        out["batch_pca"] = pca
        for d, g in pca.groupby("data", sort=False):   # one plot-data table per panel, % variance in the axis names
            v1, v2 = float(g["var_PC1"].iloc[0]), float(g["var_PC2"].iloc[0])
            out[f"batch_pca_{d}"] = g.rename(columns={"PC1": f"PC1 ({v1:.0f}%)", "PC2": f"PC2 ({v2:.0f}%)"}) \
                .drop(columns=["var_PC1", "var_PC2", "data"])
    info = {"parts": on, "batch_key": bk, "condition_key": ck, "n_batches": int(batch.nunique()),
            "keep_condition": bool(p["keep_condition"]), "random": rand, "fixed": fixed,
            "layers_added": [x for x in ("counts_combatseq", "vst_combatseq") if x in adata.layers],
            "backend": ", ".join(f"{k} {x}" for k, x in (res.get("versions") or {}).items())}
    if "batch_varpart_summary" in out:
        s = out["batch_varpart_summary"]
        info["median_batch_fraction"] = {d: float(s[(s["data"] == d) & (s["variable"] == bk)]["median_fraction"]
                                              .iloc[0]) for d in s["data"].unique()
                                         if ((s["data"] == d) & (s["variable"] == bk)).any()}
    adata.uns["batch_correction"] = info
    if project is not None:
        for name, t in out.items():
            t.to_csv(table_path(project, name), index=False)
            save_plot_data(t, project, name)
    return adata
