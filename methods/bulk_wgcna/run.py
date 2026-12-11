"""WGCNA co-expression modules of bulk samples through the R package WGCNA (official.R).

This file picks the genes (most variable, on the vst layer), builds the trait table (condition one-hot plus the
numeric obs columns asked for), and marks hub genes by module membership and gene significance cut-offs.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow import methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    layer="vst", n_top_genes=5000, parts=None,
    powers=(1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 14, 16, 18, 20), power=None, rsquared_cut=0.85,
    network_type="unsigned", tom_type="unsigned", cor_type="pearson", min_module_size=30, merge_cut_height=0.25,
    deep_split=2, reassign_threshold=0.0, pam_respects_dendro=False, max_block_size=5000, seed=54321,
    condition_key="condition", traits=(), gs_trait=None, mm_cut=0.8, gs_cut=0.2, min_samples=15, n_cpus=None,
)


def _expression(adata, layer):
    if layer and layer in adata.layers:
        return np.asarray(adata.layers[layer], dtype=float), layer
    if layer and layer != "vst":
        raise ValueError(f"layer {layer!r} not found")
    if "log_cpm" in adata.layers:
        return np.asarray(adata.layers["log_cpm"], dtype=float), "log_cpm"
    raise ValueError("WGCNA needs a variance-stabilised expression layer (run bulk_qc_filter for layers['vst'])")


def _traits(adata, p) -> pd.DataFrame:
    T = pd.DataFrame(index=adata.obs_names.astype(str))
    ck = p["condition_key"]
    if ck and ck in adata.obs:
        levels = list(pd.unique(adata.obs[ck].astype(str)))
        if len(levels) == 2:   # one binary trait: the second level (1) against the first (0)
            T[f"{ck}_{levels[1]}"] = (adata.obs[ck].astype(str).to_numpy() == levels[1]).astype(float)
        elif len(levels) > 2:  # one binary trait per level, as the tutorials code categorical traits
            for lv in levels:
                T[f"{ck}_{lv}"] = (adata.obs[ck].astype(str).to_numpy() == lv).astype(float)
    for t in p["traits"] or ():
        if t not in adata.obs:
            raise ValueError(f"trait {t!r} is not an obs column")
        T[str(t)] = pd.to_numeric(adata.obs[t], errors="coerce").to_numpy()
    return T


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    card = methods.get("bulk_wgcna")
    on = methods.parts_enabled(card, p["parts"])
    if adata.n_obs < int(p["min_samples"]):
        raise ValueError(f"WGCNA needs at least {p['min_samples']} samples (WGCNA FAQ: fewer than 15 give noisy "
                         f"correlations); got {adata.n_obs}")
    X, used = _expression(adata, p["layer"])
    genes = adata.var_names.astype(str)
    if p["n_top_genes"] and X.shape[1] > int(p["n_top_genes"]):
        keep = np.sort(np.argsort(-np.nanvar(X, axis=0), kind="stable")[: int(p["n_top_genes"])])
        X, genes = X[:, keep], genes[keep]
    samples = adata.obs_names.astype(str)
    T = _traits(adata, p) if "traits" in on else pd.DataFrame(index=samples)
    gs = p["gs_trait"] or (next(iter(T.columns), "") if "membership" in on else "")
    if gs and gs not in T.columns:
        raise ValueError(f"gs_trait {gs!r} is not one of the traits {list(T.columns)}")
    res = rcall.call(card, {"expr": rcall.matrix(X.T, genes, samples, dense=True), "traits": T},
                     {"powers": [int(x) for x in p["powers"]], "power": p["power"],
                      "rsquared_cut": float(p["rsquared_cut"]), "network_type": p["network_type"],
                      "tom_type": p["tom_type"], "cor_type": p["cor_type"],
                      "min_module_size": int(p["min_module_size"]), "merge_cut_height": float(p["merge_cut_height"]),
                      "deep_split": int(p["deep_split"]), "reassign_threshold": float(p["reassign_threshold"]),
                      "pam_respects_dendro": bool(p["pam_respects_dendro"]), "max_block_size": int(p["max_block_size"]),
                      "seed": int(p["seed"]), "traits": "traits" in on and T.shape[1] > 0,
                      "membership": "membership" in on, "gs_trait": gs or "",
                      "n_cpus": int(p["n_cpus"] or methods.default_n_cpus())})
    tb, v = res["tables"], res["values"]
    g = tb["genes"].reset_index(drop=True)
    g["gene"] = g["gene"].astype(str)
    # display names: WGCNA's numeric label (M1 is the largest module; M0 = grey, genes in no module)
    label = {c: ("M0 (grey)" if c == "grey" else f"M{m}") for c, m in zip(g["color"], g["module"])}
    g["label"] = g["color"].map(label)
    adata.uns["wgcna_genes"] = g
    adata.uns["wgcna_mes"] = tb["mes"]
    adata.uns["wgcna_sft"] = tb["sft"].reset_index(drop=True)
    me_label = lambda s: s.map(lambda x: label.get(str(x)[2:], str(x)))  # noqa: E731  'MEblue' -> 'M2'
    mes = tb["mes"].rename_axis("sample").reset_index()
    long = mes.melt(id_vars="sample", var_name="module", value_name="score")
    long["label"] = me_label(long["module"])
    ck = p["condition_key"]
    long["condition"] = long["sample"].astype(str).map(
        dict(zip(samples, adata.obs[ck].astype(str)))) if ck in adata.obs else None
    out = {"wgcna_modules": g, "wgcna_eigengenes": mes, "wgcna_eigengenes_long": long,
           "wgcna_soft_threshold": adata.uns["wgcna_sft"]}
    out["wgcna_power"] = pd.DataFrame({"power": [float(v.get("power"))], "source": [v.get("power_source")]})
    if "tree" in tb:
        out["wgcna_gene_tree"] = tb["tree"].reset_index(drop=True)
    if "module_trait" in tb:
        mt = tb["module_trait"].reset_index(drop=True)
        mt["label"] = me_label(mt["module"])
        adata.uns["wgcna_module_trait"] = mt
        out["wgcna_module_trait"] = mt
    if "membership" in tb:
        mm = tb["membership"].reset_index(drop=True)
        mm["gene"] = mm["gene"].astype(str)
        mm["label"] = mm["color"].map(label)
        mm["trait"] = gs
        mm["is_hub"] = (mm["color"] != "grey") & (mm["MM"].abs() >= float(p["mm_cut"])) & \
                       (mm["GS"].abs() >= float(p["gs_cut"]))
        adata.uns["wgcna_membership"] = mm
        out["wgcna_membership"] = mm
    sizes = g["color"].value_counts()
    adata.uns["wgcna"] = {"parts": on, "layer": used, "power": float(v.get("power")),
                          "power_source": v.get("power_source"), "n_genes": int(v.get("n_genes", len(g))),
                          "n_samples": int(v.get("n_samples", adata.n_obs)), "gs_trait": gs,
                          "n_modules": int((sizes.index != "grey").sum()), "n_grey": int(sizes.get("grey", 0)),
                          "backend": "R WGCNA " + res["versions"].get("WGCNA", "?")}
    if project is not None:
        for name, t in out.items():
            t.to_csv(table_path(project, name), index=False)
            save_plot_data(t, project, name)
    return adata
