"""Entropy-based single-cell cluster purity via ROGUE (Liu et al., Nat Commun 2020).

Computed by the authors' R package ROGUE (official.R): SE_fun entropy-expression fit, ent.toli
outlier-cell trimming and CalculateRogue, ROGUE = 1 - sum(|ds|) / (sum(|ds|) + K) per cluster.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow import methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    cluster_key="cell_type",
    platform="UMI",          # "UMI" (K=45) | "full-length" (K=500)
    k_const=None,
    span=0.5,
    r=1.0,
    remove_outlier_n=2,
    fdr_thresh=0.05,
    purity_threshold=0.90,
    min_cells=15,
    layer=None,
    seed=0,
)


def _get_raw_counts(adata, layer: str | None):
    if layer is not None:
        if layer not in adata.layers:
            raise ValueError(f"layer {layer!r} not found")
        X = adata.layers[layer]
    else:
        X = adata.X
    if not methods._is_integer_counts(X):
        raise ValueError("ROGUE requires raw non-negative integer counts (got non-integer/normalized values)")
    return X



def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    ckey = p["cluster_key"]
    if ckey not in adata.obs.columns:
        raise ValueError(f"cluster_key {ckey!r} not found in adata.obs")
    X = _get_raw_counts(adata, p["layer"])

    plat = str(p["platform"]).lower()
    if p["k_const"] is not None:
        k_const = float(p["k_const"])
    elif plat in {"umi", "10x", "droplet"}:
        k_const = 45.0
    elif plat in {"full-length", "full_length", "smart-seq2", "smartseq2"}:
        k_const = 500.0
    else:
        raise ValueError(f"platform must be 'UMI' or 'full-length', got {p['platform']!r}")

    labels = adata.obs[ckey].astype(str).to_numpy()
    platform = "UMI" if plat in {"umi", "10x", "droplet"} else "full-length"
    res = rcall.call(methods.get("cluster_purity_rogue"),
                     {"X": rcall.matrix(X, adata.obs_names, adata.var_names), "labels": labels.tolist()},
                     {"platform": platform, "k_const": k_const, "span": float(p["span"]), "r": float(p["r"]),
                      "remove_outlier_n": int(p["remove_outlier_n"]), "fdr_thresh": float(p["fdr_thresh"]),
                      "min_cells": int(p["min_cells"])})
    rows = []
    rogue_map = {}
    for _, rr in res["tables"]["res"].iterrows():
        r_val = float(rr["rogue"]) if pd.notna(rr["rogue"]) else np.nan
        pure_flag = True if not np.isfinite(r_val) else bool(r_val >= float(p["purity_threshold"]))
        rogue_map[str(rr["cluster"])] = r_val
        rows.append({"cluster": str(rr["cluster"]), "n_cells": int(rr["n_cells"]),
                     "n_sig_genes": int(rr["n_sig_genes"]), "sum_ds": round(float(rr["sum_ds"]), 4),
                     "rogue": round(r_val, 4) if np.isfinite(r_val) else np.nan,
                     "pure_flag": pure_flag, "recommend_split": not pure_flag})

    res_df = pd.DataFrame(rows).sort_values("rogue", ascending=True, na_position="last")
    valid_vals = res_df["rogue"].dropna().to_numpy(dtype=float)
    med_rogue = float(np.median(valid_vals)) if len(valid_vals) else np.nan

    adata.obs["cluster_rogue"] = pd.Series(labels, index=adata.obs_names).map(rogue_map).to_numpy(dtype=float)
    adata.uns["rogue_purity"] = {
        "cluster_key": ckey,
        "platform": p["platform"],
        "k_const": k_const,
        "backend": "R ROGUE " + res["versions"].get("ROGUE", "?"),
        "median_rogue": med_rogue,
        "summary": res_df,
    }

    if project is not None:
        res_df.to_csv(table_path(project, "cluster_purity_rogue"), index=False)
        save_plot_data(res_df, project, "cluster_purity_rogue")

    return adata
