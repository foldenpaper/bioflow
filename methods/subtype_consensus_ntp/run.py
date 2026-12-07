"""Consensus clustering molecular subtyping and Nearest Template Prediction (NTP).

Discovery: consensus clustering by the authors' Bioconductor package ConsensusClusterPlus (hierarchical, Pearson;
Wilkerson & Hayes 2010), then BioFlow's K choice (PAC + consensus silhouette) and marker templates.
Prediction: Nearest Template Prediction (Hoshida 2010) by CMScaller::ntp (cosine, permutation p, FDR).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse, stats
from sklearn.metrics import silhouette_score

from bioflow import genes as G
from bioflow import methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    mode=None,               # "discover" | "predict" | "both" (auto: both if templates is None else predict)
    templates=None,          # dict[str, list[str]]
    k_range=(2, 3, 4, 5),
    n_reps=50,
    p_item=0.8,
    p_feature=0.8,
    n_features=500,
    n_template_genes=25,
    n_perm=500,
    fdr_thresh=0.05,
    pac_bounds=(0.1, 0.9),
    layer=None,
    seed=0,
)


def _dense(adata, layer: str | None) -> np.ndarray:
    X = adata.layers[layer] if layer is not None else adata.X
    arr = np.asarray(X.toarray() if sparse.issparse(X) else X, dtype=float)
    if not np.all(np.isfinite(arr)):
        raise ValueError("expression matrix contains non-finite values")
    return arr


def _consensus_discover(X: np.ndarray, var_names: pd.Index, p: dict):
    n_obs, n_vars = X.shape
    if n_obs < 12 or n_vars < 6:
        raise ValueError("consensus clustering discovery requires at least 12 samples and 6 features")
    mad = np.median(np.abs(X - np.median(X, axis=0, keepdims=True)), axis=0)
    sd = np.std(X, axis=0)
    score = np.where(mad > 0, mad, sd)
    n_top = min(int(p["n_features"]), n_vars)
    top_idx = np.argsort(-score, kind="mergesort")[:n_top]
    X_top = X[:, top_idx]
    # Gene-wise z-score across samples
    mu = X_top.mean(axis=0, keepdims=True)
    sig = X_top.std(axis=0, keepdims=True)
    sig = np.where(sig > 1e-8, sig, 1.0)
    Z = (X_top - mu) / sig

    n_reps = max(10, int(p["n_reps"]))
    m_item = max(4, int(round(float(p["p_item"]) * n_obs)))
    lo_b, hi_b = float(p["pac_bounds"][0]), float(p["pac_bounds"][1])
    k_values = [int(k) for k in p["k_range"] if 2 <= int(k) < m_item]
    if not k_values:
        raise ValueError("no valid K in k_range for consensus clustering")
    sample_ids = [f"s{i}" for i in range(n_obs)]
    ccp = rcall.call(methods.get("subtype_consensus_ntp"),
                     {"Z": pd.DataFrame(Z, index=sample_ids)},
                     {"step": "consensus", "max_k": max(k_values), "k_values": k_values, "reps": n_reps,
                      "p_item": float(p["p_item"]), "p_feature": float(p["p_feature"]), "seed": int(p["seed"])})

    k_rows = []
    best_k = None
    best_score = -np.inf
    best_labels = None
    best_consensus = None

    for k_int in k_values:
        M = ccp["tables"][f"cm{k_int}"].to_numpy(dtype=float)
        tri = M[np.triu_indices(n_obs, k=1)]
        pac = float(np.mean((tri > lo_b) & (tri < hi_b)))
        # ConsensusClusterPlus's own final classes (hierarchical clustering of the consensus matrix)
        final_cl = ccp["tables"][f"cl{k_int}"].reindex(sample_ids)["cluster"].to_numpy(dtype=int) - 1
        sil_c = float(silhouette_score(1.0 - M, final_cl, metric="precomputed")) if len(np.unique(final_cl)) > 1 else 0.0
        # Silhouette on z-scored expression for biological separation check
        sil_expr = float(silhouette_score(Z, final_cl)) if len(np.unique(final_cl)) > 1 else 0.0
        # Selection score prioritizes low PAC and high consensus silhouette
        sel_score = (1.0 - pac) + 0.5 * sil_c + 0.25 * sil_expr
        k_rows.append({
            "k": k_int,
            "pac": round(pac, 4),
            "consensus_silhouette": round(sil_c, 4),
            "expr_silhouette": round(sil_expr, 4),
            "selection_score": round(sel_score, 4),
        })
        if sel_score > best_score:
            best_score = sel_score
            best_k = k_int
            best_labels = final_cl
            best_consensus = M

    if best_k is None or best_labels is None:
        raise ValueError("no valid K in k_range for consensus clustering")

    k_df = pd.DataFrame(k_rows)
    best_row = k_df.loc[k_df["k"] == best_k].iloc[0]
    null_flag = bool(best_row["pac"] > 0.25 or best_row["expr_silhouette"] < 0.12)
    labels_str = np.asarray([f"Subtype_{c + 1}" for c in best_labels], dtype=object)

    # Extract positive class marker templates (one-vs-rest Welch t-stat)
    templates: dict[str, list[str]] = {}
    tmpl_rows = []
    n_t = max(3, int(p["n_template_genes"]))
    # Full gene z-score for template extraction
    mu_all = X.mean(axis=0, keepdims=True)
    sig_all = np.where(X.std(axis=0, keepdims=True) > 1e-8, X.std(axis=0, keepdims=True), 1.0)
    Z_all = (X - mu_all) / sig_all
    vnames = var_names.astype(str).to_numpy()
    for st in sorted(set(labels_str)):
        m1 = labels_str == st
        m0 = ~m1
        t_vals, p_vals = stats.ttest_ind(Z_all[m1], Z_all[m0], axis=0, equal_var=False)
        t_vals = np.nan_to_num(t_vals, nan=0.0)
        order = np.argsort(-t_vals)[:n_t]
        genes_st = [str(vnames[j]) for j in order if t_vals[j] > 0]
        if not genes_st:
            genes_st = [str(vnames[j]) for j in order[:3]]
        templates[st] = genes_st
        for rank_i, j in enumerate(order[:n_t], 1):
            tmpl_rows.append({
                "subtype": st,
                "gene": str(vnames[j]),
                "rank": rank_i,
                "t_stat": float(t_vals[j]),
                "pval": float(p_vals[j]) if np.isfinite(p_vals[j]) else 1.0,
            })

    return labels_str, k_df, best_k, null_flag, templates, pd.DataFrame(tmpl_rows), best_consensus


def _ntp_predict(X: np.ndarray, var_names: pd.Index, obs_names: pd.Index, templates: dict, n_perm: int, fdr_thresh: float, seed: int):
    if not isinstance(templates, dict) or len(templates) < 2:
        raise ValueError("templates must be a dict with >= 2 subtypes")
    lookup = G.build_data_lookup(var_names)
    vmap = {str(v): i for i, v in enumerate(var_names)}

    classes = list(templates.keys())
    class_indices: dict[str, list[int]] = {}
    union_idx: list[int] = []
    seen = set()
    for cls in classes:
        idxs = []
        for g in templates[cls]:
            sym = G.resolve_symbol(str(g), lookup)
            if sym is not None and sym in vmap:
                j = vmap[sym]
                idxs.append(j)
                if j not in seen:
                    seen.add(j)
                    union_idx.append(j)
        class_indices[cls] = list(dict.fromkeys(idxs))

    if len(union_idx) < 4:
        raise ValueError("fewer than 4 template genes matched adata.var_names")

    # CMScaller::ntp expects row-wise centred and scaled features: standardize genes across samples when
    # there are enough samples (>= 10); a small cohort goes in as given.
    X_u = X[:, union_idx].astype(float)
    if X_u.shape[0] >= 10:
        g_mu = X_u.mean(axis=0, keepdims=True)
        g_sd = np.where(X_u.std(axis=0, keepdims=True) > 1e-8, X_u.std(axis=0, keepdims=True), 1.0)
        X_u = (X_u - g_mu) / g_sd
    vn = var_names.astype(str)
    u_genes = [str(vn[j]) for j in union_idx]
    tmpl_class = [c for c in classes for _ in class_indices[c]]
    tmpl_probe = [str(vn[j]) for c in classes for j in class_indices[c]]
    if any(not class_indices[c] for c in classes):
        raise ValueError("at least one subtype template had zero matched genes in adata.var_names")
    sids = [str(o) for o in obs_names]
    r = rcall.call(methods.get("subtype_consensus_ntp"),
                   {"X": pd.DataFrame(X_u, index=sids, columns=u_genes), "tmpl_class": tmpl_class,
                    "tmpl_probe": tmpl_probe},
                   {"step": "ntp", "n_perm": max(100, int(n_perm)), "seed": int(seed)})["tables"]["ntp"].reindex(sids)
    nearest = r["prediction"].astype(str).to_numpy()
    dist_cols = [f"d.{c}" for c in classes]
    min_dist = r[dist_cols].min(axis=1).to_numpy(dtype=float)
    pvals = r["p.value"].to_numpy(dtype=float)
    fdr = r["FDR"].to_numpy(dtype=float)
    pred = np.where(fdr < float(fdr_thresh), nearest.astype(object), "unassigned")

    df = pd.DataFrame({
        "sample_id": obs_names.astype(str),
        "predicted_subtype": pred,
        "nearest_subtype": nearest,
        "cosine_distance": np.round(min_dist, 4),
        "pval": pvals,
        "fdr": fdr,
    })
    return pred, fdr, min_dist, df


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    mode = p["mode"]
    if mode is None:
        mode = "both" if p["templates"] is None else "predict"
    mode = str(mode).lower()
    if mode not in {"discover", "predict", "both"}:
        raise ValueError(f"mode must be 'discover', 'predict', or 'both', got {mode!r}")

    X = _dense(adata, p["layer"])
    k_df = pd.DataFrame()
    tmpl_df = pd.DataFrame()
    best_k = None
    null_flag = False
    templates = p["templates"]
    disc_labels = None

    if mode in {"discover", "both"}:
        disc_labels, k_df, best_k, null_flag, templates, tmpl_df, _ = _consensus_discover(X, adata.var_names, p)
        adata.obs["discovered_subtype"] = pd.Categorical(disc_labels)

    if mode in {"predict", "both"}:
        pred, fdr, dist, ntp_df = _ntp_predict(
            X, adata.var_names, adata.obs_names, templates, int(p["n_perm"]), float(p["fdr_thresh"]), int(p["seed"])
        )
        adata.obs["molecular_subtype"] = pd.Categorical(pred)
        adata.obs["ntp_fdr"] = fdr
        adata.obs["ntp_distance"] = dist
    else:
        adata.obs["molecular_subtype"] = pd.Categorical(disc_labels)
        ntp_df = pd.DataFrame({
            "sample_id": adata.obs_names.astype(str),
            "predicted_subtype": disc_labels,
        })

    adata.uns["subtype_consensus_ntp"] = {
        "mode": mode,
        "best_k": best_k,
        "null_structure_flag": null_flag,
        "k_metrics": k_df,
        "templates": templates,
        "assignments": ntp_df,
    }

    if project is not None:
        ntp_df.to_csv(table_path(project, "subtype_assignments"), index=False)
        save_plot_data(ntp_df, project, "subtype_assignments")
        if not k_df.empty:
            k_df.to_csv(table_path(project, "consensus_k_metrics"), index=False)
        if not tmpl_df.empty:
            tmpl_df.to_csv(table_path(project, "subtype_templates"), index=False)

    return adata
