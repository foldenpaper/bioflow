"""Developmental potency prediction via CytoTRACE 2 (Kang 2025) and GCS (Gulati 2020)."""
from __future__ import annotations

import importlib.resources
from functools import lru_cache

import numpy as np
import pandas as pd
from scipy import sparse, stats
from sklearn.decomposition import PCA
from sklearn.metrics import pairwise_distances
from sklearn.preprocessing import MinMaxScaler

from bioflow.figures import save_plot_data
from bioflow.project import table_path

POTENCY_LABELS = [
    "Differentiated",
    "Unipotent",
    "Oligopotent",
    "Multipotent",
    "Pluripotent",
    "Totipotent",
]

DEFAULTS = dict(
    species="human",        # "human" | "mouse"
    backend="cytotrace2",   # "cytotrace2" (official weights) | "gcs" (BioFlow) | "auto" (opt-in fallback to gcs)
    group_key=None,
    layer=None,
    min_gene_overlap=500,
    n_neighbors=15,
    smooth_alpha=0.85,
    n_top_corr=200,
    flat_std_thresh=0.04,
    smooth_cytotrace2=True,
    seed=14,
)


def _to_dense(X) -> np.ndarray:
    return X.toarray().astype(np.float64) if sparse.issparse(X) else np.asarray(X, dtype=np.float64)


@lru_cache(maxsize=1)
def _load_cytotrace2_resources():
    res = importlib.resources.files("cytotrace2_py") / "resources"
    feats = pd.read_csv(str(res / "features_model_training.csv"))["0"].astype(str).tolist()
    mart = pd.read_csv(str(res / "mart_export.txt"), sep="\t").dropna().copy()
    # Pandas-3-safe one-to-one highest-identity human <-> mouse ortholog mapping
    m1 = mart.sort_values("%id. target Mouse gene identical to query gene").drop_duplicates("Gene name", keep="last")
    m2 = m1.sort_values("%id. query gene identical to target Mouse gene").drop_duplicates("Mouse gene name", keep="last")
    h2m = dict(zip(m2["Gene name"].astype(str), m2["Mouse gene name"].astype(str)))

    alias_df = pd.read_csv(str(res / "human_alias_list.txt"), sep="\t")
    h_alias = dict(zip(alias_df["Alias or Previous Gene name"].astype(str), alias_df["Mouse gene name"].astype(str)))

    feat_set = set(feats)
    for g in feats:
        if g not in set(h2m.values()):
            h2m[g.upper()] = g

    ma_df = pd.read_csv(str(res / "mouse_alias_list.txt"), sep="\t")
    m_alias = dict(zip(ma_df["alias"].astype(str), ma_df["mmgene"].astype(str)))

    import torch
    from cytotrace2_py.common import models

    bg = torch.load(str(res / "background.pt"), map_location="cpu", weights_only=False)
    model_paths = sorted((res / "models").iterdir())
    loaded_models = []
    for mp in model_paths:
        m = models.BinaryEncoder()
        m.load_state_dict(torch.load(str(mp), map_location="cpu", weights_only=False))
        m.eval()
        loaded_models.append(m)

    return feats, feat_set, h2m, h_alias, m_alias, bg, loaded_models


def _map_to_cytotrace2_space(X: np.ndarray, var_names: list[str], species: str):
    feats, feat_set, h2m, h_alias, m_alias, bg, loaded_models = _load_cytotrace2_resources()
    f_to_idx = {g: i for i, g in enumerate(feats)}

    cols_f, cols_x = [], []
    seen = set()
    for j, g in enumerate(var_names):
        gs = str(g)
        if species == "human":
            mg = h2m.get(gs) or h_alias.get(gs) or h2m.get(gs.upper())
        else:
            mg = gs if gs in feat_set else m_alias.get(gs)
        if mg in f_to_idx and mg not in seen:
            seen.add(mg)
            cols_f.append(f_to_idx[mg])
            cols_x.append(j)

    return len(cols_f), feats, cols_f, cols_x, bg, loaded_models


def _diffusion_smooth(score: np.ndarray, log2_mat: np.ndarray, n_top: int = 800, alpha: float = 0.85, max_iter: int = 30) -> np.ndarray:
    """Markov transition diffusion smoothing using top dispersion genes."""
    if len(score) < 5 or np.std(score) < 1e-8:
        return score.copy()
    mean_g = log2_mat.mean(axis=0)
    var_g = log2_mat.var(axis=0)
    disp = np.where(mean_g > 1e-8, var_g / np.maximum(mean_g, 1e-8), 0.0)
    top_idx = np.argsort(-disp)[: min(int(n_top), log2_mat.shape[1])]
    sub = log2_mat[:, top_idx]
    # Pearson cell-cell correlation similarity
    sub_c = sub - sub.mean(axis=1, keepdims=True)
    norms = np.maximum(np.linalg.norm(sub_c, axis=1, keepdims=True), 1e-12)
    Z = sub_c / norms
    C = np.clip(Z @ Z.T, 0.0, 1.0)
    np.fill_diagonal(C, 0.0)
    med_c = float(np.median(C))
    A = np.where(C > med_c, C, 0.0)
    row_s = A.sum(axis=1, keepdims=True)
    # Fallback self-loop if an isolated cell has zero neighbors
    isolated = (row_s.ravel() <= 1e-12)
    if np.any(isolated):
        A[isolated, isolated] = 1.0
        row_s = A.sum(axis=1, keepdims=True)
    P = A / np.maximum(row_s, 1e-12)

    s0 = score.copy()
    cur = s0.copy()
    for _ in range(max_iter):
        nxt = float(alpha) * (P @ cur) + (1.0 - float(alpha)) * s0
        if np.mean(np.abs(nxt - cur)) / (float(np.mean(np.abs(s0))) + 1e-6) < 1e-5:
            cur = nxt
            break
        cur = nxt
    return cur


def _run_cytotrace2_backend(X: np.ndarray, var_names: list[str], species: str, min_overlap: int, smooth_flag: bool, seed: int):
    import torch

    n_match, feats, cols_f, cols_x, bg, loaded_models = _map_to_cytotrace2_space(X, var_names, species)
    if n_match < int(min_overlap):
        raise ValueError(
            f"Only {n_match} genes matched CytoTRACE 2 {species} model features (< min_gene_overlap={min_overlap}). "
            "Check species parameter or use broad transcriptome input / backend='gcs'."
        )

    X_full = np.zeros((X.shape[0], len(feats)), dtype=np.float32)
    X_full[:, cols_f] = X[:, cols_x].astype(np.float32)
    row_sums = np.maximum(X_full.sum(axis=1, keepdims=True), 1e-12)
    log2_data = np.log2(1e6 * X_full / row_sums + 1.0)
    rank_data = stats.rankdata(-X_full, axis=1, method="average").astype(np.float32)

    x_r = torch.from_numpy(rank_data)
    x_l = torch.from_numpy(log2_data)
    order_vec = torch.arange(6, dtype=torch.float32).unsqueeze(1) / 5.0

    probs_all = []
    ords_all = []
    with torch.no_grad():
        # Batch inference to keep memory modest
        bs = 1024
        for m in loaded_models:
            m_probs, m_ords = [], []
            for start in range(0, X.shape[0], bs):
                end = min(start + bs, X.shape[0])
                logits = m(x_r[start:end], x_l[start:end], bg).squeeze(2)
                pr = torch.softmax(logits, dim=1)
                od = (pr @ order_vec).squeeze(1)
                m_probs.append(pr.numpy())
                m_ords.append(od.numpy())
            probs_all.append(np.vstack(m_probs))
            ords_all.append(np.concatenate(m_ords))

    mean_probs = np.mean(probs_all, axis=0)
    raw_order = np.mean(ords_all, axis=0).astype(np.float64)
    raw_potency_idx = np.argmax(mean_probs, axis=1)
    potency_labels = np.array([POTENCY_LABELS[i] for i in raw_potency_idx], dtype=object)

    if not smooth_flag or X.shape[0] < 30:
        final_score = np.clip(raw_order, 0.0, 1.0)
        is_flat = bool(float(np.std(raw_order)) < 0.02)
        return final_score, potency_labels, n_match, float(np.std(raw_order)), is_flat

    # Smoothing by Markov diffusion over top variable expressed genes (preserving inter-cluster boundaries)
    sub_l2 = log2_data[:, cols_f]
    sm_diff = _diffusion_smooth(raw_order, sub_l2, n_top=1000, alpha=0.55, max_iter=20)
    raw_std = float(np.std(sm_diff))
    is_flat = bool(raw_std < 0.025)

    final_score = np.clip(sm_diff, 0.0, 1.0)
    # Assign potency categories using official CytoTRACE 2 6-tier intervals [0, 1/6 .. 1]
    cat_idx = np.clip((final_score * 6.0 - 1e-9).astype(int), 0, 5)
    final_cats = np.array([POTENCY_LABELS[i] for i in cat_idx], dtype=object)
    return final_score, final_cats, n_match, raw_std, is_flat


def _run_gcs_backend(X: np.ndarray, n_top_corr: int, smooth_alpha: float, flat_std_thresh: float):
    """Gulati et al. (Science 2020) Gene Counts Signature (GCS) + diffusion smoothing."""
    row_sums = np.maximum(X.sum(axis=1, keepdims=True), 1e-12)
    log2_cpm = np.log2(1e6 * X / row_sums + 1.0)
    n_expr = (X > 0).sum(axis=1).astype(np.float64)

    # Pearson correlation of each gene across cells with total expressed gene count
    n_c = n_expr - n_expr.mean()
    n_norm = float(np.linalg.norm(n_c))
    if n_norm <= 1e-8 or float(np.std(n_expr)) <= 1e-8:
        return np.full(X.shape[0], 0.5), np.array(["Multipotent"] * X.shape[0], dtype=object), 0.0, True

    L_c = log2_cpm - log2_cpm.mean(axis=0, keepdims=True)
    L_norm = np.linalg.norm(L_c, axis=0)
    corrs = np.where(L_norm > 1e-8, (n_c @ L_c) / (n_norm * np.maximum(L_norm, 1e-8)), 0.0)
    pos_idx = np.where(corrs > 0.05)[0]
    if len(pos_idx) < 5:
        pos_idx = np.argsort(-corrs)[: min(20, X.shape[1])]
    else:
        pos_idx = pos_idx[np.argsort(-corrs[pos_idx])[: int(n_top_corr)]]

    gcs = log2_cpm[:, pos_idx].mean(axis=1)
    # Check raw signal variance relative to baseline expression noise before min-max stretching
    gcs_norm = gcs - np.mean(gcs)
    rel_spread = float(np.std(gcs_norm)) / max(float(np.mean(gcs)), 1.0)
    ng_cv = float(np.std(n_expr)) / max(float(np.mean(n_expr)), 1.0)

    sm = _diffusion_smooth(gcs, log2_cpm, alpha=float(smooth_alpha), max_iter=25)
    raw_std = float(np.std(sm))
    is_flat = bool(rel_spread < float(flat_std_thresh) and ng_cv < 0.08)

    s_min, s_max = float(np.min(sm)), float(np.max(sm))
    if s_max - s_min <= 1e-10:
        scores = np.full(X.shape[0], 0.5)
        is_flat = True
    else:
        scores = (sm - s_min) / (s_max - s_min)

    cat_idx = np.clip((scores * 6.0 - 1e-9).astype(int), 0, 5)
    cats = np.array([POTENCY_LABELS[i] for i in cat_idx], dtype=object)
    return scores, cats, raw_std, is_flat


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    species = str(p["species"]).lower()
    if species not in {"human", "mouse"}:
        raise ValueError(f"species must be 'human' or 'mouse', got {p['species']!r}")

    backend = str(p["backend"]).lower()
    if backend not in {"auto", "cytotrace2", "gcs"}:
        raise ValueError(f"backend must be 'auto', 'cytotrace2', or 'gcs', got {p['backend']!r}")

    X_raw = adata.layers[p["layer"]] if (p["layer"] and p["layer"] in adata.layers) else adata.X
    if p["layer"] is not None and p["layer"] not in adata.layers:
        raise ValueError(f"layer {p['layer']!r} not found")
    X = _to_dense(X_raw)
    if np.any(X < -1e-6):
        raise ValueError("cytotrace2_potency requires non-negative counts/CPM/log-expression (negative z-scored input refused)")
    if float(np.max(X)) <= 0.0:
        raise ValueError("Input expression matrix is all zero")

    n_matched = 0
    used_backend = backend
    if backend == "auto":
        try:
            n_match_probe, *_ = _map_to_cytotrace2_space(X, list(adata.var_names), species)
            used_backend = "cytotrace2" if n_match_probe >= int(p["min_gene_overlap"]) else "gcs"
        except Exception:
            used_backend = "gcs"

    if used_backend == "cytotrace2":
        scores, cats, n_matched, raw_spread, is_flat = _run_cytotrace2_backend(
            X, list(adata.var_names), species, int(p["min_gene_overlap"]), bool(p["smooth_cytotrace2"]), int(p["seed"])
        )
    else:
        scores, cats, raw_spread, is_flat = _run_gcs_backend(
            X, int(p["n_top_corr"]), float(p["smooth_alpha"]), float(p["flat_std_thresh"])
        )

    adata.obs["cytotrace_score"] = scores.astype(float)
    adata.obs["cytotrace_potency"] = pd.Categorical(cats, categories=POTENCY_LABELS)

    gkey = p["group_key"]
    cl_df = pd.DataFrame()
    root_cluster = None
    if gkey is not None:
        if gkey not in adata.obs.columns:
            raise ValueError(f"group_key {gkey!r} not found in adata.obs")
        tmp = pd.DataFrame({"cluster": adata.obs[gkey].astype(str).to_numpy(), "cytotrace_score": scores})
        cl_df = (
            tmp.groupby("cluster", observed=True)["cytotrace_score"]
            .agg(n_cells="count", mean_potency="mean", median_potency="median", std_potency="std")
            .reset_index()
            .sort_values("mean_potency", ascending=False)
            .reset_index(drop=True)
        )
        root_cluster = str(cl_df.iloc[0]["cluster"]) if not cl_df.empty else None

    cell_df = pd.DataFrame({
        "cell_id": adata.obs_names.astype(str),
        "cytotrace_score": np.round(scores, 6),
        "cytotrace_potency": cats.astype(str),
        "cluster": adata.obs[gkey].astype(str).to_numpy() if gkey else "",
    })

    adata.uns["cytotrace_potency"] = {
        "backend": used_backend,
        "species": species,
        "n_matched_genes": int(n_matched),
        "raw_spread": float(raw_spread),
        "is_flat_population": bool(is_flat),
        "recommended_root_cell": str(adata.obs_names[int(np.argmax(scores))]),
        "recommended_root_cluster": root_cluster,
        "cluster_summary": cl_df,
        "summary": cell_df,
    }

    if project is not None:
        cell_df.to_csv(table_path(project, "cytotrace_potency"), index=False)
        if not cl_df.empty:
            cl_df.to_csv(table_path(project, "cytotrace_cluster_summary"), index=False)
        save_plot_data(cell_df, project, "cytotrace_potency")

    return adata
