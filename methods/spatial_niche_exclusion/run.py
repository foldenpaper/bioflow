"""Spatial interface detection, boundary distance gradients, and immune exclusion.

Implements section-isolated kNN interface classification (core, interface_in,
interface_out, distal), Euclidean boundary distance gradients, first-ring
neighborhood composition, and permutation-calibrated co-localization / mutual
exclusion testing.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse, spatial, stats
from statsmodels.stats.multitest import multipletests

from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    spatial_key="spatial",
    library_key=None,
    domain_key=None,
    ref_domain=None,
    k_neighbors=6,
    features=None,
    abundance_cols=None,
    abundance_obsm=None,
    n_perm=200,
    fdr_thresh=0.05,
    layer=None,
    seed=0,
)


def _resolve_library_key(adata, library_key: str | None) -> str | None:
    if library_key is not None:
        if library_key not in adata.obs.columns:
            raise ValueError(f"obs['{library_key}'] missing")
        return library_key
    for cand in ("library_id", "sample", "slide", "section"):
        if cand in adata.obs.columns and adata.obs[cand].nunique(dropna=False) > 1:
            return cand
    return None


def _extract_feature(adata, name: str, layer: str | None) -> np.ndarray:
    if name in adata.obs.columns:
        return pd.to_numeric(adata.obs[name], errors="coerce").to_numpy(dtype=float)
    vnames = adata.var_names.astype(str)
    if name in vnames.values:
        j = int(np.where(vnames == name)[0][0])
        X = adata.layers[layer] if layer is not None else adata.X
        col = X[:, j]
        return np.asarray(col.toarray() if sparse.issparse(col) else col, dtype=float).ravel()
    raise ValueError(f"feature {name!r} not found in adata.obs or adata.var_names")


def _extract_abundances(adata, abundance_cols, abundance_obsm) -> pd.DataFrame | None:
    if abundance_obsm is not None:
        if abundance_obsm not in adata.obsm:
            raise ValueError(f"obsm['{abundance_obsm}'] missing")
        obj = adata.obsm[abundance_obsm]
        if isinstance(obj, pd.DataFrame):
            return obj.copy()
        arr = np.asarray(obj, dtype=float)
        cols = list(abundance_cols) if abundance_cols else [f"cell_{i}" for i in range(arr.shape[1])]
        return pd.DataFrame(arr, index=adata.obs_names, columns=cols)
    if abundance_cols:
        missing = [c for c in abundance_cols if c not in adata.obs.columns]
        if missing:
            raise ValueError(f"abundance_cols missing from adata.obs: {missing}")
        return adata.obs[list(abundance_cols)].apply(pd.to_numeric, errors="coerce")
    return None


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    skey = p["spatial_key"]
    if skey not in adata.obsm:
        raise ValueError(f"obsm['{skey}'] coordinates are required")
    coords_all = np.asarray(adata.obsm[skey], dtype=float)
    if coords_all.ndim != 2 or coords_all.shape[0] != adata.n_obs or coords_all.shape[1] < 2:
        raise ValueError(f"obsm['{skey}'] must have shape (n_obs, >=2)")
    coords_2d = coords_all[:, :2]
    if not np.all(np.isfinite(coords_2d)):
        raise ValueError("spatial coordinates contain NaN/inf")

    lib_col = _resolve_library_key(adata, p["library_key"])
    sec_vals = adata.obs[lib_col].astype(str).to_numpy() if lib_col else np.repeat("Section_1", adata.n_obs)
    sections = list(dict.fromkeys(sec_vals))

    dkey = p["domain_key"]
    ref_dom = p["ref_domain"]
    k_nbr = max(1, int(p["k_neighbors"]))

    zones = np.repeat("unassigned", adata.n_obs).astype(object)
    dists = np.full(adata.n_obs, np.nan, dtype=float)

    # First-ring kNN indices per global observation (strictly within section)
    nbr_lists: list[np.ndarray] = [np.empty(0, dtype=int) for _ in range(adata.n_obs)]
    for sec in sections:
        idx_sec = np.where(sec_vals == sec)[0]
        c_sec = coords_2d[idx_sec]
        n_sec = len(idx_sec)
        if n_sec > 1:
            tree = spatial.cKDTree(c_sec)
            k_eff = min(k_nbr + 1, n_sec)
            _, nn_local = tree.query(c_sec, k=k_eff)
            for li in range(n_sec):
                nbr_local = nn_local[li, 1:] if k_eff > 1 else np.empty(0, dtype=int)
                nbr_lists[idx_sec[li]] = idx_sec[nbr_local]

        if dkey is not None and ref_dom is not None:
            if dkey not in adata.obs.columns:
                raise ValueError(f"domain_key {dkey!r} missing from adata.obs")
            dom_sec = adata.obs[dkey].astype(str).to_numpy()[idx_sec]
            is_ref = dom_sec == str(ref_dom)
            if np.any(is_ref):
                ref_tree = spatial.cKDTree(c_sec[is_ref])
                d_sec, _ = ref_tree.query(c_sec, k=1)
                dists[idx_sec] = d_sec
                for li, gi in enumerate(idx_sec):
                    nbr_g = nbr_lists[gi]
                    nbr_ref = (adata.obs[dkey].astype(str).to_numpy()[nbr_g] == str(ref_dom)) if len(nbr_g) else np.empty(0, dtype=bool)
                    if is_ref[li]:
                        zones[gi] = "core" if (len(nbr_ref) == 0 or np.all(nbr_ref)) else "interface_in"
                    else:
                        zones[gi] = "interface_out" if np.any(nbr_ref) else "distal"

    if dkey is not None and ref_dom is not None:
        adata.obs["spatial_zone"] = pd.Categorical(zones)
        adata.obs["dist_to_ref"] = dists

    # Distance gradients on non-reference spots
    grad_rows = []
    if p["features"] and dkey is not None and ref_dom is not None:
        valid_mask = np.isfinite(dists) & (dists > 0)
        if int(valid_mask.sum()) >= 5:
            for feat in p["features"]:
                vec = _extract_feature(adata, str(feat), p["layer"])
                ok = valid_mask & np.isfinite(vec)
                if int(ok.sum()) < 5 or np.std(vec[ok]) <= 1e-12:
                    continue
                rho, pval = stats.spearmanr(dists[ok], vec[ok])
                grad_rows.append({
                    "feature": str(feat),
                    "n_spots": int(ok.sum()),
                    "spearman_r": float(rho),
                    "pval": float(pval),
                    "direction": "higher_near_interface" if rho < 0 else "higher_distal",
                })
    grad_df = pd.DataFrame(grad_rows)
    if not grad_df.empty:
        grad_df["padj"] = multipletests(grad_df["pval"], method="fdr_bh")[1]
        grad_df = grad_df.sort_values(["padj", "pval"])

    # Co-localization / spatial exclusion + first-ring neighbor composition
    abund_df = _extract_abundances(adata, p["abundance_cols"], p["abundance_obsm"])
    coloc_rows, nbh_rows = [], []
    rng = np.random.default_rng(int(p["seed"]))
    if abund_df is not None and abund_df.shape[1] >= 2:
        A = abund_df.to_numpy(dtype=float)
        cols = list(abund_df.columns)
        # First-ring smoothed abundances strictly within section
        A_nbr = np.zeros_like(A)
        for i in range(adata.n_obs):
            nbr = nbr_lists[i]
            A_nbr[i] = A[nbr].mean(axis=0) if len(nbr) else A[i]

        n_perm = max(20, int(p["n_perm"]))
        sec_idx_list = [np.where(sec_vals == sec)[0] for sec in sections]
        # Pre-compute within-section permutations
        perm_orders = []
        for _ in range(n_perm):
            order = np.arange(adata.n_obs)
            for idx_sec in sec_idx_list:
                order[idx_sec] = rng.permutation(idx_sec)
            perm_orders.append(order)

        for i in range(len(cols)):
            for j in range(i + 1, len(cols)):
                x = A[:, i]
                y = A[:, j]
                y_nb = A_nbr[:, j]
                r_spot, _ = stats.spearmanr(x, y)
                r_nb, _ = stats.spearmanr(x, y_nb)
                # Rank transform for fast permutation p-value
                rx = stats.rankdata(x)
                ry = stats.rankdata(y)
                rx_c = rx - rx.mean()
                ry_c = ry - ry.mean()
                denom = max(float(np.linalg.norm(rx_c) * np.linalg.norm(ry_c)), 1e-12)
                obs_r = float(np.dot(rx_c, ry_c) / denom)
                ge = 0
                for ord_idx in perm_orders:
                    rp = float(np.dot(rx_c, ry_c[ord_idx]) / denom)
                    if abs(rp) >= abs(obs_r) - 1e-12:
                        ge += 1
                pval_perm = float((1 + ge) / (1 + n_perm))
                coloc_rows.append({
                    "cell_a": cols[i],
                    "cell_b": cols[j],
                    "spearman_spot": float(r_spot),
                    "spearman_neighbor": float(r_nb),
                    "pval_perm": pval_perm,
                })

        if dkey is not None and ref_dom is not None:
            ref_mask = adata.obs[dkey].astype(str).to_numpy() == str(ref_dom)
            if np.any(ref_mask):
                nbh_mean = A_nbr[ref_mask].mean(axis=0)
                for col, val in zip(cols, nbh_mean):
                    nbh_rows.append({"ref_domain": str(ref_dom), "neighbor_component": col, "mean_first_ring": float(val)})

    coloc_df = pd.DataFrame(coloc_rows)
    if not coloc_df.empty:
        coloc_df["padj"] = multipletests(coloc_df["pval_perm"], method="fdr_bh")[1]
        fdr_cut = float(p["fdr_thresh"])
        coloc_df["relation"] = np.where(
            coloc_df["padj"] >= fdr_cut,
            "neutral",
            np.where(coloc_df["spearman_spot"] < 0, "excluded", "co-localized"),
        )
        coloc_df = coloc_df.sort_values(["padj", "pval_perm"])
    nbh_df = pd.DataFrame(nbh_rows)

    adata.uns["spatial_niche_exclusion"] = {
        "distance_gradients": grad_df,
        "coloc_exclusion": coloc_df,
        "neighbor_composition": nbh_df,
    }

    if project is not None:
        if not grad_df.empty:
            grad_df.to_csv(table_path(project, "spatial_distance_gradients"), index=False)
            save_plot_data(grad_df, project, "spatial_distance_gradients")
        if not coloc_df.empty:
            coloc_df.to_csv(table_path(project, "spatial_coloc_exclusion"), index=False)
            save_plot_data(coloc_df, project, "spatial_coloc_exclusion")
        if not nbh_df.empty:
            nbh_df.to_csv(table_path(project, "spatial_neighbor_composition"), index=False)

    return adata
