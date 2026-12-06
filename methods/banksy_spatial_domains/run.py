"""BANKSY spatially informed domain segmentation (Singhal et al., Nature Genetics 2024).

Constructs the per-section augmented cell-microenvironment feature matrix combining:
  - scaled intrinsic expression Z (weight sqrt(1 - lambda_param)),
  - Gaussian distance-weighted neighborhood mean M0 (m = 0 harmonic),
  - Azimuthal Gabor Filter local gradient magnitude M1 (m = 1 harmonic),
strictly isolated within each spatial section (`library_id` / `sample`), followed by PCA,
Leiden clustering, and marker-program domain naming compatible with `spatial_condition`.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import sparse

from bioflow import genes as G, methods
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    lambda_param=0.8,
    k_geom=15,
    agf_weight=0.5,
    n_pcs=20,
    resolution=0.5,
    n_neighbors=15,
    spatial_key="spatial",
    library_key=None,
    markers=None,
    allow_unlabelled=False,
    min_score=0.2,
    seed=0,
    key="cell_type",
)


def _load_leiden_helpers():
    p = Path(__file__).resolve().parent.parent / "leiden_marker_annotation" / "run.py"
    spec = importlib.util.spec_from_file_location("bioflow_leiden_helpers", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def _resolve_library_key(adata, library_key: str | None) -> str | None:
    if library_key is not None:
        if library_key not in adata.obs.columns:
            raise ValueError(f"obs['{library_key}'] missing")
        return library_key
    for cand in ("library_id", "sample", "slide", "section"):
        if cand in adata.obs.columns and adata.obs[cand].nunique(dropna=False) > 1:
            return cand
    return None


def _section_banksy_blocks(Z_sec: np.ndarray, coords: np.ndarray, k_geom: int) -> tuple[np.ndarray, np.ndarray]:
    """Compute Gaussian-weighted neighborhood mean (m=0) and azimuthal Gabor magnitude (m=1) for one section."""
    from sklearn.neighbors import NearestNeighbors

    n = Z_sec.shape[0]
    if n <= 1:
        zeros = np.zeros_like(Z_sec, dtype=np.float32)
        return zeros, zeros
    k = min(max(int(k_geom), 1), n - 1)
    nn = NearestNeighbors(n_neighbors=k + 1, metric="euclidean")
    nn.fit(coords)
    dists, idx = nn.kneighbors(coords)
    nbr_dists = dists[:, 1:]
    nbr_idx = idx[:, 1:]

    med_d = float(np.median(nbr_dists[:, 0]))
    sigma = med_d if med_d > 1e-8 else float(np.mean(nbr_dists) + 1e-6)
    raw_w = np.exp(-0.5 * (nbr_dists / sigma) ** 2)
    row_sums = raw_w.sum(axis=1, keepdims=True)
    row_sums = np.where(row_sums > 0, row_sums, 1.0)
    w_norm = raw_w / row_sums

    rows = np.repeat(np.arange(n), k)
    cols = nbr_idx.ravel()
    W0 = sparse.csr_matrix((w_norm.ravel(), (rows, cols)), shape=(n, n))
    M0 = np.asarray(W0 @ Z_sec, dtype=np.float32)

    dx = coords[nbr_idx, 0] - coords[:, [0]]
    dy = coords[nbr_idx, 1] - coords[:, [1]]
    theta = np.arctan2(dy, dx)
    w_cos = (w_norm * np.cos(theta)).ravel()
    w_sin = (w_norm * np.sin(theta)).ravel()
    W_cos = sparse.csr_matrix((w_cos, (rows, cols)), shape=(n, n))
    W_sin = sparse.csr_matrix((w_sin, (rows, cols)), shape=(n, n))
    g_cos = np.asarray(W_cos @ Z_sec, dtype=np.float32)
    g_sin = np.asarray(W_sin @ Z_sec, dtype=np.float32)
    M1 = np.sqrt(g_cos * g_cos + g_sin * g_sin, dtype=np.float32)
    return M0, M1


def _scale_block(block: np.ndarray) -> np.ndarray:
    mean = block.mean(axis=0, keepdims=True)
    sd = block.std(axis=0, keepdims=True)
    sd = np.where(sd > 1e-8, sd, 1.0)
    return ((block - mean) / sd).astype(np.float32)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    if p["spatial_key"] not in adata.obsm:
        raise ValueError(f"obsm['{p['spatial_key']}'] coordinates are required")
    lam = float(p["lambda_param"])
    if not (0.0 <= lam <= 1.0):
        raise ValueError(f"lambda_param must be in [0, 1], got {lam}")
    if methods._is_integer_counts(adata.X):
        raise ValueError(
            "BANKSY expects log1p_1e4 normalized expression in .X (run normalize_hvg_pca first); "
            "got raw integer counts"
        )
    leiden_mod = _load_leiden_helpers()
    markers = None
    if p["markers"] is not None or not p["allow_unlabelled"]:
        markers = leiden_mod._resolve_markers(p["markers"])

    import scanpy as sc
    from sklearn.decomposition import PCA

    coords_all = np.asarray(adata.obsm[p["spatial_key"]], dtype=np.float64)
    if coords_all.ndim != 2 or coords_all.shape[0] != adata.n_obs or coords_all.shape[1] < 2:
        raise ValueError(f"obsm['{p['spatial_key']}'] must have shape (n_obs, >=2)")
    coords_2d = coords_all[:, :2]

    use_hvg = "highly_variable" in adata.var.columns and int(adata.var["highly_variable"].sum()) >= 5
    var_mask = adata.var["highly_variable"].to_numpy(dtype=bool) if use_hvg else np.ones(adata.n_vars, dtype=bool)
    X_sub = adata.X[:, var_mask]
    X_dense = X_sub.toarray().astype(np.float32) if sparse.issparse(X_sub) else np.asarray(X_sub, dtype=np.float32)
    Z = _scale_block(X_dense)

    lib_col = _resolve_library_key(adata, p["library_key"])
    M0 = np.zeros_like(Z, dtype=np.float32)
    M1 = np.zeros_like(Z, dtype=np.float32)
    if lib_col is None:
        M0, M1 = _section_banksy_blocks(Z, coords_2d, int(p["k_geom"]))
    else:
        sec_vals = adata.obs[lib_col].astype(str).to_numpy()
        for sec in dict.fromkeys(sec_vals):
            mask = sec_vals == sec
            m0_s, m1_s = _section_banksy_blocks(Z[mask], coords_2d[mask], int(p["k_geom"]))
            M0[mask] = m0_s
            M1[mask] = m1_s

    M0_scaled = _scale_block(M0) if lam > 0 else M0
    M1_scaled = _scale_block(M1) if (lam > 0 and float(p["agf_weight"]) > 0) else M1
    agf_w = max(0.0, float(p["agf_weight"]))
    w_self = float(np.sqrt(max(0.0, 1.0 - lam)))
    w_m0 = float(np.sqrt(lam / (1.0 + agf_w))) if lam > 0 else 0.0
    w_m1 = float(np.sqrt(lam * agf_w / (1.0 + agf_w))) if (lam > 0 and agf_w > 0) else 0.0

    augmented = np.hstack([w_self * Z, w_m0 * M0_scaled, w_m1 * M1_scaled]).astype(np.float32)
    n_comps = max(2, min(int(p["n_pcs"]), augmented.shape[0] - 1, augmented.shape[1]))
    pca = PCA(n_components=n_comps, random_state=int(p["seed"]))
    adata.obsm["X_banksy_pca"] = pca.fit_transform(augmented).astype(np.float32)
    adata.uns["banksy"] = {
        "lambda_param": lam,
        "k_geom": int(p["k_geom"]),
        "agf_weight": agf_w,
        "library_key": lib_col,
        "m0_l2_by_obs": np.linalg.norm(M0, axis=1).astype(float).tolist(),
    }

    sc.pp.neighbors(adata, n_neighbors=int(p["n_neighbors"]), use_rep="X_banksy_pca", random_state=int(p["seed"]))
    sc.tl.leiden(adata, resolution=float(p["resolution"]), flavor="igraph", n_iterations=2,
                 key_added="leiden", random_state=int(p["seed"]))
    sc.tl.umap(adata, random_state=int(p["seed"]))

    if markers is not None:
        lookup = G.build_data_lookup(adata.var_names)
        score_cols = []
        for ct, genes in markers.items():
            present = list(dict.fromkeys(r for g in genes if (r := G.resolve_symbol(g, lookup)) is not None))
            if len(present) < 2:
                continue
            col = f"score_{ct}"
            sc.tl.score_genes(adata, present, score_name=col, random_state=int(p["seed"]))
            score_cols.append(col)
        if not score_cols:
            raise ValueError(
                "none of the provided marker sets had >= 2 genes present in adata.var_names; "
                "check gene symbols or organism"
            )
        means = adata.obs.groupby("leiden", observed=True)[score_cols].mean()
        best = means.idxmax(axis=1).str.removeprefix("score_")
        raw_max = means.max(axis=1)
        min_s = float(p["min_score"])
        if min_s <= 0:
            unassigned = raw_max < min_s
        else:
            sd = adata.obs[score_cols].std(ddof=0).replace(0, float("nan"))
            z_cells = (adata.obs[score_cols] - adata.obs[score_cols].mean()).div(sd)
            z_means = z_cells.groupby(adata.obs["leiden"], observed=True).mean().fillna(0.0)
            win_z = pd.Series([float(z_means.loc[idx, f"score_{ct}"]) for idx, ct in best.items()], index=best.index)
            unassigned = (raw_max < min_s) & ~((raw_max >= 0.3 * min_s) & (win_z >= min_s))
        best[unassigned] = "Unassigned"
        adata.obs[p["key"]] = adata.obs["leiden"].map(best).astype("category")
    else:
        adata.obs[p["key"]] = ("Niche_" + adata.obs["leiden"].astype(str)).astype("category")
        means = None
        best = None

    sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon")
    if project is not None:
        sc.get.rank_genes_groups_df(adata, None).to_csv(table_path(project, "cluster_markers"), index=False)
        if means is not None and best is not None:
            means.assign(cell_type=best).to_csv(table_path(project, "cluster_annotation"))
        emb = pd.DataFrame(adata.obsm["X_umap"], columns=["UMAP1", "UMAP2"], index=adata.obs_names)
        emb[p["key"]] = adata.obs[p["key"]].values
        for c in ("sample", "condition"):
            if c in adata.obs:
                emb[c] = adata.obs[c].values
        save_plot_data(emb, project, "umap")
        sp_df = pd.DataFrame(coords_2d, columns=["x", "y"], index=adata.obs_names)
        sp_df["leiden"] = adata.obs["leiden"].values
        sp_df[p["key"]] = adata.obs[p["key"]].values
        for c in ("sample", "condition"):
            if c in adata.obs:
                sp_df[c] = adata.obs[c].values
        save_plot_data(sp_df, project, "spatial_domains")
        if markers is not None:
            upper = {g.upper(): g for g in adata.var_names}
            save_plot_data(leiden_mod._dotplot_data(adata, markers, upper, p["key"]), project, "marker_dotplot")
    return adata
