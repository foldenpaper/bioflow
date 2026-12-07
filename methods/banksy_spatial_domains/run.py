"""BANKSY spatial domains (Singhal et al., Nature Genetics 2024) with the authors' pybanksy package.

pybanksy builds the BANKSY matrix (own expression, neighbourhood mean m=0, azimuthal Gabor filter m=1) separately
for each section (`library_id` / `sample`), so no neighbourhood crosses sections; BioFlow then runs PCA, Leiden and
marker-program domain naming compatible with `spatial_condition`.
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
    nbr_weight_decay="scaled_gaussian",  # pybanksy default; max_m = 1 (AGF), weights 1-lambda : 2/3 lambda : 1/3 lambda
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


def _section_banksy(X_sec: np.ndarray, coords: np.ndarray, genes: list[str], k_geom: int, lam: float,
                    decay: str) -> tuple[np.ndarray, np.ndarray]:
    """pybanksy (prabhakarlab/Banksy_py) on one section: returns the lambda-weighted BANKSY matrix and M0 (m=0)."""
    import contextlib
    import io

    import anndata as ad
    from banksy.embed_banksy import generate_banksy_matrix
    from banksy.initialize_banksy import initialize_banksy

    sub = ad.AnnData(X_sec.astype(np.float64), var=pd.DataFrame(index=genes))
    sub.obs["x"], sub.obs["y"] = coords[:, 0], coords[:, 1]
    sub.obsm["coord_xy"] = coords
    k = min(max(int(k_geom), 1), sub.n_obs - 1)
    with contextlib.redirect_stdout(io.StringIO()):
        bd = initialize_banksy(sub, ("x", "y", "coord_xy"), num_neighbours=k, nbr_weight_decay=decay, max_m=1,
                               plt_edge_hist=False, plt_nbr_weights=False, plt_agf_angles=False, plt_theta=False)
        bd, bm = generate_banksy_matrix(sub, bd, [lam], max_m=1, verbose=False)
    G = len(genes)
    raw = np.asarray(bd[decay]["norm_counts_concatenated"], dtype=np.float64)
    M = np.asarray(bm.X, dtype=np.float64)
    # pybanksy z-scores every column; a constant column (sd 0 up to rounding) comes out NaN/inf/huge: set it to 0
    const = raw.std(axis=0) <= 1e-9 * np.maximum(1.0, np.abs(raw).max(axis=0))
    M[:, const] = 0.0
    M = np.where(np.isfinite(M), M, 0.0).astype(np.float32)
    return M, raw[:, G:2 * G]


def _pybanksy_version() -> str:
    from importlib.metadata import version

    return version("pybanksy")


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

    lib_col = _resolve_library_key(adata, p["library_key"])
    genes = [str(g) for g in adata.var_names[var_mask]]
    sec_vals = adata.obs[lib_col].astype(str).to_numpy() if lib_col else np.array(["_all"] * adata.n_obs)
    augmented = np.zeros((adata.n_obs, 3 * len(genes)), dtype=np.float32)
    M0 = np.zeros((adata.n_obs, len(genes)), dtype=np.float64)
    for sec in dict.fromkeys(sec_vals):
        mask = sec_vals == sec
        if mask.sum() < 2:
            continue
        augmented[mask], M0[mask] = _section_banksy(X_dense[mask], coords_2d[mask], genes, int(p["k_geom"]), lam,
                                                    str(p["nbr_weight_decay"]))
    n_comps = max(2, min(int(p["n_pcs"]), augmented.shape[0] - 1, augmented.shape[1]))
    pca = PCA(n_components=n_comps, random_state=int(p["seed"]))
    adata.obsm["X_banksy_pca"] = pca.fit_transform(augmented).astype(np.float32)
    adata.uns["banksy"] = {
        "lambda_param": lam,
        "k_geom": int(p["k_geom"]),
        "nbr_weight_decay": str(p["nbr_weight_decay"]),
        "backend": "pybanksy " + _pybanksy_version(),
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
