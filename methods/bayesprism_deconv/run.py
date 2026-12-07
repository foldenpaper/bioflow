"""BayesPrism deconvolution (Chu et al. Nat Cancer 2022) through the authors' R package (official.R)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse

from bioflow import methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    reference=None,
    cell_type_key="cell_type",
    layer=None,
    ref_layer=None,
    alpha=1.0,
    pseudo_min=1e-8,
    gibbs_burnin=500,        # BayesPrism defaults: chain.length 1000, burn.in 500, thinning 2
    gibbs_samples=250,       # kept samples after burn-in (chain.length = burn-in + samples x thin)
    gibbs_thin=2,
    update_reference=True,
    outlier_cut=0.01,
    outlier_fraction=0.1,
    min_shared_genes=20,
    seed=0,
)


def _to_dense(X) -> np.ndarray:
    return X.toarray().astype(np.float64) if sparse.issparse(X) else np.asarray(X, dtype=np.float64)


def _check_linear_matrix(X: np.ndarray, label: str) -> None:
    if X.size == 0:
        raise ValueError(f"{label} matrix is empty")
    if not np.all(np.isfinite(X)):
        raise ValueError(f"{label} matrix contains NaN or Inf values")
    if np.any(X < -1e-6):
        raise ValueError(f"{label} matrix contains negative values; BayesPrism requires non-negative linear expression")
    # Heuristic guard against log1p/log2-transformed expression (bounded low dynamic range non-integers)
    frac = np.any(np.abs(X - np.rint(X)) > 1e-4)
    if frac and float(np.max(X)) <= 25.0 and float(np.percentile(X, 99)) <= 18.0:
        raise ValueError(f"{label} matrix appears log-transformed (max <= 25 with fractional values); pass raw linear counts or TPM/CPM")


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    X_bulk_raw = adata.layers[p["layer"]] if (p["layer"] and p["layer"] in adata.layers) else adata.X
    if p["layer"] is not None and p["layer"] not in adata.layers:
        raise ValueError(f"layer {p['layer']!r} not found")
    X_bulk = _to_dense(X_bulk_raw)
    _check_linear_matrix(X_bulk, "bulk")

    ref = p["reference"]
    if ref is None:
        raise ValueError("reference is required for bayesprism_deconv (pass annotated sc AnnData or genes x cell_types DataFrame)")
    if isinstance(ref, pd.DataFrame):          # genes x cell types expression profiles
        if ref.empty or ref.shape[1] < 2:
            raise ValueError("reference DataFrame must be genes x cell_types with >= 2 cell types")
        _check_linear_matrix(ref.to_numpy(dtype=np.float64), "reference")
        ref_mat = ref.T
        labels = [str(c) for c in ref.columns]
        input_type = "GEP"
    else:
        if not hasattr(ref, "obs") or not hasattr(ref, "var_names"):
            raise ValueError("reference must be an AnnData or pandas DataFrame")
        if p["cell_type_key"] not in ref.obs.columns:
            raise ValueError(f"cell_type_key {p['cell_type_key']!r} not found in reference.obs")
        Xr = _to_dense(ref.layers[p["ref_layer"]] if (p["ref_layer"] and p["ref_layer"] in ref.layers) else ref.X)
        _check_linear_matrix(Xr, "reference")
        labels = ref.obs[p["cell_type_key"]].astype(str).tolist()
        if len(set(labels)) < 2:
            raise ValueError("reference must contain at least 2 distinct cell types")
        ref_mat = pd.DataFrame(Xr, index=[f"c{i}" for i in range(Xr.shape[0])], columns=list(ref.var_names.astype(str)))
        input_type = "count.matrix"
    common = [str(g) for g in adata.var_names if str(g) in set(ref_mat.columns)]
    if len(common) < int(p["min_shared_genes"]):
        raise ValueError(f"Only {len(common)} shared genes between bulk and reference (< min_shared_genes={p['min_shared_genes']})")
    mix = pd.DataFrame(X_bulk, index=adata.obs_names.astype(str), columns=adata.var_names.astype(str))
    burn, thin = int(p["gibbs_burnin"]), max(1, int(p["gibbs_thin"]))
    res = rcall.call(methods.get("bayesprism_deconv"),
                     {"ref": ref_mat, "mix": mix, "labels": labels},
                     {"input_type": input_type, "outlier_cut": float(p["outlier_cut"]),
                      "outlier_fraction": float(p["outlier_fraction"]), "pseudo_min": float(p["pseudo_min"]),
                      "chain_length": burn + int(p["gibbs_samples"]) * thin, "burn_in": burn, "thinning": thin,
                      "seed": int(p["seed"]), "alpha": float(p["alpha"]),
                      "update_reference": bool(p["update_reference"])})
    tb = res["tables"]
    cell_types = [str(c) for c in res["values"]["cell_types"]]
    samples = adata.obs_names.astype(str)
    theta_init = tb["theta_initial"].reindex(samples)[cell_types].to_numpy(dtype=float)
    theta_upd = tb["theta"].reindex(samples)[cell_types].to_numpy(dtype=float)
    theta_cv_upd = tb["theta_cv"].reindex(samples)[cell_types].to_numpy(dtype=float)
    z_genes = list(tb["Z_1"].columns)
    Z_upd = np.stack([tb[f"Z_{k + 1}"].reindex(samples)[z_genes].to_numpy(dtype=float)
                      for k in range(len(cell_types))], axis=1)  # samples x cell types x genes
    common = [str(g) for g in z_genes]

    adata.obsm["bayesprism_theta_initial"] = pd.DataFrame(theta_init, index=adata.obs_names, columns=cell_types)
    adata.obsm["bayesprism_theta"] = pd.DataFrame(theta_upd, index=adata.obs_names, columns=cell_types)
    adata.obsm["bayesprism_theta_cv"] = pd.DataFrame(theta_cv_upd, index=adata.obs_names, columns=cell_types)

    frac_rows = []
    for i, sname in enumerate(adata.obs_names):
        cond = str(adata.obs["condition"].iloc[i]) if "condition" in adata.obs.columns else ""
        for k, ct in enumerate(cell_types):
            frac_rows.append({
                "sample": str(sname),
                "condition": cond,
                "cell_type": ct,
                "fraction": round(float(theta_upd[i, k]), 6),
                "fraction_initial": round(float(theta_init[i, k]), 6),
                "posterior_cv": round(float(theta_cv_upd[i, k]), 6),
            })
    frac_df = pd.DataFrame(frac_rows)

    adata.uns["bayesprism"] = {
        "cell_types": cell_types,
        "genes": common,
        "fractions_df": frac_df,
        "Z": Z_upd,
        "backend": "R BayesPrism " + res["versions"].get("BayesPrism", "?"),
    }

    if project is not None:
        frac_df.to_csv(table_path(project, "bayesprism_fractions"), index=False)
        save_plot_data(frac_df, project, "bayesprism_fractions")

    return adata
