"""Two-stage Bayesian multinomial-Dirichlet deconvolution (BayesPrism, Chu et al. Nat Cancer 2022)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse

from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    reference=None,
    cell_type_key="cell_type",
    layer=None,
    ref_layer=None,
    alpha=1.0,
    pseudo_min=1e-8,
    gibbs_burnin=40,
    gibbs_samples=60,
    gibbs_thin=1,
    update_reference=True,
    prior_strength=100.0,
    min_shared_genes=20,
    scale_nonint=1000.0,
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


def _build_reference_phi(ref, cell_type_key: str, ref_layer: str | None, pseudo_min: float) -> tuple[pd.DataFrame, list[str]]:
    if ref is None:
        raise ValueError("reference is required for bayesprism_deconv (pass annotated sc AnnData or genes x cell_types DataFrame)")
    if isinstance(ref, pd.DataFrame):
        df = ref.copy()
        if df.empty or df.shape[1] < 2:
            raise ValueError("reference DataFrame must be genes x cell_types with >= 2 cell types")
        arr = df.to_numpy(dtype=np.float64)
        _check_linear_matrix(arr, "reference")
        col_sums = np.maximum(arr.sum(axis=0, keepdims=True), pseudo_min)
        phi = arr / col_sums
        phi = np.maximum(phi, pseudo_min)
        phi = phi / phi.sum(axis=0, keepdims=True)
        return pd.DataFrame(phi.T, index=list(df.columns), columns=list(df.index)), list(df.columns)

    if not hasattr(ref, "obs") or not hasattr(ref, "var_names"):
        raise ValueError("reference must be an AnnData or pandas DataFrame")
    if cell_type_key not in ref.obs.columns:
        raise ValueError(f"cell_type_key {cell_type_key!r} not found in reference.obs")

    Xr = ref.layers[ref_layer] if (ref_layer and ref_layer in ref.layers) else ref.X
    Xr = _to_dense(Xr)
    _check_linear_matrix(Xr, "reference")

    cts_raw = ref.obs[cell_type_key].astype(str).to_numpy()
    cts = list(dict.fromkeys(cts_raw))
    if len(cts) < 2:
        raise ValueError("reference must contain at least 2 distinct cell types")

    C = np.zeros((len(cts), ref.n_vars), dtype=np.float64)
    for k, ct in enumerate(cts):
        C[k] = Xr[cts_raw == ct].sum(axis=0)
    # Normalize each cell type profile to probability simplex over genes
    C = C / np.maximum(C.sum(axis=1, keepdims=True), pseudo_min)
    C = np.maximum(C, pseudo_min)
    C = C / C.sum(axis=1, keepdims=True)
    return pd.DataFrame(C, index=cts, columns=list(ref.var_names)), cts


def _run_gibbs_stage(
    X_counts: np.ndarray,
    phi: np.ndarray,
    alpha: float,
    burnin: int,
    n_samples: int,
    thin: int,
    rng: np.random.Generator,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized Gibbs sampler over N samples x K types x G genes via sequential conditional Binomials."""
    N, G = X_counts.shape
    K = phi.shape[0]
    theta = np.full((N, K), 1.0 / K, dtype=np.float64)

    theta_sum = np.zeros((N, K), dtype=np.float64)
    theta_sq = np.zeros((N, K), dtype=np.float64)
    Z_sum = np.zeros((N, K, G), dtype=np.float64)
    kept = 0

    total_iters = int(burnin) + int(n_samples) * max(1, int(thin))
    for it in range(total_iters):
        # Unnormalized posterior multinomial weights: P[n, k, g] = theta[n, k] * phi[k, g]
        P = theta[:, :, None] * phi[None, :, :]
        P_norm = P / np.maximum(P.sum(axis=1, keepdims=True), 1e-30)

        # Draw Z[n, :, g] ~ Multinomial(X_counts[n, g], P_norm[n, :, g]) vectorized across all (N, G)
        rem = X_counts.copy()
        rem_p = np.ones((N, G), dtype=np.float64)
        Z = np.zeros((N, K, G), dtype=np.float64)
        for k in range(K - 1):
            pk = np.clip(P_norm[:, k, :] / np.maximum(rem_p, 1e-30), 0.0, 1.0)
            draw = rng.binomial(rem, pk)
            Z[:, k, :] = draw
            rem -= draw
            rem_p -= P_norm[:, k, :]
        Z[:, K - 1, :] = rem

        # Sample theta[n] ~ Dirichlet(alpha + sum_g Z[n, :, g])
        Z_nk = Z.sum(axis=2)
        gam = rng.gamma(np.maximum(float(alpha) + Z_nk, 1e-6), 1.0)
        theta = gam / np.maximum(gam.sum(axis=1, keepdims=True), 1e-30)

        if it >= int(burnin) and ((it - int(burnin)) % max(1, int(thin)) == 0):
            theta_sum += theta
            theta_sq += theta ** 2
            Z_sum += Z
            kept += 1

    theta_mean = theta_sum / max(kept, 1)
    theta_var = np.maximum(theta_sq / max(kept, 1) - theta_mean ** 2, 0.0)
    theta_cv = np.sqrt(theta_var) / np.maximum(theta_mean, 1e-12)
    Z_mean = Z_sum / max(kept, 1)
    return theta_mean, theta_cv, Z_mean


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    X_bulk_raw = adata.layers[p["layer"]] if (p["layer"] and p["layer"] in adata.layers) else adata.X
    if p["layer"] is not None and p["layer"] not in adata.layers:
        raise ValueError(f"layer {p['layer']!r} not found")
    X_bulk = _to_dense(X_bulk_raw)
    _check_linear_matrix(X_bulk, "bulk")

    phi_df, cell_types = _build_reference_phi(p["reference"], p["cell_type_key"], p["ref_layer"], float(p["pseudo_min"]))
    common = [str(g) for g in adata.var_names if str(g) in phi_df.columns]
    if len(common) < int(p["min_shared_genes"]):
        raise ValueError(f"Only {len(common)} shared genes between bulk and reference (< min_shared_genes={p['min_shared_genes']})")

    b_idx = adata.var_names.get_indexer(common)
    Xb = X_bulk[:, b_idx]
    # Prepare integer counts for multinomial Gibbs sampling; scale fractional linear rates (e.g., TPM/CPM) safely
    if np.any(np.abs(Xb - np.rint(Xb)) > 1e-4):
        row_sums = np.maximum(Xb.sum(axis=1, keepdims=True), 1.0)
        target_depth = max(float(p["scale_nonint"]) * len(common), 50000.0)
        scale_factors = np.where(row_sums < target_depth, target_depth / row_sums, 1.0)
        X_counts = np.rint(Xb * scale_factors).astype(np.int64)
    else:
        X_counts = np.rint(Xb).astype(np.int64)

    phi = phi_df[common].to_numpy(dtype=np.float64)
    phi = np.maximum(phi, float(p["pseudo_min"]))
    phi = phi / phi.sum(axis=1, keepdims=True)

    rng = np.random.default_rng(int(p["seed"]))

    # Stage 1: Initial Gibbs deconvolution
    theta_init, theta_cv, Z_init = _run_gibbs_stage(
        X_counts,
        phi,
        float(p["alpha"]),
        int(p["gibbs_burnin"]),
        int(p["gibbs_samples"]),
        int(p["gibbs_thin"]),
        rng,
    )

    # Stage 2: Empirical Bayes reference update across the bulk cohort to absorb platform scaling bias
    if p["update_reference"]:
        pooled_Z = Z_init.sum(axis=0)  # (K, G)
        pooled_tot = np.maximum(pooled_Z.sum(axis=1, keepdims=True), 1.0)
        prior_counts = float(p["prior_strength"]) * phi * pooled_tot / max(float(p["prior_strength"]), 1.0)
        psi_raw = pooled_Z + float(p["prior_strength"]) * phi
        psi = np.maximum(psi_raw, float(p["pseudo_min"]))
        psi = psi / psi.sum(axis=1, keepdims=True)
        _ = prior_counts

        theta_upd, theta_cv_upd, Z_upd = _run_gibbs_stage(
            X_counts,
            psi,
            float(p["alpha"]),
            int(p["gibbs_burnin"]),
            int(p["gibbs_samples"]),
            int(p["gibbs_thin"]),
            rng,
        )
    else:
        psi = phi
        theta_upd, theta_cv_upd, Z_upd = theta_init, theta_cv, Z_init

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
        "updated_psi": pd.DataFrame(psi, index=cell_types, columns=common),
    }

    if project is not None:
        frac_df.to_csv(table_path(project, "bayesprism_fractions"), index=False)
        save_plot_data(frac_df, project, "bayesprism_fractions")

    return adata
