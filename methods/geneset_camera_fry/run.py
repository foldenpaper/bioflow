"""Inter-gene correlation-adjusted gene set tests: CAMERA and fry.

Implements Wu & Smyth (NAR 2012) CAMERA competitive test with empirical residual
inter-gene correlation VIF, and Wu et al. (Bioinformatics 2010) / limma::fry
analytic rotation self-contained gene set test.
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse, stats
from statsmodels.stats.multitest import multipletests

from bioflow import genes as G
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    method="camera",         # "camera" | "fry" | "both"
    gene_sets=None,
    condition_key="condition",
    treated=None,
    reference=None,
    covariates=None,
    allow_neg_cor=False,
    inter_gene_cor=None,     # None = estimate from residual matrix (recommended)
    min_genes=3,
    layer=None,
    seed=0,
)


def _design_qr(obs: pd.DataFrame, ckey: str, treated: str, reference: str, covariates):
    cond = obs[ckey].astype(str)
    keep = cond.isin([str(treated), str(reference)]).to_numpy()
    if int((cond == str(treated)).sum()) < 2 or int((cond == str(reference)).sum()) < 2:
        raise ValueError(f"need >= 2 replicates in both {treated!r} and {reference!r}")
    sub = obs.loc[keep].copy()
    tr = (sub[ckey].astype(str) == str(treated)).astype(float).to_numpy()
    cols = [np.ones(len(sub), dtype=float)]
    for cov in covariates or []:
        if cov not in sub.columns:
            raise ValueError(f"covariate {cov!r} not in adata.obs")
        s = sub[cov]
        if pd.api.types.is_numeric_dtype(s):
            v = pd.to_numeric(s, errors="coerce").to_numpy(dtype=float)
            if not np.all(np.isfinite(v)):
                raise ValueError(f"covariate {cov!r} contains NaN/inf")
            cols.append(v)
        else:
            dummies = pd.get_dummies(s.astype(str), drop_first=True, dtype=float)
            for dc in dummies.columns:
                cols.append(dummies[dc].to_numpy())
    # Place treatment indicator LAST so the last column of Q spans the contrast orthogonal to nuisance terms!
    cols.append(tr)
    X_des = np.column_stack(cols)
    n, p_cols = X_des.shape
    if n <= p_cols:
        raise ValueError(f"insufficient residual degrees of freedom (n={n}, params={p_cols})")
    Q, _ = np.linalg.qr(X_des, mode="complete")
    q_contrast = Q[:, p_cols - 1]
    if np.dot(q_contrast, tr - tr.mean()) < 0:
        q_contrast = -q_contrast
    Q_resid = Q[:, p_cols:]
    return keep, q_contrast, Q_resid


def _resolve_sets(gene_sets, var_names, min_genes: int) -> list[tuple[str, np.ndarray]]:
    if not isinstance(gene_sets, dict) or not gene_sets:
        raise ValueError("gene_sets must be a non-empty dict mapping set name -> gene list")
    lookup = G.build_data_lookup(var_names)
    vmap = {str(v): i for i, v in enumerate(var_names)}
    out = []
    for name, gs in gene_sets.items():
        if not isinstance(gs, (list, tuple, set)):
            continue
        idxs, seen = [], set()
        for g in gs:
            sym = G.resolve_symbol(str(g), lookup)
            if sym is not None and sym in vmap:
                j = vmap[sym]
                if j not in seen:
                    seen.add(j)
                    idxs.append(j)
        if len(idxs) >= int(min_genes):
            out.append((str(name), np.asarray(idxs, dtype=int)))
    if not out:
        raise ValueError("no gene sets had >= min_genes matched in adata.var_names")
    return out


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    method = str(p["method"]).lower()
    if method not in {"camera", "fry", "both"}:
        raise ValueError(f"method must be 'camera', 'fry', or 'both', got {method!r}")
    if p["treated"] is None or p["reference"] is None:
        raise ValueError("treated and reference contrast levels are required")
    ckey = p["condition_key"]
    if ckey not in adata.obs.columns:
        raise ValueError(f"condition_key {ckey!r} not found in adata.obs")

    keep, q_contrast, Q_resid = _design_qr(adata.obs, ckey, p["treated"], p["reference"], p["covariates"])
    X_raw = adata.layers[p["layer"]] if p["layer"] is not None else adata.X
    X_sub = X_raw[keep]
    Y = (X_sub.toarray() if sparse.issparse(X_sub) else np.asarray(X_sub)).astype(float).T  # genes x samples
    if not np.all(np.isfinite(Y)):
        raise ValueError("expression matrix contains non-finite values")

    n_genes = Y.shape[0]
    df_r = Q_resid.shape[1]
    sets = _resolve_sets(p["gene_sets"], adata.var_names, int(p["min_genes"]))

    # Orthonormal contrast effect z_g and residual matrix U (genes x df_r)
    z_eff = Y @ q_contrast
    U = Y @ Q_resid
    rss = np.sum(U * U, axis=1)
    s2 = np.maximum(rss / df_r, 1e-12)
    t_stat = z_eff / np.sqrt(s2)

    # Normal z-score transformation of gene-level t-statistics (Wu & Smyth 2012)
    p_two = 2.0 * stats.t.sf(np.abs(t_stat), df=df_r)
    p_clipped = np.clip(p_two / 2.0, 1e-15, 0.5)
    z_gene = np.sign(t_stat) * stats.norm.isf(p_clipped)

    # Unit-norm residual rows for fast inter-gene correlation
    u_norms = np.sqrt(np.maximum(rss, 1e-12))
    U_unit = U / u_norms[:, None]

    do_camera = method in {"camera", "both"}
    do_fry = method in {"fry", "both"}
    camera_rows, fry_rows = [], []

    for name, idx in sets:
        m = len(idx)
        m2 = n_genes - m
        if m2 < 2:
            continue

        if do_camera:
            if p["inter_gene_cor"] is not None:
                rho = float(p["inter_gene_cor"])
            else:
                u_sum = np.sum(U_unit[idx], axis=0)
                rho = (float(np.dot(u_sum, u_sum)) - m) / (m * (m - 1))
                if not p["allow_neg_cor"]:
                    rho = max(0.0, rho)
            vif = max(1.0 + (m - 1) * rho, 1e-6)
            in_mask = np.zeros(n_genes, dtype=bool)
            in_mask[idx] = True
            z1 = z_gene[in_mask]
            z2 = z_gene[~in_mask]
            mean1, mean2 = float(np.mean(z1)), float(np.mean(z2))
            ss1 = float(np.sum((z1 - mean1) ** 2))
            ss2 = float(np.sum((z2 - mean2) ** 2))
            df_t = max(df_r - 1, 1) if p["inter_gene_cor"] is None else (n_genes - 2)
            # Pooled variance estimate across all genes (CAMERA Eq. 3)
            s_pool2 = max((ss1 + ss2) / (n_genes - 2), 1e-12)
            se = np.sqrt(s_pool2 * (vif / m + 1.0 / m2))
            t_cam = (mean1 - mean2) / max(se, 1e-12)
            pval = float(2.0 * stats.t.sf(abs(t_cam), df=df_t))
            camera_rows.append({
                "pathway": name,
                "NGenes": m,
                "Correlation": round(float(rho), 4),
                "VIF": round(float(vif), 4),
                "Direction": "Up" if t_cam >= 0 else "Down",
                "stat": float(t_cam),
                "PValue": pval,
            })

        if do_fry:
            # Analytic rotation self-contained test (Wu et al. 2010 / limma::fry)
            z_s = z_eff[idx]
            u_s = U[idx]
            sum_z = float(np.sum(z_s))
            u_sum_vec = np.sum(u_s, axis=0)
            s2_rot = max(float(np.dot(u_sum_vec, u_sum_vec)) / df_r, 1e-12)
            t_rot = sum_z / np.sqrt(s2_rot)
            pval_dir = float(2.0 * stats.t.sf(abs(t_rot), df=df_r))
            # Mixed statistic: sum(z^2) / sum(s^2)
            f_mix = float(np.mean((z_s * z_s) / s2[idx]))
            pval_mix = float(stats.f.sf(f_mix, dfn=m, dfd=m * df_r))
            fry_rows.append({
                "pathway": name,
                "NGenes": m,
                "Direction": "Up" if t_rot >= 0 else "Down",
                "stat": float(t_rot),
                "PValue": pval_dir,
                "PValue.Mixed": pval_mix,
            })

    if do_camera:
        cam_df = pd.DataFrame(camera_rows)
        if not cam_df.empty:
            cam_df["FDR"] = multipletests(cam_df["PValue"], method="fdr_bh")[1]
            cam_df = cam_df.sort_values("PValue")
        adata.uns["camera_results"] = cam_df
    if do_fry:
        fry_df = pd.DataFrame(fry_rows)
        if not fry_df.empty:
            fry_df["FDR"] = multipletests(fry_df["PValue"], method="fdr_bh")[1]
            fry_df["FDR.Mixed"] = multipletests(fry_df["PValue.Mixed"], method="fdr_bh")[1]
            fry_df = fry_df.sort_values("PValue")
        adata.uns["fry_results"] = fry_df

    if project is not None:
        primary = adata.uns.get("camera_results") if do_camera else adata.uns.get("fry_results")
        if primary is not None and not primary.empty:
            primary.to_csv(table_path(project, "camera_genesets"), index=False)
            save_plot_data(primary, project, "camera_genesets")
        if do_camera and do_fry and not adata.uns["fry_results"].empty:
            adata.uns["fry_results"].to_csv(table_path(project, "fry_genesets"), index=False)

    return adata
