"""Inter-gene correlation-adjusted gene set tests: CAMERA and fry.

Wu & Smyth (NAR 2012) CAMERA competitive test and Wu et al. (Bioinformatics 2010)
fry rotation self-contained test, computed by the authors' R package limma (official.R).
"""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse

from bioflow import genes as G
from bioflow import methods, rcall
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
    inter_gene_cor=None,     # None = estimate per set (inter.gene.cor = NA); 0.01 = limma's preset, which fails the
                             # correlated-null trap (bench geneset_camera_correlated_null_trap: 50% false positives)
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
    design = pd.DataFrame(X_des, index=sub.index.astype(str), columns=[f"c{i}" for i in range(p_cols)])
    return keep, design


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

    keep, design = _design_qr(adata.obs, ckey, p["treated"], p["reference"], p["covariates"])
    X_raw = adata.layers[p["layer"]] if p["layer"] is not None else adata.X
    X_sub = X_raw[keep]
    Y = (X_sub.toarray() if sparse.issparse(X_sub) else np.asarray(X_sub)).astype(float)  # samples x genes
    if not np.all(np.isfinite(Y)):
        raise ValueError("expression matrix contains non-finite values")
    sets = _resolve_sets(p["gene_sets"], adata.var_names, int(p["min_genes"]))
    genes = [str(g) for g in adata.var_names]
    res = rcall.call(methods.get("geneset_camera_fry"),
                     {"X": rcall.matrix(Y, design.index, genes, dense=True), "design": design,
                      "sets": {name: [genes[j] for j in idx] for name, idx in sets}},
                     {"method": method, "inter_gene_cor": p["inter_gene_cor"],
                      "allow_neg_cor": bool(p["allow_neg_cor"])})
    backend = "R limma " + res["versions"].get("limma", "?")
    for key in ("camera", "fry"):
        if key in res["tables"]:
            df = res["tables"][key].rename_axis("pathway").reset_index()
            adata.uns[f"{key}_results"] = df
    adata.uns["geneset_camera_fry"] = {"method": method, "backend": backend,
                                       "methods": ["camera", "fry"] if method == "both" else [method]}
    do_camera = method in {"camera", "both"}
    do_fry = method in {"fry", "both"}

    if project is not None:
        primary = adata.uns.get("camera_results") if do_camera else adata.uns.get("fry_results")
        if primary is not None and not primary.empty:
            primary.to_csv(table_path(project, "camera_genesets"), index=False)
            save_plot_data(primary, project, "camera_genesets")
        if do_camera and do_fry and not adata.uns["fry_results"].empty:
            adata.uns["fry_results"].to_csv(table_path(project, "fry_genesets"), index=False)

    return adata
