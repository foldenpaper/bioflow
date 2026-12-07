"""Bulk phenotype-to-single-cell mapping with the authors' R Scissor package (Sun et al., Nat Biotechnol 2022; official.R)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse

from bioflow import methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    bulk=None,
    phenotype=None,
    family="binomial",  # "binomial" | "gaussian" | "cox"
    alpha=None,         # None: Scissor's own grid 0.005 ... 0.9, stops at the first alpha under cutoff
    cutoff=0.20,
    min_common_genes=50,
    n_perm=49,          # reliability.test permutations (Scissor default 100)
    cv_folds=5,         # reliability.test folds (Scissor default 10)
    sc_layer=None,
    bulk_layer=None,
)


def _to_dense(X) -> np.ndarray:
    return X.toarray().astype(np.float64) if sparse.issparse(X) else np.asarray(X, dtype=np.float64)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    if p["bulk"] is None or p["phenotype"] is None:
        raise ValueError("bulk and phenotype are required for scissor_phenotype_cells")

    family = str(p["family"]).lower()
    if family not in {"binomial", "gaussian", "cox"}:
        raise ValueError(f"family must be 'binomial', 'gaussian', or 'cox', got {p['family']!r}")

    bulk = p["bulk"]
    if isinstance(bulk, pd.DataFrame):
        bulk_samples = list(bulk.index)
        bulk_genes = list(bulk.columns)
        B_mat = bulk.to_numpy(dtype=np.float64)
    elif hasattr(bulk, "X") and hasattr(bulk, "var_names"):
        bulk_samples = list(bulk.obs_names)
        bulk_genes = list(bulk.var_names)
        B_raw = bulk.layers[p["bulk_layer"]] if (p["bulk_layer"] and p["bulk_layer"] in bulk.layers) else bulk.X
        B_mat = _to_dense(B_raw)
    else:
        raise ValueError("bulk must be an AnnData or pandas DataFrame (samples x genes)")

    if B_mat.shape[0] < 4:
        raise ValueError("bulk must contain at least 4 samples")

    # Align phenotype
    phen = p["phenotype"]
    if family == "cox":
        if isinstance(phen, pd.DataFrame) and {"time", "status"}.issubset(phen.columns):
            t_arr = phen["time"].to_numpy(dtype=np.float64)
            s_arr = phen["status"].to_numpy(dtype=np.float64)
        elif isinstance(phen, (list, tuple)) and len(phen) == 2:
            t_arr = np.asarray(phen[0], dtype=np.float64)
            s_arr = np.asarray(phen[1], dtype=np.float64)
        else:
            raise ValueError("For family='cox', phenotype must be DataFrame(time, status) or (time, status) tuple")
        if len(t_arr) != len(bulk_samples):
            raise ValueError("phenotype length does not match number of bulk samples")
        y = (t_arr, s_arr)
    else:
        y_arr = np.asarray(phen, dtype=np.float64).ravel()
        if len(y_arr) != len(bulk_samples):
            raise ValueError("phenotype length does not match number of bulk samples")
        if family == "binomial":
            uniq = np.unique(y_arr)
            if len(uniq) != 2 or not np.all(np.isin(uniq, [0.0, 1.0])):
                raise ValueError("For family='binomial', phenotype must be binary 0/1 values with both classes present")
        y = y_arr

    sc_raw = adata.layers[p["sc_layer"]] if (p["sc_layer"] and p["sc_layer"] in adata.layers) else adata.X
    sc_genes = [str(g) for g in adata.var_names]
    bulk_set = {str(g): i for i, g in enumerate(bulk_genes)}
    common = [g for g in sc_genes if g in bulk_set]
    if len(common) < int(p["min_common_genes"]):
        raise ValueError(f"Only {len(common)} common genes between sc and bulk (< min_common_genes={p['min_common_genes']})")

    sc_mat = _to_dense(sc_raw)
    sc_df = pd.DataFrame(sc_mat, index=adata.obs_names.astype(str), columns=sc_genes)
    bulk_df = pd.DataFrame(B_mat, index=[str(x) for x in bulk_samples], columns=[str(g) for g in bulk_genes])
    if family == "cox":
        phen_in = pd.DataFrame({"time": y[0], "status": y[1]}, index=bulk_df.index)
    else:
        phen_in = [float(v) for v in y]
    res = rcall.call(methods.get("scissor_phenotype_cells"),
                     {"sc": sc_df, "bulk": bulk_df, "phenotype": phen_in},
                     {"family": family, "alpha": p["alpha"], "cutoff": float(p["cutoff"]),
                      "n_perm": int(p["n_perm"]), "cv_folds": int(p["cv_folds"])})
    beta = res["tables"]["coefs"]["beta"].reindex(adata.obs_names.astype(str)).fillna(0.0).to_numpy(dtype=float)
    v = res["values"]
    best_alpha, best_lam = float(v["alpha"]), float(v["lambda"])
    cv_obs = float(v["reliability_stat"]) if v["reliability_stat"] is not None else float("nan")
    rel_p = float(v["reliability_p"]) if v["reliability_p"] is not None else float("nan")
    is_reliable = bool(rel_p < 0.05)  # NaN (no cell selected, or n_perm=0) is not reliable
    status_arr = np.where(beta > 0, "Scissor+", np.where(beta < 0, "Scissor-", "Background"))

    adata.obs["scissor_status"] = pd.Categorical(status_arr, categories=["Background", "Scissor-", "Scissor+"])
    adata.obs["scissor_beta"] = beta

    cell_df = pd.DataFrame({
        "cell_id": adata.obs_names.astype(str),
        "scissor_status": status_arr,
        "scissor_beta": np.round(beta, 6),
    })
    summ_df = pd.DataFrame([{
        "family": family,
        "alpha": best_alpha,
        "lambda": round(best_lam, 6),
        "n_common_genes": int(v["n_common_genes"]),
        "n_pos": int((status_arr == "Scissor+").sum()),
        "n_neg": int((status_arr == "Scissor-").sum()),
        "n_background": int((status_arr == "Background").sum()),
        "reliability_stat": round(float(cv_obs), 4),
        "reliability_p": round(rel_p, 4),
        "is_reliable": is_reliable,
    }])

    adata.uns["scissor"] = {
        "alpha": best_alpha,
        "lambda": best_lam,
        "n_common_genes": int(v["n_common_genes"]),
        "backend": "R Scissor " + res["versions"].get("Scissor", "?"),
        "reliability_stat": float(cv_obs),
        "reliability_p": rel_p,
        "is_reliable": is_reliable,
        "summary": summ_df,
    }

    if project is not None:
        cell_df.to_csv(table_path(project, "scissor_cells"), index=False)
        summ_df.to_csv(table_path(project, "scissor_summary"), index=False)
        save_plot_data(cell_df, project, "scissor_cells")

    return adata
