"""Bulk phenotype-to-single-cell subpopulation mapping via Scissor (Sun et al., Nat Biotechnol 2022)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import PCA
from sklearn.metrics import mean_squared_error, roc_auc_score
from sklearn.model_selection import KFold, StratifiedKFold
from sklearn.neighbors import NearestNeighbors

from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    bulk=None,
    phenotype=None,
    family="binomial",  # "binomial" | "gaussian" | "cox"
    alpha=None,
    cutoff=0.20,
    n_neighbors=15,
    min_common_genes=50,
    n_perm=49,
    cv_folds=5,
    sc_layer=None,
    bulk_layer=None,
    use_rep="X_pca",
    seed=0,
)


def _to_dense(X) -> np.ndarray:
    return X.toarray().astype(np.float64) if sparse.issparse(X) else np.asarray(X, dtype=np.float64)


def _quantile_normalize_cols(M: np.ndarray) -> np.ndarray:
    """Exact preprocessCore::normalize.quantiles across columns (genes x total_samples)."""
    n_rows, n_cols = M.shape
    order = np.argsort(M, axis=0, kind="mergesort")
    sorted_M = np.take_along_axis(M, order, axis=0)
    row_means = sorted_M.mean(axis=1)
    ranks = np.argsort(order, axis=0, kind="mergesort")
    return row_means[ranks]


def _build_snn_laplacian(Z: np.ndarray, n_neighbors: int) -> np.ndarray:
    """Seurat-style SNN Jaccard affinity matrix and normalized graph Laplacian L = I - D^-1/2 A D^-1/2."""
    n = Z.shape[0]
    k = max(2, min(int(n_neighbors), n - 1))
    nbrs = NearestNeighbors(n_neighbors=k + 1).fit(Z)
    _, indices = nbrs.kneighbors(Z)
    # Build binary kNN indicator matrix (n x n), then Jaccard via matrix product
    rows = np.repeat(np.arange(n), k + 1)
    cols = indices.ravel()
    B = sparse.csr_matrix((np.ones(len(rows), dtype=np.float64), (rows, cols)), shape=(n, n))
    inter = (B @ B.T).toarray()
    union = 2.0 * (k + 1) - inter
    A = np.where(union > 0, inter / np.maximum(union, 1e-12), 0.0)
    A[A <= 1.0 / 15.0] = 0.0
    np.fill_diagonal(A, 1.0)
    d = A.sum(axis=1)
    d_inv_sqrt = np.where(d > 1e-12, 1.0 / np.sqrt(np.maximum(d, 1e-12)), 0.0)
    return np.eye(n) - (d_inv_sqrt[:, None] * A) * d_inv_sqrt[None, :]


def _cox_breslow_grad(eta: np.ndarray, time: np.ndarray, status: np.ndarray) -> tuple[float, np.ndarray]:
    order = np.argsort(-time, kind="mergesort")
    e_s = np.clip(eta[order], -30.0, 30.0)
    st_s = status[order]
    exp_eta = np.exp(e_s)
    risk_sum = np.cumsum(exp_eta)
    loss = -float(np.sum(st_s * (e_s - np.log(np.maximum(risk_sum, 1e-30))))) / max(len(time), 1)
    ratio = st_s / np.maximum(risk_sum, 1e-30)
    # Reverse order back to cumulative hazard contribution per subject
    haz_cum = np.cumsum(ratio[::-1])[::-1] * 0.0
    # Wait: patient at risk set of events with smaller/equal index (earlier in descending time = later/equal time!)
    # Correct cumulative hazard: subjects at order index j are in risk sets of events i <= j (since time[order[i]] <= time[order[j]])
    haz_cum = np.cumsum(ratio)
    grad_s = (exp_eta * haz_cum - st_s) / max(len(time), 1)
    grad = np.empty_like(grad_s)
    grad[order] = grad_s
    return loss, grad


def _solve_network_lasso_fista(
    X: np.ndarray,
    y,
    L: np.ndarray,
    family: str,
    alpha: float,
    lam: float,
    max_iter: int = 250,
    tol: float = 1e-5,
) -> tuple[np.ndarray, float]:
    """Solve APML1/Scissor objective via accelerated proximal gradient (FISTA)."""
    n_samples, p = X.shape
    l1_w = lam * alpha
    l2_w = lam * (1.0 - alpha)

    # Smooth Lipschitz upper bound for step size
    s_norm = float(np.linalg.norm(X, ord=2)) ** 2
    if family == "gaussian":
        L_smooth = s_norm / n_samples + 2.0 * l2_w + 1e-6
    elif family == "binomial":
        L_smooth = 0.25 * s_norm / n_samples + 2.0 * l2_w + 1e-6
    else:
        L_smooth = 0.5 * s_norm / n_samples + 2.0 * l2_w + 1e-6
    step = 1.0 / max(L_smooth, 1e-6)

    beta = np.zeros(p, dtype=np.float64)
    z = beta.copy()
    b0 = 0.0
    if family == "gaussian":
        b0 = float(np.mean(y))
    elif family == "binomial":
        pbar = float(np.clip(np.mean(y), 1e-4, 1.0 - 1e-4))
        b0 = float(np.log(pbar / (1.0 - pbar)))

    t_fista = 1.0
    for _ in range(max_iter):
        eta = X @ z + b0
        if family == "gaussian":
            res = eta - y
            grad_z = (X.T @ res) / n_samples + l2_w * (L @ z)
            b0_new = float(np.mean(y - X @ z))
        elif family == "binomial":
            prob = 1.0 / (1.0 + np.exp(-np.clip(eta, -30.0, 30.0)))
            res = prob - y
            grad_z = (X.T @ res) / n_samples + l2_w * (L @ z)
            b0_new = b0 - step * float(np.mean(res))
        else:
            time, status = y
            _, grad_eta = _cox_breslow_grad(eta, time, status)
            grad_z = (X.T @ grad_eta) + l2_w * (L @ z)
            b0_new = 0.0

        u = z - step * grad_z
        thresh = step * l1_w
        beta_new = np.sign(u) * np.maximum(np.abs(u) - thresh, 0.0)
        b0 = b0_new
        if float(np.max(np.abs(beta_new - beta))) < tol:
            beta = beta_new
            break
        t_new = 0.5 * (1.0 + np.sqrt(1.0 + 4.0 * t_fista * t_fista))
        z = beta_new + ((t_fista - 1.0) / t_new) * (beta_new - beta)
        beta = beta_new
        t_fista = t_new

    return beta, b0


def _cv_metric(X: np.ndarray, y, L: np.ndarray, family: str, alpha: float, lam: float, cv_folds: int, seed: int) -> float:
    n = X.shape[0]
    k_folds = max(2, min(int(cv_folds), n))
    if family == "binomial":
        n_min = int(min(np.sum(y == 0), np.sum(y == 1)))
        if n_min < 2:
            return 0.5
        k_folds = min(k_folds, n_min)
        splitter = StratifiedKFold(n_splits=k_folds, shuffle=True, random_state=seed)
        splits = list(splitter.split(X, y))
    else:
        splitter = KFold(n_splits=k_folds, shuffle=True, random_state=seed)
        splits = list(splitter.split(X))

    preds = np.zeros(n, dtype=np.float64)
    for tr, te in splits:
        y_tr = (y[0][tr], y[1][tr]) if family == "cox" else y[tr]
        b, b0 = _solve_network_lasso_fista(X[tr], y_tr, L, family, alpha, lam, max_iter=150)
        preds[te] = X[te] @ b + b0

    if family == "binomial":
        return float(roc_auc_score(y, preds))
    if family == "gaussian":
        return -float(mean_squared_error(y, preds))
    # Harrell's C-index for Cox
    time, status = y
    num, den = 0.0, 0.0
    for i in range(n):
        if status[i] == 1:
            for j in range(n):
                if time[j] > time[i]:
                    den += 1.0
                    if preds[i] > preds[j]:
                        num += 1.0
                    elif preds[i] == preds[j]:
                        num += 0.5
    return float(num / den) if den > 0 else 0.5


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

    sc_idx = adata.var_names.get_indexer(common)
    bk_idx = [bulk_set[g] for g in common]
    X_sc = _to_dense(sc_raw)[:, sc_idx].T       # common_genes x n_cells
    X_bk = B_mat[:, bk_idx].T                    # common_genes x n_bulk

    # 1. Joint column-wise quantile normalization
    M_qn = _quantile_normalize_cols(np.hstack([X_bk, X_sc]))
    B_qn = M_qn[:, : B_mat.shape[0]].T           # n_bulk x common_genes
    Sc_qn = M_qn[:, B_mat.shape[0] :].T          # n_cells x common_genes

    # 2. Standardized Pearson correlation matrix S (n_bulk x n_cells), matching Scissor::Scissor X <- cor(bulk, sc)
    Bz = (B_qn - B_qn.mean(axis=1, keepdims=True)) / np.maximum(B_qn.std(axis=1, ddof=1, keepdims=True), 1e-12)
    Sz = (Sc_qn - Sc_qn.mean(axis=1, keepdims=True)) / np.maximum(Sc_qn.std(axis=1, ddof=1, keepdims=True), 1e-12)
    S = (Bz @ Sz.T) / max(len(common) - 1, 1)
    S_work = S

    # 3. Single-cell SNN Jaccard graph Laplacian
    if p["use_rep"] in adata.obsm:
        Z_rep = np.asarray(adata.obsm[p["use_rep"]], dtype=np.float64)[:, :20]
    else:
        n_comp = min(20, adata.n_obs - 1, Sc_qn.shape[1])
        Z_rep = PCA(n_components=max(2, n_comp), random_state=int(p["seed"])).fit_transform(Sc_qn)
    L = _build_snn_laplacian(Z_rep, int(p["n_neighbors"]))

    # 4. Scan alpha + lambda regularization path calibrated to cutoff
    cutoff = float(p["cutoff"])
    alpha_grid = [float(p["alpha"])] if p["alpha"] is not None else [0.005, 0.01, 0.05, 0.1, 0.2, 0.5]

    if family == "gaussian":
        g_max = float(np.max(np.abs(S_work.T @ (y - np.mean(y)) / B_mat.shape[0])))
    elif family == "binomial":
        g_max = float(np.max(np.abs(S_work.T @ (y - np.mean(y)) / B_mat.shape[0])))
    else:
        _, g_eta = _cox_breslow_grad(np.zeros(B_mat.shape[0]), y[0], y[1])
        g_max = float(np.max(np.abs(S_work.T @ g_eta)))

    best_pick = None
    for a_val in alpha_grid:
        lam_top = max(g_max / max(a_val, 1e-4), 1e-3)
        lam_grid = np.geomspace(lam_top * 1.05, lam_top * 0.01, 28)
        chosen = None
        lam_hi = float(lam_grid[0])
        lam_lo = None
        for lam_val in lam_grid:
            b, b0 = _solve_network_lasso_fista(S_work, y, L, family, a_val, float(lam_val))
            nz = int(np.sum(np.abs(b) > 1e-7))
            frac = nz / adata.n_obs
            if nz == 0:
                lam_hi = float(lam_val)
            elif frac <= cutoff + 0.02:
                chosen = (a_val, float(lam_val), b, b0, frac)
                lam_hi = float(lam_val)
            else:
                lam_lo = float(lam_val)
                break
        if chosen is None and lam_lo is not None:
            # Binary search in log-space between lam_hi (too sparse/0) and lam_lo (too dense)
            lo_l, hi_l = np.log(lam_lo), np.log(max(lam_hi, lam_lo * 1.01))
            for _ in range(8):
                mid = float(np.exp(0.5 * (lo_l + hi_l)))
                b, b0 = _solve_network_lasso_fista(S_work, y, L, family, a_val, mid)
                nz = int(np.sum(np.abs(b) > 1e-7))
                frac = nz / adata.n_obs
                if nz == 0:
                    hi_l = np.log(mid)
                elif frac <= cutoff + 0.02:
                    chosen = (a_val, mid, b, b0, frac)
                    hi_l = np.log(mid)
                else:
                    lo_l = np.log(mid)
        if chosen is None:
            lam_val = float(lam_grid[min(8, len(lam_grid) - 1)])
            b, b0 = _solve_network_lasso_fista(S_work, y, L, family, a_val, lam_val)
            chosen = (a_val, lam_val, b, b0, float(np.mean(np.abs(b) > 1e-7)))

        metric_val = _cv_metric(S_work, y, L, family, chosen[0], chosen[1], int(p["cv_folds"]), int(p["seed"]))
        b_cand = chosen[2]
        in_budget = int(0 < chosen[4] <= cutoff + 0.03)
        both_signs = int(np.any(b_cand > 1e-7) and np.any(b_cand < -1e-7))
        rank_key = (in_budget, both_signs, round(metric_val, 4), a_val)
        if best_pick is None or rank_key > best_pick[0]:
            best_pick = (rank_key, metric_val, *chosen)

    _, cv_obs, best_alpha, best_lam, beta, b0, sel_frac = best_pick
    _ = b0, sel_frac

    status_arr = np.where(beta > 1e-7, "Scissor+", np.where(beta < -1e-7, "Scissor-", "Background"))

    # 5. Permutation reliability significance test
    rng = np.random.default_rng(int(p["seed"]))
    n_perm = int(p["n_perm"])
    null_stats = np.zeros(n_perm, dtype=np.float64)
    for b_i in range(n_perm):
        perm = rng.permutation(B_mat.shape[0])
        y_perm = (y[0][perm], y[1][perm]) if family == "cox" else y[perm]
        null_stats[b_i] = _cv_metric(S_work, y_perm, L, family, best_alpha, best_lam, int(p["cv_folds"]), int(p["seed"]) + b_i + 1)

    rel_p = float((1 + np.sum(null_stats >= cv_obs)) / (n_perm + 1)) if n_perm > 0 else 1.0
    is_reliable = bool(rel_p < 0.05)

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
        "n_common_genes": len(common),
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
        "n_common_genes": len(common),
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
