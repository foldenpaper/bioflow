"""Distance-constrained spatial cell-cell communication via unbalanced OT (COMMOT)."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.spatial.distance import cdist
from statsmodels.stats.multitest import multipletests

from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    lr_pairs=None,
    dis_thr=None,
    section_key=None,
    cluster_key=None,
    layer=None,
    reg=0.1,
    reg_m=1.0,
    heteromeric_delim="_",
    include_autocrine=False,
    n_perm=40,
    fdr_thresh=0.05,
    max_perm_spots=600,
    seed=0,
)


def _normalize_lr_pairs(lr_pairs) -> list[tuple[str, str, str]]:
    if lr_pairs is None:
        raise ValueError("lr_pairs is required for spatial_ccc_commot (pass list of (ligand, receptor) or DataFrame)")
    out: list[tuple[str, str, str]] = []
    if isinstance(lr_pairs, pd.DataFrame):
        if lr_pairs.empty or lr_pairs.shape[1] < 2:
            raise ValueError("lr_pairs DataFrame must have at least 2 columns (ligand, receptor)")
        l_col = "ligand" if "ligand" in lr_pairs.columns else lr_pairs.columns[0]
        r_col = "receptor" if "receptor" in lr_pairs.columns else lr_pairs.columns[1]
        p_col = "pathway" if "pathway" in lr_pairs.columns else (lr_pairs.columns[2] if lr_pairs.shape[1] >= 3 else None)
        for _, row in lr_pairs.iterrows():
            lig, rec = str(row[l_col]).strip(), str(row[r_col]).strip()
            pw = str(row[p_col]).strip() if p_col is not None else f"{lig}-{rec}"
            if lig and rec:
                out.append((lig, rec, pw))
    elif isinstance(lr_pairs, (list, tuple)):
        for item in lr_pairs:
            if not isinstance(item, (list, tuple)) or len(item) < 2:
                raise ValueError("Each entry in lr_pairs must be (ligand, receptor[, pathway])")
            lig, rec = str(item[0]).strip(), str(item[1]).strip()
            pw = str(item[2]).strip() if len(item) >= 3 else f"{lig}-{rec}"
            if lig and rec:
                out.append((lig, rec, pw))
    else:
        raise ValueError("lr_pairs must be a DataFrame or list of tuples")
    if not out:
        raise ValueError("No valid (ligand, receptor) pairs provided")
    return out


def _get_gene_vector(X, var_to_idx: dict[str, int], symbol: str, delim: str, is_sp: bool) -> np.ndarray | None:
    parts = [s.strip() for s in symbol.split(delim) if s.strip()]
    if not parts or any(pt not in var_to_idx for pt in parts):
        return None
    if len(parts) == 1:
        col = X[:, var_to_idx[parts[0]]]
        v = col.toarray().ravel() if is_sp else np.asarray(col, dtype=float).ravel()
        return np.maximum(v.astype(float), 0.0)
    cols = []
    for pt in parts:
        col = X[:, var_to_idx[pt]]
        v = col.toarray().ravel() if is_sp else np.asarray(col, dtype=float).ravel()
        cols.append(np.maximum(v.astype(float), 0.0))
    return np.power(np.prod(np.stack(cols, axis=0), axis=0), 1.0 / len(cols))


def _unbalanced_ot_flow(
    s: np.ndarray,
    r: np.ndarray,
    D: np.ndarray,
    dis_thr: float,
    reg: float,
    reg_m: float,
    include_autocrine: bool,
    n_iter: int = 80,
) -> tuple[np.ndarray, float, float]:
    """Masked unbalanced Sinkhorn OT preserving K_ij = 0 strictly outside dis_thr."""
    if dis_thr < 0:
        raise ValueError("dis_thr must be >= 0")
    if dis_thr == 0.0 and not include_autocrine:
        return np.zeros((len(s), len(r)), dtype=float), 0.0, 0.0

    allowed = D <= dis_thr
    if not include_autocrine and D.shape[0] == D.shape[1]:
        # Callers passing D between active subsets must handle self-identity if needed
        pass
    if not np.any(allowed):
        return np.zeros((len(s), len(r)), dtype=float), 0.0, 0.0

    s_sum, r_sum = float(s.sum()), float(r.sum())
    if s_sum <= 1e-12 or r_sum <= 1e-12:
        return np.zeros((len(s), len(r)), dtype=float), 0.0, 0.0

    scale = max(float(dis_thr), 1e-9)
    K = np.zeros_like(D, dtype=float)
    K[allowed] = np.exp(-D[allowed] / (scale * max(float(reg), 1e-4)))
    if float(K.sum()) <= 1e-30:
        return np.zeros((len(s), len(r)), dtype=float), 0.0, 0.0

    tau = float(reg_m) / (float(reg_m) + float(reg))
    u = np.ones(len(s), dtype=float)
    v = np.ones(len(r), dtype=float)
    for _ in range(n_iter):
        Kv = K @ v
        u = np.where(Kv > 1e-30, np.power(np.maximum(s, 0.0) / np.maximum(Kv, 1e-30), tau), 0.0)
        KTu = K.T @ u
        v = np.where(KTu > 1e-30, np.power(np.maximum(r, 0.0) / np.maximum(KTu, 1e-30), tau), 0.0)
        if not (np.all(np.isfinite(u)) and np.all(np.isfinite(v))):
            break
    P = (u[:, None] * K) * v[None, :]
    tot = float(P.sum())
    mean_d = float((P * D).sum() / tot) if tot > 1e-12 else 0.0
    return P, tot, mean_d


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    if "spatial" not in adata.obsm:
        raise ValueError("obsm['spatial'] is required for spatial_ccc_commot")
    coords = np.asarray(adata.obsm["spatial"], dtype=float)
    if coords.ndim != 2 or coords.shape[1] < 2 or coords.shape[0] != adata.n_obs:
        raise ValueError("obsm['spatial'] must have shape (n_obs, >=2)")
    coords = coords[:, :2]

    lr_list = _normalize_lr_pairs(p["lr_pairs"])
    X = adata.layers[p["layer"]] if p["layer"] is not None else adata.X
    if p["layer"] is not None and p["layer"] not in adata.layers:
        raise ValueError(f"layer {p['layer']!r} not found")
    is_sp = sparse.issparse(X)
    var_to_idx = {str(g): i for i, g in enumerate(adata.var_names)}

    sec_key = p["section_key"]
    if sec_key is None:
        for cand in ("library_id", "sample", "section"):
            if cand in adata.obs.columns and adata.obs[cand].astype(str).nunique() > 1:
                sec_key = cand
                break
    elif sec_key not in adata.obs.columns:
        raise ValueError(f"section_key {sec_key!r} not found in adata.obs")

    sec_labels = adata.obs[sec_key].astype(str).to_numpy() if sec_key else np.array(["Section_1"] * adata.n_obs)
    sections = list(dict.fromkeys(sec_labels))

    if p["dis_thr"] is None:
        nn_dists = []
        for sec in sections:
            c_sub = coords[sec_labels == sec]
            if len(c_sub) >= 2:
                d_nn, _ = cKDTree(c_sub).query(c_sub, k=2)
                nn_dists.extend(d_nn[:, 1].tolist())
        med_nn = float(np.median(nn_dists)) if nn_dists else 1.0
        dis_thr = max(med_nn * 5.0, 1e-3)
    else:
        dis_thr = float(p["dis_thr"])
        if dis_thr < 0.0:
            raise ValueError("dis_thr must be >= 0")

    ckey = p["cluster_key"]
    if ckey is not None and ckey not in adata.obs.columns:
        raise ValueError(f"cluster_key {ckey!r} not found in adata.obs")

    rng = np.random.default_rng(int(p["seed"]))
    n_lr = len(lr_list)
    sender_mat = np.zeros((adata.n_obs, n_lr), dtype=float)
    receiver_mat = np.zeros((adata.n_obs, n_lr), dtype=float)
    pair_names = [f"{l}-{r}" for l, r, _ in lr_list]

    # Precompute section indices and full or active distance helper
    sec_indices = [np.where(sec_labels == sec)[0] for sec in sections]
    lr_rows = []
    cluster_rows = []

    for col_j, (lig, rec, pathway) in enumerate(lr_list):
        v_lig = _get_gene_vector(X, var_to_idx, lig, p["heteromeric_delim"], is_sp)
        v_rec = _get_gene_vector(X, var_to_idx, rec, p["heteromeric_delim"], is_sp)
        if v_lig is None or v_rec is None:
            lr_rows.append({
                "lr_pair": f"{lig}-{rec}",
                "ligand": lig,
                "receptor": rec,
                "pathway": pathway,
                "present": False,
                "total_flow": 0.0,
                "mean_distance": 0.0,
                "n_active_edges": 0,
                "pvalue": 1.0,
                "padj": 1.0,
            })
            continue

        tot_flow_all = 0.0
        weighted_dist_sum = 0.0
        n_edges_all = 0
        null_totals = np.zeros(int(p["n_perm"]), dtype=float)

        for idx_sec in sec_indices:
            c_sec = coords[idx_sec]
            s_full = v_lig[idx_sec]
            r_full = v_rec[idx_sec]
            act_s = np.where(s_full > 0.0)[0]
            act_r = np.where(r_full > 0.0)[0]
            if len(act_s) == 0 or len(act_r) == 0:
                continue

            if dis_thr == 0.0 and not p["include_autocrine"]:
                continue

            # Work on active subsets for efficiency & mask diagonal for autocrine control
            D_sub = cdist(c_sec[act_s], c_sec[act_r])
            if not p["include_autocrine"]:
                # Set self-spot distances above dis_thr so diagonal K == 0
                same = act_s[:, None] == act_r[None, :]
                D_sub = np.where(same, dis_thr + 1.0, D_sub)

            P_sub, flow_sec, md_sec = _unbalanced_ot_flow(
                s_full[act_s],
                r_full[act_r],
                D_sub,
                dis_thr=dis_thr,
                reg=float(p["reg"]),
                reg_m=float(p["reg_m"]),
                include_autocrine=bool(p["include_autocrine"]),
            )
            if flow_sec > 0.0:
                tot_flow_all += flow_sec
                weighted_dist_sum += md_sec * flow_sec
                n_edges_all += int((P_sub > 1e-8).sum())
                sender_mat[idx_sec[act_s], col_j] += P_sub.sum(axis=1)
                receiver_mat[idx_sec[act_r], col_j] += P_sub.sum(axis=0)

                if ckey is not None:
                    cl_sec = adata.obs[ckey].astype(str).to_numpy()[idx_sec]
                    cl_s = cl_sec[act_s]
                    cl_r = cl_sec[act_r]
                    for cs in np.unique(cl_s):
                        ms = cl_s == cs
                        for cr in np.unique(cl_r):
                            mr = cl_r == cr
                            f_cl = float(P_sub[np.ix_(ms, mr)].sum())
                            if f_cl > 1e-8:
                                cluster_rows.append({
                                    "section": str(sec_labels[idx_sec[0]]),
                                    "lr_pair": f"{lig}-{rec}",
                                    "pathway": pathway,
                                    "sender": str(cs),
                                    "receiver": str(cr),
                                    "flow": f_cl,
                                })

            # Within-section spatial coordinate permutation null
            if int(p["n_perm"]) > 0 and flow_sec > 0.0:
                max_n = int(p["max_perm_spots"])
                # Subsample symmetrically if active set is huge while scaling flow consistently
                if len(act_s) > max_n:
                    sub_s = rng.choice(len(act_s), size=max_n, replace=False)
                    perm_s_idx = act_s[sub_s]
                    s_perm_vec = s_full[perm_s_idx] * (s_full[act_s].sum() / max(s_full[perm_s_idx].sum(), 1e-12))
                else:
                    perm_s_idx = act_s
                    s_perm_vec = s_full[act_s]
                if len(act_r) > max_n:
                    sub_r = rng.choice(len(act_r), size=max_n, replace=False)
                    perm_r_idx = act_r[sub_r]
                    r_perm_vec = r_full[perm_r_idx] * (r_full[act_r].sum() / max(r_full[perm_r_idx].sum(), 1e-12))
                else:
                    perm_r_idx = act_r
                    r_perm_vec = r_full[act_r]

                for b in range(int(p["n_perm"])):
                    c_perm = rng.permutation(c_sec)
                    Dp = cdist(c_perm[perm_s_idx], c_perm[perm_r_idx])
                    if not p["include_autocrine"]:
                        Dp = np.where(perm_s_idx[:, None] == perm_r_idx[None, :], dis_thr + 1.0, Dp)
                    _, fp, _ = _unbalanced_ot_flow(
                        s_perm_vec,
                        r_perm_vec,
                        Dp,
                        dis_thr=dis_thr,
                        reg=float(p["reg"]),
                        reg_m=float(p["reg_m"]),
                        include_autocrine=bool(p["include_autocrine"]),
                        n_iter=30,
                    )
                    null_totals[b] += fp

        if tot_flow_all <= 1e-12 or int(p["n_perm"]) <= 0:
            pval = 1.0
        else:
            pval = float((1 + np.sum(null_totals >= tot_flow_all)) / (int(p["n_perm"]) + 1))

        lr_rows.append({
            "lr_pair": f"{lig}-{rec}",
            "ligand": lig,
            "receptor": rec,
            "pathway": pathway,
            "present": True,
            "total_flow": round(tot_flow_all, 6),
            "mean_distance": round(weighted_dist_sum / tot_flow_all, 4) if tot_flow_all > 1e-12 else 0.0,
            "n_active_edges": n_edges_all,
            "pvalue": float(pval),
            "padj": 1.0,
        })

    lr_df = pd.DataFrame(lr_rows)
    if not lr_df.empty:
        pres = lr_df["present"].to_numpy(dtype=bool) & (lr_df["total_flow"].to_numpy(dtype=float) > 1e-12)
        if np.any(pres):
            lr_df.loc[pres, "padj"] = multipletests(lr_df.loc[pres, "pvalue"], method="fdr_bh")[1]
    lr_df["significant"] = lr_df["padj"] < float(p["fdr_thresh"])
    lr_df = lr_df.sort_values(["padj", "total_flow"], ascending=[True, False]).reset_index(drop=True)

    cl_df = pd.DataFrame(cluster_rows) if cluster_rows else pd.DataFrame(
        columns=["section", "lr_pair", "pathway", "sender", "receiver", "flow"]
    )

    adata.obsm["commot_sender"] = pd.DataFrame(sender_mat, index=adata.obs_names, columns=pair_names)
    adata.obsm["commot_receiver"] = pd.DataFrame(receiver_mat, index=adata.obs_names, columns=pair_names)
    adata.uns["spatial_ccc_commot"] = {
        "dis_thr": dis_thr,
        "section_key": sec_key,
        "lr_summary": lr_df,
        "cluster_flow": cl_df,
    }

    if project is not None:
        lr_df.to_csv(table_path(project, "spatial_ccc_commot"), index=False)
        cl_df.to_csv(table_path(project, "spatial_ccc_cluster_flow"), index=False)
        save_plot_data(lr_df, project, "spatial_ccc_commot")

    return adata
