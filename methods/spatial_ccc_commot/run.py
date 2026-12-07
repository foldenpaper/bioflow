"""Spatial cell-cell communication with the COMMOT package (Cang et al., Nat Methods 2023)."""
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
    cot_eps_p=0.1,          # COMMOT defaults
    cot_rho=10.0,
    cot_nitermax=10000,
    heteromeric_delim="_",
    heteromeric_rule="min",
    include_autocrine=False,
    n_perm=40,              # BioFlow coordinate-permutation test (COMMOT re-run per permutation)
    fdr_thresh=0.05,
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


def _import_commot():
    if not hasattr(np, "Inf"):  # commot 0.0.3 uses np.Inf as a default argument, removed in NumPy 2
        np.Inf = np.inf
    import commot

    return commot


def _commot_flows(sub, lr_df: pd.DataFrame, dis_thr: float, p: dict) -> dict[str, sparse.csr_matrix]:
    """Run commot.tl.spatial_communication on one section; returns sender x receiver flow per LR pair."""
    ct = _import_commot()
    # commot 0.0.3 reads df_ligrec.iloc[i][0]: integer column labels keep that working on pandas >= 3,
    # which no longer falls back from a label lookup to a position
    lr_pos = lr_df.copy()
    lr_pos.columns = list(range(lr_pos.shape[1]))
    ct.tl.spatial_communication(sub, database_name="bf", df_ligrec=lr_pos, dis_thr=dis_thr,
                                heteromeric=True, heteromeric_delimiter=p["heteromeric_delim"],
                                heteromeric_rule=p["heteromeric_rule"], pathway_sum=False,
                                cot_eps_p=float(p["cot_eps_p"]), cot_rho=float(p["cot_rho"]),
                                cot_nitermax=int(p["cot_nitermax"]), copy=False)
    out = {}
    for lig, rec, _ in lr_df.itertuples(index=False):
        key = f"commot-bf-{lig}-{rec}"
        out[f"{lig}-{rec}"] = sparse.csr_matrix(sub.obsp[key]) if key in sub.obsp else None
    return out


def _commot_version() -> str:
    from importlib.metadata import version

    return version("commot")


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

    import anndata as ad

    rng = np.random.default_rng(int(p["seed"]))
    n_lr = len(lr_list)
    pair_names = [f"{l}-{r}" for l, r, _ in lr_list]
    sender_mat = np.zeros((adata.n_obs, n_lr), dtype=float)
    receiver_mat = np.zeros((adata.n_obs, n_lr), dtype=float)
    lr_in = pd.DataFrame(lr_list, columns=["ligand", "receptor", "pathway"])
    known = set(var_to_idx)
    present = [all(g in known for g in str(x).split(p["heteromeric_delim"]) if g)
               for x in lr_in["ligand"]]
    present = [a_ and all(g in known for g in str(x).split(p["heteromeric_delim"]) if g)
               for a_, x in zip(present, lr_in["receptor"])]
    lr_use = lr_in[present].reset_index(drop=True)
    Xd = X.toarray() if is_sp else np.asarray(X, dtype=float)
    if np.nanmin(Xd) < 0:
        raise ValueError("COMMOT needs non-negative expression (log-normalized counts)")
    sec_indices = [np.where(sec_labels == sec)[0] for sec in sections]
    total = {k: 0.0 for k in pair_names}
    dist_sum = {k: 0.0 for k in pair_names}
    n_edges = {k: 0 for k in pair_names}
    null_tot = {k: np.zeros(int(p["n_perm"])) for k in pair_names}
    cluster_rows = []
    for idx_sec in sec_indices:
        if lr_use.empty or len(idx_sec) < 2:
            continue
        sub = ad.AnnData(X=Xd[idx_sec], var=pd.DataFrame(index=list(adata.var_names.astype(str))))
        c_sec = coords[idx_sec]
        sub.obsm["spatial"] = c_sec
        flows = _commot_flows(sub, lr_use, dis_thr, p)
        D = cdist(c_sec, c_sec)
        cl_sec = adata.obs[ckey].astype(str).to_numpy()[idx_sec] if ckey is not None else None
        for name, P in flows.items():
            if P is None:
                continue
            j = pair_names.index(name)
            if not p["include_autocrine"]:
                P = P.tolil()
                P.setdiag(0)
                P = P.tocsr()
                P.eliminate_zeros()
            f = float(P.sum())
            if f <= 0:
                continue
            total[name] += f
            coo = P.tocoo()
            dist_sum[name] += float((coo.data * D[coo.row, coo.col]).sum())
            n_edges[name] += int((coo.data > 1e-8).sum())
            sender_mat[idx_sec, j] += np.asarray(P.sum(axis=1)).ravel()
            receiver_mat[idx_sec, j] += np.asarray(P.sum(axis=0)).ravel()
            if cl_sec is not None:
                Pd = P.toarray()
                for cs in np.unique(cl_sec):
                    for cr in np.unique(cl_sec):
                        f_cl = float(Pd[np.ix_(cl_sec == cs, cl_sec == cr)].sum())
                        if f_cl > 1e-8:
                            cluster_rows.append({"section": str(sec_labels[idx_sec[0]]), "lr_pair": name,
                                                 "pathway": lr_list[j][2], "sender": str(cs), "receiver": str(cr),
                                                 "flow": f_cl})
        # BioFlow addition: within-section coordinate permutation null, COMMOT re-run on shuffled positions
        if int(p["n_perm"]) > 0 and any(total[k] > 0 for k in flows):
            for b in range(int(p["n_perm"])):
                subp = sub.copy()
                for key in list(subp.obsp.keys()):
                    del subp.obsp[key]
                subp.obsm = {"spatial": c_sec[rng.permutation(len(c_sec))]}
                for name, P in _commot_flows(subp, lr_use, dis_thr, p).items():
                    if P is None:
                        continue
                    if not p["include_autocrine"]:
                        P = P.tolil()
                        P.setdiag(0)
                    null_tot[name][b] += float(P.sum())

    lr_rows = []
    for (lig, rec, pathway), name, ok in zip(lr_list, pair_names, present):
        tot = total[name]
        if tot <= 1e-12 or int(p["n_perm"]) <= 0:
            pval = 1.0
        else:
            pval = float((1 + np.sum(null_tot[name] >= tot)) / (int(p["n_perm"]) + 1))
        lr_rows.append({"lr_pair": name, "ligand": lig, "receptor": rec, "pathway": pathway, "present": bool(ok),
                        "total_flow": round(tot, 6),
                        "mean_distance": round(dist_sum[name] / tot, 4) if tot > 1e-12 else 0.0,
                        "n_active_edges": n_edges[name], "pvalue": pval, "padj": 1.0})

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
        "backend": "commot " + _commot_version(),
        "section_key": sec_key,
        "lr_summary": lr_df,
        "cluster_flow": cl_df,
    }

    if project is not None:
        lr_df.to_csv(table_path(project, "spatial_ccc_commot"), index=False)
        cl_df.to_csv(table_path(project, "spatial_ccc_cluster_flow"), index=False)
        save_plot_data(lr_df, project, "spatial_ccc_commot")

    return adata
