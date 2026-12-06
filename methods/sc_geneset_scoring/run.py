"""Single-cell rank-based gene signature scoring via UCell and AUCell.

UCell (Andreatta & Carmona, CSBJ 2021) computes per-cell Mann-Whitney U rank
statistics independent of other cells in the dataset, supporting directional '+'/'-'
gene modifiers. AUCell (Aibar et al., Nat Methods 2017) computes the normalized
area under the top-rank recovery curve per cell.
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
    method="ucell",          # "ucell" | "aucell" | "both"
    gene_sets=None,
    max_rank=1500,
    auc_frac=0.05,
    w_neg=1.0,
    min_genes=2,
    min_coverage=0.3,
    layer=None,
    group_key=None,
    seed=0,
)


def _get_matrix(adata, layer: str | None):
    if layer is not None:
        if layer not in adata.layers:
            raise ValueError(f"layer {layer!r} not found in adata.layers")
        return adata.layers[layer]
    return adata.X


def _parse_gene_sets(gene_sets, var_names, min_genes: int, min_coverage: float) -> list[dict]:
    if not isinstance(gene_sets, dict) or not gene_sets:
        raise ValueError("gene_sets must be a non-empty dict mapping signature name -> gene list")
    lookup = G.build_data_lookup(var_names)
    var_to_idx = {str(v): i for i, v in enumerate(var_names)}
    parsed = []
    for name, raw_genes in gene_sets.items():
        if not isinstance(raw_genes, (list, tuple, set)):
            continue
        raw_list = [str(g).strip() for g in raw_genes if str(g).strip()]
        if not raw_list:
            continue
        pos_idx, neg_idx = [], []
        seen_pos, seen_neg = set(), set()
        for tok in raw_list:
            sign = "-" if tok.endswith("-") else "+"
            sym = tok[:-1] if tok.endswith(("+", "-")) else tok
            resolved = G.resolve_symbol(sym, lookup)
            if resolved is None or resolved not in var_to_idx:
                continue
            j = var_to_idx[resolved]
            if sign == "-":
                if j not in seen_neg:
                    seen_neg.add(j)
                    neg_idx.append(j)
            else:
                if j not in seen_pos:
                    seen_pos.add(j)
                    pos_idx.append(j)
        n_total = len(raw_list)
        n_found = len(pos_idx) + len(neg_idx)
        cov = n_found / max(n_total, 1)
        if n_found >= int(min_genes) and cov >= float(min_coverage) and pos_idx:
            parsed.append({
                "name": str(name),
                "pos_idx": np.asarray(pos_idx, dtype=int),
                "neg_idx": np.asarray(neg_idx, dtype=int),
                "n_input": n_total,
                "n_matched": n_found,
                "coverage": round(cov, 4),
            })
    if not parsed:
        raise ValueError(
            "none of the gene_sets met min_genes and min_coverage in adata.var_names"
        )
    return parsed


def _ucell_from_ranks(ranks_row: np.ndarray, idx: np.ndarray, r_max: int) -> float:
    k = len(idx)
    if k == 0 or r_max <= 0:
        return 0.0
    r_sub = np.minimum(ranks_row[idx], float(r_max + 1))
    u_val = float(np.sum(r_sub)) - (k * (k + 1)) / 2.0
    u_max = float(k * r_max) - (k * (k - 1)) / 2.0
    if u_max <= 0:
        return 0.0
    return float(np.clip(1.0 - u_val / u_max, 0.0, 1.0))


def _aucell_from_ranks(ranks_row: np.ndarray, idx: np.ndarray, max_rank: int) -> float:
    k = len(idx)
    if k == 0 or max_rank <= 0:
        return 0.0
    r_sub = ranks_row[idx]
    hit = r_sub[r_sub <= max_rank]
    if hit.size == 0:
        return 0.0
    # Area under recovery curve up to max_rank, normalized by ideal step recovery
    auc_raw = float(np.sum(max_rank - hit + 1.0))
    m_cap = min(k, max_rank)
    auc_max = float(m_cap * (max_rank + 1.0) - (m_cap * (m_cap + 1.0)) / 2.0)
    return float(np.clip(auc_raw / max(auc_max, 1e-12), 0.0, 1.0))


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    method = str(p["method"]).lower()
    if method not in {"ucell", "aucell", "both"}:
        raise ValueError(f"method must be 'ucell', 'aucell', or 'both', got {method!r}")

    X = _get_matrix(adata, p["layer"])
    n_obs, n_vars = adata.shape
    if n_obs == 0 or n_vars < 2:
        raise ValueError("adata must contain at least 1 cell and 2 genes")

    sets = _parse_gene_sets(p["gene_sets"], adata.var_names, p["min_genes"], p["min_coverage"])
    r_max_ucell = min(max(int(p["max_rank"]), 2), n_vars)
    m_max_aucell = max(1, int(np.ceil(float(p["auc_frac"]) * n_vars)))
    w_neg = float(p["w_neg"])

    do_ucell = method in {"ucell", "both"}
    do_aucell = method in {"aucell", "both"}
    ucell_scores = np.zeros((n_obs, len(sets)), dtype=np.float32) if do_ucell else None
    aucell_scores = np.zeros((n_obs, len(sets)), dtype=np.float32) if do_aucell else None

    is_sp = sparse.issparse(X)
    chunk_size = 512
    for start in range(0, n_obs, chunk_size):
        stop = min(start + chunk_size, n_obs)
        block = X[start:stop].toarray() if is_sp else np.asarray(X[start:stop], dtype=float)
        for loc_i in range(stop - start):
            row = block[loc_i]
            if not np.all(np.isfinite(row)):
                raise ValueError("expression matrix contains non-finite values")
            ranks = stats.rankdata(-row, method="average")
            obs_i = start + loc_i
            for s_i, s in enumerate(sets):
                if do_ucell:
                    sp = _ucell_from_ranks(ranks, s["pos_idx"], r_max_ucell)
                    sn = _ucell_from_ranks(ranks, s["neg_idx"], r_max_ucell) if len(s["neg_idx"]) else 0.0
                    ucell_scores[obs_i, s_i] = float(np.clip(sp - w_neg * sn, 0.0, 1.0))
                if do_aucell:
                    all_idx = s["pos_idx"]
                    aucell_scores[obs_i, s_i] = _aucell_from_ranks(ranks, all_idx, m_max_aucell)

    score_cols = []
    for s_i, s in enumerate(sets):
        if do_ucell:
            col = f"{s['name']}_ucell"
            adata.obs[col] = ucell_scores[:, s_i]
            score_cols.append(col)
        if do_aucell:
            col = f"{s['name']}_aucell"
            adata.obs[col] = aucell_scores[:, s_i]
            score_cols.append(col)

    summary_rows = []
    gcol = p["group_key"] if p["group_key"] in adata.obs.columns else None
    for s in sets:
        for col in [c for c in (f"{s['name']}_ucell" if do_ucell else None, f"{s['name']}_aucell" if do_aucell else None) if c]:
            vals = adata.obs[col].to_numpy(dtype=float)
            row = {
                "signature": s["name"],
                "metric": col.rsplit("_", 1)[-1],
                "column": col,
                "n_input": s["n_input"],
                "n_matched": s["n_matched"],
                "coverage": s["coverage"],
                "mean": float(np.mean(vals)),
                "median": float(np.median(vals)),
                "sd": float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0,
            }
            if gcol is not None:
                grp_means = adata.obs.groupby(gcol, observed=True)[col].mean()
                top_grp = str(grp_means.idxmax())
                in_vals = vals[adata.obs[gcol].astype(str).to_numpy() == top_grp]
                out_vals = vals[adata.obs[gcol].astype(str).to_numpy() != top_grp]
                if len(in_vals) >= 2 and len(out_vals) >= 2:
                    _, pval = stats.mannwhitneyu(in_vals, out_vals, alternative="greater")
                else:
                    pval = 1.0
                row["top_group"] = top_grp
                row["top_group_mean"] = float(grp_means.max())
                row["pval_top_vs_rest"] = float(pval)
            summary_rows.append(row)

    summary_df = pd.DataFrame(summary_rows)
    if "pval_top_vs_rest" in summary_df.columns and len(summary_df) > 0:
        summary_df["padj_top_vs_rest"] = multipletests(summary_df["pval_top_vs_rest"], method="fdr_bh")[1]

    adata.uns["sc_geneset_scoring"] = {
        "method": method,
        "max_rank": r_max_ucell,
        "auc_max_rank": m_max_aucell,
        "summary": summary_df,
    }

    if project is not None:
        summary_df.to_csv(table_path(project, "sc_geneset_scores_summary"), index=False)
        plot_df = adata.obs[score_cols].copy()
        plot_df.index.name = "cell_id"
        if gcol is not None:
            plot_df[gcol] = adata.obs[gcol].values
        for extra in ("sample", "condition"):
            if extra in adata.obs.columns and extra not in plot_df.columns:
                plot_df[extra] = adata.obs[extra].values
        save_plot_data(plot_df.reset_index(), project, "sc_geneset_scores")

    return adata
