"""Spatially informed gene set enrichment scoring via EnrichMap (Celik & Secrier 2025).

Supports unweighted signatures ({sig: [genes]}), signed up/down signatures
({sig: {"up": [...], "down": [...]}}), BioFlow library references ('library:<id>[/<set>]'),
.gmt/.json files, and 'hallmark'. Expects log-normalized expression in .X and 2D spatial
coordinates in obsm['spatial'].
"""
from __future__ import annotations

from pathlib import Path
import warnings

import numpy as np
import pandas as pd

from bioflow import enrich, methods
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    gene_sets=None,
    gene_weights=None,
    organism="human",
    symbol_col=None,
    spatial_key="spatial",
    batch_key=None,
    n_neighbors=6,
    delaunay=False,
    n_rings=1,
    smoothing=True,
    correct_spatial_covariates=False,
    null_model=True,
    n_control_sets=None,
    compute_q_vals=True,
    gam_kwargs=None,
    group_key=None,
    treated=None,
    reference=None,
    min_genes=2,
    seed=0,
    prefix="enrichmap",
)

_BATCH_CANDIDATES = ("sample", "library_id", "slide", "batch", "sample_id")


def _resolve_gene_sets(gene_sets, gene_weights, organism: str | None) -> tuple[dict | None, dict | None]:
    """Validate and resolve explicit gene_sets or gene_weights without tissue/pathway defaults."""
    if gene_weights is not None:
        if not isinstance(gene_weights, dict) or not gene_weights:
            raise ValueError("gene_weights must be a non-empty dict {signature: {gene: weight}}")
        clean_w = {}
        for sig, wmap in gene_weights.items():
            if not isinstance(wmap, dict) or not wmap:
                raise ValueError(f"gene_weights['{sig}'] must be a non-empty {{gene: weight}} dict")
            clean_w[str(sig)] = {str(g): float(w) for g, w in wmap.items()}
        return None, clean_w

    if gene_sets is None:
        raise ValueError(
            "gene_sets is required: pass a dict {signature: [genes] | {'up': [...], 'down': [...]}}, "
            "'library:<id>[/<set>]', an existing .gmt/.json file path, or 'hallmark'"
        )
    if isinstance(gene_sets, (str, Path)):
        s = str(gene_sets).strip()
        if not s:
            raise ValueError("gene_sets cannot be empty")
        if s.startswith(("library:", "lib:")):
            from bioflow import library, provenance
            loaded = library.load_genesets(s)
            rid, _ = library._parse_ref(s)
            rdir = library._safe_resource_dir(None, rid)
            jf = rdir / "genesets.json"
            src = jf if jf.is_file() and not jf.is_symlink() else library.safe_gmt_file(rid)
            if src is not None:
                provenance.note_input(src, url=s, resource_id=rid)
            gene_sets = loaded
        elif s.lower() == "hallmark":
            net = enrich.to_net("hallmark", organism=organism)
            gene_sets = net.groupby("source")["target"].apply(list).to_dict()
        else:
            p = Path(s)
            if p.is_file():
                from bioflow import library, provenance
                provenance.note_input(p)
                gene_sets = library.parse_geneset_file(p)
            else:
                raise ValueError(
                    f"unknown gene_sets {gene_sets!r}: pass a dict, 'library:<id>[/<set>]', "
                    "an existing .gmt/.json file path, or 'hallmark'"
                )
    elif isinstance(gene_sets, (list, tuple, set)):
        items = [str(g).strip() for g in gene_sets if str(g).strip()]
        if not items:
            raise ValueError("gene_sets list cannot be empty")
        gene_sets = {"enrichmap": items}

    if not isinstance(gene_sets, dict):
        raise ValueError(f"gene_sets must resolve to a dict, got {type(gene_sets).__name__}")

    clean: dict = {}
    for sig, spec in gene_sets.items():
        name = str(sig).strip()
        if not name:
            continue
        if isinstance(spec, dict) and ("up" in spec or "down" in spec):
            up = [str(g).strip() for g in spec.get("up", []) if str(g).strip()]
            down = [str(g).strip() for g in spec.get("down", []) if str(g).strip()]
            if up and down:
                clean[name] = {"up": up, "down": down}
        elif isinstance(spec, (list, tuple, set, pd.Series, np.ndarray)):
            genes = [str(g).strip() for g in spec if str(g).strip()]
            if genes:
                clean[name] = genes
    if not clean:
        raise ValueError("gene_sets has no non-empty gene signatures")
    return clean, None


def _resolve_batch_key(adata, batch_key: str | None) -> str | None:
    if batch_key is not None:
        if batch_key not in adata.obs.columns:
            raise ValueError(f"obs['{batch_key}'] missing")
        if adata.obs[batch_key].isna().any():
            raise ValueError(f"obs['{batch_key}'] contains missing batch labels")
        return None if adata.obs[batch_key].nunique() <= 1 else batch_key
    for col in _BATCH_CANDIDATES:
        if col in adata.obs.columns and adata.obs[col].nunique() > 1:
            if adata.obs[col].isna().any():
                raise ValueError(f"obs['{col}'] contains missing batch labels")
            return col
    return None


def _prepare_working_anndata(adata, symbol_col: str | None):
    """Return an expressed-only AnnData with unique uppercase-indexable symbols."""
    import anndata as ad
    from scipy import sparse

    X = adata.X
    gene_sum = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)
    expr_idx = np.flatnonzero(gene_sum > 0)
    if expr_idx.size == 0:
        raise ValueError("all genes have zero expression in .X")

    if symbol_col is not None:
        if symbol_col not in adata.var.columns:
            raise ValueError(f"var['{symbol_col}'] missing")
        syms = adata.var[symbol_col].iloc[expr_idx].astype(str).to_numpy()
        best_pos: dict[str, tuple[float, int]] = {}
        for pos, sym in zip(expr_idx, syms):
            score = float(gene_sum[pos])
            if sym not in best_pos or score > best_pos[sym][0]:
                best_pos[sym] = (score, int(pos))
        keep_idx = np.array([v[1] for v in best_pos.values()], dtype=int)
        var_names = pd.Index(list(best_pos.keys()), name=symbol_col)
    else:
        keep_idx = expr_idx
        var_names = pd.Index(adata.var_names[keep_idx].astype(str), name=adata.var_names.name)

    X_sub = X[:, keep_idx]
    if sparse.issparse(X_sub):
        X_sub = X_sub.tocsr()
    else:
        X_sub = np.asarray(X_sub, dtype=np.float32)

    ad_work = ad.AnnData(
        X=X_sub,
        obs=adata.obs.copy(),
        var=pd.DataFrame(index=var_names),
        obsm={k: np.asarray(v) for k, v in adata.obsm.items()},
    )
    if not ad_work.var_names.is_unique:
        ad_work.var_names_make_unique()
    return ad_work


def _map_signatures(var_names, resolved_sets, resolved_weights, min_genes: int):
    """Map gene names case-insensitively onto ad_work.var_names."""
    upper = {str(g).upper(): str(g) for g in var_names}
    coverage: dict[str, tuple[int, int]] = {}

    if resolved_weights is not None:
        mapped_w = {}
        for sig, wmap in resolved_weights.items():
            mw = {}
            for g, w in wmap.items():
                hit = upper.get(str(g).upper())
                if hit is not None:
                    mw[hit] = float(w)
            if len(mw) >= min_genes:
                mapped_w[sig] = mw
                coverage[sig] = (len(wmap), len(mw))
            else:
                warnings.warn(
                    f"Skipping signature '{sig}': only {len(mw)}/{len(wmap)} matched (< min_genes={min_genes}).",
                    UserWarning,
                    stacklevel=2,
                )
        if not mapped_w:
            raise ValueError("No signatures passed minimum matched gene threshold.")
        return None, mapped_w, coverage

    mapped_sets = {}
    for sig, spec in resolved_sets.items():
        if isinstance(spec, dict):
            up = list(dict.fromkeys(upper[g.upper()] for g in spec["up"] if g.upper() in upper))
            down = list(dict.fromkeys(upper[g.upper()] for g in spec["down"] if g.upper() in upper))
            down = [g for g in down if g not in set(up)]
            n_raw = len(set(spec["up"]) | set(spec["down"]))
            n_hit = len(up) + len(down)
            if up and down and n_hit >= min_genes:
                mapped_sets[sig] = {"up": up, "down": down}
                coverage[sig] = (n_raw, n_hit)
            else:
                warnings.warn(
                    f"Skipping signed signature '{sig}': matched up={len(up)}, down={len(down)}.",
                    UserWarning,
                    stacklevel=2,
                )
        else:
            raw_u = list(dict.fromkeys(str(g) for g in spec))
            hits = list(dict.fromkeys(upper[g.upper()] for g in raw_u if g.upper() in upper))
            if len(hits) >= min_genes:
                mapped_sets[sig] = hits
                coverage[sig] = (len(raw_u), len(hits))
            else:
                warnings.warn(
                    f"Skipping signature '{sig}': only {len(hits)}/{len(raw_u)} matched (< min_genes={min_genes}).",
                    UserWarning,
                    stacklevel=2,
                )
    if not mapped_sets:
        raise ValueError("No signatures passed minimum matched gene threshold.")
    return mapped_sets, None, coverage


def _moran_knn(coords: np.ndarray, values: np.ndarray, n_neighbors: int) -> float:
    """Compute global Moran's I with binary symmetric kNN spatial weights."""
    from scipy import sparse
    from sklearn.neighbors import NearestNeighbors

    n = coords.shape[0]
    if n < 3:
        return np.nan
    k = min(int(n_neighbors), n - 1)
    if k < 1:
        return np.nan
    nn = NearestNeighbors(n_neighbors=k + 1, metric="euclidean").fit(coords)
    _, idx = nn.kneighbors(coords)
    rows = np.repeat(np.arange(n), k)
    cols = idx[:, 1:].ravel()
    A = sparse.csr_matrix((np.ones(len(rows), dtype=np.float64), (rows, cols)), shape=(n, n))
    W = ((A + A.T) > 0).astype(np.float64).tocsr()
    W.setdiag(0.0)
    W.eliminate_zeros()
    s0 = float(W.sum())
    z = np.asarray(values, dtype=np.float64) - float(np.mean(values))
    denom = float(np.dot(z, z))
    if denom <= 0.0 or s0 <= 0.0:
        return 0.0
    return float((n / s0) * float(np.dot(z, W @ z)) / denom)


def _compute_summaries(adata, sigs, coverage, coords_all, batch_col, n_neighbors, compute_q_vals, null_model):
    """Build per-slice and combined EnrichMap summary rows."""
    slices = (
        [(str(b), adata.obs[batch_col].astype(str).to_numpy() == str(b)) for b in adata.obs[batch_col].unique()]
        if batch_col
        else [("all", np.ones(adata.n_obs, dtype=bool))]
    )
    if len(slices) > 1:
        slices.append(("combined", np.ones(adata.n_obs, dtype=bool)))

    null_uns = adata.uns.get("null_model", {})
    rows = []
    for sl_name, mask in slices:
        sub_coords = coords_all[mask]
        for sig in sigs:
            vals = adata.obs.loc[mask, f"{sig}_score"].to_numpy(dtype=np.float64)
            qcol = f"{sig}_q"
            pct_q05 = (
                float((adata.obs.loc[mask, qcol].to_numpy(dtype=np.float64) < 0.05).mean() * 100.0)
                if compute_q_vals and qcol in adata.obs
                else np.nan
            )
            mi = _moran_knn(sub_coords, vals, n_neighbors) if sl_name != "combined" else np.nan
            n_raw, n_hit = coverage[sig]
            ninfo = null_uns.get(sig, {})
            rows.append({
                "slice": sl_name,
                "signature": sig,
                "n_genes_raw": int(n_raw),
                "n_genes_matched": int(n_hit),
                "coverage_pct": round(100.0 * n_hit / max(n_raw, 1), 2),
                "mean_score": float(np.mean(vals)),
                "median_score": float(np.median(vals)),
                "sd_score": float(np.std(vals, ddof=1)) if len(vals) > 1 else 0.0,
                "pct_q05": pct_q05,
                "moran_i": mi,
                "control_overlap": float(ninfo["control_overlap"]) if "control_overlap" in ninfo else np.nan,
                "level_offset_ratio": float(ninfo["level_offset_ratio"]) if "level_offset_ratio" in ninfo else np.nan,
                "null_model_used": bool(null_model),
            })
    df = pd.DataFrame(rows)
    if len(slices) > 1:
        # Fill combined moran_i as mean across individual slices
        sl_means = df[df["slice"] != "combined"].groupby("signature")["moran_i"].mean()
        comb_mask = df["slice"] == "combined"
        df.loc[comb_mask, "moran_i"] = df.loc[comb_mask, "signature"].map(sl_means)
    return df


def _compute_region_stats(adata, sigs, group_key: str, treated: str, reference: str, batch_col: str | None, compute_q_vals: bool):
    """Compare EnrichMap scores and empirical q < 0.05 rates between treated and reference zones."""
    from scipy.stats import mannwhitneyu

    slices = (
        [(str(b), adata.obs[batch_col].astype(str).to_numpy() == str(b)) for b in adata.obs[batch_col].unique()]
        if batch_col
        else [("all", np.ones(adata.n_obs, dtype=bool))]
    )
    if len(slices) > 1:
        slices.append(("combined", np.ones(adata.n_obs, dtype=bool)))

    grp_vals = adata.obs[group_key].astype(str).to_numpy()
    rows = []
    for sl_name, smask in slices:
        m_t = smask & (grp_vals == treated)
        m_r = smask & (grp_vals == reference)
        n_t, n_r = int(m_t.sum()), int(m_r.sum())
        if n_t == 0 or n_r == 0:
            continue
        for sig in sigs:
            v_t = adata.obs.loc[m_t, f"{sig}_score"].to_numpy(dtype=np.float64)
            v_r = adata.obs.loc[m_r, f"{sig}_score"].to_numpy(dtype=np.float64)
            mean_t, mean_r = float(np.mean(v_t)), float(np.mean(v_r))
            med_t, med_r = float(np.median(v_t)), float(np.median(v_r))
            sd_pool = float(np.sqrt(0.5 * (np.var(v_t, ddof=1) + np.var(v_r, ddof=1))))
            cohens_d = (mean_t - mean_r) / sd_pool if sd_pool > 0 else 0.0
            u_stat, pval = mannwhitneyu(v_t, v_r, alternative="two-sided")
            auroc = float(u_stat / (n_t * n_r))
            rbc = float(2.0 * auroc - 1.0)
            qcol = f"{sig}_q"
            if compute_q_vals and qcol in adata.obs:
                qt = float((adata.obs.loc[m_t, qcol].to_numpy(dtype=np.float64) < 0.05).mean() * 100.0)
                qr = float((adata.obs.loc[m_r, qcol].to_numpy(dtype=np.float64) < 0.05).mean() * 100.0)
                q_ratio = (qt + 1e-6) / (qr + 1e-6)
            else:
                qt, qr, q_ratio = np.nan, np.nan, np.nan
            rows.append({
                "slice": sl_name,
                "signature": sig,
                "n_treated": n_t,
                "n_reference": n_r,
                "mean_treated": mean_t,
                "mean_reference": mean_r,
                "median_treated": med_t,
                "median_reference": med_r,
                "delta_mean": mean_t - mean_r,
                "cohens_d": cohens_d,
                "auroc": auroc,
                "mannwhitney_u": float(u_stat),
                "pvalue": float(pval),
                "rank_biserial_r": rbc,
                "pct_q05_treated": qt,
                "pct_q05_reference": qr,
                "q05_enrichment_ratio": q_ratio,
            })
    df = pd.DataFrame(rows)
    if len(df):
        df["fdr_bh"] = np.nan
        for _, idx in df.groupby("slice").groups.items():
            df.loc[idx, "fdr_bh"] = enrich.bh(df.loc[idx, "pvalue"].to_numpy())
    return df


def _compute_driver_genes(adata, sigs, group_key: str | None, treated: str | None, reference: str | None) -> pd.DataFrame:
    """Summarize per-gene spatial contributions from adata.uns['gene_contributions']."""
    contribs = adata.uns.get("gene_contributions", {})
    grp_vals = adata.obs[group_key].astype(str).to_numpy() if group_key else None
    m_t = grp_vals == treated if grp_vals is not None else None
    m_r = grp_vals == reference if grp_vals is not None else None

    rows = []
    for sig in sigs:
        gmap = contribs.get(sig, {})
        for gene, vec in gmap.items():
            arr = np.asarray(vec, dtype=np.float64)
            row = {
                "signature": sig,
                "gene": str(gene),
                "mean_contribution": float(np.mean(arr)),
                "sd_contribution": float(np.std(arr, ddof=1)) if len(arr) > 1 else 0.0,
            }
            if m_t is not None and m_r is not None and m_t.any() and m_r.any():
                mt = float(np.mean(arr[m_t]))
                mr = float(np.mean(arr[m_r]))
                row["mean_contrib_treated"] = mt
                row["mean_contrib_reference"] = mr
                row["delta_contrib"] = mt - mr
            rows.append(row)
    df = pd.DataFrame(rows)
    if len(df):
        sort_col = "delta_contrib" if "delta_contrib" in df.columns else "mean_contribution"
        df = df.sort_values(["signature", sort_col], ascending=[True, False]).reset_index(drop=True)
    return df


def run(adata, project=None, **params):
    """Run EnrichMap spatially informed gene set enrichment scoring on log-normalized spatial AnnData."""
    p = {**DEFAULTS, **params}
    if p["spatial_key"] not in adata.obsm:
        raise ValueError(f"obsm['{p['spatial_key']}'] spatial coordinates are required")

    resolved_sets, resolved_weights = _resolve_gene_sets(p["gene_sets"], p["gene_weights"], p["organism"])

    if methods._is_integer_counts(adata.X):
        raise ValueError(
            "EnrichMap expects log-normalized expression in .X (run normalize_total + log1p first); "
            "got raw integer counts"
        )

    batch_col = _resolve_batch_key(adata, p["batch_key"])
    group_key = p["group_key"]
    treated, reference = p["treated"], p["reference"]
    if group_key is not None:
        treated, reference = methods.require_contrast(adata, group_key, treated, reference)

    import enrichmap as em

    ad_work = _prepare_working_anndata(adata, p["symbol_col"])
    mapped_sets, mapped_weights, coverage = _map_signatures(
        ad_work.var_names, resolved_sets, resolved_weights, int(p["min_genes"])
    )
    sigs = list(mapped_weights.keys()) if mapped_weights is not None else list(mapped_sets.keys())

    em.tl.score(
        ad_work,
        gene_set=mapped_sets,
        gene_weights=mapped_weights,
        spatial_key=p["spatial_key"],
        n_neighbors=int(p["n_neighbors"]),
        smoothing=bool(p["smoothing"]),
        correct_spatial_covariates=bool(p["correct_spatial_covariates"]),
        batch_key=batch_col,
        null_model=bool(p["null_model"]),
        n_control_sets=p["n_control_sets"],
        compute_q_vals=bool(p["compute_q_vals"]) if p["null_model"] else False,
        gam_kwargs=p["gam_kwargs"],
        random_state=int(p["seed"]) if p["seed"] is not None else None,
        delaunay=bool(p["delaunay"]),
        n_rings=int(p["n_rings"]),
    )

    compute_q = bool(p["compute_q_vals"]) and bool(p["null_model"])
    for sig in sigs:
        adata.obs[f"{sig}_score"] = ad_work.obs[f"{sig}_score"].to_numpy(dtype=np.float64)
        if compute_q and f"{sig}_q" in ad_work.obs:
            adata.obs[f"{sig}_q"] = ad_work.obs[f"{sig}_q"].to_numpy(dtype=np.float64)

    adata.uns.setdefault("gene_contributions", {}).update(ad_work.uns.get("gene_contributions", {}))
    if p["null_model"]:
        adata.uns.setdefault("null_model", {}).update(ad_work.uns.get("null_model", {}))

    coords_all = np.asarray(adata.obsm[p["spatial_key"]], dtype=np.float64)
    summary_df = _compute_summaries(
        adata, sigs, coverage, coords_all, batch_col, int(p["n_neighbors"]), compute_q, bool(p["null_model"])
    )
    region_df = (
        _compute_region_stats(adata, sigs, group_key, treated, reference, batch_col, compute_q)
        if group_key is not None
        else pd.DataFrame()
    )
    drivers_df = _compute_driver_genes(adata, sigs, group_key, treated, reference)

    spot_cols = [
        c for c in (batch_col, group_key, "sample", "condition", "region", "Fibrogenic_spot",
                    "n_umi", "n_genes", "pct_counts_mt", "c2l_npc_fraction")
        if c and c in adata.obs.columns
    ]
    spot_cols = list(dict.fromkeys(spot_cols))
    spot_df = adata.obs[spot_cols].copy()
    spot_df.insert(0, "spot_id", adata.obs_names.astype(str))
    spot_df["x"] = coords_all[:, 0]
    spot_df["y"] = coords_all[:, 1]
    for sig in sigs:
        spot_df[f"{sig}_score"] = adata.obs[f"{sig}_score"].to_numpy(dtype=np.float64)
        if compute_q and f"{sig}_q" in adata.obs:
            spot_df[f"{sig}_q"] = adata.obs[f"{sig}_q"].to_numpy(dtype=np.float64)

    prefix = str(p["prefix"] or "enrichmap")
    adata.uns[prefix] = {
        "summary": summary_df,
        "region_stats": region_df if len(region_df) else None,
        "top_gene_contributions": drivers_df,
        "signatures": sigs,
        "batch_key": batch_col,
    }

    if project is not None:
        summary_df.to_csv(table_path(project, f"{prefix}_summary"), index=False)
        spot_df.to_csv(table_path(project, f"{prefix}_spot_scores"), index=False)
        drivers_df.to_csv(table_path(project, f"{prefix}_top_gene_contributions"), index=False)
        save_plot_data(summary_df, project, f"{prefix}_summary")
        save_plot_data(spot_df, project, f"{prefix}_spot_scores")
        if len(region_df):
            region_df.to_csv(table_path(project, f"{prefix}_region_stats"), index=False)
            save_plot_data(region_df, project, f"{prefix}_region_stats")

    return adata
