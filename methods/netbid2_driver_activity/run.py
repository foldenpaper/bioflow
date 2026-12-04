"""NetBID2 sample-level hidden driver activity inference and differential activity testing.

Pure-Python faithful implementation of the NetBID2 core workflow (Dong et al.,
Nature Communications 14:2581, 2023; doi:10.1038/s41467-023-38335-6):
  1. Load context-specific TF and/or SIG interactomes (SJARACNe consensus_network_ncol_.txt,
     generic signed weighted edge tables, dicts, or BioFlow library resources) and merge
     TF/SIG drivers with NetBID2's `_TF` / `_SIG` suffixes (`merge_TF_SIG.network`).
  2. Infer sample-level driver activity (`cal.Activity`) with per-sample z-standardization
     (`ddof=1`, matching R `sd()`) and `weightedmean` (default: MI * sign(spearman)),
     `mean`, `absmean`, or `maxmean`.
  3. Test replicate-level Differential Activity (DA) via empirical Bayes moderated-t
     (`bioflow.omics.moderated_t`, supporting fixed covariates and paired designs),
     compute NetBID2 signed Z-statistics and BH FDR (`padj`), and contrast DA against
     driver expression DE to flag hidden drivers.
  4. Optionally integrate multi-omics / multi-contrast DA tables via signed Stouffer or
     Fisher combination (`combineDE`).
"""
from __future__ import annotations

from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import sparse, stats

from bioflow import enrich, methods, omics, provenance
from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(
    treated=None,
    reference=None,
    condition_key="condition",
    sample_key="sample",
    covariates=None,
    layer=None,
    network=None,
    tf_network=None,
    sig_network=None,
    es_method="weightedmean",
    std=True,
    min_targets=5,
    max_targets=None,
    min_mi=0.0,
    max_edge_pvalue=1.0,
    min_abs_spearman=0.0,
    id_col="auto",
    de_key="bulk_de",
    compute_de_if_missing=True,
    da_padj_cutoff=0.05,
    de_flat_padj_cutoff=0.10,
    de_flat_lfc_cutoff=0.5,
    extra_da=None,
    combine_method="stouffer",
    top=15,
)

_VALID_ES_METHODS = ("weightedmean", "mean", "absmean", "maxmean")
_MIN_HALF_P = 1e-16  # caps |z| <= 8.21 so p=0 float underflow stays finite (matches bioflow.synthesis)


def _signed_z(diff: np.ndarray, pvalue: np.ndarray) -> np.ndarray:
    """NetBID2 signed Z-statistic from effect direction and two-sided p-value."""
    diff = np.asarray(diff, dtype=float)
    pvalue = np.asarray(pvalue, dtype=float)
    z = np.full(diff.shape, np.nan, dtype=float)
    ok = np.isfinite(diff) & np.isfinite(pvalue) & (pvalue >= 0.0) & (pvalue <= 1.0)
    if np.any(ok):
        half_p = np.clip(pvalue[ok] / 2.0, _MIN_HALF_P, 0.5)
        mag = stats.norm.isf(half_p)
        sgn = np.sign(diff[ok])
        z[ok] = np.where(sgn == 0.0, 0.0, sgn * mag)
    return z


def _looks_like_raw_counts(X: np.ndarray) -> bool:
    """True when finite entries are all non-negative integers (unnormalized raw counts)."""
    vals = X[np.isfinite(X)]
    if vals.size == 0:
        return False
    return bool(np.all(vals >= 0.0) and np.allclose(vals, np.round(vals)))


def _resolve_expression(adata, layer: str | None) -> tuple[np.ndarray, str]:
    """Select log-normalized expression matrix (samples x genes) and reject raw counts."""
    if layer is not None:
        if layer == "X":
            raw = adata.X
            used = "X"
        elif layer in adata.layers:
            raw = adata.layers[layer]
            used = layer
        else:
            raise ValueError(f"layer {layer!r} not found in adata.layers (available: {sorted(adata.layers)})")
    elif "log_cpm" in adata.layers:
        raw = adata.layers["log_cpm"]
        used = "log_cpm"
    else:
        raw = adata.X
        used = "X"

    X = raw.toarray().astype(float) if sparse.issparse(raw) else np.asarray(raw, dtype=float)
    if X.ndim != 2 or X.shape[0] == 0 or X.shape[1] == 0:
        raise ValueError("expression matrix must be a non-empty 2D array (samples x genes)")
    if _looks_like_raw_counts(X):
        raise ValueError(
            f"expression matrix ({used}) looks like raw integer counts; provide log-normalized "
            "expression (e.g. layers['log_cpm'], VST, or log2 intensities) before inferring driver activity"
        )
    return X, used


def _read_single_network(
    src: Any,
    *,
    var_names: pd.Index,
    driver_type: str | None,
    id_col: str,
    min_mi: float,
    max_edge_pvalue: float,
    min_abs_spearman: float,
) -> pd.DataFrame:
    """Parse one TF, SIG, or generic interactome into (driver, driver_gene, driver_type, target, weight, mi, spearman)."""
    from bioflow import library

    if isinstance(src, (str, Path)):
        s = str(src).strip()
        if not s:
            raise ValueError("network path cannot be empty")
        if s.startswith(("library:", "lib:")):
            loaded = library.load_genesets(s)
            rows = [(str(k), str(g), 1.0) for k, genes in loaded.items() for g in genes]
            df = pd.DataFrame(rows, columns=["source", "target", "weight"])
        else:
            p = Path(s)
            if not p.is_file():
                raise ValueError(f"interactome network file not found: {p}")
            provenance.note_input(p)
            sep = "," if p.name.lower().endswith((".csv", ".csv.gz")) else "\t"
            df = pd.read_csv(p, sep=sep)
    elif isinstance(src, dict):
        rows = []
        for drv, targets in src.items():
            if isinstance(targets, dict):
                for tgt, w in targets.items():
                    rows.append((str(drv), str(tgt), float(w)))
            else:
                for tgt in targets:
                    rows.append((str(drv), str(tgt), 1.0))
        df = pd.DataFrame(rows, columns=["source", "target", "weight"])
    elif isinstance(src, pd.DataFrame):
        df = src.copy()
    else:
        raise ValueError(
            "network must be a file path (SJARACNe consensus_network_ncol_.txt or CSV/TSV), "
            "DataFrame, dict {driver: {target: weight} | [targets]}, or 'library:<id>'"
        )

    if df.empty:
        return pd.DataFrame(columns=["driver", "driver_gene", "driver_type", "target", "weight", "mi", "spearman"])

    cols_lower = {c.lower(): c for c in df.columns}
    has_symbol_cols = "source.symbol" in cols_lower and "target.symbol" in cols_lower
    has_base_cols = "source" in cols_lower and "target" in cols_lower
    if not has_base_cols and not has_symbol_cols:
        if {"driver", "target"} <= set(cols_lower):
            df = df.rename(columns={cols_lower["driver"]: "source", cols_lower["target"]: "target"})
            cols_lower = {c.lower(): c for c in df.columns}
            has_base_cols = True
        else:
            raise ValueError(
                f"interactome table must have 'source' and 'target' columns (got: {list(df.columns)})"
            )

    if id_col == "symbol":
        if not has_symbol_cols:
            raise ValueError("id_col='symbol' requested but 'source.symbol'/'target.symbol' columns are missing")
        src_col, tgt_col = cols_lower["source.symbol"], cols_lower["target.symbol"]
    elif id_col == "source":
        src_col, tgt_col = cols_lower["source"], cols_lower["target"]
    elif id_col == "auto":
        if has_base_cols and has_symbol_cols:
            vset = set(var_names.astype(str))
            ov_base = int(df[cols_lower["target"]].astype(str).isin(vset).sum())
            ov_sym = int(df[cols_lower["target.symbol"]].astype(str).isin(vset).sum())
            if ov_sym > ov_base:
                src_col, tgt_col = cols_lower["source.symbol"], cols_lower["target.symbol"]
            else:
                src_col, tgt_col = cols_lower["source"], cols_lower["target"]
        elif has_base_cols:
            src_col, tgt_col = cols_lower["source"], cols_lower["target"]
        else:
            src_col, tgt_col = cols_lower["source.symbol"], cols_lower["target.symbol"]
    else:
        raise ValueError(f"id_col must be 'auto', 'source', or 'symbol' (got {id_col!r})")

    out = pd.DataFrame(
        {
            "driver_gene": df[src_col].astype(str).str.strip(),
            "target": df[tgt_col].astype(str).str.strip(),
        }
    )

    mi_col = cols_lower.get("mi")
    sp_col = cols_lower.get("spearman")
    w_col = cols_lower.get("weight")
    sign_col = cols_lower.get("sign")
    pval_col = cols_lower.get("p-value") or cols_lower.get("pvalue") or cols_lower.get("p.value")

    if mi_col is not None and sp_col is not None:
        out["mi"] = pd.to_numeric(df[mi_col], errors="coerce")
        out["spearman"] = pd.to_numeric(df[sp_col], errors="coerce")
        out["weight"] = out["mi"] * np.sign(out["spearman"])
    elif w_col is not None:
        w = pd.to_numeric(df[w_col], errors="coerce")
        if sign_col is not None:
            s_val = np.sign(pd.to_numeric(df[sign_col], errors="coerce"))
            w = np.abs(w) * s_val
        out["weight"] = w
        out["mi"] = np.abs(w)
        out["spearman"] = np.sign(w)
    else:
        out["weight"] = 1.0
        out["mi"] = 1.0
        out["spearman"] = 1.0

    if pval_col is not None:
        out["edge_pvalue"] = pd.to_numeric(df[pval_col], errors="coerce")
    else:
        out["edge_pvalue"] = np.nan

    out = out.dropna(subset=["driver_gene", "target", "weight"]).copy()
    out = out[(out["driver_gene"] != "") & (out["target"] != "") & np.isfinite(out["weight"])]

    if min_mi > 0.0:
        out = out[out["mi"] >= float(min_mi)]
    if min_abs_spearman > 0.0:
        out = out[out["spearman"].abs() >= float(min_abs_spearman)]
    if max_edge_pvalue < 1.0 and out["edge_pvalue"].notna().any():
        out = out[out["edge_pvalue"].isna() | (out["edge_pvalue"] <= float(max_edge_pvalue))]

    if driver_type is not None:
        tag = str(driver_type).upper()
        out["driver_type"] = tag
        out["driver"] = out["driver_gene"].map(
            lambda g: g if g.endswith(f"_{tag}") else f"{g}_{tag}"
        )
        out["driver_gene"] = out["driver_gene"].map(
            lambda g: g[: -(len(tag) + 1)] if g.endswith(f"_{tag}") else g
        )
    elif "driver_type" in cols_lower:
        out["driver_type"] = df.loc[out.index, cols_lower["driver_type"]].astype(str).str.strip()
        out["driver"] = out["driver_gene"]
    else:
        # Preserve _TF / _SIG suffixes if already present in a pre-merged NetBID2 network
        is_tf = out["driver_gene"].str.endswith("_TF")
        is_sig = out["driver_gene"].str.endswith("_SIG")
        out["driver"] = out["driver_gene"]
        out["driver_type"] = np.where(is_tf, "TF", np.where(is_sig, "SIG", "driver"))
        out["driver_gene"] = np.where(
            is_tf,
            out["driver_gene"].str.slice(0, -3),
            np.where(is_sig, out["driver_gene"].str.slice(0, -4), out["driver_gene"]),
        )

    # Deduplicate (driver, target) keeping strongest |weight|
    out = (
        out.assign(_abs_w=out["weight"].abs())
        .sort_values("_abs_w", ascending=False)
        .drop_duplicates(subset=["driver", "target"], keep="first")
        .drop(columns=["_abs_w", "edge_pvalue"])
        .reset_index(drop=True)
    )
    return out


def load_interactome(
    var_names: pd.Index,
    *,
    network=None,
    tf_network=None,
    sig_network=None,
    id_col: str = "auto",
    min_mi: float = 0.0,
    max_edge_pvalue: float = 1.0,
    min_abs_spearman: float = 0.0,
) -> pd.DataFrame:
    """Load and merge TF/SIG (or unified) interactomes into canonical edge table."""
    if network is None and tf_network is None and sig_network is None:
        raise ValueError(
            "interactome is required: pass `network`, or `tf_network` and/or `sig_network` "
            "(SJARACNe consensus_network_ncol_.txt, DataFrame, dict, or library:<id>)"
        )
    parts = []
    if tf_network is not None:
        parts.append(
            _read_single_network(
                tf_network,
                var_names=var_names,
                driver_type="TF",
                id_col=id_col,
                min_mi=min_mi,
                max_edge_pvalue=max_edge_pvalue,
                min_abs_spearman=min_abs_spearman,
            )
        )
    if sig_network is not None:
        parts.append(
            _read_single_network(
                sig_network,
                var_names=var_names,
                driver_type="SIG",
                id_col=id_col,
                min_mi=min_mi,
                max_edge_pvalue=max_edge_pvalue,
                min_abs_spearman=min_abs_spearman,
            )
        )
    if network is not None:
        parts.append(
            _read_single_network(
                network,
                var_names=var_names,
                driver_type=None,
                id_col=id_col,
                min_mi=min_mi,
                max_edge_pvalue=max_edge_pvalue,
                min_abs_spearman=min_abs_spearman,
            )
        )
    merged = pd.concat(parts, ignore_index=True) if parts else pd.DataFrame()
    if merged.empty:
        raise ValueError("interactome has no edges after filtering")
    merged = (
        merged.assign(_abs_w=merged["weight"].abs())
        .sort_values("_abs_w", ascending=False)
        .drop_duplicates(subset=["driver", "target"], keep="first")
        .drop(columns="_abs_w")
        .reset_index(drop=True)
    )
    return merged


def network_qc(net_all: pd.DataFrame, net_ov: pd.DataFrame) -> dict[str, Any]:
    """Compute NetBID2-style network QC metrics including target-size summary and scale-free R^2."""
    deg_all = net_all.groupby("driver")["target"].nunique()
    deg_ov = net_ov.groupby("driver")["target"].nunique() if len(net_ov) else pd.Series(dtype=int)

    scale_free_r2 = np.nan
    if len(deg_all) >= 3:
        vc = deg_all.value_counts().sort_index()
        vc = vc[vc.index > 0]
        if len(vc) >= 3:
            xk = np.log10(vc.index.to_numpy(dtype=float))
            yp = np.log10((vc.to_numpy(dtype=float)) / float(vc.sum()))
            r = stats.linregress(xk, yp).rvalue
            scale_free_r2 = float(r * r) if np.isfinite(r) else np.nan

    drv_meta = net_ov[["driver", "driver_type"]].drop_duplicates() if len(net_ov) else pd.DataFrame(columns=["driver", "driver_type"])
    return {
        "n_drivers_network": int(net_all["driver"].nunique()),
        "n_drivers_tested": int(len(drv_meta)),
        "n_tf": int((drv_meta["driver_type"] == "TF").sum()),
        "n_sig": int((drv_meta["driver_type"] == "SIG").sum()),
        "n_targets_network": int(net_all["target"].nunique()),
        "n_targets_measured": int(net_ov["target"].nunique()) if len(net_ov) else 0,
        "n_edges_network": int(len(net_all)),
        "n_edges_measured": int(len(net_ov)),
        "min_targets": int(deg_ov.min()) if len(deg_ov) else 0,
        "median_targets": float(deg_ov.median()) if len(deg_ov) else 0.0,
        "mean_targets": float(deg_ov.mean()) if len(deg_ov) else 0.0,
        "max_targets": int(deg_ov.max()) if len(deg_ov) else 0,
        "scale_free_r2": round(scale_free_r2, 4) if np.isfinite(scale_free_r2) else np.nan,
    }


def calculate_activity(
    X: np.ndarray,
    var_names: pd.Index,
    obs_names: pd.Index,
    net_df: pd.DataFrame,
    *,
    es_method: str = "weightedmean",
    std: bool = True,
    min_targets: int = 5,
    max_targets: int | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Exact pure-Python equivalent of NetBID2 `cal.Activity()`.

    Args:
        X: expression matrix (samples x genes), log-normalized (NaN allowed).
        var_names: gene identifiers matching columns of X.
        obs_names: sample identifiers matching rows of X.
        net_df: edge table with columns `driver`, `driver_gene`, `driver_type`, `target`, `weight`.
        es_method: 'weightedmean' (default), 'mean', 'absmean', or 'maxmean'.
        std: if True (default), z-standardize each sample across all measured genes (ddof=1).
        min_targets: minimum overlapping measured targets required per driver.
        max_targets: optional maximum overlapping targets per driver.

    Returns:
        (activity_df [samples x drivers], filtered_net_df)
    """
    if es_method not in _VALID_ES_METHODS:
        raise ValueError(f"es_method must be one of {_VALID_ES_METHODS} (got {es_method!r})")
    if int(min_targets) < 1:
        raise ValueError("min_targets must be >= 1")

    X = np.asarray(X, dtype=float)
    var_str = pd.Index(var_names.astype(str))
    if var_str.duplicated().any():
        raise ValueError("expression matrix contains duplicate gene identifiers")

    # Match NetBID2 cal.Activity: column-wise (per-sample) z-standardization BEFORE target subsetting
    if std:
        n_obs_valid = np.sum(np.isfinite(X), axis=1)
        if np.any(n_obs_valid < 2):
            raise ValueError("each sample must have at least two finite measured genes for z-standardization")
        means = np.nanmean(X, axis=1)
        sds = np.nanstd(X, axis=1, ddof=1)
        if not np.all(np.isfinite(sds) & (sds > 0.0)):
            raise ValueError("each sample must have positive finite expression variance for z-standardization")
        Z = (X - means[:, None]) / sds[:, None]
    else:
        Z = X.copy()

    # Align network target gene names against measured var_names (exact first, then case-insensitive fallback)
    exact_set = set(var_str)
    net = net_df.copy()
    if not net["target"].isin(exact_set).any():
        upper_map = {}
        for g in var_str:
            upper_map.setdefault(g.upper(), g)
        net["target"] = net["target"].map(lambda g: upper_map.get(str(g).upper(), g))

    net = net[net["target"].isin(exact_set)].copy()
    if net.empty:
        raise ValueError("no network target genes overlap measured genes in adata.var_names")

    counts_per_drv = net.groupby("driver")["target"].nunique()
    keep_drv = counts_per_drv[counts_per_drv >= int(min_targets)]
    if max_targets is not None:
        keep_drv = keep_drv[keep_drv <= int(max_targets)]
    if keep_drv.empty:
        raise ValueError(f"no drivers have >= {min_targets} overlapping measured targets")

    drivers = sorted(keep_drv.index.tolist())
    net = net[net["driver"].isin(drivers)].copy()

    ov_genes = sorted(net["target"].unique().tolist())
    gene_to_idx = {g: i for i, g in enumerate(ov_genes)}
    drv_to_idx = {d: i for i, d in enumerate(drivers)}

    rows_i = net["driver"].map(drv_to_idx).to_numpy(dtype=int)
    cols_j = net["target"].map(gene_to_idx).to_numpy(dtype=int)
    n_drv, n_ov = len(drivers), len(ov_genes)

    B = sparse.csr_matrix((np.ones(len(net), dtype=float), (rows_i, cols_j)), shape=(n_drv, n_ov))
    if es_method == "weightedmean":
        w_vals = net["weight"].to_numpy(dtype=float)
        W = sparse.csr_matrix((w_vals, (rows_i, cols_j)), shape=(n_drv, n_ov))
    else:
        W = B

    col_pos = var_str.get_indexer(ov_genes)
    Z_ov = Z[:, col_pos]  # samples x n_ov
    has_nan = bool(np.isnan(Z_ov).any())

    if has_nan:
        valid = (~np.isnan(Z_ov)).astype(float)
        Z_fill = np.where(np.isnan(Z_ov), 0.0, Z_ov)
        denom = valid @ B.T  # samples x n_drv
    else:
        Z_fill = Z_ov
        denom = np.broadcast_to(np.asarray(B.sum(axis=1)).ravel()[None, :], (Z_ov.shape[0], n_drv))

    with np.errstate(invalid="ignore", divide="ignore"):
        if es_method in ("weightedmean", "mean"):
            num = Z_fill @ W.T
            act = np.where(denom > 0.0, num / denom, np.nan)
        elif es_method == "absmean":
            num = np.abs(Z_fill) @ W.T
            act = np.where(denom > 0.0, num / denom, np.nan)
        else:  # maxmean (NetBID2 lines 1769-1780)
            Z_pos = np.where(Z_fill > 0.0, Z_fill, 0.0)
            Z_neg = np.where(Z_fill < 0.0, Z_fill, 0.0)
            m_pos = np.where(denom > 0.0, (Z_pos @ W.T) / denom, np.nan)
            m_neg = np.where(denom > 0.0, (Z_neg @ W.T) / denom, np.nan)
            diff_abs = np.abs(m_pos) - np.abs(m_neg)
            act = np.where(diff_abs > 0.0, m_pos, np.where(diff_abs < 0.0, m_neg, 0.0))
            act = np.where(denom > 0.0, act, np.nan)

    act_df = pd.DataFrame(act, index=obs_names.astype(str), columns=drivers)
    return act_df, net


def combine_da(
    tables: dict[str, pd.DataFrame],
    *,
    method: str = "stouffer",
    id_col: str = "driver",
) -> pd.DataFrame:
    """Combine multiple NetBID2 DA (or DE) tables across omics layers / contrasts (NetBID2 `combineDE`)."""
    m = str(method).strip().lower()
    if m not in ("stouffer", "fisher"):
        raise ValueError("combine_method must be 'stouffer' or 'fisher'")
    if len(tables) < 2:
        raise ValueError("combine_da requires at least two tables")

    layer_names = list(tables.keys())
    indexed = {}
    for name, df in tables.items():
        if not isinstance(df, pd.DataFrame) or df.empty:
            raise ValueError(f"DA table for layer {name!r} is empty")
        key_c = id_col if id_col in df.columns else ("gene" if "gene" in df.columns else "ID")
        if key_c not in df.columns or "pvalue" not in df.columns:
            raise ValueError(f"DA table for layer {name!r} needs {id_col!r} (or 'gene') and 'pvalue'")
        effect_c = "da_diff" if "da_diff" in df.columns else ("log2FoldChange" if "log2FoldChange" in df.columns else "z_score")
        if effect_c not in df.columns:
            raise ValueError(f"DA table for layer {name!r} needs 'da_diff', 'log2FoldChange', or 'z_score'")
        sub = df.dropna(subset=[key_c, "pvalue", effect_c]).drop_duplicates(subset=[key_c]).set_index(key_c)
        z_vals = (
            pd.to_numeric(sub["z_score"], errors="coerce").to_numpy(float)
            if "z_score" in sub.columns
            else _signed_z(sub[effect_c].to_numpy(float), sub["pvalue"].to_numpy(float))
        )
        indexed[name] = pd.DataFrame(
            {
                "effect": pd.to_numeric(sub[effect_c], errors="coerce").to_numpy(float),
                "pvalue": pd.to_numeric(sub["pvalue"], errors="coerce").to_numpy(float),
                "z": z_vals,
            },
            index=sub.index.astype(str),
        )

    common = sorted(set.intersection(*(set(d.index) for d in indexed.values())))
    if not common:
        raise ValueError("no overlapping drivers across tables to combine")

    Z_mat = np.column_stack([indexed[n].loc[common, "z"].to_numpy(float) for n in layer_names])
    P_mat = np.column_stack([indexed[n].loc[common, "pvalue"].to_numpy(float) for n in layer_names])
    E_mat = np.column_stack([indexed[n].loc[common, "effect"].to_numpy(float) for n in layer_names])
    k = len(layer_names)

    if m == "stouffer":
        z_comb = np.sum(Z_mat, axis=1) / np.sqrt(k)
        p_comb = 2.0 * stats.norm.sf(np.abs(z_comb))
    else:
        p_clip = np.clip(P_mat, _MIN_HALF_P, 1.0)
        chi2_stat = -2.0 * np.sum(np.log(p_clip), axis=1)
        p_comb = stats.chi2.sf(chi2_stat, df=2 * k)
        mean_eff = np.mean(E_mat, axis=1)
        z_comb = _signed_z(mean_eff, p_comb)

    mean_eff = np.mean(E_mat, axis=1)
    same_dir = np.sum(np.sign(E_mat) == np.sign(z_comb)[:, None], axis=1) / float(k)

    out = pd.DataFrame(
        {
            "driver": common,
            "term": common,
            "n_layers": k,
            "mean_da_diff": mean_eff,
            "z_score": z_comb,
            "score": z_comb,
            "pvalue": p_comb,
            "padj": enrich.bh(p_comb),
            "direction_concordance": same_dir,
        }
    )
    for idx_i, name in enumerate(layer_names):
        out[f"z_{name}"] = Z_mat[:, idx_i]
        out[f"pvalue_{name}"] = P_mat[:, idx_i]
    out = (
        out.assign(_abs=-out["z_score"].abs())
        .sort_values(["padj", "pvalue", "_abs"])
        .drop(columns="_abs")
        .reset_index(drop=True)
    )
    return out


def _extract_driver_de(
    adata,
    *,
    de_key: str,
    X_sub: np.ndarray,
    design: np.ndarray,
    driver_genes: set[str],
    compute_de_if_missing: bool,
) -> pd.DataFrame | None:
    """Retrieve or compute driver-level expression DE for hidden driver classification."""
    raw_de = adata.uns.get(de_key)
    if raw_de is None and de_key != "de":
        raw_de = adata.uns.get("de")
    if isinstance(raw_de, pd.DataFrame) and not raw_de.empty and {"gene", "log2FoldChange", "pvalue"} <= set(raw_de.columns):
        sub = raw_de[["gene", "log2FoldChange", "pvalue"] + (["padj"] if "padj" in raw_de.columns else [])].copy()
        sub["gene"] = sub["gene"].astype(str)
        if "padj" not in sub.columns:
            sub["padj"] = enrich.bh(sub["pvalue"])
        sub = sub.drop_duplicates(subset=["gene"], keep="first").set_index("gene")
        sub["de_z_score"] = _signed_z(sub["log2FoldChange"].to_numpy(float), sub["pvalue"].to_numpy(float))
        return sub.rename(columns={"log2FoldChange": "de_log2FoldChange", "pvalue": "de_pvalue", "padj": "de_padj"})

    if not compute_de_if_missing:
        return None

    # Compute limma empirical Bayes DE on all measured genes using the same replicate design
    # (borrows variance across the full transcriptome, identical to NetBID2 getDE.limma.2G)
    res = omics.moderated_t(X_sub, design, coef=design.shape[1] - 1)
    res.index = adata.var_names.astype(str)
    res["de_z_score"] = _signed_z(res["log2FoldChange"].to_numpy(float), res["pvalue"].to_numpy(float))
    sub = res.loc[res.index.isin(driver_genes), ["log2FoldChange", "pvalue", "padj", "de_z_score"]].copy()
    return sub.rename(columns={"log2FoldChange": "de_log2FoldChange", "pvalue": "de_pvalue", "padj": "de_padj"})


def _classify_drivers(
    df: pd.DataFrame,
    *,
    da_padj_cutoff: float,
    de_flat_padj_cutoff: float,
    de_flat_lfc_cutoff: float,
) -> pd.Series:
    """Classify drivers into hidden_driver, canonical_driver, discordant_driver, or not_significant."""
    labels = []
    for row in df.itertuples(index=False):
        if not np.isfinite(row.padj) or row.padj >= da_padj_cutoff:
            labels.append("not_significant")
            continue
        de_p = row.de_padj
        de_lfc = row.de_log2FoldChange
        de_is_flat = (
            (not np.isfinite(de_p))
            or (not np.isfinite(de_lfc))
            or (de_p >= de_flat_padj_cutoff)
            or (abs(de_lfc) < de_flat_lfc_cutoff)
        )
        if de_is_flat:
            labels.append("hidden_driver")
        elif np.sign(row.da_diff) == np.sign(de_lfc):
            labels.append("canonical_driver")
        else:
            labels.append("discordant_driver")
    return pd.Series(labels, index=df.index, dtype="object")


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    cond_key, sample_key = p["condition_key"], p["sample_key"]
    treated, reference = methods.require_contrast(adata, cond_key, p["treated"], p["reference"])

    X, used_layer = _resolve_expression(adata, p["layer"])
    net_all = load_interactome(
        adata.var_names,
        network=p["network"],
        tf_network=p["tf_network"],
        sig_network=p["sig_network"],
        id_col=p["id_col"],
        min_mi=float(p["min_mi"]),
        max_edge_pvalue=float(p["max_edge_pvalue"]),
        min_abs_spearman=float(p["min_abs_spearman"]),
    )

    act_df, net_ov = calculate_activity(
        X,
        adata.var_names,
        adata.obs_names,
        net_all,
        es_method=p["es_method"],
        std=bool(p["std"]),
        min_targets=int(p["min_targets"]),
        max_targets=p["max_targets"],
    )
    qc = network_qc(net_all, net_ov)
    qc["expression_layer"] = used_layer
    qc["es_method"] = p["es_method"]
    qc["std"] = bool(p["std"])

    # Build replicate-level contrast design (rejects confounded covariates and pseudo-replicates)
    meta, design, formula, dropped = omics.sample_design(
        adata.obs, sample_key, cond_key, treated, reference, p["covariates"]
    )
    n_t = int((meta[cond_key] == treated).sum())
    n_r = int((meta[cond_key] == reference).sum())
    if n_t < 2 or n_r < 2:
        raise ValueError(f"NetBID2 DA requires >= 2 biological replicates per group (got {treated}={n_t}, {reference}={n_r})")

    # Align rows of act_df and X to meta sample order
    obs_sample = adata.obs[sample_key].astype(str)
    sample_to_pos = {s: i for i, s in enumerate(obs_sample)}
    row_idx = np.asarray([sample_to_pos[s] for s in meta.index], dtype=int)

    Y_act = act_df.to_numpy(dtype=float)[row_idx]
    da_fit = omics.moderated_t(Y_act, design, coef=design.shape[1] - 1)

    t_mask = (meta[cond_key] == treated).to_numpy()
    r_mask = (meta[cond_key] == reference).to_numpy()
    ave_t = np.nanmean(Y_act[t_mask], axis=0)
    ave_r = np.nanmean(Y_act[r_mask], axis=0)

    drv_info = (
        net_ov.groupby("driver")
        .agg(
            driver_gene=("driver_gene", "first"),
            driver_type=("driver_type", "first"),
            n_targets=("target", "nunique"),
        )
        .reindex(act_df.columns)
    )

    z_da = _signed_z(da_fit["log2FoldChange"].to_numpy(float), da_fit["pvalue"].to_numpy(float))
    res = pd.DataFrame(
        {
            "driver": act_df.columns.astype(str),
            "term": act_df.columns.astype(str),
            "driver_gene": drv_info["driver_gene"].astype(str).values,
            "driver_type": drv_info["driver_type"].astype(str).values,
            "n_targets": drv_info["n_targets"].astype(int).values,
            "da_diff": da_fit["log2FoldChange"].to_numpy(float),
            "AveAct": da_fit["AveExpr"].to_numpy(float),
            "ave_treated": ave_t,
            "ave_reference": ave_r,
            "da_stat": da_fit["stat"].to_numpy(float),
            "z_score": z_da,
            "score": z_da,
            "pvalue": da_fit["pvalue"].to_numpy(float),
            "padj": da_fit["padj"].to_numpy(float),
            "df": da_fit["df"].to_numpy(float),
            "n_samples_treated": n_t,
            "n_samples_reference": n_r,
            "design": formula,
        }
    )

    # Merge driver expression DE to expose hidden drivers (significant DA without DE)
    driver_gene_set = set(res["driver_gene"])
    de_df = _extract_driver_de(
        adata,
        de_key=p["de_key"],
        X_sub=X[row_idx],
        design=design,
        driver_genes=driver_gene_set,
        compute_de_if_missing=bool(p["compute_de_if_missing"]),
    )
    if de_df is not None and not de_df.empty:
        # Exact match first, fallback to upper-case match for cross-case tables
        upper_de = de_df.copy()
        upper_de.index = upper_de.index.str.upper()
        upper_de = upper_de[~upper_de.index.duplicated(keep="first")]
        for col in ("de_log2FoldChange", "de_pvalue", "de_padj", "de_z_score"):
            exact_vals = res["driver_gene"].map(de_df[col])
            upper_vals = res["driver_gene"].str.upper().map(upper_de[col])
            res[col] = exact_vals.where(exact_vals.notna(), upper_vals)
    else:
        for col in ("de_log2FoldChange", "de_pvalue", "de_padj", "de_z_score"):
            res[col] = np.nan

    res["driver_class"] = _classify_drivers(
        res,
        da_padj_cutoff=float(p["da_padj_cutoff"]),
        de_flat_padj_cutoff=float(p["de_flat_padj_cutoff"]),
        de_flat_lfc_cutoff=float(p["de_flat_lfc_cutoff"]),
    )

    res = (
        res.assign(_abs=-res["z_score"].abs())
        .sort_values(["padj", "pvalue", "_abs"])
        .drop(columns="_abs")
        .reset_index(drop=True)
    )

    adata.uns["netbid2_da"] = res
    adata.uns["netbid2_activity"] = act_df
    adata.uns["netbid2_network_qc"] = qc
    adata.uns["netbid2_design"] = {"formula": formula, "dropped_covariates": dropped, "treated": treated, "reference": reference}

    combined = None
    if p.get("extra_da"):
        if not isinstance(p["extra_da"], dict):
            raise ValueError("extra_da must be a dict {layer_name: DataFrame}")
        combined = combine_da({"primary": res, **p["extra_da"]}, method=p["combine_method"])
        adata.uns["netbid2_combined_da"] = combined

    if project is not None:
        res.to_csv(table_path(project, "netbid2_da"), index=False)
        act_df.to_csv(table_path(project, "netbid2_activity"))
        pd.DataFrame([qc]).to_csv(table_path(project, "netbid2_network_qc"), index=False)
        top_n = int(p["top"])
        top_df = res.head(top_n)[["term", "score", "padj", "da_diff", "de_log2FoldChange", "driver_type", "driver_class"]]
        save_plot_data(top_df, project, "netbid2_da")
        hidden_df = res[res["driver_class"] == "hidden_driver"].head(top_n)[
            ["term", "score", "padj", "da_diff", "de_log2FoldChange", "de_padj", "driver_type"]
        ]
        save_plot_data(hidden_df, project, "netbid2_hidden_drivers")
        if combined is not None:
            combined.to_csv(table_path(project, "netbid2_combined_da"), index=False)
            save_plot_data(combined.head(top_n)[["term", "score", "padj", "direction_concordance"]], project, "netbid2_combined_da")

    return adata
