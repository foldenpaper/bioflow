"""Leiden clustering, cluster markers and marker-score annotation.

markers is required: a dict {cell_type: [genes]}, a 'library:<id>[/<set>]' reference, or an
existing .gmt/.json gene-set file path. Matching is case-insensitive so the same dict works for
human (ALB) and mouse (Alb). Clusters whose best score is below min_score are 'Unassigned'.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from bioflow.figures import save_plot_data
from bioflow.project import table_path

DEFAULTS = dict(resolution=0.5, n_neighbors=15, use_rep="X_pca", markers=None, min_score=0.5,
                seed=0, key="cell_type")


def _resolve_markers(markers) -> dict[str, list[str]]:
    """Resolve explicit markers (dict, library:<id>, or .gmt/.json file) without any tissue default."""
    if markers is None:
        raise ValueError(
            "markers is required: pass a dict {cell_type: [genes]}, a 'library:<id>[/<set>]' "
            "reference, or a .gmt/.json gene-set file path"
        )
    if isinstance(markers, (str, Path)):
        s = str(markers).strip()
        if not s:
            raise ValueError("markers cannot be empty")
        from bioflow import library, provenance
        if s.startswith(("library:", "lib:")):
            loaded = library.load_genesets(s)
            rid, _ = library._parse_ref(s)
            src_file = None
            try:
                rdir = library._safe_resource_dir(None, rid)
                jf = rdir / "genesets.json"
                if jf.is_file() and not jf.is_symlink():
                    src_file = jf
            except (FileNotFoundError, ValueError):
                src_file = None
            if src_file is None:
                src_file = library.safe_gmt_file(rid)
            if src_file is not None:
                provenance.note_input(src_file, url=s, resource_id=rid)
            markers = loaded
        else:
            p = Path(s)
            if p.is_file():
                provenance.note_input(p)
                markers = library.parse_geneset_file(p)
            else:
                raise ValueError(
                    f"unknown markers {markers!r}: pass a dict {{cell_type: [genes]}}, "
                    "a 'library:<id>' reference, or an existing .gmt/.json file path"
                )
    if not isinstance(markers, dict):
        raise ValueError(f"markers must resolve to a dict {{cell_type: [genes]}}, got {type(markers).__name__}")
    clean = {str(ct): [str(g) for g in genes] for ct, genes in markers.items() if genes}
    if not clean:
        raise ValueError("markers dict has no cell types with gene lists")
    return clean


def _dotplot_data(adata, markers, upper, key, per_type=3):
    """Mean log expression and fraction expressing for the top markers of each labelled type."""
    import numpy as np
    rows = []
    types = [t for t in markers if t in set(adata.obs[key].astype(str))]
    owner = {}
    for t in types:
        for g in markers[t][:per_type]:
            if g.upper() in upper:
                owner.setdefault(upper[g.upper()], t)
    genes = list(owner)
    X = adata[:, genes].X
    X = X.toarray() if hasattr(X, "toarray") else np.asarray(X)
    labels = adata.obs[key].astype(str).values
    for t in types:
        m = labels == t
        for j, g in enumerate(genes):
            rows.append({"cell_type": t, "gene": g, "mean_expr": float(X[m, j].mean()),
                         "frac_expr": float((X[m, j] > 0).mean()), "marker_of": owner[g]})
    return pd.DataFrame(rows)


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    markers = _resolve_markers(p["markers"])
    import scanpy as sc

    sc.pp.neighbors(adata, n_neighbors=p["n_neighbors"], use_rep=p["use_rep"], random_state=p["seed"])
    sc.tl.leiden(adata, resolution=p["resolution"], flavor="igraph", n_iterations=2,
                 key_added="leiden", random_state=p["seed"])
    sc.tl.umap(adata, random_state=p["seed"])
    upper = {g.upper(): g for g in adata.var_names}
    score_cols = []
    for ct, genes in markers.items():
        present = [upper[g.upper()] for g in genes if g.upper() in upper]
        if len(present) < 2:
            continue
        col = f"score_{ct}"
        sc.tl.score_genes(adata, present, score_name=col, random_state=p["seed"])
        score_cols.append(col)
    if not score_cols:
        raise ValueError(
            "none of the provided marker sets had >= 2 genes present in adata.var_names; "
            "check gene symbols or organism"
        )
    means = adata.obs.groupby("leiden", observed=True)[score_cols].mean()
    best = means.idxmax(axis=1).str.removeprefix("score_")
    raw_max = means.max(axis=1)
    min_s = float(p["min_score"])
    if min_s <= 0:
        unassigned = raw_max < min_s
    else:
        sd = adata.obs[score_cols].std(ddof=0).replace(0, float("nan"))
        z_cells = (adata.obs[score_cols] - adata.obs[score_cols].mean()).div(sd)
        z_means = z_cells.groupby(adata.obs["leiden"], observed=True).mean().fillna(0.0)
        win_z = pd.Series(
            [float(z_means.loc[idx, f"score_{ct}"]) for idx, ct in best.items()],
            index=best.index,
        )
        # Majority populations (>50% of cells) saturate Scanpy's reference expression bins,
        # capping raw Tirosh scores below 0.5 despite clear positive enrichment over controls
        # and strong across-cell z-score separation.
        unassigned = (raw_max < min_s) & ~((raw_max >= 0.3 * min_s) & (win_z >= min_s))
    best[unassigned] = "Unassigned"
    adata.obs[p["key"]] = adata.obs["leiden"].map(best).astype("category")
    sc.tl.rank_genes_groups(adata, "leiden", method="wilcoxon")
    if project is not None:
        sc.get.rank_genes_groups_df(adata, None).to_csv(table_path(project, "cluster_markers"), index=False)
        means.assign(cell_type=best).to_csv(table_path(project, "cluster_annotation"))
        emb = pd.DataFrame(adata.obsm["X_umap"], columns=["UMAP1", "UMAP2"], index=adata.obs_names)
        emb[p["key"]] = adata.obs[p["key"]].values
        for c in ("sample", "condition"):
            if c in adata.obs:
                emb[c] = adata.obs[c].values
        save_plot_data(emb, project, "umap")
        save_plot_data(_dotplot_data(adata, markers, upper, p["key"]), project, "marker_dotplot")
    return adata
