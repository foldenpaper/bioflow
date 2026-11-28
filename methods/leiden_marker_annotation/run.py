"""Leiden clustering, cluster markers and marker-score annotation.

markers: {cell_type: [genes]} or a named set ("liver", "liver_immune"). Matching is case-insensitive so the same dict works for
human (ALB) and mouse (Alb). Clusters whose best score is below min_score are 'Unassigned'.
"""
from __future__ import annotations

import pandas as pd
import scanpy as sc

from bioflow.figures import save_plot_data
from bioflow.project import table_path

LIVER_MARKERS = {
    "Hepatocyte": ["ALB", "APOA1", "TTR", "SERPINA1A", "CYP2E1"],
    "Kupffer": ["CLEC4F", "VSIG4", "MARCO", "CD5L"],
    "LSEC": ["CLEC4G", "STAB2", "FCGR2B", "KDR"],
    "Stellate": ["DCN", "LRAT", "PDGFRB", "RELN"],
    "Cholangiocyte": ["KRT19", "EPCAM", "SOX9"],
    "Neutrophil": ["S100A8", "S100A9", "CSF3R", "RETNLG"],
}
# CD45+ immune cells of mouse/human liver (canonical markers; tune per dataset)
LIVER_IMMUNE_MARKERS = {
    "Kupffer": ["CLEC4F", "VSIG4", "CD5L", "TIMD4", "MARCO"],
    "Mono/Macrophage": ["LY6C2", "CCR2", "CHIL3", "PLAC8", "F13A1"],
    "Neutrophil": ["S100A8", "S100A9", "RETNLG", "CSF3R", "LY6G"],
    "cDC": ["XCR1", "CLEC9A", "CD209A", "FLT3", "H2-AB1"],
    "pDC": ["SIGLECH", "CCR9", "BST2", "CLEC12A"],
    "B": ["CD79A", "CD79B", "MS4A1", "CD19", "EBF1"],
    "Plasma": ["JCHAIN", "MZB1", "XBP1", "IGKC"],
    "CD4 T": ["CD3E", "CD4", "IL7R", "CD40LG"],
    "CD8 T": ["CD3E", "CD8A", "CD8B1", "CD8B"],
    "NK/ILC1": ["NKG7", "KLRB1C", "NCR1", "GZMA", "PRF1"],
    "Basophil/Mast": ["CPA3", "FCER1A", "MCPT8", "CD200R3"],
    # non-immune cells that leak into CD45+ sorts; labelled so they can be excluded
    "LSEC": ["KDR", "PTPRB", "DNASE1L3", "CLEC4G", "STAB2", "EHD3"],
    "Stellate/Fibroblast": ["DCN", "COL1A2", "COL3A1", "RELN", "LRAT"],
    "Hepatocyte": ["ALB", "APOA2", "SERPINA1C", "FABP1", "TTR"],
}
NON_IMMUNE = ("LSEC", "Stellate/Fibroblast", "Hepatocyte")
MARKER_SETS = {"liver": LIVER_MARKERS, "liver_immune": LIVER_IMMUNE_MARKERS}
DEFAULTS = dict(resolution=0.5, n_neighbors=15, use_rep="X_pca", markers=None, min_score=0.5,
                seed=0, key="cell_type")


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
    markers = p["markers"] or LIVER_MARKERS
    if isinstance(markers, str):
        markers = MARKER_SETS[markers]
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
    means = adata.obs.groupby("leiden", observed=True)[score_cols].mean()
    best = means.idxmax(axis=1).str.removeprefix("score_")
    best[means.max(axis=1) < p["min_score"]] = "Unassigned"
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
