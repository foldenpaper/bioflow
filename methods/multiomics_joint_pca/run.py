"""Multiple Factor Analysis (Abdi et al., 2013): singular-value block scaling + RV permutation test."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

from bioflow import enrich
from bioflow.figures import save_plot_data
from bioflow.project import table_path


def run(adata, project=None, blocks=None, seed: int = 0, permutations: int = 199, condition_key: str = "condition", **params):
    if not blocks or permutations < 1:
        raise ValueError("matched assays and at least one permutation required")
    layers = {"primary": adata, **blocks}
    shared = adata.obs_names
    for a in layers.values():
        if a.obs_names.has_duplicates:
            raise ValueError("duplicate biological sample IDs")
        shared = shared.intersection(a.obs_names, sort=False)
    if len(shared) < 3:
        raise ValueError("need at least three matched biological samples")

    matrices = []
    for a in layers.values():
        sub = a[shared]
        raw = sub.layers["log_cpm"] if "log_cpm" in sub.layers else sub.X
        arr = np.asarray(raw.toarray() if sparse.issparse(raw) else raw, dtype=float)
        if not np.isfinite(arr).all():
            raise ValueError("assay contains non-finite or missing values")
        X = StandardScaler().fit_transform(arr)
        svals = np.linalg.svd(X, full_matrices=False, compute_uv=False)
        sigma1 = float(svals[0]) if len(svals) else 0.0
        if not np.isfinite(sigma1) or sigma1 <= 0:
            raise ValueError("assay is constant or incomplete")
        matrices.append(X / sigma1)

    n_comp = min(3, len(shared) - 1, sum(x.shape[1] for x in matrices))
    model = PCA(n_components=n_comp)
    pcs = model.fit_transform(np.hstack(matrices))
    pc_cols = [f"PC{i + 1}" for i in range(pcs.shape[1])]
    scores = pd.DataFrame(pcs, index=shared, columns=pc_cols).rename_axis("sample").reset_index()
    if condition_key in adata.obs.columns:
        scores.insert(1, "condition", adata.obs.loc[shared, condition_key].astype(str).values)

    rng = np.random.default_rng(seed)
    rows = []
    layer_names = list(layers)
    for i, (name, X) in enumerate(zip(layer_names, matrices, strict=True)):
        G = X @ X.T
        g_norm = float(np.linalg.norm(G))
        for j in range(i):
            H = matrices[j] @ matrices[j].T
            scale = g_norm * float(np.linalg.norm(H))
            rv = float(np.sum(G * H) / scale)
            null = [
                float(np.sum(G * H[np.ix_(perm, perm)]) / scale)
                for perm in (rng.permutation(len(shared)) for _ in range(permutations))
            ]
            rows.append(
                dict(
                    layer=name,
                    other=layer_names[j],
                    rv=rv,
                    pvalue=(1 + sum(v >= rv for v in null)) / (1 + permutations),
                )
            )
    rv_df = pd.DataFrame(rows)
    if len(rv_df):
        rv_df["padj"] = enrich.bh(rv_df["pvalue"])

    variance = (
        pd.DataFrame(
            {
                name: [float(np.linalg.norm(X.T @ pc) ** 2 / (pc @ pc)) for pc in pcs.T]
                for name, X in zip(layer_names, matrices, strict=True)
            },
            index=pc_cols,
        )
        .rename_axis("component")
        .reset_index()
    )
    for key, table in (
        ("joint_pca", scores),
        ("joint_rv", rv_df),
        ("joint_variance", variance),
    ):
        adata.uns[key] = table
        if project is not None:
            table.to_csv(table_path(project, key), index=False)
    if project is not None:
        save_plot_data(scores, project, "joint_pca")
    return adata
