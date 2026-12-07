"""Multiple Factor Analysis with the R package FactoMineR (MFA, coeffRV) via official.R.

Python checks the matched samples and standardizes nothing itself: blocks go to FactoMineR::MFA as
standardized groups (type "s"); sample scores, per-block component coordinates (Lg) and the RV test
(coeffRV) come back from R."""
from __future__ import annotations

import numpy as np
import pandas as pd
from scipy import sparse
from bioflow import enrich, methods, rcall
from bioflow.figures import save_plot_data
from bioflow.project import table_path


def run(adata, project=None, blocks=None, seed: int = 0, permutations: int = 199, condition_key: str = "condition", **params):
    # seed and permutations are kept for old calls; coeffRV tests RV analytically (no permutations)
    if not blocks:
        raise ValueError("matched assays required")
    layers = {"primary": adata, **blocks}
    shared = adata.obs_names
    for a in layers.values():
        if a.obs_names.has_duplicates:
            raise ValueError("duplicate biological sample IDs")
        shared = shared.intersection(a.obs_names, sort=False)
    if len(shared) < 3:
        raise ValueError("need at least three matched biological samples")

    matrices, names = [], []
    for name, a in layers.items():
        sub = a[shared]
        raw = sub.layers["log_cpm"] if "log_cpm" in sub.layers else sub.X
        arr = np.asarray(raw.toarray() if sparse.issparse(raw) else raw, dtype=float)
        if not np.isfinite(arr).all():
            raise ValueError("assay contains non-finite or missing values")
        keep = arr.std(axis=0) > 0
        if not keep.any():
            raise ValueError("assay is constant or incomplete")
        matrices.append(arr[:, keep])
        names.append(str(name))

    n_comp = min(3, len(shared) - 1, sum(x.shape[1] for x in matrices))
    X = pd.DataFrame(np.hstack(matrices), index=[str(x) for x in shared],
                     columns=[f"v{i}" for i in range(sum(m.shape[1] for m in matrices))])
    res = rcall.call(methods.get("multiomics_joint_pca"),
                     {"X": X, "sizes": [int(m.shape[1]) for m in matrices], "names": names},
                     {"ncp": int(n_comp)})
    coord = res["tables"]["coord"].reindex(X.index)
    pc_cols = list(coord.columns)
    scores = coord.rename_axis("sample").reset_index()
    if condition_key in adata.obs.columns:
        scores.insert(1, "condition", adata.obs.loc[shared, condition_key].astype(str).values)
    rv_df = res["tables"].get("rv", pd.DataFrame()).reset_index(drop=True)
    if len(rv_df):
        rv_df["padj"] = enrich.bh(rv_df["pvalue"].to_numpy(dtype=float))
    variance = res["tables"]["group"].reindex(pc_cols).rename_axis("component").reset_index()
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
