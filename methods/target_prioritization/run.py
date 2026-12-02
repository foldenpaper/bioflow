"""Rank hypothesis-generating candidates using replicate-backed DE evidence and positive weights."""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow.figures import save_plot_data
from bioflow.project import table_path


def run(adata, project=None, evidence=None, weights=None, de_key: str = "de", top: int = 20, **params):
    de = adata.uns.get(de_key)
    if de is None and de_key == "de" and isinstance(adata.uns.get("bulk_de"), pd.DataFrame):
        de = adata.uns["bulk_de"]
    counts = ["n_samples_treated", "n_samples_reference"]
    if de is None or de.empty or not set(counts + ["gene", "log2FoldChange"]) <= set(de.columns):
        raise ValueError("replicate-validated nonempty DE input required")
    if not de[counts].apply(pd.to_numeric, errors="coerce").ge(2).all().all():
        raise ValueError("each differential test requires at least two biological replicates per group")

    indexed = de.copy()
    indexed["gene"] = indexed["gene"].astype(str)
    indexed = indexed.set_index("gene", verify_integrity=True)
    lfc_abs = pd.to_numeric(indexed["log2FoldChange"], errors="coerce").abs()
    if "padj" in indexed.columns and indexed["padj"].notna().any():
        padj_clip = np.clip(pd.to_numeric(indexed["padj"], errors="coerce").fillna(1.0), 1e-50, 1.0)
        de_evidence = lfc_abs * (-np.log10(padj_clip))
    elif "pvalue" in indexed.columns and indexed["pvalue"].notna().any():
        p_clip = np.clip(pd.to_numeric(indexed["pvalue"], errors="coerce").fillna(1.0), 1e-50, 1.0)
        de_evidence = lfc_abs * (-np.log10(p_clip))
    else:
        de_evidence = lfc_abs

    scores = pd.DataFrame({"de": de_evidence}, index=indexed.index)
    for name, values in (evidence or {}).items():
        if name in scores:
            raise ValueError("duplicate evidence column")
        s = pd.Series(values, dtype=float)
        s.index = s.index.astype(str)
        if len(s) and not set(s.index).intersection(scores.index):
            raise ValueError(f"evidence {name!r} has no genes overlapping the DE table")
        # Baseline 0.0 for unmeasured genes ensures positive support > unmeasured (0) > negative penalty
        aligned = s.reindex(scores.index).fillna(0.0)
        if not np.isfinite(aligned.to_numpy(dtype=float)).all():
            raise ValueError(f"non-finite values in evidence {name!r}")
        scores[name] = aligned

    w = pd.Series(weights if weights is not None else {k: 1.0 for k in scores.columns}, dtype=float)
    if set(w.index) != set(scores.columns) or not np.isfinite(w).all() or (w <= 0).any():
        raise ValueError("specify positive finite weights for every evidence column")

    for col in list(w.index):
        scores[col + "_rank"] = scores[col].rank(pct=True, method="average").fillna(0.0)
    scores["score"] = sum(w[c] * scores[c + "_rank"] for c in w.index) / float(w.sum())
    out = scores.sort_values("score", ascending=False).reset_index()
    adata.uns["target_scores"] = out
    adata.uns["target_weights"] = w.to_dict()
    if project is not None:
        out.to_csv(table_path(project, "target_scores"), index=False)
        save_plot_data(out.head(int(top))[["gene", "score"]], project, "target_scores")
    return adata
