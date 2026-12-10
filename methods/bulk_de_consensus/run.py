"""Three-method DE consensus: DESeq2, edgeR QLF and limma-voom on the same counts, design and contrast.

Each method runs through its own card (bulk_deseq2, bulk_edger_qlf, bulk_limma_voom), so every number comes from
the official R package of that method; this card only lines the three tables up by gene and calls a gene a
consensus DEG when at least `min_methods` of the methods that ran call it significant (padj < alpha and
|log2FC| >= lfc_cut) in the same direction. The set logic is plain bookkeeping: there is no package for it.
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow import methods
from bioflow.methods import require_contrast

DEFAULTS = dict(
    sample_key="sample",
    condition_key="condition",
    treated=None,
    reference=None,
    covariates=(),
    exclude_samples=(),
    alpha=0.05,
    lfc_cut=0.0,
    min_methods=None,      # None = every method that ran (strict intersection)
    parts=None,
    method_params=None,    # {part id: {extra card params}}, e.g. {limma_voom: {quality_weights: true}}
    top_genes=8,
)
CARDS = {"deseq2": "bulk_deseq2", "edger": "bulk_edger_qlf", "limma_voom": "bulk_limma_voom"}


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    p["treated"], p["reference"] = require_contrast(adata, p["condition_key"], p["treated"], p["reference"])
    on = methods.parts_enabled(methods.get("bulk_de_consensus"), p["parts"])
    if len(on) < 2:
        raise ValueError("bulk_de_consensus needs at least two methods (parts) switched on")
    k = int(p["min_methods"] or len(on))
    if not 1 <= k <= len(on):
        raise ValueError(f"min_methods must be between 1 and {len(on)} (the methods that run)")
    common = {x: p[x] for x in ("sample_key", "condition_key", "treated", "reference", "covariates",
                                "exclude_samples", "alpha")}
    extra = p["method_params"] or {}
    tabs, backends = {}, {}
    for part in on:
        # project=None: the method cards would each write de.csv; this card writes one combined table instead
        out = methods.run(CARDS[part], adata.copy(), None, **{**common, **(extra.get(part) or {})})
        de = out.uns["bulk_de"]
        tabs[part] = de.set_index("gene")
        backends[part] = de.attrs.get("backend", CARDS[part])
    genes = adata.var_names.astype(str)
    res = pd.DataFrame({"gene": genes})
    calls = []
    for part, t in tabs.items():
        t = t.reindex(genes)
        lfc = t["log2FoldChange"].to_numpy(dtype=float)
        padj = t["padj"].to_numpy(dtype=float)
        res[f"log2FC_{part}"] = lfc
        res[f"padj_{part}"] = padj
        sig = np.nan_to_num(padj, nan=1.0) < p["alpha"]
        sig &= np.abs(np.nan_to_num(lfc)) >= float(p["lfc_cut"])
        call = np.where(sig, np.sign(np.nan_to_num(lfc)), 0).astype(int)
        res[f"call_{part}"] = call
        calls.append(call)
    C = np.vstack(calls)
    up, down = (C > 0).sum(0), (C < 0).sum(0)
    res["n_methods_up"], res["n_methods_down"] = up, down
    res["consensus"] = np.where(up >= k, 1, np.where(down >= k, -1, 0)).astype(int)
    res["consensus_sig"] = (res["consensus"] != 0).astype(int)
    # a single DE-shaped view for downstream cards (GSEA, ORA, PPI): DESeq2 numbers when it ran, else the first
    lead = "deseq2" if "deseq2" in tabs else on[0]
    res["log2FoldChange"] = res[f"log2FC_{lead}"]
    res["padj"] = res[f"padj_{lead}"]
    res["stat"] = tabs[lead].reindex(genes)["stat"].to_numpy(dtype=float)
    res.attrs["backend"] = "; ".join(f"{k_}: {v}" for k_, v in backends.items())
    summary = {"methods": on, "min_methods": k, "alpha": p["alpha"], "lfc_cut": float(p["lfc_cut"]),
               "n_called": {pt: int((res[f"call_{pt}"] != 0).sum()) for pt in on},
               "n_consensus_up": int((res["consensus"] > 0).sum()),
               "n_consensus_down": int((res["consensus"] < 0).sum()), "backends": backends}
    adata.uns["bulk_de_consensus"] = res
    adata.uns["bulk_de"] = res
    adata.uns["de_consensus_summary"] = summary
    if project is not None:
        from bioflow.figures import save_plot_data
        from bioflow.project import table_path
        res.to_csv(table_path(project, "de_consensus"), index=False)
        sets = pd.DataFrame([{"method": pt, "gene": g, "direction": int(d)} for pt in on
                             for g, d in zip(res["gene"], res[f"call_{pt}"]) if d != 0])
        save_plot_data(sets, project, "de_method_overlap")
        save_plot_data(res[["gene", "log2FoldChange", "padj", "consensus"]].dropna(subset=["padj"]), project, "volcano")
    return adata
