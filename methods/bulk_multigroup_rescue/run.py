"""Control / model / drug comparisons for drug-rescue designs.

Two DE runs through a DE card (default bulk_deseq2, R DESeq2): model vs control (the disease signature) and drug
vs model (the treatment effect). Then three small cards:
- rescue: share of disease genes the drug reverses (significant, opposite sign) and each gene's % recovery,
  -log2FC(drug vs model) / log2FC(model vs control) x 100. Plain bookkeeping on the DE tables; no package exists.
- rrho2: RRHO2 rank-rank hypergeometric overlap of the two signed lists (official.R); rescue shows up in the
  discordant quadrants (up/down, down/up).
- mfuzz: Mfuzz soft clusters of the per-group mean expression (control -> model -> drug) of the DE genes (official.R).
"""
from __future__ import annotations

import numpy as np
import pandas as pd

from bioflow import methods, rcall
from bioflow.methods import require_contrast

DEFAULTS = dict(
    sample_key="sample",
    condition_key="condition",
    control=None,
    model=None,
    drug=None,
    covariates=(),
    exclude_samples=(),
    de_card="bulk_deseq2",
    alpha=0.05,
    lfc_cut=0.0,
    parts=None,
    rrho_method="hyper",
    mfuzz_genes="any",     # any: DE in either contrast; disease: DE in model vs control only
    mfuzz_c=6,
    mfuzz_m=None,          # None: Mfuzz::mestimate
    expr_layer=None,       # group means from this layer; None: 'vst', else 'log_cpm'
    seed=1,
)


def _signed(de: pd.DataFrame) -> pd.Series:
    t = de.set_index("gene")
    p = t["pvalue"].astype(float).clip(lower=1e-300)
    return -np.log10(p) * np.sign(t["log2FoldChange"].astype(float))


def run(adata, project=None, **params):
    p = {**DEFAULTS, **params}
    if not (p["control"] and p["model"] and p["drug"]):
        raise ValueError("bulk_multigroup_rescue needs control, model and drug: the condition levels for the "
                         "untreated control, the disease model and the drug-treated model")
    card = methods.get("bulk_multigroup_rescue")
    on = methods.parts_enabled(card, p["parts"])
    require_contrast(adata, p["condition_key"], p["model"], p["control"])
    require_contrast(adata, p["condition_key"], p["drug"], p["model"])
    common = {k: p[k] for k in ("sample_key", "condition_key", "covariates", "exclude_samples", "alpha")}
    runs = {}
    for name, (t, r) in {"model_vs_control": (p["model"], p["control"]),
                         "drug_vs_model": (p["drug"], p["model"])}.items():
        out = methods.run(p["de_card"], adata.copy(), None, treated=t, reference=r, **common)
        runs[name] = out.uns["bulk_de"].copy()
    genes = adata.var_names.astype(str)
    d1 = runs["model_vs_control"].set_index("gene").reindex(genes)
    d2 = runs["drug_vs_model"].set_index("gene").reindex(genes)
    tab = pd.DataFrame({"gene": genes,
                        "log2FC_model_vs_control": d1["log2FoldChange"].to_numpy(dtype=float),
                        "padj_model_vs_control": d1["padj"].to_numpy(dtype=float),
                        "log2FC_drug_vs_model": d2["log2FoldChange"].to_numpy(dtype=float),
                        "padj_drug_vs_model": d2["padj"].to_numpy(dtype=float)})
    sig1 = (tab["padj_model_vs_control"].fillna(1) < p["alpha"]) & \
        (tab["log2FC_model_vs_control"].abs().fillna(0) >= p["lfc_cut"])
    sig2 = (tab["padj_drug_vs_model"].fillna(1) < p["alpha"]) & \
        (tab["log2FC_drug_vs_model"].abs().fillna(0) >= p["lfc_cut"])
    opposite = np.sign(tab["log2FC_model_vs_control"]) == -np.sign(tab["log2FC_drug_vs_model"])
    tab["disease_gene"] = sig1.astype(int)
    tab["drug_gene"] = sig2.astype(int)
    tab["rescued"] = (sig1 & sig2 & opposite).astype(int)
    tab["aggravated"] = (sig1 & sig2 & ~opposite).astype(int)
    with np.errstate(divide="ignore", invalid="ignore"):
        rec = -tab["log2FC_drug_vs_model"] / tab["log2FC_model_vs_control"] * 100
    tab["recovery_pct"] = np.where(sig1, rec, np.nan)
    summary = {"control": p["control"], "model": p["model"], "drug": p["drug"], "de_card": p["de_card"],
               "alpha": p["alpha"], "lfc_cut": float(p["lfc_cut"]), "parts": on,
               "n_disease_genes": int(sig1.sum()), "n_drug_genes": int(sig2.sum())}
    if "rescue" in on:
        n = int(sig1.sum())
        summary.update({"n_rescued": int(tab["rescued"].sum()), "n_aggravated": int(tab["aggravated"].sum()),
                        "rescue_rate": float(tab["rescued"].sum() / n) if n else float("nan"),
                        "n_reversed_direction": int((sig1 & opposite).sum()),
                        "median_recovery_pct": float(np.nanmedian(tab["recovery_pct"])) if n else float("nan")})
    inp, rp = {}, {"rrho2": "rrho2" in on, "mfuzz": "mfuzz" in on, "rrho_method": p["rrho_method"],
                   "mfuzz_c": int(p["mfuzz_c"]), "mfuzz_m": p["mfuzz_m"], "seed": int(p["seed"])}
    if "rrho2" in on:
        s1, s2 = _signed(runs["model_vs_control"]), _signed(runs["drug_vs_model"])
        both = s1.dropna().index.intersection(s2.dropna().index)
        inp["lists"] = pd.DataFrame({"model_vs_control": s1[both], "drug_vs_model": s2[both]})
    if "mfuzz" in on:
        pick = sig1 | sig2 if p["mfuzz_genes"] == "any" else sig1
        layer = p["expr_layer"] or ("vst" if "vst" in adata.layers else "log_cpm")
        E = pd.DataFrame(np.asarray(adata.layers[layer], dtype=float), index=adata.obs_names, columns=genes)
        cond = adata.obs[p["condition_key"]].astype(str)
        means = E.groupby(cond.values).mean().T[[str(p["control"]), str(p["model"]), str(p["drug"])]]
        means = means.loc[tab.loc[pick.to_numpy(), "gene"]]
        if len(means) < int(p["mfuzz_c"]) * 2:
            raise ValueError(f"mfuzz: only {len(means)} DE genes for {p['mfuzz_c']} clusters")
        inp["means"] = means
        summary["mfuzz_layer"] = layer
    if inp:
        res = rcall.call(card, inp, rp)
        summary["versions"] = res["versions"]
        summary.update({k: v for k, v in (res.get("values") or {}).items()})
        if "rrho2" in on:
            for q in ("uu", "dd", "ud", "du"):
                g = res["tables"].get(f"rrho_genes_{q}")
                tab[f"rrho_{q}"] = tab["gene"].isin([] if g is None else g.index.astype(str)).astype(int)
            adata.uns["rrho2_hypermat"] = res["tables"]["rrho_hypermat"]
        if "mfuzz" in on:
            mm = res["tables"]["mfuzz_membership"]
            tab["mfuzz_cluster"] = tab["gene"].map(mm["cluster"]).astype("Int64")
            tab["mfuzz_membership"] = tab["gene"].map(mm["max_membership"])
            adata.uns["mfuzz_centers"] = res["tables"]["mfuzz_centers"]
    adata.uns["multigroup_rescue"] = tab
    adata.uns["multigroup_summary"] = summary
    if project is not None:
        from bioflow.figures import save_plot_data
        from bioflow.project import table_path
        tab.to_csv(table_path(project, "multigroup_rescue"), index=False)
        for name, de in runs.items():
            de.to_csv(table_path(project, f"de_{name}"), index=False)
        save_plot_data(tab.loc[tab["disease_gene"] == 1, ["gene", "log2FC_model_vs_control", "log2FC_drug_vs_model",
                                                         "rescued", "recovery_pct"]], project, "rescue_scatter")
        if "rrho2_hypermat" in adata.uns:
            save_plot_data(adata.uns["rrho2_hypermat"].reset_index(drop=True), project, "rrho2_hypermat")
        if "mfuzz_centers" in adata.uns:
            save_plot_data(adata.uns["mfuzz_centers"].rename_axis("cluster").reset_index(), project, "mfuzz_centers")
    return adata
