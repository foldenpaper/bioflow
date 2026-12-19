"""Proteomics and metabolomics recipe (recipe: omics_condition), run by `bioflow run` from plan.yaml.

table (PRIDE protein table or Metabolomics Workbench matrix) -> prot_qc_normalize / metab_qc_normalize
-> impute_left_censored -> limma_moderated_t (or bulk_wilcoxon) -> gsea_prerank (proteins) or
ora_hypergeom (metabolites with pathway sets) -> figure. Returns the summary the report draft reads.
"""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from . import decisions, gate, io, methods, notebook as nb
from .decisions import DecisionPending
from .execution import card_for
from .provenance import note_skip, safe_text
from .figures import layout, save_figure
from .recipes import contrast_prefix, _de_counts, _design_choice, _step, run_adhoc_steps, run_step_card, user_excluded


def load_omics(project, d: dict, data_dir: Path):
    ds = d["id"]
    _step(project, ds, "00", "running", "bioflow.io")
    try:
        a = io.read_omics(d, data_dir)
    except Exception as e:  # noqa: BLE001
        decisions.ask(project, f"{ds}:table", "The data table cannot be read as planned",
                      options=[{"id": "fix", "label": "Fix the plan's table block or sample columns",
                                "consequence": "The dataset waits until table or samples[].column is corrected."},
                               {"id": "drop", "label": "Drop this dataset",
                                "consequence": "It stays in the ledger as excluded."}],
                      recommended="fix", detail=safe_text(f"{type(e).__name__}: {e}", 300), dataset=ds, step="00")
        raise DecisionPending(decisions.find(project, f"{ds}:table")) from e
    drop = user_excluded(project, ds, d.get("source_dataset")) | {str(s["sample"]) for s in d.get("samples", []) if s.get("excluded")}
    a = a[~a.obs["sample"].astype(str).isin(drop).values].copy()
    a.uns["dataset"] = ds
    _step(project, ds, "00", "done", "bioflow.io", f"{a.n_obs} samples × {a.n_vars:,} features")
    nb.upsert_dataset(project, ds, status="downloaded")
    return a


def _flags(project, ds, a):
    if "qc_flag" not in a.obs:
        return
    for s, flag in a.obs["qc_flag"].items():
        if flag:
            decisions.notify(project, f"{ds}:qc:{s}", f"Sample {s}: {flag}",
                             f"median correlation {a.obs.loc[s, 'median_r']:.3f}, {int(a.obs.loc[s, 'n_quantified'])} "
                             "features quantified. Kept; leave it out if the run failed.", dataset=ds, step="01",
                             options=[{"id": "keep", "label": "Keep the sample", "consequence": "No change."},
                                      {"id": "exclude", "label": "Leave the sample out",
                                       "consequence": "It is dropped on the next run."}],
                             recommended="keep")


def omics_condition(project, d: dict, ctx: dict) -> dict:
    ds, p, c = d["id"], d["params"], d["contrast"]
    cond_key = c.get("key", "condition")
    if _design_choice(project, ds, d.get("source_dataset")) == "drop" or (decisions.find(project, f"{ds}:table") or {}).get("chosen") == "drop":
        nb.upsert_dataset(project, ds, status="excluded", notes="dropped by the user")
        return {"id": ds, "dropped": True}
    ran_built = [st["step"] for st in d.get("steps") or [] if st.get("card") == "adhoc" and st["step"] in ("qc", "impute")]

    def prepare():
        a = load_omics(project, d, ctx["data_dir"])
        qc_card = card_for(d, "qc")
        if qc_card:
            a = run_step_card(project, d, "qc", qc_card, a, ds, **(p.get("qc") or {}))
        _flags(project, ds, a)
        imp_card = card_for(d, "impute")
        if imp_card:
            ikw = dict(p.get("impute") or {})
            if imp_card != "adhoc":
                ikw.setdefault("seed", ctx.get("seed", 0))
            a = run_step_card(project, d, "impute", imp_card, a, ds, **ikw)
        return a

    a = contrast_prefix(project, d, ctx, prepare)
    de_card = card_for(d, "de")
    if de_card == "adhoc":
        raise ValueError(f"{ds}: ad-hoc code is forbidden for condition DE step 'de'")
    if de_card:
        de_p = dict(p.get("de") or {})
        if de_card == "bulk_wilcoxon":
            de_p.pop("covariates", None)
        for ck in ("treated", "reference", "condition_key"):
            de_p.pop(ck, None)
        a = methods.run(de_card, a, project, dataset=ds, treated=c["treated"], reference=c["reference"],
                        condition_key=cond_key, **de_p)
    else:
        _step(project, ds, "04", "skip", "", "descriptive only")
    de = a.uns.get("de")
    q = a.uns.get("omics_qc") or {}
    flagged = {s: f for s, f in a.obs["qc_flag"].items() if f} if "qc_flag" in a.obs else {}
    summary = {"id": ds, "modality": d["modality"], "n_samples": int(a.n_obs), "n_features": int(a.n_vars),
               "features_before_filter": q.get("features_before", int(a.n_vars)), "pct_missing": q.get("pct_missing"),
               "rsd_removed": q.get("rsd_removed"), "qc_injections": q.get("qc_injections"),
               "imputation": a.uns.get("imputation"),
               "replicates": a.obs.groupby(cond_key, observed=True)["sample"].nunique().to_dict(),
               "pc_variance": (q.get("pc_variance") or [])[:2], "flagged": flagged,
               "contrast": c, "de_card": de_card, "design": a.uns.get("de_design")}
    if de is not None:
        summary["de"] = _de_counts({"all": de})["all"]
        if "pct_imputed_treated" in de:
            sig = de[(de.padj < 0.05) & (de.log2FoldChange.abs() > 1)]
            summary["de"]["mostly_imputed"] = int(((sig.pct_imputed_treated >= 50) |
                                                   (sig.pct_imputed_reference >= 50)).sum())
    enr = card_for(d, "enrichment")
    if de is not None and enr:
        kw = dict(p.get("enrichment") or {})
        try:
            if enr != "adhoc":
                kw["de_key"] = "de"
                kw.setdefault("organism", d.get("organism"))
                kw.setdefault("modality", d["modality"])
            a = run_step_card(project, d, "enrichment", enr, a, ds, **kw)
            if enr == "adhoc":
                ran_built.append("enrichment")
        except Exception as e:  # noqa: BLE001  network or id mismatch: DE stands
            _step(project, ds, "11", "failed", enr, safe_text(f"{type(e).__name__}: {e}", 120))
            decisions.notify(project, f"{ds}:enrichment:failed", f"{enr} failed, run went on", safe_text(e, 200),
                             dataset=ds, step="11")
        for key in ("gsea", "ora", "ksea"):
            t = a.uns.get(key)
            if isinstance(t, pd.DataFrame) and len(t):
                sig = t[t["padj"] < 0.05]
                set_col = "set" if "set" in sig else ("kinase" if "kinase" in sig else sig.columns[0])
                label = sig[set_col].astype(str) + (" (" + sig["direction"] + ")" if "direction" in sig else "")
                summary[key] = {"n_significant": int(len(sig)), "tested": int(len(t)),
                                "up": list(label[sig.score > 0].head(5)), "down": list(label[sig.score < 0].head(5))}
    else:
        if enr:
            note_skip(project, ds, "enrichment", "no DE statistic")
        _step(project, ds, "11", "skip", "", "no DE statistic" if enr else "no enrichment step in the plan")
    a, adhoc_ran = run_adhoc_steps(project, d, a, skip_steps=("qc", "impute", "de", "enrichment"),
                                   executed_steps=ran_built)
    if adhoc_ran:
        summary["adhoc_steps"] = adhoc_ran
    ctx.setdefault("adata", {})[ds] = a
    ctx.setdefault("de", {})[ds] = {"all": de} if de is not None else {}
    ctx.setdefault("contrast", {})[ds] = c
    return gate.guard(project, d, summary, omics_figure)  # result checks first (bioflow.gate)


def omics_figure(project, d: dict, summary: dict, name: str | None = None) -> Path:
    from . import plots

    ds, c = d["id"], d["contrast"]
    _step(project, ds, "09", "running", "bioflow.plots")
    P = f"{ds}/"
    pd_dir = Path(project) / "results" / "figures" / "plot_data" / ds
    enr = next((n for n in ("gsea", "ora", "phospho_ksea") if (pd_dir / f"{n}.csv").exists()), None)
    fig, ax = layout("AB;CD" + (";EE" if enr else ""), width="double", height_mm=200 if enr else 140,
                     height_ratios=[1, 1.1, 0.8] if enr else [1, 1.1])
    plots.pca(project, P + "pca", ax=ax["A"])
    plots.heatmap(project, P + "sample_correlation", ax=ax["B"], center=None, label="Pearson r")
    unit = "protein" if d["modality"] == "proteomics" else "metabolite"
    if (pd_dir / "volcano.csv").exists():
        plots.volcano(project, P + "volcano", ax=ax["C"], title=f"{c['treated']} vs {c['reference']}", label_top=10,
                      italic=d["modality"] == "proteomics")
        plots.sample_expression(project, P + "top_genes", ax=ax["D"], ylabel=r"log$_2$ abundance",
                                italic=d["modality"] == "proteomics")
        ax["D"].tick_params(axis="x", labelrotation=90)
    else:
        ax["C"].set_axis_off()
        ax["D"].set_axis_off()
    if enr:
        titles = {
            "gsea": ("Hallmark GSEA (NES)", "NES"),
            "ora": ("Pathway over-representation", "Share of set changed (signed)"),
            "phospho_ksea": ("Kinase-substrate enrichment (KSEA)", "KSEA z-score"),
        }
        ttl, xlb = titles[enr]
        plots.enrichment(project, P + enr, ax=ax["E"], pretty=enr == "gsea", title=ttl, xlabel=xlb)
    out = Path(project) / "results" / "figures" / (name or f"Figure_{ds}")
    save_figure(fig, out)
    n = summary["replicates"]
    reps = ", ".join(f"{k} n = {v}" for k, v in n.items())
    cap = (f"a, PCA of {unit} abundances (log2, complete {unit}s), one dot per sample ({reps}). "
           f"b, Pearson correlation between samples. ")
    if (pd_dir / "volcano.csv").exists():
        cap += (f"c, {summary.get('design') or 'DE'}: {c['treated']} vs {c['reference']}, padj < 0.05 and |log2FC| > 1 "
                f"coloured. d, top {unit}s, log2 abundance per sample. ")
    if enr == "gsea":
        cap += "e, pre-ranked GSEA of the moderated t on Hallmark sets."
    elif enr == "ora":
        cap += f"e, over-representation of changed {unit}s in pathways, measured {unit}s as background."
    if min(n.values(), default=0) < 3:
        cap += " With fewer than three replicates per group the results are exploratory."
    out.with_suffix(".caption.md").write_text(cap.strip() + "\n", encoding="utf-8")
    _step(project, ds, "09", "done", "bioflow.plots", out.name)
    return out
