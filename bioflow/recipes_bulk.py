"""Bulk RNA-seq recipe that `bioflow run` executes from plan.yaml (recipe: bulk_condition).

download counts (NCBI-generated, author table or per-sample files) -> bulk_qc_filter (flags become
notify decisions) -> DE (bulk_deseq2 with batch covariate, or bulk_wilcoxon for large cohorts) ->
GSEA (Hallmark) -> TF / pathway activity -> [deconvolution on an sc dataset's signature] -> figure.

Like the sc and spatial recipes, it returns a summary dict that the report draft reads.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from . import decisions, gate, io, methods, notebook as nb
from .decisions import DecisionPending
from .execution import card_for
from .provenance import note_skip, safe_text
from .figures import layout, save_figure
from .recipes import contrast_prefix, _de_counts, _design_choice, _step, _tables, run_adhoc_steps, run_step_card, user_excluded


def load_bulk(project, d: dict, data_dir: Path, quick: bool = False, seed: int = 0):
    ds = d["id"]
    _step(project, ds, "00", "running", "bioflow.io")
    try:
        a = io.read_bulk(d, data_dir)
    except Exception as e:  # noqa: BLE001  table missing, columns not matching the sheet, not counts
        decisions.ask(project, f"{ds}:counts", "The count table cannot be read as planned",
                      options=[{"id": "fix", "label": "Fix the plan's counts block or sample columns",
                                "consequence": "The dataset waits until counts.url or samples[].column is corrected."},
                               {"id": "drop", "label": "Drop this dataset",
                                "consequence": "It stays in the ledger as excluded."}],
                      recommended="fix", detail=safe_text(f"{type(e).__name__}: {e}", 300), dataset=ds, step="00")
        raise DecisionPending(decisions.find(project, f"{ds}:counts")) from e
    drop = user_excluded(project, ds, d.get("source_dataset")) | {str(s["sample"]) for s in d.get("samples", []) if s.get("excluded")}
    a = a[~a.obs["sample"].astype(str).isin(drop).values].copy()
    # quick runs keep every sample: bulk tables are small, and dropping samples could leave a
    # covariate level without one of the conditions
    a.uns["dataset"] = ds
    _step(project, ds, "00", "done", "bioflow.io",
          f"{a.n_obs} samples × {a.n_vars:,} genes ({(d.get('counts') or {}).get('source', 'table')})")
    nb.upsert_dataset(project, ds, status="downloaded")
    return a


def qc_flags(project, ds: str, a) -> None:
    if "qc_flag" not in a.obs:
        return
    for s, flag in a.obs["qc_flag"].items():
        if not flag:
            continue
        decisions.notify(project, f"{ds}:qc:{s}", f"Sample {s}: {flag}",
                         f"median correlation {a.obs.loc[s, 'median_r']:.3f}, {int(a.obs.loc[s, 'lib_size']):,} "
                         "reads. Kept; leave it out if it is a failed library.", dataset=ds, step="01",
                         options=[{"id": "keep", "label": "Keep the sample", "consequence": "No change."},
                                  {"id": "exclude", "label": "Leave the sample out",
                                   "consequence": "It is dropped on the next run."}],
                         recommended="keep")


def bulk_condition(project, d: dict, ctx: dict) -> dict:
    ds, p, c = d["id"], d["params"], d["contrast"]
    cond_key = c.get("key", "condition")
    seed = ctx.get("seed", 0)
    if _design_choice(project, ds, d.get("source_dataset")) == "drop" or (decisions.find(project, f"{ds}:counts") or {}).get("chosen") == "drop":
        nb.upsert_dataset(project, ds, status="excluded", notes="dropped by the user")
        return {"id": ds, "dropped": True}
    qc_card = card_for(d, "qc")
    bc_card = card_for(d, "batch_correction")

    def prepare():
        a = load_bulk(project, d, ctx["data_dir"], ctx.get("quick", False), seed)
        if qc_card:
            a = run_step_card(project, d, "qc", qc_card, a, ds, **(p.get("qc") or {}))
        qc_flags(project, ds, a)
        if bc_card:
            bkw = dict(p.get("batch_correction") or {})
            if bc_card != "adhoc":
                bkw.setdefault("condition_key", cond_key)
            a = run_step_card(project, d, "batch_correction", bc_card, a, ds, **bkw)
        return a

    a = contrast_prefix(project, d, ctx, prepare)
    org = d.get("organism")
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
        _step(project, ds, "04", "skip", "", "descriptive only (too few replicates, see plan steps)")
    de = a.uns.get("bulk_de")
    bqc = a.uns.get("bulk_qc") or {}
    flagged = {s: f for s, f in a.obs["qc_flag"].items() if f} if "qc_flag" in a.obs else {}
    summary = {"id": ds, "modality": d["modality"], "n_samples": int(a.n_obs), "n_genes": int(a.n_vars),
               "genes_before_filter": bqc.get("genes_before", int(a.n_vars)),
               "replicates": a.obs.groupby(cond_key, observed=True)["sample"].nunique().to_dict(),
               "pc_variance": (bqc.get("pc_variance") or [])[:2],
               "flagged": flagged,
               "contrast": c, "de_card": de_card, "design": a.uns.get("de_design")}
    if de is not None:
        summary["de"] = _de_counts({"all": de})["all"]
    if "batch_correction" in a.uns:
        summary["batch_correction"] = a.uns["batch_correction"]
    ran_built = [
        s["step"] for s in d.get("steps") or []
        if s.get("card") == "adhoc" and ((s.get("step") == "qc" and qc_card)
                                         or (s.get("step") == "batch_correction" and bc_card))
    ]
    for step in ("enrichment", "activity"):
        card = card_for(d, step)
        if de is None or not card:
            if card:
                note_skip(project, ds, step, "no DE statistic")
            _step(project, ds, "11", "skip", "", "no DE statistic" if de is None else "not in the plan")
            continue
        try:
            kw = dict(p.get(step) or {})
            if card != "adhoc":
                kw["de_key"] = "bulk_de"
                kw.setdefault("organism", org)
                if card == "netbid2_driver_activity":
                    kw.setdefault("treated", c["treated"])
                    kw.setdefault("reference", c["reference"])
                    kw.setdefault("condition_key", cond_key)
            a = run_step_card(project, d, step, card, a, ds, **kw)
            if card == "adhoc":
                ran_built.append(step)
        except Exception as e:  # noqa: BLE001  resource download failed: the DE still stands
            _step(project, ds, "11", "failed", card, safe_text(f"{type(e).__name__}: {e}", 120))
            decisions.notify(project, f"{ds}:{step}:failed", f"{card} failed, run went on", safe_text(e, 200),
                             dataset=ds, step="11")
    for key, name in (("gsea", "gsea"), ("tf_activity", "tf"), ("pathway_activity", "pathways"), ("netbid2_da", "drivers")):
        t = a.uns.get(key)
        if isinstance(t, pd.DataFrame):
            col = "driver" if "driver" in t else ("set" if "set" in t else "source")
            sig = t[t["padj"] < 0.05]
            entry = {"n_significant": int(len(sig)), "tested": int(len(t)),
                     "up": list(sig[sig.score > 0][col].head(5)), "down": list(sig[sig.score < 0][col].head(5))}
            if "driver_class" in t.columns:
                entry["n_hidden"] = int((t["driver_class"] == "hidden_driver").sum())
            summary[name] = entry
    ref_id = (p.get("deconvolution") or {}).get("reference")
    deconv_card = card_for(d, "deconvolution")
    if deconv_card:
        ref = ctx.get("adata", {}).get(ref_id)
        if ref is None and deconv_card != "adhoc":
            note_skip(project, ds, "deconvolution", f"reference {ref_id} unavailable")
            _step(project, ds, "12", "skip", deconv_card, f"reference {ref_id} not run in this session")
        else:
            dkw = dict(p.get("deconvolution") or {})
            if deconv_card != "adhoc":
                if ref is not None and hasattr(ref, "uns") and isinstance(ref.uns, dict) and ref_id:
                    ref.uns.setdefault("dataset", ref_id)
                dkw["reference"] = ref
            a = run_step_card(project, d, "deconvolution", deconv_card, a, ds, **dkw)
            if deconv_card == "adhoc":
                ran_built.append("deconvolution")
            else:
                f = pd.read_csv(_tables(project, ds) / "deconvolution.csv")
                m = f.groupby(["condition", "cell_type"])["fraction"].mean().unstack(0).round(4)
                summary["deconvolution"] = {"reference": ref_id, "mean_fraction": m.to_dict(),
                                            "n_genes": a.uns["deconvolution"]["n_genes"]}
    else:
        _step(project, ds, "12", "skip", "", "no matched single-cell reference")
    ml_card = card_for(d, "ml_biomarkers")
    if ml_card:
        mkw = dict(p.get("ml_biomarkers") or {})
        if ml_card != "adhoc" and de is None and not mkw.get("genes"):
            note_skip(project, ds, "ml_biomarkers", "no DE statistic or candidate genes")
        else:
            if ml_card != "adhoc":
                mkw.setdefault("treated", c["treated"])
                mkw.setdefault("reference", c["reference"])
                mkw.setdefault("condition_key", cond_key)
            a = run_step_card(project, d, "ml_biomarkers", ml_card, a, ds, **mkw)
            if ml_card == "adhoc":
                ran_built.append("ml_biomarkers")
            elif "ml_biomarkers" in a.uns:
                summary["ml_biomarkers"] = a.uns["ml_biomarkers"]
    surv_card = card_for(d, "survival")
    if surv_card:
        a = run_step_card(project, d, "survival", surv_card, a, ds, **dict(p.get("survival") or {}))
        if surv_card == "adhoc":
            ran_built.append("survival")
        elif isinstance(a.uns.get("survival_cox"), pd.DataFrame):
            scox = a.uns["survival_cox"]
            summary["survival"] = {"tested": int(len(scox)), "n_significant": int((scox["padj"] < 0.05).sum())}
    pm_card = card_for(d, "prognostic_model")
    if pm_card:
        pkw = dict(p.get("prognostic_model") or {})
        if pm_card != "adhoc" and not pkw.get("genes") and not pkw.get("score_col") and "survival_cox" not in a.uns:
            note_skip(project, ds, "prognostic_model", "no candidate genes, survival_cox table or score_col")
        else:
            a = run_step_card(project, d, "prognostic_model", pm_card, a, ds, **pkw)
            if pm_card == "adhoc":
                ran_built.append("prognostic_model")
            elif "prognostic_model" in a.uns:
                summary["prognostic_model"] = a.uns["prognostic_model"]
    a, adhoc_ran = run_adhoc_steps(
        project, d, a,
        skip_steps=("qc", "batch_correction", "de", "enrichment", "activity", "deconvolution",
                    "ml_biomarkers", "survival", "prognostic_model"),
        executed_steps=ran_built,
    )
    if adhoc_ran:
        summary["adhoc_steps"] = adhoc_ran
    ctx.setdefault("adata", {})[ds] = a
    ctx.setdefault("de", {})[ds] = {"all": de} if de is not None else {}
    ctx.setdefault("contrast", {})[ds] = c
    return gate.guard(project, d, summary, bulk_figure)  # result checks first (bioflow.gate)


def bulk_qc_figure(project, ds: str, name: str | None = None) -> Path:
    """The QC big card on one page: one panel per small card that ran. Every panel keeps its own
    proportions (layout aspects); nothing is stretched to square up a row."""
    from . import plots
    P = f"{ds}/"
    pd_dir = Path(project) / "results" / "figures" / "plot_data" / ds
    has = lambda n: (pd_dir / f"{n}.csv").exists()  # noqa: E731
    qs = pd.read_csv(pd_dir / "qc_samples.csv")
    n = len(qs)
    wide = min(max(n * 0.14, 1.0), 2.4)  # per-sample panels widen with the number of samples
    top = "A" + ("B" if has("biotypes") else "") + "C"
    mid = "D" + ("EF" if has("sample_embedding") else "") + ("J" if has("vst_density") else "")
    low = ("G" if has("sample_tree") else "") + ("H" if has("sample_distance") else "") + \
          ("I" if has("rpca_outlier_map") else "")
    aspects = {"A": wide * 0.8, "B": wide, "C": wide, "D": 1.0, "E": 1.0, "F": 1.0, "G": wide, "H": 1.0, "I": 1.0, "J": 1.0}
    extra = {"A": (16, 24), "B": (26, 24), "C": (14, 24), "D": (26, 12), "E": (14, 12), "F": (14, 12),
             "G": (14, 24), "H": (24, 26), "I": (22, 12), "J": (14, 12)}  # E, F, J share the PCA legend
    fig, ax = layout(";".join(r for r in (top, mid, low) if r), width="double", aspects=aspects, extra_mm=extra,
                     max_row_mm=42)
    plots.sample_metric_strips(project, P + "qc_samples",
                               [("lib_size", "Reads\n(M)", 1e-6), ("n_detected", "Genes\n(k)", 1e-3),
                                ("mito_percent", "Mito\n(%)", 1)], ax=ax["A"])
    if "B" in ax:
        plots.composition(project, P + "biotypes", group="sample", color="biotype", weight="fraction",
                          ax=ax["B"], ylabel="Share of counts")
    plots.sample_boxes(project, P + "vst_distribution", ax=ax["C"], ylabel="VST expression",
                       density=P + "vst_density" if has("vst_density") else None)
    if "J" in ax:
        plots.sample_density(project, P + "vst_density", ax=ax["J"], xlabel="VST expression",
                              legend=False)  # colours as in the PCA legend
    shape = "batch" if "batch" in pd.read_csv(pd_dir / "pca.csv", nrows=1) else None
    plots.pca(project, P + "pca", ax=ax["D"], shape=shape)
    if "E" in ax:
        plots.pca(project, P + "sample_embedding", ax=ax["E"], shape=shape, x="UMAP1", y="UMAP2", label=None,
                  legend=False)
        plots.pca(project, P + "sample_embedding", ax=ax["F"], shape=shape, x="tSNE1", y="tSNE2", label=None,
                  legend=False)
    if "G" in ax:
        plots.dendrogram(project, P + "sample_tree", P + "sample_tree_labels", ax=ax["G"])
    if "H" in ax:
        plots.heatmap(project, P + "sample_distance", ax=ax["H"], center=None, label="Euclidean distance",
                      annot="condition", annot_data=P + "qc_samples", kind="sequential_r")
    if "I" in ax:
        plots.outlier_map(project, P + "rpca_outlier_map", ax=ax["I"])
    out = Path(project) / "results" / "figures" / (name or f"Figure_QC_{ds}")
    save_figure(fig, out)
    return out


def bulk_de_figure(project, ds: str, title: str | None = None, name: str | None = None) -> Path:
    """The DE big card on one page: P value histogram, MA (shrunken LFC), volcano, dispersion estimates, top
    genes heatmap and, when the three-method consensus ran, the method overlap. Panels keep their own proportions."""
    from . import plots
    P = f"{ds}/"
    pd_dir = Path(project) / "results" / "figures" / "plot_data" / ds
    has = lambda n: (pd_dir / f"{n}.csv").exists()  # noqa: E731
    full = pd.read_csv(pd_dir / "de_full.csv", nrows=1)
    rows = ["ABC", "E" if has("de_heatmap") else "",
            ("D" if has("dispersion") else "") + ("F" if has("de_method_overlap") else "")]
    n_s = len(pd.read_csv(pd_dir / "de_samples.csv")) if has("de_samples") else 8
    n_g = len(pd.read_csv(pd_dir / "de_heatmap.csv")) if has("de_heatmap") else 30
    aspects = {"A": 1.25, "B": 1.25, "C": 1.0, "D": 1.3, "E": n_g / max(n_s, 1), "F": 1.6}
    extra = {"A": (16, 12), "B": (16, 12), "C": (16, 12), "D": (16, 12), "E": (44, 18), "F": (16, 10)}
    fig, ax = layout(";".join(r for r in rows if r), width="double", aspects=aspects, extra_mm=extra,
                     max_row_mm=55, same_scale=True)
    plots.pvalue_hist(project, P + "de_full", ax=ax["A"])
    eff = "log2FC_shrunk" if "log2FC_shrunk" in full else "log2FoldChange"
    mean = "baseMean" if "baseMean" in full else "AveExpr"
    plots.ma_plot(project, P + "de_full", mean=mean, effect=eff, ax=ax["B"], legend="corner")
    ax["B"].set_ylabel(r"log$_2$ fold change" + (" (shrunken)" if eff == "log2FC_shrunk" else ""))
    ax["B"].set_xlabel("Mean of normalized counts" if mean == "baseMean" else "Average log expression")
    if mean == "AveExpr":
        ax["B"].set_xscale("linear")
    plots.volcano(project, P + "de_full", ax=ax["C"], title=title, label_top=10)
    if "D" in ax:
        plots.dispersion(project, P + "dispersion", ax=ax["D"])
    if "E" in ax:
        plots.heatmap(project, P + "de_heatmap", ax=ax["E"], center=0.0, label="z-score", transpose=True,
                      italic_cols=True, annot="condition", annot_data=P + "de_samples" if has("de_samples") else None)
    if "F" in ax:
        plots.upset(project, P + "de_method_overlap", group="method", ax=ax["F"])
    out = Path(project) / "results" / "figures" / (name or f"Figure_DE_{ds}")
    save_figure(fig, out)
    return out


def bulk_enrichment_figure(project, ds: str, name: str | None = None) -> Path:
    """The enrichment big card on one page, from whatever ran: GSEA (hallmark NES), GSVA scores of the most
    changed pathways (limma), GO and Reactome over-representation dot plots, TF (CollecTRI) and pathway
    (PROGENy) activity. Panels keep their own proportions; missing analyses are left out."""
    from . import plots
    P = f"{ds}/"
    pd_dir = Path(project) / "results" / "figures" / "plot_data" / ds
    has = lambda n: (pd_dir / f"{n}.csv").exists()  # noqa: E731
    hm_e = "tf_activity_samples_heatmap" if has("tf_activity_samples_heatmap") else None
    hm_f = "pathway_activity_samples_heatmap" if has("pathway_activity_samples_heatmap") else None
    rows = ["".join(k for k, n in (("A", "gsea"), ("E", "tf_activity"), ("F", "pathway_activity")) if has(n)),
            "D" if has("sample_pathway_heatmap") else "",
            "B" if has("ora_go") else "", "C" if has("ora_reactome") else ""]
    rows = [r for r in rows if r]
    if not rows:
        raise FileNotFoundError(f"no enrichment plot data under {pd_dir}")
    n_p, n_s = 20, 8
    if has("sample_pathway_heatmap"):
        hm = pd.read_csv(pd_dir / "sample_pathway_heatmap.csv")
        n_p, n_s = len(hm), hm.shape[1] - 1
    top_ora = 6  # terms per direction in the dot plots

    def _n_terms(f):
        d = pd.read_csv(pd_dir / f"{f}.csv")
        return int(d.groupby("direction").size().clip(upper=top_ora).sum()) if "direction" in d else min(len(d), top_ora)

    def _shape(f):  # (terms, samples) of a terms x samples heatmap table
        d = pd.read_csv(pd_dir / f"{f}.csv")
        return len(d), d.shape[1] - 1
    n_go = _n_terms("ora_go") if has("ora_go") else 12
    n_rc = _n_terms("ora_reactome") if has("ora_reactome") else 12
    # row 1: GSEA running-score curves, then TF and PROGENy activity per sample as heatmaps (lollipops /
    # bubbles of the contrast when the per-sample part did not run); row 2 the GSVA heatmap (samples x
    # pathways); rows 3-4 the GO and Reactome dot plots, each with a narrow data area
    curves = has("gsea_curves") and has("gsea_stats") and has("gsea_ticks")
    aspects = {"A": 1.25 if curves else 0.75, "D": n_p / max(n_s, 1),
               "B": 0.7 * 14 / max(n_go, 4), "C": 0.7 * 14 / max(n_rc, 4)}
    extra = {"A": (16, 12) if curves else (44, 12), "D": (46, 34), "B": (105, 12), "C": (105, 12)}
    for k, f in (("E", hm_e), ("F", hm_f)):
        if f:
            nt, ns = _shape(f)
            aspects[k], extra[k] = ns / max(nt, 1), (34, 18)
        else:
            aspects[k], extra[k] = 0.7, (36 if k == "E" else 40, 12)
    fig, ax = layout(";".join(rows), width="double", aspects=aspects, extra_mm=extra, max_row_mm=36)
    if "A" in ax:
        if curves:
            plots.gsea_curves(project, P + "gsea", ax=ax["A"], title="GSEA hallmark (NES)")
        else:
            plots.enrichment(project, P + "gsea", ax=ax["A"], title="GSEA hallmark (NES)", xlabel="NES",
                             pretty=True, legend=False)
    samples_tab = P + "activity_samples" if has("activity_samples") else None
    for k, f, contrast, title in (("E", hm_e, "tf_activity", "TF activity (CollecTRI)"),
                                  ("F", hm_f, "pathway_activity", "Pathways (PROGENy)")):
        if k not in ax:
            continue
        if f:
            plots.heatmap(project, P + f, ax=ax[k], center=0.0, label="ULM z-score", annot="condition",
                          annot_data=samples_tab, show_cols=False, title=title)
        elif k == "E":
            plots.lollipop(project, P + contrast, ax=ax[k], title=title, xlabel="ULM t")
        else:
            plots.activity_bubbles(project, P + contrast, ax=ax[k], title=title, xlabel="ULM t")
    if "D" in ax:
        plots.heatmap(project, P + "sample_pathway_heatmap", ax=ax["D"], center=0.0, label="GSVA z-score",
                      transpose=True, pretty_names=True, annot="condition",
                      annot_data=P + "sample_pathway_samples" if has("sample_pathway_samples") else None)
    if "B" in ax:
        plots.ora_dotplot(project, P + "ora_go", ax=ax["B"], title="GO biological process (ORA)", top=top_ora)
    if "C" in ax:
        plots.ora_dotplot(project, P + "ora_reactome", ax=ax["C"], title="Reactome (ORA)", top=top_ora)
    out = Path(project) / "results" / "figures" / (name or f"Figure_enrichment_{ds}")
    save_figure(fig, out)
    return out


def bulk_figure(project, d: dict, summary: dict, name: str | None = None) -> Path:
    from . import plots

    ds, c = d["id"], d["contrast"]
    _step(project, ds, "09", "running", "bioflow.plots")
    P = f"{ds}/"
    pd_dir = Path(project) / "results" / "figures" / "plot_data" / ds
    has = lambda n: (pd_dir / f"{n}.csv").exists()  # noqa: E731
    bottom = [k for k, n in (("gsea", "gsea"), ("tf", "tf_activity"), ("nb", "netbid2_da"),
                             ("pw", "pathway_activity"), ("dc", "deconvolution")) if has(n)][:2]
    # every panel keeps its own proportions (rows of the same scale, white space rather than stretching)
    aspects = {"A": 1.2, "B": 1.0, "C": 1.0, "D": 1.8, "E": 0.75, "F": 0.75}
    extra = {"A": (40, 12), "B": (48, 24), "C": (16, 16), "D": (16, 30)}
    for k, kind in zip("EF", bottom):  # bar charts: room for the term names on the left and the legend
        if kind != "dc":
            src = {"gsea": "gsea", "tf": "tf_activity", "nb": "netbid2_da", "pw": "pathway_activity"}[kind]
            try:
                terms = pd.read_csv(pd_dir / f"{src}.csv", usecols=["term"])["term"].head(10).astype(str)
            except (ValueError, KeyError):
                terms = pd.Series([], dtype=str)
            n = max((len(t.removeprefix("HALLMARK_")) for t in terms), default=12)
            extra[k] = (min(1.7 * n, 70) + 30, 12)
    fig, ax = layout("AB;CD" + (";" + "EF"[:len(bottom)] if bottom else ""), width="double",
                     aspects=aspects, extra_mm=extra, max_row_mm=60, same_scale="ABCD")
    plots.pca(project, P + "pca", ax=ax["A"])
    plots.heatmap(project, P + "sample_correlation", ax=ax["B"], center=None, label="Pearson r")
    if has("volcano"):
        plots.volcano(project, P + "volcano", ax=ax["C"], title=f"{c['treated']} vs {c['reference']}", label_top=10)
        plots.sample_expression(project, P + "top_genes", ax=ax["D"], ylabel=r"log$_2$ CPM")
        ax["D"].tick_params(axis="x", labelrotation=90)
    else:
        ax["C"].set_axis_off()
        ax["D"].set_axis_off()
    titles = {"gsea": "GSEA (NES)", "tf": "TF activity (ULM t)", "nb": "NetBID2 drivers (DA Z)",
              "pw": "Pathway activity (ULM t)"}
    for k, kind in zip("EF", bottom):
        if kind == "dc":
            plots.composition(project, P + "deconvolution", color="cell_type", weight="fraction", ax=ax[k])
        else:
            plots.enrichment(project, P + {"gsea": "gsea", "tf": "tf_activity", "nb": "netbid2_da",
                                           "pw": "pathway_activity"}[kind],
                             ax=ax[k], title=titles[kind], pretty=kind == "gsea")
    out = Path(project) / "results" / "figures" / (name or f"Figure_{ds}")
    save_figure(fig, out)
    n = summary["replicates"]
    reps = ", ".join(f"{k} n = {v}" for k, v in n.items())
    cap = (f"a, PCA of the 500 most variable genes (DESeq2 blind VST, as plotPCA), one dot per sample ({reps}). "
           f"b, Pearson correlation between samples on the same VST, ordered as the DESeq2 vignette's "
           f"sample-distance heatmap. ")
    if has("volcano"):
        cap += (f"c, {summary.get('design') or 'DE'}: {c['treated']} vs {c['reference']}, padj < 0.05 and "
                f"|log2FC| > 1 coloured. d, top DE genes, log CPM per sample. ")
    letters = iter("ef")
    for kind in bottom:
        L = next(letters)
        gs = (d["params"].get("enrichment") or {}).get("gene_sets", "hallmark")
        from .enrich import genesets_label
        sets = genesets_label(gs, full=False)
        cap += {"gsea": f"{L}, pre-ranked GSEA of the DE statistic on {sets} (top by padj). ",
                "tf": f"{L}, transcription-factor activity (CollecTRI, ULM on the DE statistic). ",
                "nb": f"{L}, NetBID2 sample-level TF/SIG hidden driver differential activity (weighted mean + empirical Bayes moderated t, BH FDR). ",
                "pw": f"{L}, pathway activity (PROGENy, ULM). ",
                "dc": f"{L}, estimated cell-type mRNA fractions per sample (NNLS on the "
                      f"{(summary.get('deconvolution') or {}).get('reference', 'sc')} signature)."}[kind]
    if min(n.values(), default=0) < 3:
        cap += " With fewer than three replicates per group the DE results are exploratory."
    out.with_suffix(".caption.md").write_text(cap.strip() + "\n", encoding="utf-8")
    if "batch_correction" in summary and (has("batch_varpart") or has("batch_pca_before")):
        bulk_batch_figure(project, ds)
    if "ml_biomarkers" in summary and (has("ml_selected") or has("ml_roc")):
        bulk_ml_figure(project, ds)
    if "survival" in summary and has("survival_hr"):
        bulk_survival_figure(project, ds)
    if "prognostic_model" in summary and has("pm_risk"):
        bulk_prognostic_figure(project, ds)
    _step(project, ds, "09", "done", "bioflow.plots", out.name)
    return out


def bulk_immune_figure(project, ds: str, name: str | None = None) -> Path:
    """Immune infiltration big-card figure from plot_data only: MCP-counter heatmap (cell types x samples, row
    z-score), ESTIMATE scores by condition, ssGSEA-28 and xCell heatmaps, MCP-counter scores by condition with the Wilcoxon BH padj, and the absolute
    fractions per sample of the parts that give them (quanTIseq, EPIC, CIBERSORT). The ssGSEA-28 and xCell heatmaps
    (samples x cell types) go to a second figure, <name>_celltypes. Missing parts are left out."""
    from . import plots
    P = f"{ds}/"
    pd_dir = Path(project) / "results" / "figures" / "plot_data" / ds
    has = lambda n: (pd_dir / f"{n}.csv").exists()  # noqa: E731
    if not has("immune_scores"):
        raise FileNotFoundError(f"no immune_scores plot data under {pd_dir}")
    sc = pd.read_csv(pd_dir / "immune_scores.csv")
    meths = set(sc["method"])
    frac = [m for m in ("quantiseq", "epic", "cibersort") if m in meths]
    n_samp = sc["sample"].nunique()

    def _rows(f):
        return len(pd.read_csv(pd_dir / f"{f}.csv")) if has(f) else 0
    keys = {"A": "immune_mcpcounter_heatmap", "G": "immune_ssgsea28_heatmap", "H": "immune_xcell_heatmap"}
    est = "estimate" in meths and sc["condition"].notna().any()
    row1 = ("A" if has(keys["A"]) else "") + ("B" if est else "")
    row2 = "C" if "mcpcounter" in meths and sc["condition"].notna().any() else ""
    row3 = "".join("DEF"[i] for i in range(len(frac)))
    rows = [r for r in (row1, row2, row3) if r]
    # ssGSEA-28 and xCell (many cell types) go to a second figure, drawn samples x cell types
    rows_b = [k for k in "GH" if has(keys[k])]
    aspects = {"A": n_samp / max(_rows(keys["A"]), 1), "B": 0.9, "C": 5.0, "D": 0.9, "E": 0.9, "F": 0.9,
               "G": _rows(keys["G"]) / n_samp, "H": _rows(keys["H"]) / n_samp}   # G, H: samples x cell types
    extra = {"A": (44, 16), "B": (40, 26), "C": (30, 28), "D": (40, 12), "E": (40, 12), "F": (40, 12),
             "G": (30, 50), "H": (30, 54)}
    samples_tab = P + "immune_samples" if has("immune_samples") else None
    if rows_b:
        fig_b, ax_b = layout(";".join(rows_b), width="double", aspects=aspects, extra_mm=extra, max_row_mm=34)
        for k, title in (("G", "ssGSEA, 28 immune cell types (Charoentong 2017)"),
                         ("H", "xCell (25 most variable cell types)")):
            if k in ax_b:
                plots.heatmap(project, P + keys[k], ax=ax_b[k], center=0.0, label="z-score", annot="condition",
                              annot_data=samples_tab, transpose=True, show_rows=False, title=title)
        save_figure(fig_b, Path(project) / "results" / "figures" / f"{name or f'Figure_immune_{ds}'}_celltypes")
    fig, ax = layout(";".join(rows), width="double", aspects=aspects, extra_mm=extra, max_row_mm=44)
    if "A" in ax:
        plots.heatmap(project, P + keys["A"], ax=ax["A"], center=0.0, label="z-score", annot="condition",
                      annot_data=samples_tab, show_cols=False, title="MCP-counter")
    if "B" in ax:   # ESTIMATE scores share one scale: raw scores, no z-score
        plots.group_boxes(project, P + "immune_scores", method="estimate", ax=ax["B"], zscore=False,
                          test=P + "immune_test" if has("immune_test") else None, ylabel="ESTIMATE score",
                          order=["StromalScore", "ImmuneScore", "ESTIMATEScore"], title="ESTIMATE")
    if "C" in ax:
        plots.group_boxes(project, P + "immune_scores", method="mcpcounter", ax=ax["C"],
                          test=P + "immune_test" if has("immune_test") else None,
                          title="MCP-counter by condition (Wilcoxon, BH)")
    names = {"quantiseq": "quanTIseq", "epic": "EPIC", "cibersort": "CIBERSORT"}
    for k, m in zip("DEF", frac):
        plots.fraction_bars(project, P + "immune_scores", m, ax=ax[k], title=names[m])
    out = Path(project) / "results" / "figures" / (name or f"Figure_immune_{ds}")
    save_figure(fig, out)
    return out


def bulk_wgcna_figure(project, ds: str, name: str | None = None, traits=None) -> Path:
    """WGCNA big-card figure from plot_data only: soft-threshold fit, gene tree with module colours, module-trait
    heatmap (r and BH padj), membership against significance for the module most linked to the gene-significance
    trait, and module eigengenes by condition (when there are conditions). Missing parts are left out."""
    from . import plots
    P = f"{ds}/"
    pd_dir = Path(project) / "results" / "figures" / "plot_data" / ds
    has = lambda n: (pd_dir / f"{n}.csv").exists()  # noqa: E731
    if not has("wgcna_modules"):
        raise FileNotFoundError(f"no wgcna_modules plot data under {pd_dir}")
    mods = pd.read_csv(pd_dir / "wgcna_modules.csv")
    n_mod = mods["label"].nunique()
    mt = pd.read_csv(pd_dir / "wgcna_module_trait.csv") if has("wgcna_module_trait") else None
    mm = pd.read_csv(pd_dir / "wgcna_membership.csv") if has("wgcna_membership") else None
    focus = None
    if mm is not None and mt is not None and len(mm):
        gs = str(mm["trait"].iloc[0])
        t = mt[(mt["trait"] == gs) & ~mt["label"].astype(str).str.startswith("M0")]
        focus = str(t.loc[t["pvalue"].idxmin(), "label"]) if len(t) else None
    eig = pd.read_csv(pd_dir / "wgcna_eigengenes_long.csv") if has("wgcna_eigengenes_long") else None
    by_cond = eig is not None and eig["condition"].notna().any() and eig["condition"].nunique() > 1
    if traits:
        trs = list(traits)
    elif mt is not None:   # at most 8 traits: those with the strongest module link (smallest padj), in table order
        best = mt.groupby("trait")["padj"].min()
        keep = set(best.nsmallest(8).index)
        trs = [t for t in dict.fromkeys(mt["trait"]) if t in keep]
    else:
        trs = []
    row1 = "A" + ("B" if has("wgcna_gene_tree") else "")
    few = len(trs) <= 3   # a narrow heatmap shares its row with the membership panel
    row2 = ("C" if mt is not None else "") + ("D" if focus and few else "")
    row3 = ("D" if focus and not few else "") + ("E" if by_cond else "")
    rows = [r for r in (row1, row2, row3) if r]
    aspects = {"A": 2.6, "B": 2.4, "C": 5.5 * len(trs) / max(n_mod, 1), "D": 1.0, "E": max(n_mod, 2) * 0.5}
    extra = {"A": (24, 16), "B": (14, 10), "C": (40, 26), "D": (26, 18), "E": (30, 24)}
    fig, ax = layout(";".join(rows), width="double", aspects=aspects, extra_mm=extra, max_row_mm=60)
    sft = pd.read_csv(pd_dir / "wgcna_soft_threshold.csv")
    power = None
    if has("wgcna_power"):
        power = float(pd.read_csv(pd_dir / "wgcna_power.csv")["power"].iloc[0])
    plots.soft_threshold(project, P + "wgcna_soft_threshold", power=power, ax=ax["A"])
    del sft
    if "B" in ax:
        plots.gene_dendrogram(project, P + "wgcna_gene_tree", P + "wgcna_modules", ax=ax["B"],
                              title=f"{len(mods)} genes, {n_mod - int(mods['label'].astype(str).str.startswith('M0').any())} modules")
    if "C" in ax:
        plots.module_trait(project, P + "wgcna_module_trait", traits=trs, ax=ax["C"], title="Module-trait (r, BH padj)")
    if "D" in ax:
        plots.mm_gs(project, P + "wgcna_membership", focus, ax=ax["D"], title=f"{focus}: hub genes")
    if "E" in ax:
        plots.group_boxes(project, P + "wgcna_eigengenes_long", feature="label", value="score", zscore=False,
                          ax=ax["E"], ylabel="Module eigengene", order=sorted(
                              set(eig["label"].astype(str)), key=lambda m: (m.startswith("M0"), len(m), m)),
                          title="Module eigengenes by condition")
    out = Path(project) / "results" / "figures" / (name or f"Figure_wgcna_{ds}")
    save_figure(fig, out)
    return out


def bulk_ml_figure(project, ds: str, name: str | None = None) -> Path:
    """Machine-learning biomarker figure from plot_data only: LASSO CV curve and coefficient paths, random-forest
    importance, overlap of the selected sets (UpSet), ROC curves of the consensus genes (AUC, DeLong CI) and their
    expression by condition. Missing parts are left out."""
    from . import plots
    P = f"{ds}/"
    pd_dir = Path(project) / "results" / "figures" / "plot_data" / ds
    has = lambda n: (pd_dir / f"{n}.csv").exists()  # noqa: E731
    if not has("ml_selected") and not has("ml_roc"):
        raise FileNotFoundError(f"no ml_selected / ml_roc plot data under {pd_dir}")
    sel = pd.read_csv(pd_dir / "ml_selected.csv") if has("ml_selected") else pd.DataFrame(columns=["gene", "method"])
    expr = pd.read_csv(pd_dir / "ml_consensus_expression.csv") if has("ml_consensus_expression") else None
    consensus = list(dict.fromkeys(expr["gene"].astype(str))) if expr is not None and len(expr) else []
    n_methods = sel["method"].nunique()
    row1 = ("A" if has("ml_lasso_cv") else "") + ("B" if has("ml_lasso_path") else "")
    row2 = ("C" if has("ml_rf") else "") + ("D" if n_methods >= 2 else "")
    row3 = ("E" if has("ml_roc_curves") else "") + ("F" if consensus else "")
    rows = [r for r in (row1, row2, row3) if r]
    if not rows:
        raise FileNotFoundError(f"no plottable ML biomarker panels under {pd_dir}")
    nf = max(len(consensus), 1)
    aspects = {"A": 1.5, "B": 1.5, "C": 1.1, "D": 1.4, "E": 1.0, "F": max(1.2, 0.45 * nf)}
    extra = {"A": (20, 22), "B": (20, 16), "C": (24, 14), "D": (22, 10), "E": (20, 16), "F": (26, 22)}
    fig, ax = layout(";".join(rows), width="double", aspects=aspects, extra_mm=extra, max_row_mm=60)
    if "A" in ax:
        plots.lasso_cv(project, P + "ml_lasso_cv", ax=ax["A"], title="LASSO cross-validation")
    if "B" in ax:
        cv = pd.read_csv(pd_dir / "ml_lasso_cv.csv") if has("ml_lasso_cv") else None
        lam = float(cv["lambda_used"].iloc[0]) if cv is not None and "lambda_used" in cv else None
        lasso_genes = sel.loc[sel["method"] == "lasso", "gene"].astype(str).tolist()
        plots.lasso_path(project, P + "ml_lasso_path", selected=lasso_genes, lam=lam, ax=ax["B"],
                         title=f"LASSO paths ({len(lasso_genes)} genes kept)")
    if "C" in ax:
        plots.importance_bars(project, P + "ml_rf", selected=consensus, ax=ax["C"], title="Random forest")
    if "D" in ax:
        bar = plots.upset(project, P + "ml_selected", feature="gene", group="method", ax=ax["D"])
        if hasattr(bar, "set_title"):
            bar.set_title(f"Selected genes ({len(consensus)} in all)")
    if "E" in ax:
        plots.roc_curves(project, P + "ml_roc_curves", P + "ml_roc", ax=ax["E"], title="ROC (discovery set)")
    if "F" in ax:
        plots.group_boxes(project, P + "ml_consensus_expression", feature="gene", value="expression", zscore=False,
                          ax=ax["F"], ylabel="Expression (VST)", order=consensus, title="Consensus genes")
    out = Path(project) / "results" / "figures" / (name or f"Figure_ml_{ds}")
    save_figure(fig, out)
    return out


def bulk_prognostic_figure(project, ds: str, name: str | None = None, unit: str = "") -> Path:
    """Prognostic-model figure from plot_data only: LASSO-Cox CV curve and paths, risk plot, KM of the risk groups
    (log-rank P and HR from R), time-dependent ROC, nomogram and calibration. Missing parts are left out."""
    from . import plots
    P = f"{ds}/"
    pd_dir = Path(project) / "results" / "figures" / "plot_data" / ds
    has = lambda n: (pd_dir / f"{n}.csv").exists()  # noqa: E731
    if not has("pm_risk"):
        raise FileNotFoundError(f"no pm_risk plot data under {pd_dir}")
    summ = pd.read_csv(pd_dir / "pm_summary.csv").iloc[0] if has("pm_summary") else None
    row1 = ("A" if has("pm_lasso_cv") else "") + ("B" if has("pm_lasso_path") else "") + "C"
    row2 = ("D" if has("pm_km") else "") + ("E" if has("pm_timeroc") else "") + \
        ("G" if has("pm_calibration") else "")
    row3 = "F" if has("pm_nomogram_points") else ""
    rows = [r for r in (row1, row2, row3) if r]
    aspects = {"A": 1.2, "B": 1.2, "C": 1.1, "D": 1.1, "E": 1.0, "G": 1.0, "F": 3.6}
    extra = {"A": (20, 22), "B": (20, 16), "C": (20, 16), "D": (20, 14), "E": (20, 16), "G": (24, 16), "F": (30, 6)}
    fig, ax = layout(";".join(rows), width="double", aspects=aspects, extra_mm=extra, max_row_mm=52)
    if "A" in ax:
        plots.lasso_cv(project, P + "pm_lasso_cv", ax=ax["A"], title="LASSO-Cox cross-validation",
                       ylabel="Partial likelihood deviance")
    if "B" in ax:
        las = pd.read_csv(pd_dir / "pm_lasso.csv")
        cv = pd.read_csv(pd_dir / "pm_lasso_cv.csv") if has("pm_lasso_cv") else None
        lam = float(cv["lambda_used"].iloc[0]) if cv is not None and "lambda_used" in cv else None
        sig = las.loc[las["coef"] != 0, "gene"].astype(str).tolist()
        plots.lasso_path(project, P + "pm_lasso_path", selected=sig, lam=lam, ax=ax["B"],
                         title=f"LASSO-Cox paths ({len(sig)} genes kept)")
    cut = float(summ["cutoff"]) if summ is not None and pd.notna(summ["cutoff"]) else None
    plots.risk_plot(project, P + "pm_risk", cutoff=cut, ax=ax["C"], title="Risk score")
    if "D" in ax:
        hr = (float(summ["hr_high"]), float(summ["hr_ci_low"]), float(summ["hr_ci_high"])) \
            if summ is not None and pd.notna(summ.get("hr_high")) else None
        plots.km_curves(project, P + "pm_km", pvalue=float(summ["logrank_pvalue"]) if summ is not None else None,
                        hr=hr, ax=ax["D"], title="High vs low risk", group_order=["Low risk", "High risk"])
    if "E" in ax:
        plots.timeroc_curves(project, P + "pm_timeroc_curves", P + "pm_timeroc", ax=ax["E"],
                             title="Time-dependent ROC", unit=unit)
    if "G" in ax:
        plots.calibration_plot(project, P + "pm_calibration", ax=ax["G"], title="Calibration (bootstrap)", unit=unit)
    if "F" in ax:
        c = f", C-index {float(summ['c_index']):.2f}" if summ is not None and pd.notna(summ.get("c_index")) else ""
        plots.nomogram(project, P + "pm_nomogram_points", P + "pm_nomogram_total", ax=ax["F"], title=f"Nomogram{c}")
    out = Path(project) / "results" / "figures" / (name or f"Figure_prognostic_{ds}")
    save_figure(fig, out)
    return out


def bulk_batch_figure(project, ds: str, name: str | None = None) -> Path:
    """Batch-effect figure from plot_data only: PCA before and after ComBat-seq (colour = condition, shape = batch)
    and the variance-partition fractions per variable before and after. Missing parts are left out."""
    from . import plots
    P = f"{ds}/"
    pd_dir = Path(project) / "results" / "figures" / "plot_data" / ds
    has = lambda n: (pd_dir / f"{n}.csv").exists()  # noqa: E731
    if not has("batch_varpart") and not has("batch_pca_before"):
        raise FileNotFoundError(f"no batch_varpart / batch_pca plot data under {pd_dir}")
    row1 = ("A" if has("batch_pca_before") else "") + ("B" if has("batch_pca_after") else "")
    row2 = "C" if has("batch_varpart") else ""
    rows = [r for r in (row1, row2) if r]
    aspects = {"A": 1.0, "B": 1.0, "C": 3.6}
    extra = {"A": (40, 16), "B": (40, 16), "C": (36, 16)}
    fig, ax = layout(";".join(rows), width="double", aspects=aspects, extra_mm=extra, max_row_mm=60)
    bk = "batch"
    for k, d, t in (("A", "before", "Before correction"), ("B", "after", "After ComBat-seq")):
        if k in ax:
            plots.pca(project, P + f"batch_pca_{d}", color="condition", shape=bk, ax=ax[k], title=t)
    if "C" in ax:
        vp = pd.read_csv(pd_dir / "batch_varpart.csv")
        vs = [v for v in dict.fromkeys(vp["variable"].astype(str)) if v != "Residuals"]
        first = [v for v in ("condition", "batch") if v in vs]   # condition, batch, covariates, residuals
        order = first + [v for v in vs if v not in first] + ["Residuals"]
        plots.group_boxes(project, P + "batch_varpart", feature="variable", group="data", value="fraction",
                          zscore=False, ax=ax["C"], ylabel="Fraction of variance", order=order,
                          title="Variance partition (per gene)")
    out = Path(project) / "results" / "figures" / (name or f"Figure_batch_{ds}")
    save_figure(fig, out)
    return out


def bulk_survival_figure(project, ds: str, name: str | None = None) -> Path:
    """Survival figure from plot_data only: Kaplan-Meier curves (survfit, log-rank P from survdiff) and the forest
    plot of the Cox hazard ratios (per 1 SD, 95% CI)."""
    from . import plots
    P = f"{ds}/"
    pd_dir = Path(project) / "results" / "figures" / "plot_data" / ds
    has = lambda n: (pd_dir / f"{n}.csv").exists()  # noqa: E731
    if not has("survival_hr"):
        raise FileNotFoundError(f"no survival_hr plot data under {pd_dir}")
    n_hr = len(pd.read_csv(pd_dir / "survival_hr.csv"))
    mosaic = ("A" if has("survival_km") else "") + "B"
    aspects = {"A": 1.2, "B": max(0.9, 6.0 / max(n_hr, 1))}
    extra = {"A": (20, 16), "B": (40, 16)}
    fig, ax = layout(mosaic, width="double", aspects=aspects, extra_mm=extra, max_row_mm=70)
    if "A" in ax:
        pv = float(pd.read_csv(pd_dir / "survival_km_logrank.csv")["logrank_pvalue"].iloc[0]) \
            if has("survival_km_logrank") else None
        plots.km_curves(project, P + "survival_km", pvalue=pv, ax=ax["A"], title="Kaplan-Meier")
    plots.forest(project, P + "survival_hr", effect="hr", label="feature", null=1, log=True,
                 xlabel="Hazard ratio (log scale)", ax=ax["B"])
    ax["B"].set_title("Cox hazard ratios (continuous: per 1 SD)")
    out = Path(project) / "results" / "figures" / (name or f"Figure_survival_{ds}")
    save_figure(fig, out)
    return out
