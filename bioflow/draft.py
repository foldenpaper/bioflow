"""Draft report.md from a finished `bioflow run`, then let the agent finish the prose.

    python -m bioflow run <project> --report         # or: python -m bioflow report draft <project>
    python -m bioflow report check <project>        # numbers, directions, units
    python -m bioflow report export <project> --to docx      # pandoc: docx, pdf, html

What the draft fills by itself, from results/summary/*.json, the DE tables and method cards:
Data table, Methods (one paragraph per step with card citation and parameters), Results
(cell numbers, composition shifts, DE counts and top genes per cell type or zone, spatial
read-outs), figure links with their captions, Limitations that follow from the design
(replicates, excluded samples, clusters that follow the condition).

What it leaves to the agent, marked `<!-- AGENT: ... -->`: Summary, Background with verified
citations, interpretation, candidate targets, next steps. Every number the draft writes is
also written to results/tables/<dataset>/summary_numbers.csv, so `report --check` can trace it.
"""
from __future__ import annotations

import json
import re
import shutil
import subprocess
import tempfile
from datetime import date
from pathlib import Path

import pandas as pd

from . import __version__, decisions, methods, refs
from .recipes import source_url

STEP_CARDS = {
    "sc_condition": ["qc_mad_filtering", "doublet_scrublet", "normalize_hvg_pca", "harmony_integration",
                     "leiden_marker_annotation", "pseudobulk_deseq2"],
    "spatial_condition": ["qc_mad_filtering", "normalize_hvg_pca", "leiden_marker_annotation",
                          "squidpy_spatial_stats", "pseudobulk_deseq2"],
    "bulk_condition": ["bulk_qc_filter", "bulk_deseq2", "gsea_prerank", "tf_pathway_activity"],
    "omics_condition": ["prot_qc_normalize", "impute_left_censored", "limma_moderated_t", "gsea_prerank"],
}
METHOD_TEXT = {
    "qc_mad_filtering": "Cells (spots) were filtered per sample with median absolute deviation (MAD) "
                        "thresholds on log counts, log genes and top-20-gene fraction (nmads = {nmads}) and "
                        "a mitochondrial cap of {max_pct_mt}, following scverse best practices",
    "doublet_scrublet": "Doublets were called per sample with Scrublet and removed",
    "normalize_hvg_pca": "Counts were library-size normalized and log-transformed; highly variable genes "
                         "were selected and reduced by PCA",
    "harmony_integration": "Batches were integrated with Harmony on the PCA embedding",
    "scvi_integration": "Batches were integrated with scVI and the latent space used for clustering",
    "leiden_marker_annotation": "Leiden clusters (resolution {resolution}) were named by the highest mean "
                                "marker-gene score; clusters below {min_score} stayed Unassigned",
    "squidpy_spatial_stats": "Spatial neighbourhood enrichment and autocorrelation were computed per "
                             "section with squidpy (sections kept apart)",
    "bulk_qc_filter": "Bulk samples were checked for sequencing depth, detected genes and median Pearson "
                      "correlation to the other samples (log CPM; outliers flagged, not removed), genes were "
                      "kept with edgeR filterByExpr rules (min count {min_count}) and samples inspected by PCA "
                      "of the 500 most variable genes",
    "bulk_deseq2": "Differential expression was tested with DESeq2 (R package; PyDESeq2 only where R was "
                   "unavailable, see the run record) (Wald test, design {design}), "
                   "Benjamini-Hochberg adjusted P; the biological sample is the unit",
    "bulk_wilcoxon": "Differential expression was tested gene by gene with a two-sided Wilcoxon rank-sum "
                     "test on CPM, Benjamini-Hochberg adjusted P, as recommended for large human cohorts",
    "gsea_prerank": "Genes were ranked by the DE statistic and gene sets ({gene_sets}) tested by pre-ranked "
                    "GSEA in decoupler (normalized enrichment score, permutation P, BH across sets)",
    "tf_pathway_activity": "Transcription-factor (CollecTRI) and pathway (PROGENy) activities were inferred "
                           "from the DE statistic with decoupler's univariate linear model",
    "netbid2_driver_activity": "Sample-level transcription-factor (TF) and signaling-protein (SIG) driver "
                               "activities were inferred with NetBID2 weighted-mean aggregation on a "
                               "context-specific interactome, followed by replicate-level empirical-Bayes "
                               "moderated-t differential activity (BH FDR) and DE-vs-DA hidden driver classification",
    "bulk_deconvolution_music": "Cell-type fractions per bulk sample were estimated with MuSiC (weighted "
                                "non-negative least squares across reference subjects) using the annotated "
                                "single-cell dataset {reference}",
    "bulk_deconvolution_nnls": "Cell-type mRNA fractions per bulk sample were estimated by non-negative least "
                               "squares on CPM against a signature of marker genes from the annotated "
                               "single-cell dataset {reference}",
    "prot_qc_normalize": "Protein intensities were log2-transformed, kept when quantified in at least {min_valid_pct}% "
                         "of the samples of one group and median-centred per sample",
    "metab_qc_normalize": "Metabolite features with RSD above {max_rsd_pct}% across pooled QC injections were removed, "
                          "features kept when detected in at least {min_valid_pct}% of one group (80 % rule), "
                          "intensities normalized by probabilistic quotient normalization and log2-transformed",
    "impute_left_censored": "Missing values, treated as below the detection limit, were imputed by {impute}",
    "limma_moderated_t": "Differential abundance was tested per feature with a linear model and empirical-Bayes "
                         "moderated t statistics (limma method, design {design}), Benjamini-Hochberg adjusted P",
    "ora_hypergeom": "Pathway over-representation of changed features was tested by the hypergeometric test "
                     "with all measured features as background, up and down separately",
    "phospho_ksea": "Kinase activities were inferred from phosphosite log2 fold changes by kinase-substrate "
                    "enrichment analysis (KSEA z-score, Benjamini-Hochberg adjusted P)",
    "pseudobulk_deseq2": "Condition differences were tested by pseudobulk DESeq2: counts summed per "
                         "sample and {group}, samples as replicates, Benjamini-Hochberg adjusted P",
}


def _cite(card_id: str) -> str:
    try:
        s = methods.get(card_id).get("source", {})
    except KeyError:
        return ""
    ref = s.get("doi") and f"doi:{s['doi']}" or s.get("pmid") and f"PMID {s['pmid']}" or ""
    if not s.get("citation"):
        return ""
    impl = methods.get(card_id).get("implementation") or {}
    how = "BioFlow re-implementation of the method of " if impl.get("kind") == "reimplementation" else ""
    return f" ({how}{s['citation']}{'; ' + ref if ref else ''})"


def _fmt(x) -> str:
    return f"{x:,}" if isinstance(x, int) else f"{x:.2f}" if isinstance(x, float) else str(x)


def _numbers_table(project: Path, ds: str, rows: list[tuple[str, float]]):
    t = project / "results" / "tables" / ds
    t.mkdir(parents=True, exist_ok=True)
    full = [*rows, ("fdr threshold", 0.05)]
    pd.DataFrame(full, columns=["what", "value"]).to_csv(t / "summary_numbers.csv", index=False)


def _top_genes(project: Path, ds: str, group: str, n=5, padj=0.05, lfc=1.0):
    f = project / "results" / "tables" / ds / f"de_{group.replace(' ', '_').replace('/', '_')}.csv"
    if not f.exists():
        return [], []
    d = pd.read_csv(f).dropna(subset=["padj"])
    sig = d[(d.padj < padj) & (d.log2FoldChange.abs() > lfc)]
    up = sig[sig.log2FoldChange > 0].nsmallest(n, "padj")
    down = sig[sig.log2FoldChange < 0].nsmallest(n, "padj")
    return list(up["gene"]), list(down["gene"])


def _population_summary(summary: dict, nums: list) -> list[str]:
    lines = []
    if "composition_significant" in summary:
        labels = ", ".join(summary["composition_significant"]) or "none"
        lines.append(f"Relative composition by sample (CLR moderated t, BH FDR < 0.05): {labels}.")
    for key in ("gsea", "tf_activity", "pathway_activity"):
        if key in summary and isinstance(summary[key], dict) and summary[key]:
            for group, n in summary[key].items():
                nums.append((f"{key} {group}", int(n)))
            counts = ", ".join(f"{group} ({n})" for group, n in summary[key].items())
            lines.append(f"{key} results at BH FDR < 0.05 by population: {counts}.")
    return lines


def _sc_results(project, d, s, nums) -> list[str]:
    c = s["contrast"]
    t, r = c["treated"], c["reference"]
    reps = ", ".join(f"{k} {v}" for k, v in s["replicates"].items())
    nums += [("cells after QC", s["n_cells"])] + [(f"cells {k}", v) for k, v in s["cell_types"].items()]
    out = [f"### {d['id']}: cell types and {t} vs {r}", ""]
    types = sorted(s["cell_types"].items(), key=lambda kv: -kv[1])
    out.append(f"After QC, {s['n_cells']:,} cells from {reps} samples were annotated into "
               f"{len(types)} groups; the largest were " +
               ", ".join(f"{k} ({v:,} cells)" for k, v in types[:4]) + " (Figure, a–c).")
    frac = s.get("mean_fraction", {})
    if t in frac and r in frac:
        diff = {ct: frac[t].get(ct, 0) - frac[r].get(ct, 0) for ct in set(frac[t]) | set(frac[r])}
        top = sorted(diff, key=lambda k: -abs(diff[k]))[:3]
        parts = []
        for ct in top:
            a, b = 100 * frac[r].get(ct, 0), 100 * frac[t].get(ct, 0)
            nums += [(f"{ct} % {r}", round(a, 1)), (f"{ct} % {t}", round(b, 1))]
            parts.append(f"{ct} {a:.1f}% → {b:.1f}%")
        out.append(f"The largest shifts in mean cell-type fraction from {r} to {t} were " + "; ".join(parts)
                   + " (Figure, b). Fractions are descriptive (one value per sample).")
    out.extend(_population_summary(s, nums))
    for ct in s["de_order"][:3]:
        k = s["de"][ct]
        nums += [(f"{ct} up", k["up"]), (f"{ct} down", k["down"]), (f"{ct} tested", k["tested"])]
        up, down = _top_genes(project, d["id"], ct)
        line = (f"In {ct}, pseudobulk DESeq2 found {k['up']} genes higher and {k['down']} lower in {t} "
                f"(padj < 0.05, |log2FC| > 1, of {k['tested']:,} tested).")
        if up:
            line += f" Up in {t} in {ct}: {', '.join(up)}."
        if down:
            line += f" Down in {t} in {ct}: {', '.join(down)}."
        out.append(line)
    out.append("<!-- AGENT: one or two sentences interpreting these cell types for the topic, cited. -->")
    return out


def _spatial_results(project, d, s, nums) -> list[str]:
    c = s["contrast"]
    t, r = c["treated"], c["reference"]
    secs = ", ".join(f"{k} {v}" for k, v in s["sections"].items())
    nums += [("spots after QC", s["n_spots"])] + [(f"spots {k}", v) for k, v in s["domains"].items()]
    out = [f"### {d['id']}: tissue context", ""]
    out.append(f"{s['n_spots']:,} spots from {secs} sections were grouped into expression clusters "
               + ", ".join(f"{k} ({v:,} spots)" for k, v in s["domains"].items()) + ".")
    if s.get("clusters_follow_condition"):
        out.append(f"The clusters largely follow the condition ({t} sections are dominated by different "
                   f"clusters than {r}), so the comparison is made inside a within-section gradient "
                   f"instead of inside clusters.")
    rz = s.get("readout_by_zone")
    g = d["params"].get("gradient") or {}
    if rz and t in rz and r in rz:
        parts = []
        for z in rz[t]:
            nums += [(f"{g.get('readout')} {z} {t}", rz[t][z]), (f"{g.get('readout')} {z} {r}", rz[r][z])]
            parts.append(f"{z} {rz[r][z]:.2f} vs {rz[t][z]:.2f}")
        out.append(f"Mean {g.get('readout')} score per {g.get('name', 'gradient')} tertile, {r} vs {t}: "
                   + "; ".join(parts) + " (one value per section, descriptive).")
    out.extend(_population_summary(s, nums))
    for z in s["de_order"][:3]:
        k = s["de"][z]
        nums += [(f"{z} up", k["up"]), (f"{z} down", k["down"])]
        up, down = _top_genes(project, d["id"], z)
        line = f"Within {z}, {k['up']} genes were higher and {k['down']} lower in {t} (padj < 0.05, |log2FC| > 1)."
        if up:
            line += f" Up in {t} in {z}: {', '.join(up)}."
        out.append(line)
    sig = s.get("signature")
    if sig and t in sig["by_condition"] and r in sig["by_condition"]:
        a, b = sig["by_condition"][r], sig["by_condition"][t]
        nums += [("signature score " + r, a), ("signature score " + t, b), ("signature genes", sig["n_genes"])]
        out.append(f"The {sig['cell_type']} {sig.get('treated', t)}-up signature from {sig['from']} ({sig['n_genes']} genes) "
                   f"scored {a:.2f} on {r} and {b:.2f} on {t} sections (mean per section, descriptive).")
    out.append("<!-- AGENT: what the tissue context adds to the single-cell result, cited. -->")
    return out


def _genesets_label(gs, *, full: bool = False, sha: str | None = None) -> str:
    from .enrich import genesets_label
    return genesets_label(gs, full=full, sha=sha)


def _recorded_geneset_sha(project: Path, gs, dataset_id: str | None = None) -> str | None:
    if not isinstance(gs, str) or not gs.startswith(("library:", "lib:")):
        return None
    from . import library, provenance
    try:
        rid, _ = library._parse_ref(gs)
    except ValueError:
        rid = gs.split(":", 1)[1].split("/", 1)[0]
    run_id = None
    man = project / "results" / "run_manifest.json"
    if man.is_file():
        try:
            run_id = json.loads(man.read_text(encoding="utf-8")).get("run_id")
        except (OSError, ValueError):
            run_id = None
    if not run_id:
        runs = provenance.list_runs(project, limit=1)
        run_id = runs[0]["id"] if runs else None
    if not run_id:
        return None
    inp_f = project / provenance.RUNS / str(run_id) / "inputs.jsonl"
    if not inp_f.is_file():
        return None
    fallback: str | None = None
    try:
        lines = inp_f.read_text(encoding="utf-8").splitlines()
    except OSError:
        return None
    for raw in reversed(lines):
        if not raw.strip():
            continue
        try:
            rec = json.loads(raw)
        except ValueError:
            continue
        if rec.get("resource_id") != rid and rec.get("url") != gs:
            continue
        sha = rec.get("sha256")
        if not sha:
            continue
        if dataset_id and rec.get("dataset") == dataset_id:
            return str(sha)
        if fallback is None:
            fallback = str(sha)
    return fallback


def _bulk_results(project, d, s, nums) -> list[str]:
    c = s["contrast"]
    t, r = c["treated"], c["reference"]
    reps = ", ".join(f"{k} {v}" for k, v in s["replicates"].items())
    nums += [("samples", s["n_samples"]), ("genes tested", s["n_genes"]),
             ("genes before filter", s["genes_before_filter"])]
    out = [f"### {d['id']}: bulk RNA-seq, {t} vs {r}", ""]
    pv = s.get("pc_variance") or []
    line = (f"{s['n_samples']} samples ({reps}) passed to analysis with {s['n_genes']:,} of "
            f"{s['genes_before_filter']:,} genes above the expression filter.")
    if len(pv) == 2:
        nums += [("PC1 %", round(100 * pv[0])), ("PC2 %", round(100 * pv[1]))]
        line += f" PC1 and PC2 explain {100 * pv[0]:.0f}% and {100 * pv[1]:.0f}% of the variance (Figure, a)."
    out.append(line)
    if s.get("flagged"):
        out.append("Flagged by QC and kept: " + "; ".join(f"{k} ({v})" for k, v in s["flagged"].items()) + ".")
    k = s.get("de")
    if k:
        nums += [("up", k["up"]), ("down", k["down"]), ("tested", k["tested"])]
        up, down = _top_bulk(project, d["id"])
        line = (f"{k['up']} genes were higher and {k['down']} lower in {t} (padj < 0.05, |log2FC| > 1, "
                f"of {k['tested']:,} tested; {s.get('design') or 'DE'}; Figure, c–d).")
        if up:
            line += f" Up in {t}: {', '.join(up)}."
        if down:
            line += f" Down in {t}: {', '.join(down)}."
        out.append(line)
    gs = (d["params"].get("enrichment") or {}).get("gene_sets", "hallmark")
    for key, what in (("gsea", _genesets_label(gs, full=False)),
                      ("tf", "transcription factors"), ("pathways", "pathways")):
        g = s.get(key)
        if not g:
            continue
        nums += [(f"{key} significant", g["n_significant"])]
        line = f"{g['n_significant']} of {g['tested']} {what} changed (padj < 0.05)"
        if g["up"]:
            line += f"; higher in {t}: {', '.join(g['up'])}"
        if g["down"]:
            line += f"; lower in {t}: {', '.join(g['down'])}"
        out.append(line + ".")
    dc = s.get("deconvolution")
    if dc and t in dc["mean_fraction"] and r in dc["mean_fraction"]:
        a, b = dc["mean_fraction"][r], dc["mean_fraction"][t]
        top = sorted(a, key=lambda ct: -abs(b.get(ct, 0) - a[ct]))[:3]
        for ct in top:
            nums += [(f"{ct} fraction {r}", round(100 * a[ct], 1)), (f"{ct} fraction {t}", round(100 * b[ct], 1))]
        out.append(f"Estimated from the {dc['reference']} signature ({dc['n_genes']} genes), the largest shifts in "
                   f"mean cell-type mRNA fraction from {r} to {t} were "
                   + "; ".join(f"{ct} {100 * a[ct]:.1f}% → {100 * b[ct]:.1f}%" for ct in top)
                   + " (descriptive; part of the bulk DE may reflect these shifts).")
    out.append("<!-- AGENT: what the bulk signal says for the topic and how it agrees with the sc data, cited. -->")
    return out


def _omics_results(project, d, s, nums) -> list[str]:
    c = s["contrast"]
    t, r = c["treated"], c["reference"]
    unit = "proteins" if d["modality"] == "proteomics" else "metabolites"
    reps = ", ".join(f"{k} {v}" for k, v in s["replicates"].items())
    nums += [("samples", s["n_samples"]), (f"{unit} analysed", s["n_features"]),
             (f"{unit} before filter", s["features_before_filter"]), ("% missing", s["pct_missing"])]
    out = [f"### {d['id']}: {d['modality']}, {t} vs {r}", ""]
    line = (f"{s['n_samples']} samples ({reps}) with {s['n_features']:,} of {s['features_before_filter']:,} {unit} "
            f"after filtering; {s['pct_missing']}% of the remaining values were missing")
    imp = s.get("imputation")
    if imp:
        line += f" and imputed ({imp['method']})"
    if s.get("rsd_removed"):
        nums += [("removed by QC RSD", s["rsd_removed"]), ("QC injections", s["qc_injections"])]
        line += f"; {s['rsd_removed']} features failed the pooled-QC RSD filter ({s['qc_injections']} QC injections)"
    out.append(line + ".")
    pv = s.get("pc_variance") or []
    if len(pv) == 2:
        nums += [("PC1 %", round(100 * pv[0])), ("PC2 %", round(100 * pv[1]))]
        out.append(f"PC1 and PC2 explain {100 * pv[0]:.0f}% and {100 * pv[1]:.0f}% of the variance (Figure, a).")
    if s.get("flagged"):
        out.append("Flagged by QC and kept: " + "; ".join(f"{k} ({v})" for k, v in s["flagged"].items()) + ".")
    k = s.get("de")
    if k:
        nums += [("up", k["up"]), ("down", k["down"]), ("tested", k["tested"])]
        up, down = _top_bulk(project, d["id"])
        line = (f"{k['up']} {unit} were higher and {k['down']} lower in {t} (padj < 0.05, |log2FC| > 1, of "
                f"{k['tested']:,} tested; {s.get('design') or 'DE'}; Figure, c–d).")
        if up:
            line += f" Up in {t}: {', '.join(up)}."
        if down:
            line += f" Down in {t}: {', '.join(down)}."
        if k.get("mostly_imputed"):
            nums += [("hits mostly imputed", k["mostly_imputed"])]
            line += f" {k['mostly_imputed']} of these hits rest mostly on imputed values in one group."
        out.append(line)
    for key, what in (("gsea", "Hallmark gene sets"), ("ora", "pathway tests")):
        g = s.get(key)
        if g:
            nums += [(f"{key} significant", g["n_significant"])]
            line = f"{g['n_significant']} of {g['tested']} {what} were significant (padj < 0.05)"
            if g["up"]:
                line += f"; up in {t}: {', '.join(g['up'])}"
            if g["down"]:
                line += f"; down in {t}: {', '.join(g['down'])}"
            out.append(line + ".")
    out.append("<!-- AGENT: what this layer adds for the topic and whether it agrees with the transcript data, cited. -->")
    return out


def _top_bulk(project: Path, ds: str, n=5, padj=0.05, lfc=1.0):
    f = project / "results" / "tables" / ds / "de.csv"
    if not f.exists():
        return [], []
    d = pd.read_csv(f).dropna(subset=["padj"])
    sig = d[(d.padj < padj) & (d.log2FoldChange.abs() > lfc)]
    return (list(sig[sig.log2FoldChange > 0].nsmallest(n, "padj")["gene"]),
            list(sig[sig.log2FoldChange < 0].nsmallest(n, "padj")["gene"]))


def _draft_imported_report(project: Path, title: str | None = None) -> Path:
    from . import notebook as nb

    meta = json.loads((project / "project.json").read_text(encoding="utf-8")) if (project / "project.json").exists() else {}
    man = json.loads((project / "import_manifest.json").read_text(encoding="utf-8"))
    datasets = nb.read_datasets(project)
    prog = nb.read_progress(project)
    topic = title or meta.get("topic") or project.name
    summ = man.get("summary") or {}
    L = [
        f"# {topic}", "",
        f"Topic: {meta.get('topic', project.name)} · Date: {date.today().isoformat()} · BioFlow {__version__} · "
        f"Imported manifest: `import_manifest.json`", "",
        "## Summary",
        "<!-- AGENT: 3–5 sentences: question, data, main findings from legacy results/tables and legacy_notes, implication. -->",
        "",
        "## 1. Background",
        "<!-- AGENT: short, summarize background from literature/legacy_notes and cite verified PMID/DOI. -->",
        "",
        "## 2. Data", "",
        "| Dataset | Modality | Organism | Source | Notes |",
        "|---|---|---|---|---|",
    ]
    for d in datasets:
        L.append(f"| {d.get('id')} | {d.get('modality', '')} | {d.get('organism', '')} | "
                 f"{d.get('source', '')} | {d.get('notes', '')} |")
    if not datasets:
        L.append(f"| {man.get('dataset', project.name)} | mixed | | legacy_import | {man.get('source_root', '')} |")
    L += [
        "", "## 3. Methods", "",
        f"- Imported from legacy directory `{man.get('source_root', '')}` "
        f"({summ.get('copied_count', 0)} lightweight files copied; "
        f"{summ.get('pointer_count', 0)} pointer files totaling {summ.get('pointer_mb', 0)} MB kept external).",
    ]
    if man.get("baidu_archive"):
        L.append(f"- Baidu Netdisk archive root: `{man['baidu_archive']}`.")
    for ds_id, rows in (prog.get("datasets") or {}).items():
        for r in rows:
            if r.get("status") == "done":
                L.append(f"- {ds_id} · {r['step']} ({r['label']}): {r.get('method', '')} — {r.get('note', '')}")
    L += [
        "<!-- AGENT: summarize statistical methods and exact thresholds from literature/legacy_notes and legacy_scripts/. -->",
        "", "## 4. Results", "",
        "<!-- AGENT: synthesize key results from results/tables/ and literature/legacy_notes/; every number must exist in results/tables/. -->",
        "",
    ]
    figs = sorted((project / "results" / "figures").glob("*.png")) if (project / "results" / "figures").exists() else []
    for idx, fig in enumerate(figs, 1):
        cap = fig.with_suffix(".caption.md")
        cap_txt = cap.read_text(encoding="utf-8").strip() if cap.exists() else fig.stem
        L += [f"![Figure {idx}](../results/figures/{fig.name})", "", f"*Figure {idx}.* {cap_txt}", ""]
    L += [
        "## 5. Key findings and candidate targets", "",
        "| Rank | Gene / pathway / cell state | Evidence | Strength |",
        "|---|---|---|---|",
        "<!-- AGENT: summarize top genes/pathways from imported DE and enrichment tables. -->", "",
        "## 6. Limitations",
        "<!-- AGENT: note sample size, method caveats, and any external pointer-only objects. -->", "",
        "## 7. Suggested next steps",
        "<!-- AGENT: follow-up experiments or BioFlow sub-topics. -->", "",
        "## Decision log", "",
        decisions.report_section(project) or "_No decisions recorded._", "",
        "## References",
        "<!-- AGENT: numbered, verified (PMID or DOI); unverified marked UNVERIFIED. -->", "",
    ]
    out = project / "report" / "report.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists() and "<!-- AGENT" not in out.read_text(encoding="utf-8"):
        out = out.with_name("report.draft.md")
    out.write_text("\n".join(L) + "\n", encoding="utf-8")
    return out


def draft_report(project, title: str | None = None) -> Path:
    from . import quality
    from .plan import contrast_blocks, load

    project = Path(project)
    sums = {p.stem: json.loads(p.read_text(encoding="utf-8"))
            for p in sorted((project / "results" / "summary").glob("*.json"))}
    if not sums and (project / "import_manifest.json").exists():
        return _draft_imported_report(project, title)
    plan = load(project)
    blocks = [quality.effective_dataset(project, d, sums.get(d["id"])) for d in contrast_blocks(plan) if d["id"] in sums]
    L = [f"# {title or plan.get('topic', project.name)}", "",
         f"Topic: {plan.get('topic')} · Date: {date.today().isoformat()} · BioFlow {__version__} · "
         f"Run manifest: `results/run_manifest.json`", "",
         "## Summary", "<!-- AGENT: 3–5 sentences: question, data, main finding with its numbers, implication. -->", "",
         "## 1. Background",
         "<!-- AGENT: short, every claim cited from literature/papers.json (verified PMID or DOI). State the gap. -->", "",
         "## 2. Data", "",
         "| Dataset | Modality | Organism | Groups (n biological replicates) | After QC (cells, spots or genes) | Excluded |",
         "|---|---|---|---|---|---|"]
    for d in blocks:
        s = sums[d["id"]]
        conds = [x["condition"] for x in d["samples"]]
        groups = ", ".join(f"{k} {conds.count(k)}" for k in dict.fromkeys(conds))
        n = s.get("n_cells") or s.get("n_spots")
        n = (f"{s['n_genes']:,} genes" if d["recipe"] == "bulk_condition" else
             f"{s['n_features']:,} {'proteins' if d['modality'] == 'proteomics' else 'metabolites'}"
             if d["recipe"] == "omics_condition" else f"{n:,}")
        exc = "; ".join(f"{e['sample']} ({e['reason']})" for e in d.get("excluded", [])) or "none"
        L.append(f"| [{d['gse']}]({source_url(d['gse'])}) "
                 f"{d['id']} | {d['modality']} | {d.get('organism', '')} | {groups} | {n} | {exc} |")
    L += ["", "## 3. Methods", ""]
    seen = set()
    for d in blocks:
        p = d["params"]
        if d.get("steps"):  # cards the plan's rules picked (or the user switched to)
            cards = [st["card"] for st in d["steps"] if st["card"]]
        else:  # older plans
            cards = [c for c in STEP_CARDS[d["recipe"]]
                     if not (c == "harmony_integration" and p.get("integrate") != "harmony")
                     and not (c == "doublet_scrublet" and not p.get("doublets", True))
                     and not (c == "pseudobulk_deseq2" and p.get("de") is None)]
        for st in d.get("steps") or []:
            if st.get("card") == "adhoc":
                sname = st.get("step", "step")
                L.append(f"- {d['modality']}: step `{sname}` used temporary ad-hoc code (unverified) "
                         f"in `adhoc/{sname}/run.py`.")
        for cid in cards:
            if cid == "adhoc":
                continue
            if cid not in METHOD_TEXT:
                L.append(f"- {d['modality']}: card `{cid}`{_cite(cid)}.")
                continue
            key = (cid, d["modality"])
            if key in seen:
                continue
            seen.add(key)
            qc = p.get("qc") or {}
            ann = p.get("annotation") or p.get("domains") or {}
            mt = qc.get("max_pct_mt", "auto")  # the card default since v0.17.1
            mt = ("median + 3 MAD of all cells, clipped to 10–50%" if mt == "auto" else f"{mt}%")
            summ = sums.get(d["id"], {})
            gs = (p.get("enrichment") or {}).get("gene_sets", "hallmark")
            text = METHOD_TEXT[cid].format(nmads=qc.get("nmads", 5), max_pct_mt=mt,
                                           resolution=ann.get("resolution", 0.5),
                                           min_score=ann.get("min_score", 0.5),
                                           group="cell type" if d["recipe"] == "sc_condition"
                                           else "spatial group",
                                           min_count=qc.get("min_count", 10),
                                           design=summ.get("design") or "~ condition",
                                           gene_sets=_genesets_label(
                                               gs, full=True, sha=_recorded_geneset_sha(project, gs, d.get("id")),
                                           ),
                                           reference=(p.get("deconvolution") or {}).get("reference"),
                                           min_valid_pct=round(100 * qc.get("min_valid", 0.7 if d["modality"] ==
                                                                             "proteomics" else 0.8)),
                                           max_rsd_pct=round(100 * qc.get("max_rsd", 0.3)),
                                           impute={"minprob": "MinProb (draws around the 1st percentile of each "
                                                              "sample)", "halfmin": "half of each feature's minimum"}
                                           .get((p.get("impute") or {}).get("method"), "MinProb"))
            L.append(f"- {d['modality']}: {text}{_cite(cid)}. Card `{cid}`.")
    man = project / "results" / "run_manifest.json"
    if man.exists():
        m = json.loads(man.read_text(encoding="utf-8"))
        pk = m.get("packages") or {}
        if pk:
            L.append("- Software: " + ", ".join(f"{k} {v}" for k, v in pk.items()) + f"; seed {m.get('seed')}.")
        code = m.get("code") or {}
        if m.get("run_id"):  # bioflow.provenance: exact environment and lineage of this run
            L.append(f"- Reproducibility: run `{m['run_id']}` (BioFlow {code.get('bioflow', '')}"
                     + (f", commit {str(code['commit'])[:8]}" if code.get("commit") else "")
                     + f"); pinned packages in `results/runs/{m['run_id']}/requirements.txt`, inputs with "
                     "sha256 checksums and per-file lineage in the same folder.")
    L.append("- Statistical unit: the biological sample (animal, donor or section); cell-level P values "
             "are not used for condition claims.")
    L += ["", "## 4. Results", ""]
    for d in blocks:
        s, nums = sums[d["id"]], []
        L += {"sc_condition": _sc_results, "spatial_condition": _spatial_results,
              "bulk_condition": _bulk_results, "omics_condition": _omics_results}[d["recipe"]](project, d, s, nums)
        fig = project / "results" / "figures" / f"Figure_{d['id']}.png"
        if fig.exists():
            cap = fig.with_suffix(".caption.md")
            L += ["", f"![Figure {d['id']}](../results/figures/{fig.name})", "",
                  f"*Figure {d['id']}.* " + (cap.read_text(encoding="utf-8").strip() if cap.exists() else "")]
        L.append("")
        _numbers_table(project, d["id"], nums)
    L += ["## 5. Key findings and candidate targets", ""]
    from . import conclusions as cc
    cres = cc.check(project) if cc.load(project) else None
    if cres and cres["cards"]:
        L += ["Each finding scored against every DE table (`bioflow report conclude`, conclusion cards):", "",
              cc.markdown(cres).rstrip(), "",
              "<!-- AGENT: write strong and moderate findings as results, weak ones as trends only; explain mixed ones; "
              "drop contradicted ones. Then rank candidate targets and check druggability with ChEMBL / Open Targets. -->",
              ""]
    else:
        L += ["| Rank | Gene / pathway / cell state | Evidence across datasets | Strength | Druggable / docking ready |",
              "|---|---|---|---|---|",
              "<!-- AGENT: write each finding into conclusions.yaml and run `bioflow report conclude`; rank from the DE tables "
              "above; check druggability with ChEMBL / Open Targets. -->", ""]
    L += ["## 6. Limitations", ""]
    for d in blocks:
        s = sums[d["id"]]
        reps = s.get("replicates") or s.get("sections") or {}
        if reps and min(reps.values()) < 3:
            L.append(f"- {d['id']}: {min(reps.values())} replicates in the smallest group; DE is exploratory.")
        if d.get("excluded"):
            L.append(f"- {d['id']}: {len(d['excluded'])} samples excluded (no per-sample processed files).")
        if s.get("clusters_follow_condition"):
            L.append(f"- {d['id']}: expression clusters follow the condition, so they are not anatomical domains.")
        qcf = project / "results" / "tables" / d["id"] / "qc_summary.csv"
        if d["recipe"] in ("bulk_condition", "omics_condition"):
            if s.get("de", {}).get("mostly_imputed"):
                L.append(f"- {d['id']}: {s['de']['mostly_imputed']} hits rest mostly on imputed values; check "
                         "`pct_imputed_*` in de.csv before calling them changed.")
            if s.get("flagged"):
                L.append(f"- {d['id']}: QC flagged {', '.join(s['flagged'])}; kept unless you chose otherwise.")
            if s.get("deconvolution"):
                L.append(f"- {d['id']}: cell-type fractions are mRNA shares estimated from a single-cell "
                         "signature, not counted cells.")
        elif qcf.exists():
            q = pd.read_csv(qcf)
            if "flag" in q:
                for r in q[q["flag"].fillna("") != ""].itertuples():
                    L.append(f"- {d['id']}: sample {r.sample} {r.flag.removeprefix('check: ')} "
                             f"(median mt {r.median_pct_mt}%, cap {r.max_pct_mt_used}%, "
                             f"{r.n_cells_before} → {r.n_cells_after} cells).")
    from . import gate, quality
    L += gate.limitations(project)  # warnings from the result checks before each figure
    if any(st.get("card") == "adhoc" for d in blocks for st in d.get("steps") or []):
        L.append("- Temporary ad-hoc code (unverified) was used for one or more steps; promote to a benchmarked card before reuse.")
    if any(d["recipe"] in ("sc_condition", "spatial_condition") for d in blocks):
        L.append("- Cell types are named from marker scores; check `cluster_annotation.csv` before strong claims.")
    att = quality.attempts_report_section(project)
    if att:
        L += ["", *att]
    L += [
          "<!-- AGENT: model mismatch, technical caveats, what was not tested. -->", "",
          "## 7. Suggested next steps",
          "<!-- AGENT: wet-lab validation, more datasets, follow-up analyses (deconvolution, CCC). -->", "",
          "## Decision log",
          "Choices made during the analysis: automatic ones (from rules and the data), ones made "
          "and reported to the user, and ones the user decided.", "",
          decisions.report_section(project) or "_No decisions recorded._", "",
          "## References", "<!-- AGENT: numbered, verified (PMID or DOI); unverified marked UNVERIFIED. -->", ""]
    for d in blocks:
        L.append(f"- {d['gse']}: {source_url(d['gse'])}")
    meta_path = project / "results/tables/_synthesis/meta_de.csv"
    if meta_path.exists():
        meta = pd.read_csv(meta_path)
        n = int(meta["padj"].lt(0.05).sum())
        _numbers_table(project, "_synthesis", [("pooled significant", n), ("pooled tested", len(meta))])
        idx = L.index("## References")
        L[idx:idx] = [
            "## Cross-cohort synthesis",
            "",
            f"Across matched contrasts, {n} of {len(meta)} pooled gene tests met BH FDR < 0.05. "
            "Study counts, direction agreement and heterogeneity are recorded in meta_de.csv.",
            "",
        ]
    waiting = [q for q in decisions.pending(project)]
    if waiting:
        L.insert(2, "> **Waiting for decisions:** " + "; ".join(f"{q.get('dataset') or ''} {q['title']}"
                                                              for q in waiting) + "\n")
    out = project / "report" / "report.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    if out.exists() and "<!-- AGENT" not in out.read_text(encoding="utf-8"):
        out = out.with_name("report.draft.md")  # never overwrite a report the agent finished
    out.write_text("\n".join(L) + "\n", encoding="utf-8")
    return out


def todo_markers(report) -> list[str]:
    """AGENT placeholders still open in a report."""
    return re.findall(r"<!-- AGENT: (.*?) -->", Path(report).read_text(encoding="utf-8"))


def export(project, to: str = "docx", report=None, style: str = "vancouver") -> Path:
    """report.md -> docx / pdf / html with pandoc (figures embedded)."""
    project = Path(project)
    src = Path(report or project / "report" / "report.md")
    if not shutil.which("pandoc"):
        raise RuntimeError("pandoc not found; on Colab: !apt-get -qq install pandoc")
    out = src.with_suffix(f".{to}")
    cmd = ["pandoc", src.name, "-o", out.name, "--resource-path", str(src.parent)]
    if to == "pdf":
        eng = next((e for e in ("xelatex", "wkhtmltopdf", "weasyprint") if shutil.which(e)), None)
        if eng is None:
            raise RuntimeError("no PDF engine; export docx or html instead")
        cmd += ["--pdf-engine", eng]
    if to == "html":
        cmd += ["--embed-resources", "--standalone"]
    text = src.read_text(encoding="utf-8")
    if refs.CITE.search(text):  # [@key] citations -> [n] and a numbered reference list
        text = refs.render(text, refs.library(project), style)
    with tempfile.NamedTemporaryFile(
        mode="w",
        encoding="utf-8",
        dir=src.parent,
        prefix=f".{src.stem}.export.",
        suffix=".md",
        delete=False,
    ) as fh:
        # Drop agent placeholders from a unique temp file rather than mutating report.md.
        fh.write(re.sub(r"<!-- (?:AGENT|refs): .*? -->\n?", "", text))
        tmp = Path(fh.name)
    cmd[1] = tmp.name
    try:
        res = subprocess.run(cmd, cwd=src.parent, capture_output=True, text=True)
    finally:
        tmp.unlink(missing_ok=True)
    if res.returncode != 0:
        detail = (res.stderr or res.stdout or "").strip()
        if len(detail) > 400:
            detail = detail[-400:]
        raise RuntimeError(f"pandoc export failed ({res.returncode})" + (f": {detail}" if detail else ""))
    return out
