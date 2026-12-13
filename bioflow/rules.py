"""Method selection rules: one default card per step, switched by features of the data.

`choose(features, recipe)` returns the plan's `steps`: for every step the card picked, why,
and the alternatives the user can switch to (in plan.yaml or by clicking the step in the
notebook). Rules are plain data in RULES so every agent applies the same ones.

Features (from bioflow.geo / the sample sheet): modality, n_samples, min_reps (smallest
group), n_batches, batch_confounded (each batch holds one condition), est_cells, gpu, organism.
"""
from __future__ import annotations

# DE needs >= 3 biological replicates per group to be the default (user rule 2026-11-28);
# with 2 it is offered as an exploratory alternative, with 1 it is not offered.
MIN_REPS_DE = 3
SCVI_MIN_CELLS = 50_000  # above this, and with a GPU, scVI is the default integration
LARGE_COHORT = 8  # per group; Li et al. 2022: rank tests keep FDR where count models inflate it
ENRICH_ORGANISMS = ("homo sapiens", "mus musculus", "human", "mouse", "rattus norvegicus", "rat")


def _step(step, card, why, alternatives=()):
    out = {"step": step, "card": card, "why": why,
           "alternatives": [{"card": c, "when": w} for c, w in alternatives]}
    from . import bench
    b = bench.short(card)
    if b:  # the card's latest score on data with a known answer (bioflow.bench), shown with the plan
        out["benchmark"] = b
    return out


def _de(f, unit, group_word):
    if f["min_reps"] >= MIN_REPS_DE:
        return _step("de", "pseudobulk_deseq2",
                     f"{f['min_reps']}+ {unit} per group: pseudobulk DESeq2 per {group_word}, {unit} as replicates",
                     [(None, "descriptive only")])
    if f["min_reps"] == 2:
        return _step("de", None,
                     f"only 2 {unit} in the smallest group (< {MIN_REPS_DE}): descriptive comparison, no test",
                     [("pseudobulk_deseq2", "exploratory DE with 2 vs 2, labelled exploratory")])
    return _step("de", None, f"{f['min_reps']} {unit} in the smallest group: descriptive only")


def choose(f: dict, recipe: str) -> list[dict]:
    steps = []
    if recipe == "sc_condition":
        sn = f["modality"] == "snRNA-seq"
        steps.append(_step("qc", "qc_mad_filtering",
                           "per-sample MAD on counts, genes, top-20 share; mt cap "
                           + ("5 % (nuclei)" if sn else "from the data (median + 3 MAD, 10–50 %)")))
        steps.append(_step("doublets", "doublet_scrublet", "droplet data: Scrublet per sample (benchmark: flags about 1 in 5 doublets, so removal is partial)",
                           [("doublet_scdblfinder", "higher heterotypic doublet recall via Bioconductor scDblFinder (R)"),
                            (None, "skip (plate-based or already filtered)")]))
        steps.append(_step("normalize", "normalize_hvg_pca", "log-normalize, seurat_v3 HVGs per sample, PCA"))
        accel = str(f.get("accel") or ("cuda" if f.get("gpu") else "cpu")).lower()
        has_scvi_accel = bool(f.get("gpu")) or accel == "cuda" or (accel == "tpu" and bool(f.get("tpu_xla", True)))
        if f["n_batches"] <= 1:
            steps.append(_step("integration", None, "one batch: no integration",
                               [("harmony_integration", "if samples still separate by sample in the UMAP")]))
        elif f.get("batch_confounded"):
            steps.append(_step("integration", None,
                               "each batch holds one condition: integrating would remove the condition "
                               "effect too (decision logged)",
                               [("harmony_integration", "only if the user accepts losing the condition signal")]))
        elif has_scvi_accel and f.get("est_cells", 0) >= SCVI_MIN_CELLS:
            accel_label = "TPU" if accel == "tpu" else "GPU"
            steps.append(_step("integration", "scvi_integration",
                               f"{f['n_batches']} batches, ~{f['est_cells']:,} cells and a {accel_label}: scVI",
                               [("harmony_integration", "faster, CPU")]))
        else:
            steps.append(_step("integration", "harmony_integration",
                               f"{f['n_batches']} batches: Harmony on PCA",
                               [("scvi_integration", "large data with a GPU or TPU (scvi-tools[tpu])")]))
        steps.append(_step("annotation", "leiden_marker_annotation",
                           "Leiden clusters named by marker scores from plan markers",
                           [("celltypist_reference_annotation", "human data with a matching CellTypist model")]))
        steps.append(_de(f, "samples", "cell type"))
    elif recipe == "spatial_condition":
        steps.append(_step("qc", "qc_mad_filtering", "per-section MAD; mt cap from the data"))
        steps.append(_step("normalize", "normalize_hvg_pca", "log-normalize, HVGs, PCA"))
        steps.append(_step("domains", "leiden_marker_annotation", "expression clusters named by marker programs",
                           [("banksy_spatial_domains", "spatially informed niche/domain segmentation (Visium HD, Xenium, CosMx)")]))
        steps.append(_step("stats", "squidpy_spatial_stats", "neighbourhood enrichment per section"))
        steps.append(_step("deconvolution", None, "not by default (needs a matched sc reference and a CUDA GPU)",
                           [("cell2location_deconvolution", "with a same-organism sc dataset in the plan and a CUDA GPU")]))
        steps.append(_de(f, "sections", "cluster or gradient tertile"))
    elif recipe == "bulk_condition":
        steps += _bulk_steps(f)
    elif recipe == "omics_condition":
        steps += _omics_steps(f)
    if recipe in ("sc_condition", "spatial_condition"):
        reps = f["min_reps"]
        steps.append(_step("composition", "composition_clr_limma" if reps >= 3 else None,
                           f"{reps} independent samples per group for relative composition",
                           [("composition_clr_limma", "exploratory at two replicates")] if reps == 2 else []))
        org_norm = str(f.get("organism") or "").split("(")[0].lower().strip()
        if card_for(steps, "de") and org_norm in ENRICH_ORGANISMS:
            steps.extend(st for st in _bulk_steps(f) if st["step"] in ("enrichment", "activity"))
    return steps


def _bulk_steps(f: dict) -> list[dict]:
    steps = [_step("qc", "bulk_qc_filter",
                   "raw counts: depth, detected genes, correlation and PCA per sample; edgeR-style "
                   "expression filter; flagged samples are reported, not dropped")]
    covariate = f["n_batches"] > 1 and not f.get("batch_confounded")
    design = "~ batch + condition" if covariate else "~ condition"
    if f["min_reps"] >= MIN_REPS_DE:
        alts = [
            ("bulk_edger_qlf", "edgeR quasi-likelihood F-test (R edgeR)"),
            ("bulk_wilcoxon", f"human cohort with >= {LARGE_COHORT} per group (Li et al. 2022)"),
        ]
        why = f"{f['min_reps']}+ samples per group: PyDESeq2, design {design}"
        if f["min_reps"] >= LARGE_COHORT and not covariate:
            why += (f"; with {f['min_reps']} per group a rank test is offered if these are human donors, "
                    "not lab animals")
        steps.append(_step("de", "bulk_deseq2", why, alts))
    elif f["min_reps"] == 2:
        steps.append(_step("de", None, f"only 2 samples in the smallest group (< {MIN_REPS_DE}): descriptive "
                                       "fold changes, no test",
                           [("bulk_deseq2", "exploratory DE with 2 vs 2, labelled exploratory"),
                            ("bulk_edger_qlf", "exploratory edgeR QLF with 2 vs 2")]))
    else:
        steps.append(_step("de", None, f"{f['min_reps']} sample in the smallest group: descriptive only"))
    org_base = str(f.get("organism") or "").strip().lower().split("(")[0].strip()
    known = org_base in ENRICH_ORGANISMS or not org_base
    if known:
        steps.append(_step("enrichment", "gsea_prerank", "pre-ranked GSEA of the Wald statistic on MSigDB Hallmark",
                           [(None, "skip")]))
        act_alts = [(None, "skip")]
        if f.get("modality") in ("bulk", "bulk RNA-seq", "proteomics"):
            act_alts.insert(
                0,
                ("netbid2_driver_activity",
                 "sample-level TF/SIG hidden driver activity with a context-specific interactome (SJARACNe / TCGA / GTEx)"),
            )
        steps.append(_step("activity", "tf_pathway_activity",
                           "TF (CollecTRI) and pathway (PROGENy) activity from the same statistic",
                           act_alts))
    else:
        steps.append(_step("enrichment", None, f"no curated gene sets for {f.get('organism')}",
                           [("gsea_prerank", "with gene sets given in the plan")]))
    if f.get("sc_reference"):
        steps.append(_step("deconvolution", "bulk_deconvolution_music",
                           f"same-organism single-cell dataset {f['sc_reference']} in the plan: MuSiC on its "
                           "cells and subjects, fractions per sample",
                           [("bulk_deconvolution_nnls", "NNLS on a cell-type signature (BioFlow baseline; also takes "
                             "a signature table or a one-subject reference)"), (None, "skip")]))
    else:
        steps.append(_step("deconvolution", None, "no matched single-cell reference in the plan",
                           [("bulk_deconvolution_music", "after adding an annotated sc dataset of the same tissue")]))
    if f.get("has_survival"):
        steps.append(_step("survival", "survival_cox_km",
                           "follow-up time and event status available: Kaplan-Meier + multivariable Cox PH",
                           [(None, "skip")]))
    return steps


def _omics_steps(f: dict) -> list[dict]:
    prot = f["modality"] == "proteomics"
    steps = [_step("qc", "prot_qc_normalize" if prot else "metab_qc_normalize",
                   "log2, valid values in >= 70 % of a group, median centering" if prot else
                   "pooled-QC RSD <= 30 %, 80 % rule, PQN, log2"),
             _step("impute", "impute_left_censored",
                   ("MinProb" if prot else "half-minimum") + ": missing values are mostly below detection",
                   [(None, "no imputation: features with gaps are fit on observed samples")])]
    if f["min_reps"] >= 2:
        why = f"{f['min_reps']}+ samples per group: limma moderated t (variance shared across features)"
        if f["min_reps"] == 2:
            why += "; 2 per group is exploratory"
        steps.append(_step("de", "limma_moderated_t", why,
                           [("bulk_wilcoxon", f"human cohort with >= {LARGE_COHORT} per group")]))
    else:
        steps.append(_step("de", None, "one sample in a group: descriptive fold changes only"))
    if prot:
        steps.append(_step("enrichment", "gsea_prerank", "pre-ranked GSEA of the moderated t on MSigDB Hallmark",
                           [("ora_hypergeom", "hits only, with plan gene sets"), (None, "skip")]))
    else:
        steps.append(_step("enrichment", "ora_hypergeom" if f.get("has_sets") else None,
                           "pathway over-representation against the measured metabolites" if f.get("has_sets")
                           else "no metabolite pathway sets in the plan yet (enrichment.sets)",
                           [("ora_hypergeom", "after adding pathway sets mapped to the metabolite ids")]))
    if f.get("has_survival"):
        steps.append(_step("survival", "survival_cox_km",
                           "follow-up time and event status available: Kaplan-Meier + multivariable Cox PH",
                           [(None, "skip")]))
    return steps


def features(sheet_rows: list[dict], modality: str, gpu: bool = False, est_cells: int = 0,
             organism: str | None = None, sc_reference: str | None = None,
             accel: str | None = None) -> dict:
    conds = [r["condition"] for r in sheet_rows]
    groups = {c: conds.count(c) for c in dict.fromkeys(conds)}
    batches = {}
    for r in sheet_rows:
        batches.setdefault(r.get("batch") or "_", set()).add(r["condition"])
    confounded = len(batches) > 1 and all(len(v) == 1 for v in batches.values()) and len(groups) > 1
    eff_accel = accel or ("cuda" if gpu else "cpu")
    return {"modality": modality, "n_samples": len(sheet_rows), "groups": groups,
            "min_reps": min(groups.values()) if groups else 0, "n_batches": len(batches),
            "batch_confounded": confounded, "gpu": bool(gpu or eff_accel == "cuda"), "accel": eff_accel,
            "est_cells": est_cells, "organism": organism, "sc_reference": sc_reference}


def card_for(steps: list[dict], step: str, default=None):
    """The card a plan's steps list picked for `step` (None = skipped)."""
    for s in steps or []:
        if isinstance(s, dict) and s.get("step") == step:
            return s.get("card")
    return default


LAYER_RECIPES = ("bulk_condition", "omics_condition")


def joint_steps(datasets: list[dict]) -> list[dict]:
    """Steps across datasets (plan.yaml `joint`), for two or more bulk / protein / metabolite layers with
    a DE test each. Empty when the plan has fewer: one layer has nothing to compare with."""
    layers = [d for d in datasets if d.get("recipe") in LAYER_RECIPES and card_for(d.get("steps"), "de")]
    pairs = [(a["id"], b["id"]) for i, a in enumerate(layers) for b in layers[i + 1:]
             if a["modality"] != b["modality"]
             and (a.get("organism") == b.get("organism") or not a.get("organism") or not b.get("organism"))]
    if not pairs:
        return []
    names = {d["id"]: {str(s.get("sample")) for s in d.get("samples") or [] if not s.get("excluded")}
             for d in layers}
    matched = [(a, b) for a, b in pairs if len(names[a] & names[b]) >= 3]
    steps = [_step("concordance", "multiomics_concordance",
                   f"{len(pairs)} pair(s) of layers ({', '.join(a + ' vs ' + b for a, b in pairs)}): "
                   "do fold changes agree in direction across layers for the same contrast",
                   [(None, "skip")])]
    if matched:
        steps.append(_step("joint_pca", "multiomics_joint_pca",
                           f"{len(matched)} pair(s) share >= 3 sample names: block-balanced joint PCA with an "
                           "RV permutation test", [(None, "skip")]))
    else:
        steps.append(_step("joint_pca", None, "the layers share fewer than 3 sample names",
                           [("multiomics_joint_pca", "when the layers come from the same animals: give "
                                                     "joint.params.joint_pca.sample_map")]))
    steps.append(_step("targets", "target_prioritization",
                       "candidate targets ranked by the DE of the RNA (or first) layer plus agreement in the "
                       "other layers; hypotheses for follow-up, not validated targets", [(None, "skip")]))
    steps.append(_step("docking", None, "needs prepared receptor and ligand structures and a pocket box",
                       [("vina_structure_docking", "after adding joint.params.docking: receptor, ligand "
                                                   "(.pdbqt), center and box (angstroms)")]))
    return steps
