"""plan.yaml: the one executable analysis plan of a project, shared by every agent.

    python -m bioflow plan <project> --gse GSE1 GSE2 --organism "Mus musculus"   # draft
    python -m bioflow plan <project> --check                                    # validate
    python -m bioflow run <project> [--only ID] [--quick]                       # execute

draft() profiles each series (bioflow.geo), keeps the modalities that a bioflow.io reader opens,
and writes one dataset block per (series, modality) with its sample sheet, contrast and the
recipe defaults. The agent then fills what only it can judge (marker sets for the tissue,
which samples to drop, a gradient for spatial data) and the user approves the plan.
"""
from __future__ import annotations

from pathlib import Path
import re

import yaml

from . import decisions, geo, rules

RECIPE_FOR = {"scRNA-seq": "sc_condition", "snRNA-seq": "sc_condition", "spatial": "spatial_condition",
              "bulk RNA-seq": "bulk_condition", "proteomics": "omics_condition",
              "metabolomics": "omics_condition"}

SC_DEFAULTS = {
    "qc": {"nmads": 5, "max_pct_mt": "auto"},
    "doublets": True,
    "normalize": {},
    "annotation": {"markers": "TODO: dict {cell type: [genes]} or library:<id>",
                   "resolution": 0.8, "min_score": 0.2},
    "de": {"min_reps": 2, "exclude": ["Unassigned"]},
}
SN_OVERRIDES = {"qc": {"nmads": 5, "max_pct_mt": 5.0}}
SPATIAL_DEFAULTS = {
    "qc": {"nmads": 5, "max_pct_mt": "auto"},
    "normalize": {},
    "domains": {"markers": "TODO: dict {domain or program: [genes]}", "resolution": 0.5,
                "min_score": 0.1},
    "stats": {"n_perms": 100},
    "gradient": None,  # e.g. {high: Pericentral, low: Periportal, readout: Stress/injury, name: zonation}
    "signature_from": None,  # an sc dataset id: score its most responsive cell type's up genes
    "de": {"min_reps": 2, "min_cells": 20},
}

BULK_DEFAULTS = {
    "qc": {"min_count": 10, "min_total_count": 15},
    "de": {"covariates": []},  # ["batch"] when batches hold both conditions
    "enrichment": {"gene_sets": "hallmark"},  # or {set name: [genes]}
    "activity": {"tf_net": "collectri", "pathway_net": "progeny"},
    "deconvolution": {"reference": None},  # an sc dataset id of the same tissue and organism
}
OMICS_DEFAULTS = {
    "qc": {},  # proteomics: min_valid 0.7; metabolomics: max_rsd 0.3, min_valid 0.8
    "impute": {},  # method minprob (proteomics) / halfmin (metabolomics) is set from the modality
    "de": {"covariates": []},
    "enrichment": {},  # proteomics: {gene_sets: hallmark}; metabolomics: {sets: {pathway: [metabolites]}}
}
OBJECTIVE_TIERS = ("tier_a", "tier_b", "tier_c")
COGNITIVE_DIMS = (
    "control",
    "causality",
    "tail_extreme",
    "lagrangian_time",
    "competing_threshold",
    "designed_system",
    "spatial_geometry",
    "cross_domain_iso",
    "ai_paradigm",
)
COUNTS_NOTE = {"ncbi": "raw counts: GEO NCBI-generated (HISAT2 + featureCounts, one pipeline for all series)",
               "series": "raw counts: the authors' series-level table (check it holds raw counts)",
               "per_sample": "raw counts: one counts file per sample"}


def plan_path(project) -> Path:
    return Path(project) / "plan.yaml"


def _dataset_block(prof, modality: str, gpu: bool = False) -> dict:
    g = prof.groups[modality]
    sheet = geo.samplesheet(prof, modality)
    levels = sorted(sheet["condition"].unique())
    short = {lv: geo.short_label(lv) for lv in levels}
    ref = geo.guess_reference(levels)
    treated = [lv for lv in levels if lv != ref]
    defaults = (SPATIAL_DEFAULTS if modality == "spatial" else BULK_DEFAULTS if modality == "bulk RNA-seq"
                else OMICS_DEFAULTS if modality in ("proteomics", "metabolomics") else SC_DEFAULTS)
    params = {k: (dict(v) if isinstance(v, dict) else v) for k, v in defaults.items()}
    if modality == "snRNA-seq":
        params.update(SN_OVERRIDES)
    rows = [{"condition": short[r.condition], "batch": r.batch} for r in sheet.itertuples()]
    feats = rules.features(rows, modality, gpu=gpu, organism=prof.organism)
    steps = rules.choose(feats, RECIPE_FOR[modality])
    notes = []
    if feats["batch_confounded"]:
        notes.append("each batch holds one condition: batch and condition cannot be separated")
    tag = {"scRNA-seq": "scRNA", "snRNA-seq": "snRNA", "spatial": "spatial",
           "bulk RNA-seq": "bulk", "proteomics": "prot", "metabolomics": "metab"}.get(modality, modality)
    extra, covs = {}, {}
    if modality in ("proteomics", "metabolomics"):
        extra["table"] = g.get("table", {})
        if g.get("qc_samples"):
            extra["qc_samples"] = g["qc_samples"]
        params["impute"] = {"method": "minprob" if modality == "proteomics" else "halfmin"}
        if modality == "proteomics":
            params["enrichment"] = {"gene_sets": "hallmark"}
        else:
            params["enrichment"] = {"sets": None}
        covs = crossed_factors(g)
        params["de"]["covariates"] = list(covs) + (["batch"] if feats["n_batches"] > 1
                                                   and not feats["batch_confounded"] else [])
        for k in ("analyses",):
            if (extra["table"] or {}).get(k) and len(extra["table"][k]) > 1:
                notes.append("several analyses (e.g. ion modes); this block uses table.analysis, copy the "
                             "block for the others: " + "; ".join(extra["table"][k]))
        if g.get("design_from") == "column names":
            notes.append("no SDRF: conditions guessed from column names, check them")
    if modality == "bulk RNA-seq":
        extra["counts"] = g.get("counts", {})
        notes.append(COUNTS_NOTE.get(extra["counts"].get("source"), "raw counts: source unknown"))
        if feats["n_batches"] > 1 and not feats["batch_confounded"]:
            params["de"]["covariates"] = ["batch"]
        covs = crossed_factors(g)
        if covs:
            params["de"]["covariates"] = list(covs) + params["de"]["covariates"]
            notes.append("covariates crossed with the condition enter the DE design: " + ", ".join(covs))
            for st in steps:
                if st["card"] == "bulk_deseq2":
                    st["why"] = st["why"].replace("~ condition", "~ " + " + ".join([*covs, "condition"])) \
                        .replace("~ batch + condition", "~ " + " + ".join([*covs, "batch", "condition"]))
    if RECIPE_FOR[modality] in ("sc_condition", "spatial_condition"):
        covs = crossed_factors(g)
        batch = ["batch"] if feats["n_batches"] > 1 and not feats["batch_confounded"] else []
        params["de"]["covariates"] = list(dict.fromkeys([*covs, *batch]))
    return {
        "id": f"{prof.gse}_{tag}",
        "gse": prof.gse,
        "modality": modality,
        "recipe": RECIPE_FOR[modality],
        "title": prof.title,
        "organism": prof.organism,
        "score": g["score"],
        "why": g["why"],
        **({"leverage_score": g["leverage_score"], "leverage_tags": list(g.get("leverage_tags") or []),
            "quadrant": g.get("quadrant", "")} if "leverage_score" in g else {}),
        "contrast": {"key": "condition", "reference": short.get(ref) if ref else "TODO",
                     "treated": short[treated[0]] if len(treated) == 1 else "TODO"},
        "samples": [{"gsm": r.gsm, "sample": r.sample, "condition": short[r.condition],
                     "batch": r.batch or None, "reader": r.reader,
                     "files": [f for f in r.files.split(";") if f],
                     **({"covariates": {k: v[r.gsm] for k, v in covs.items()}} if covs else {}),
                     **({"column": r.column} if "column" in sheet else {})}
                    for r in sheet.itertuples()],
        **extra,
        "excluded": [{"gsm": r.gsm, "sample": r.sample, "reason": "no per-sample processed files"}
                     for r in g["_df"].itertuples() if not r.reader],
        "features": {k: feats[k] for k in ("n_samples", "groups", "min_reps", "n_batches", "batch_confounded")},
        "steps": steps,
        "params": params,
        "notes": notes,
    }


def draft(project, gses, organism: str | None = None, topic: str | None = None,
          modalities=("scRNA-seq", "snRNA-seq", "spatial", "bulk RNA-seq", "proteomics", "metabolomics"),
          cache=None, profiles=None,
          gpu: bool = True) -> Path:
    """Write plan.yaml from GEO profiles. Existing dataset blocks (by id) are kept as edited."""
    project = Path(project)
    old = load(project) if plan_path(project).exists() else {}
    kept = {d["id"]: d for d in old.get("datasets", [])}
    datasets, notes = [], []
    for gse in gses:
        if (profiles or {}).get(gse):
            prof = profiles[gse]
        elif gse.upper().startswith(("ST", "PXD", "E-MTAB-", "S-BSST", "TCGA-")):  # MWB, PRIDE, BioStudies, GDC
            from . import repos
            prof = repos.profile(gse, organism)
        else:
            prof = geo.profile(gse, organism=organism, cache=cache)
        for mod, g in prof.groups.items():
            if mod not in modalities:
                continue
            if not g["readers"]:
                hint = (" (raw reads only: align with nf-core/rnaseq, then add the counts table)"
                        if mod == "bulk RNA-seq" else "")
                notes.append(f"{gse} {mod}: {g['readiness']}, no per-sample files a reader opens{hint}")
                continue
            block = _dataset_block(prof, mod, gpu)
            datasets.append(kept.get(block["id"], block))
    _link_bulk_references(datasets, kept)
    for d in datasets:
        _plan_decisions(project, d)
    if datasets:
        sc_ids = [d["id"] for d in datasets if d["recipe"] == "sc_condition"]
        for d in datasets:
            if d["recipe"] == "spatial_condition" and d["params"].get("signature_from") is None:
                same = [i for i in sc_ids if i.startswith(d["gse"])]
                d["params"]["signature_from"] = (same or sc_ids or [None])[0]
    plan = {"topic": topic or old.get("topic") or project.name, "organism": organism or old.get("organism"),
            "seed": old.get("seed", 0), "status": "draft",
            "hypothesis": old.get("hypothesis", []),  # e.g. [{cell_type: Neutrophil, measure: fraction, direction: up}]
            "datasets": datasets, "skipped": notes}
    if old.get("design"):
        plan["design"] = old["design"]
    joint = old.get("joint") or ({"steps": rules.joint_steps(datasets), "params": {}}
                                 if rules.joint_steps(datasets) else None)
    if joint:  # steps across datasets (bioflow.recipes_joint), only with two or more omics layers
        plan["joint"] = joint
    plan_path(project).write_text(yaml.safe_dump(plan, sort_keys=False, allow_unicode=True, width=100),
                                  encoding="utf-8")
    return plan_path(project)


NOT_COVARIATE = ("sample", "replicate", "rep", "library", "lane", "title", "id")


def crossed_factors(g: dict) -> dict:
    """Other characteristics that vary and hold every condition in each of their levels (tissue,
    donor in a paired design, sex, time point): {safe name: {gsm: value}}. They belong in the design;
    a factor nested in the condition does not (it would be confounded)."""
    import re

    df = g["_df"]
    out = {}
    conds = set(df["condition"])
    for k in g.get("factors", {}):
        if k in (g.get("condition_key"), g.get("batch_key")) or any(n in k for n in NOT_COVARIATE):
            continue
        vals = df["characteristics"].map(lambda ch: ch.get(k, "NA"))
        levels = set(vals)
        if len(levels) < 2 or len(levels) >= len(df):
            continue
        if all(set(df.loc[vals == lv, "condition"]) == conds for lv in levels):
            out[re.sub(r"\W+", "_", k).strip("_")] = dict(zip(df["gsm"], vals))
    return out


def _link_bulk_references(datasets: list[dict], kept: dict) -> None:
    """A bulk block gets a deconvolution step when an sc block of the same organism exists."""
    sc = [d for d in datasets if d["recipe"] == "sc_condition"]
    for d in datasets:
        if d["recipe"] != "bulk_condition" or d["id"] in kept:
            continue
        ref = next((x for x in sc if x.get("organism") == d.get("organism")), None)
        if ref is None:
            continue
        rows = [{"condition": s["condition"], "batch": s.get("batch")} for s in d["samples"]]
        feats = rules.features(rows, d["modality"], organism=d.get("organism"), sc_reference=ref["id"])
        d["steps"] = rules.choose(feats, "bulk_condition")
        d["params"]["deconvolution"]["reference"] = ref["id"]


def _plan_decisions(project, d: dict) -> None:
    """Log the automatic method choices; ask the user when batch and condition coincide."""
    for st in d.get("steps", []):
        if st.get("card") == "adhoc":
            decisions.notify(project, f"{d['id']}:adhoc:{st['step']}",
                             f"Temporary ad-hoc code for {st['step']}",
                             st.get("why") or "No method card covers this step; outputs marked unverified.",
                             dataset=d["id"], step=st["step"])
            continue
        decisions.auto(project, f"{d['id']}:method:{st['step']}", f"{st['step']}: {st['card'] or 'skipped'}",
                       st["why"], dataset=d["id"], step=st["step"], chosen=st["card"] or "none")
    if (d.get("features") or {}).get("batch_confounded"):
        decisions.record(
            project, f"{d['id']}:batch_confounded", "ask",
            "Batch and condition coincide",
            "Every batch holds only one condition, so a condition difference cannot be told apart from "
            "a batch difference.", dataset=d["id"], step="design",
            options=[{"id": "proceed", "label": "Analyse without integration, report the caveat",
                      "consequence": "Condition results are labelled as possibly batch-driven."},
                     {"id": "integrate", "label": "Integrate batches anyway",
                      "consequence": "Batch correction will also remove much of the condition effect."},
                     {"id": "drop", "label": "Drop this dataset",
                      "consequence": "It stays in the ledger as excluded."}],
            recommended="proceed")


def load(project) -> dict:
    return yaml.safe_load(plan_path(project).read_text(encoding="utf-8")) or {}


def contrast_blocks(plan: dict) -> list[dict]:
    """Resolve named comparisons (`contrasts: [...]`) into independently addressable dataset blocks."""
    blocks = []
    seen = set()
    datasets = plan.get("datasets", [])
    if not isinstance(datasets, list):
        raise ValueError("datasets must be a list")
    for dataset in datasets:
        if not isinstance(dataset, dict) or not isinstance(dataset.get("id"), str) or not dataset["id"].strip():
            raise ValueError("each dataset needs a nonempty string id")
        for field in ("params", "counts", "table"):
            if dataset.get(field) is not None and not isinstance(dataset[field], dict):
                raise ValueError(f"{dataset['id']}: {field} must be a mapping")
        params = dataset.get("params") or {}
        for key in ("qc", "batch_correction", "normalize", "impute", "de", "annotation", "domains",
                    "deconvolution", "enrichment", "composition", "activity", "gradient", "stats",
                    "ml_biomarkers", "survival", "prognostic_model"):
            if params.get(key) is not None and not isinstance(params[key], dict):
                raise ValueError(f"{dataset['id']}: params.{key} must be a mapping")
        covariates = (params.get("de") or {}).get("covariates")
        if covariates is not None and not isinstance(covariates, (list, tuple)):
            raise ValueError(f"{dataset['id']}: params.de.covariates must be a list")
        comparisons = dataset.get("contrasts")
        if comparisons is None:
            entries = [dataset]
        else:
            if not isinstance(comparisons, list) or not comparisons:
                raise ValueError(f"{dataset.get('id', '?')}: contrasts must be a nonempty list")
            entries = []
            for c in comparisons:
                if not isinstance(c, dict) or not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", str(c.get("name") or "")):
                    raise ValueError(f"{dataset.get('id', '?')}: each contrast needs a safe, unique name")
                ckey = c.get("key") or "condition"
                if not c.get("treated") or not c.get("reference") or c["treated"] == c["reference"]:
                    raise ValueError(f"{dataset.get('id', '?')}: invalid condition key or levels in contrast {c['name']}")
                norm_c = {**c, "key": ckey}
                params_copy = dict(dataset.get("params") or {})
                if isinstance(params_copy.get("de"), dict) and "covariates" in params_copy["de"]:
                    params_copy["de"] = {
                        **params_copy["de"],
                        "covariates": [x for x in (params_copy["de"].get("covariates") or []) if x != ckey],
                    }
                block = {**dataset, "contrast": norm_c, "params": params_copy}
                if len(comparisons) > 1:
                    block.update(id=f"{dataset['id']}__{c['name']}", source_dataset=dataset["id"])
                entries.append(block)
        for block in entries:
            if block["id"] in seen:
                raise ValueError(f"duplicate dataset or contrast identifier: {block['id']}")
            seen.add(block["id"])
            blocks.append(block)
    return blocks


APPROVAL_ERROR = "plan status is not 'approved' (set it after the user agrees)"


def check(plan: dict, project=None, *, force=False) -> list[str]:
    """Problems that stop `bioflow run`. Empty list = runnable."""
    return checked_blocks(plan, project, force=force)[1]


def checked_blocks(plan: dict, project=None, *, force=False) -> tuple[list[dict], list[str]]:
    """Validate the same expanded blocks the runner will use."""
    if not isinstance(plan, dict):
        return [], ["plan must be a mapping"]
    out = []
    if project is not None:
        for q in decisions.pending(project):
            if q.get("step") == "design":
                out.append(f"{q.get('dataset')}: waiting for your decision: {q['title']}")
    if not force and plan.get("status") != "approved":
        out.append(APPROVAL_ERROR)
    try:
        blocks = contrast_blocks(plan)
    except ValueError as exc:
        return [], [*out, str(exc)]
    if not blocks:
        return [], [*out, "no datasets selected"]
    sc_ref_ids = {
        x["id"] for x in [*(plan.get("datasets") or []), *blocks] if x.get("recipe") == "sc_condition"
    }
    from . import methods
    from .execution import JOINT_CARDS, card_for, domain_step, resolve_spatial_domain_params_with_errors

    if plan.get("joint") is not None and not isinstance(plan["joint"], dict):
        return [], [*out, "joint must be a mapping"]
    checked_cards = {}
    for d in [*blocks, *([plan["joint"]] if plan.get("joint") else [])]:
        if d.get("steps") is not None and not isinstance(d["steps"], list):
            return [], [*out, f"{d.get('id', 'joint')}: steps must be a list"]
        if d.get("params") is not None and not isinstance(d["params"], dict):
            return [], [*out, f"{d.get('id', 'joint')}: params must be a mapping"]
        if d is plan.get("joint"):
            for key, value in (d.get("params") or {}).items():
                if key in JOINT_CARDS and value is not None and not isinstance(value, dict):
                    out.append(f"joint: params.{key} must be a mapping")
        seen_steps = set()
        for step in d.get("steps") or []:
            if (not isinstance(step, dict) or not isinstance(step.get("step"), str)
                    or not step["step"].strip() or "card" not in step):
                out.append(f"{d.get('id', 'joint')}: invalid step, expected step and card")
                continue
            name, card_id = step["step"], step["card"]
            where = f"{d.get('id', 'joint')}: {name}"
            if name in seen_steps:
                out.append(f"{where}: duplicate step")
            seen_steps.add(name)
            if card_id is not None and (not isinstance(card_id, str) or not card_id.strip()):
                out.append(f"{where}: expected a card id or null")
                continue
            if d is plan.get("joint") and card_id and JOINT_CARDS.get(name) != card_id:
                out.append(f"{where}: joint recipe cannot execute {card_id}")
                continue
            if card_id is None or card_id == "adhoc":
                continue
            try:
                if card_id not in checked_cards:
                    checked_cards[card_id] = methods.get(card_id)
                card = checked_cards[card_id]
            except (KeyError, ValueError) as exc:
                out.append(f"{where}: {exc}")
                continue
            if card["status"] == "draft":
                out.append(f"{where}: {card_id} is a draft")
    for d in blocks:
        i = d.get("id", "?")
        if d.get("recipe") in ("sc_condition", "spatial_condition"):
            required = domain_step(d) if d["recipe"] == "spatial_condition" else "annotation"
            if card_for(d, required) is None:
                out.append(f"{i}: the recipe requires {required}")
        c = d.get("contrast", {})
        if not isinstance(c, dict):
            out.append(f"{i}: contrast must be a mapping")
            continue
        key = c.get("key", "condition")
        samples = d.get("samples")
        if not isinstance(key, str) or not key:
            out.append(f"{i}: contrast.key must be a nonempty string")
            continue
        if not isinstance(samples, list) or any(
            not isinstance(s, dict) or (s.get("covariates") is not None and not isinstance(s["covariates"], dict))
            for s in samples
        ):
            out.append(f"{i}: samples must be a list of mappings with optional covariate mappings")
            continue
        active_samples = [s for s in samples if not s.get("excluded")]
        conds = [s.get(key, (s.get("covariates") or {}).get(key)) for s in active_samples]
        if any(x is None for x in conds):
            out.append(f"{i}: missing sample metadata for contrast key {key}")
            continue
        if c.get("reference") not in (None, "TODO") and c["reference"] == c.get("treated"):
            out.append(f"{i}: contrast.reference and contrast.treated must differ")
        for k in ("reference", "treated"):
            if c.get(k) in (None, "TODO"):
                out.append(f"{i}: contrast.{k} not set")
            elif c[k] not in conds:
                out.append(f"{i}: contrast.{k} '{c[k]}' is not a sample condition {sorted(set(map(str, conds)))}")
        p = d.get("params") or {}
        de_card = card_for(d, "de")
        for k in ("reference", "treated"):
            n = conds.count(c.get(k))
            if 0 < n < 2 and de_card:
                out.append(f"{i}: only {n} replicate for '{c[k]}'; DE needs >= 2 (set the de step's "
                           "card to null for a descriptive comparison)")
        if d.get("recipe") == "spatial_condition":
            resolved_dom, dom_errors = resolve_spatial_domain_params_with_errors(d)
            out.extend(dom_errors)
            if "annotation" in p or "domains" in p:
                blk = "domains" if "domains" in p else "annotation"
                m = resolved_dom.get("markers")
                if m is None or (isinstance(m, str) and m.strip().startswith("TODO")):
                    out.append(f"{i}: params.{blk}.markers not set")
                elif isinstance(m, dict):
                    if not any(genes for genes in m.values()):
                        out.append(f"{i}: params.{blk}.markers is empty")
                elif isinstance(m, str):
                    ms = m.strip()
                    if not (ms.startswith(("library:", "lib:")) or Path(ms).is_file()):
                        out.append(
                            f"{i}: params.{blk}.markers {m!r} must be a dict {{cell_type: [genes]}}, "
                            "a library:<id> ref, or an existing gene-set file"
                        )
                else:
                    out.append(f"{i}: params.{blk}.markers must be a dict, library:<id>, or file path")
        else:
            for blk in ("annotation", "domains"):
                if blk not in p:
                    continue
                blk_cfg = p.get(blk)
                if blk_cfg is not None and not isinstance(blk_cfg, dict):
                    continue
                m = (blk_cfg or {}).get("markers")
                if m is None or (isinstance(m, str) and m.strip().startswith("TODO")):
                    out.append(f"{i}: params.{blk}.markers not set")
                elif isinstance(m, dict):
                    if not any(genes for genes in m.values()):
                        out.append(f"{i}: params.{blk}.markers is empty")
                elif isinstance(m, str):
                    ms = m.strip()
                    if not (ms.startswith(("library:", "lib:")) or Path(ms).is_file()):
                        out.append(
                            f"{i}: params.{blk}.markers {m!r} must be a dict {{cell_type: [genes]}}, "
                            "a library:<id> ref, or an existing gene-set file"
                        )
                else:
                    out.append(f"{i}: params.{blk}.markers must be a dict, library:<id>, or file path")
        if d.get("recipe") == "omics_condition" and not (d.get("table") or {}).get("source"):
            out.append(f"{i}: no table source (table.url for PRIDE, table.study/analysis for MWB)")
        if d.get("recipe") == "omics_condition" and rules.card_for(d.get("steps"), "enrichment") == "ora_hypergeom" \
                and not (p.get("enrichment") or {}).get("sets"):
            out.append(f"{i}: enrichment.sets not set for ora_hypergeom")
        if d.get("recipe") == "bulk_condition":
            if not (d.get("counts") or {}).get("source") and not all(x.get("files") for x in d.get("samples", [])):
                out.append(f"{i}: no counts source (counts.url, or one counts file per sample)")
            ref = (p.get("deconvolution") or {}).get("reference")
            if card_for(d, "deconvolution") and (not isinstance(ref, str) or ref not in sc_ref_ids):
                out.append(f"{i}: deconvolution reference {ref!r} is not an sc dataset of this plan")
        if p.get("signature_from") is not None and not isinstance(p["signature_from"], str):
            out.append(f"{i}: params.signature_from must be a dataset id")
        if d.get("recipe") not in RECIPE_FOR.values():
            out.append(f"{i}: unknown recipe {d.get('recipe')}")
        for st in d.get("steps") or []:
            if isinstance(st, dict) and st.get("card") == "adhoc":
                from . import adhoc
                sname = st.get("step", "")
                meta = adhoc.load_meta(project, sname) if project is not None else {}
                plan_slot = st.get("slot")
                meta_slot = meta.get("slot") if isinstance(meta, dict) else None
                eff_slot = plan_slot or meta_slot
                g_errs = adhoc.check_guardrails(sname, eff_slot, require_slot=True)
                if plan_slot and meta_slot and str(plan_slot) != str(meta_slot):
                    g_errs.append(f"ad-hoc step {sname!r} slot mismatch: plan has {plan_slot!r}, meta.yaml has {meta_slot!r}")
                out.extend(f"{i}: {e}" for e in g_errs)
                if project is not None and not g_errs:
                    rf = adhoc.step_dir(project, sname) / "run.py"
                    if not rf.exists():
                        out.append(f"{i}: ad-hoc step {sname!r} missing {rf}")
                    else:
                        out.extend(f"{i}: {e}" for e in adhoc.check_guardrails(
                            sname, eff_slot, rf.read_text(encoding="utf-8"), require_slot=True))
    return blocks, out


def advisories(plan: dict) -> list[str]:
    """Non-blocking scientific-design advisories from optional `plan['design']` metadata."""
    design = plan.get("design")
    if not isinstance(design, dict) or not design:
        return []
    out: list[str] = []
    tier = design.get("objective_tier")
    if tier is not None and tier not in OBJECTIVE_TIERS:
        out.append(f"design.objective_tier {tier!r} should be one of {OBJECTIVE_TIERS}")
    dims = list(design.get("cognitive_dims") or [])
    unknown = [d for d in dims if d not in COGNITIVE_DIMS]
    if unknown:
        out.append(f"unknown design.cognitive_dims: {', '.join(map(str, unknown))}")
    if tier == "tier_a":
        has_lev = any(bool(d.get("leverage_tags")) for d in plan.get("datasets") or [])
        if not dims and not has_lev:
            out.append(
                "mechanical_scan_risk: tier_a objective has zero cognitive_dims and no dataset leverage_tags; "
                "re-check whether at least one cognitive-gap switch applies"
            )
        if not design.get("ideal_to_feasible"):
            out.append("design.ideal_to_feasible is empty; state the infinite-resource ideal vs public-data downgrade")
    genesis = design.get("genesis_papers")
    if isinstance(genesis, list) and len(genesis) > 5:
        out.append(f"design.genesis_papers has {len(genesis)} entries (> 5); keep mainline Genesis papers <= 5")
    return out


def summary(plan: dict) -> str:
    """Short markdown of the plan for the user to approve."""
    lines = [f"**{plan.get('topic')}** ({plan.get('organism')}), status: {plan.get('status')}", ""]
    for d in contrast_blocks(plan):
        c = d["contrast"]
        ckey = c.get("key", "condition")
        active = [s for s in d["samples"] if not s.get("excluded")]
        n_excl = len(d.get("excluded") or []) + sum(1 for s in d["samples"] if s.get("excluded"))
        conds = [s.get(ckey, (s.get("covariates") or {}).get(ckey)) for s in active]
        reps = ", ".join(f"{k} {conds.count(k)}" for k in dict.fromkeys(conds))
        lines.append(f"- {d['id']} ({d.get('modality')}, score {d.get('score')}): {d.get('recipe')}, "
                     f"{c['treated']} vs {c['reference']}; {reps}"
                     + (f"; excluded {n_excl}" if n_excl else ""))
        for st in d.get("steps") or []:
            if not isinstance(st, dict) or "step" not in st or "card" not in st:
                continue
            alt = ", ".join(a["card"] or "skip" for a in st.get("alternatives", []))
            lines.append(f"  - {st['step']}: **{st['card'] or 'skip'}**: {st.get('why', '')}"
                         + (f" (alternatives: {alt})" if alt else ""))
    for n in plan.get("skipped", []):
        lines.append(f"- skipped: {n}")
    return "\n".join(lines) + "\n"


def set_step_card(project, dataset: str, step: str, card, by: str = "user") -> dict:
    """Switch a step's method (notebook click). The card must be the current one or an alternative."""
    plan = load(project)
    raw_id = dataset.split("__", 1)[0]
    if dataset == "joint" and plan.get("joint"):  # steps across datasets (bioflow.recipes_joint)
        d = plan["joint"]
    else:
        d = next((x for x in plan["datasets"] if x["id"] == dataset), None) or next(
            x for x in plan["datasets"] if x["id"] == raw_id
        )
    st = next(x for x in d.get("steps", []) if x["step"] == step)
    allowed = {st["card"], *(a["card"] for a in st.get("alternatives", []))}
    if card not in allowed:
        raise ValueError(f"{card!r} is not offered for {step}: {sorted(map(str, allowed))}")
    if card != st["card"]:
        old = st["card"]
        alts = [a for a in st.get("alternatives", []) if a["card"] != card]
        alts.append({"card": old, "when": "previous default"})
        st.update(card=card, alternatives=alts, why=f"changed by the {by} (was {old or 'skip'})")
        plan_path(project).write_text(yaml.safe_dump(plan, sort_keys=False, allow_unicode=True, width=100),
                                      encoding="utf-8")
        decisions.record(project, f"{dataset}:method:{step}", "auto", f"{step}: {card or 'skipped'}",
                         f"changed by the {by} from {old or 'skip'}", dataset=dataset, step=step,
                         chosen=card or "none")
        decisions.resolve(project, f"{dataset}:method:{step}", card or "none", by=by)
    return st
