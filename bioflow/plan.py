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

import yaml

from . import geo

RECIPE_FOR = {"scRNA-seq": "sc_condition", "snRNA-seq": "sc_condition", "spatial": "spatial_condition"}

SC_DEFAULTS = {
    "qc": {"nmads": 5, "max_pct_mt": "auto"},
    "doublets": True,
    "normalize": {},
    "integrate": None,  # "harmony" when samples come in several batches
    "annotation": {"markers": "TODO: dict {cell type: [genes]} or a built-in set name",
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


def plan_path(project) -> Path:
    return Path(project) / "plan.yaml"


def _dataset_block(prof, modality: str) -> dict:
    g = prof.groups[modality]
    sheet = geo.samplesheet(prof, modality)
    levels = sorted(sheet["condition"].unique())
    short = {lv: geo.short_label(lv) for lv in levels}
    ref = geo.guess_reference(levels)
    treated = [lv for lv in levels if lv != ref]
    params = {k: (dict(v) if isinstance(v, dict) else v) for k, v in
              (SPATIAL_DEFAULTS if modality == "spatial" else SC_DEFAULTS).items()}
    if modality == "snRNA-seq":
        params.update(SN_OVERRIDES)
    if g["batch_key"] and sheet["batch"].nunique() > 1 and modality != "spatial":
        params["integrate"] = "harmony"
    conds = list(sheet["condition"].map(short))
    small = min((conds.count(x) for x in set(conds)), default=0) < 2
    notes = []
    if small:
        params["de"] = None
        notes.append("fewer than 2 replicates in a group: no DE, descriptive comparison only")
    tag = {"scRNA-seq": "scRNA", "snRNA-seq": "snRNA", "spatial": "spatial"}.get(modality, modality)
    return {
        "id": f"{prof.gse}_{tag}",
        "gse": prof.gse,
        "modality": modality,
        "recipe": RECIPE_FOR[modality],
        "title": prof.title,
        "organism": prof.organism,
        "score": g["score"],
        "why": g["why"],
        "contrast": {"key": "condition", "reference": short.get(ref) if ref else "TODO",
                     "treated": short[treated[0]] if len(treated) == 1 else "TODO"},
        "samples": [{"gsm": r.gsm, "sample": r.sample, "condition": short[r.condition],
                     "batch": r.batch or None, "reader": r.reader, "files": r.files.split(";")}
                    for r in sheet.itertuples()],
        "excluded": [{"gsm": r.gsm, "sample": r.sample, "reason": "no per-sample processed files"}
                     for r in g["_df"].itertuples() if not r.reader],
        "params": params,
        "notes": notes,
    }


def draft(project, gses, organism: str | None = None, topic: str | None = None,
          modalities=("scRNA-seq", "snRNA-seq", "spatial"), cache=None, profiles=None) -> Path:
    """Write plan.yaml from GEO profiles. Existing dataset blocks (by id) are kept as edited."""
    project = Path(project)
    old = load(project) if plan_path(project).exists() else {}
    kept = {d["id"]: d for d in old.get("datasets", [])}
    datasets, notes = [], []
    for gse in gses:
        prof = (profiles or {}).get(gse) or geo.profile(gse, organism=organism, cache=cache)
        for mod, g in prof.groups.items():
            if mod not in modalities:
                continue
            if not g["readers"]:
                notes.append(f"{gse} {mod}: {g['readiness']}, no per-sample files a reader opens")
                continue
            block = _dataset_block(prof, mod)
            datasets.append(kept.get(block["id"], block))
    if datasets:
        sc_ids = [d["id"] for d in datasets if d["recipe"] == "sc_condition"]
        for d in datasets:
            if d["recipe"] == "spatial_condition" and d["params"].get("signature_from") is None:
                same = [i for i in sc_ids if i.startswith(d["gse"])]
                d["params"]["signature_from"] = (same or sc_ids or [None])[0]
    plan = {"topic": topic or old.get("topic") or project.name, "organism": organism or old.get("organism"),
            "seed": old.get("seed", 0), "status": "draft", "datasets": datasets, "skipped": notes}
    plan_path(project).write_text(yaml.safe_dump(plan, sort_keys=False, allow_unicode=True, width=100),
                                  encoding="utf-8")
    return plan_path(project)


def load(project) -> dict:
    return yaml.safe_load(plan_path(project).read_text(encoding="utf-8")) or {}


def check(plan: dict) -> list[str]:
    """Problems that stop `bioflow run`. Empty list = runnable."""
    out = []
    if plan.get("status") != "approved":
        out.append("plan status is not 'approved' (set it after the user agrees)")
    for d in plan.get("datasets", []):
        i = d.get("id", "?")
        c = d.get("contrast", {})
        conds = [s["condition"] for s in d.get("samples", [])]
        for k in ("reference", "treated"):
            if c.get(k) in (None, "TODO"):
                out.append(f"{i}: contrast.{k} not set")
            elif c[k] not in conds:
                out.append(f"{i}: contrast.{k} '{c[k]}' is not a sample condition {sorted(set(conds))}")
        p = d.get("params", {})
        for k in ("reference", "treated"):
            n = conds.count(c.get(k))
            if 0 < n < 2 and p.get("de") is not None:
                out.append(f"{i}: only {n} replicate for '{c[k]}'; DE needs >= 2 (set params.de: null "
                           "for a descriptive comparison)")
        for blk in ("annotation", "domains"):
            m = (p.get(blk) or {}).get("markers")
            if blk in p and (m is None or (isinstance(m, str) and m.startswith("TODO"))):
                out.append(f"{i}: params.{blk}.markers not set")
        if d.get("recipe") not in RECIPE_FOR.values():
            out.append(f"{i}: unknown recipe {d.get('recipe')}")
    return out


def summary(plan: dict) -> str:
    """Short markdown of the plan for the user to approve."""
    lines = [f"**{plan.get('topic')}** ({plan.get('organism')}), status: {plan.get('status')}", ""]
    for d in plan.get("datasets", []):
        c = d["contrast"]
        conds = [s["condition"] for s in d["samples"]]
        reps = ", ".join(f"{k} {conds.count(k)}" for k in dict.fromkeys(conds))
        lines.append(f"- {d['id']} ({d['modality']}, score {d.get('score')}): {d['recipe']}, "
                     f"{c['treated']} vs {c['reference']}; {reps}"
                     + (f"; excluded {len(d['excluded'])}" if d.get("excluded") else ""))
    for n in plan.get("skipped", []):
        lines.append(f"- skipped: {n}")
    return "\n".join(lines) + "\n"
