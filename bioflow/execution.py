"""Resolve recipe choices for both a read-only preview and the real run."""
from __future__ import annotations

from dataclasses import dataclass

from . import decisions, methods, rules


JOINT_CARDS = {"concordance": "multiomics_concordance", "joint_pca": "multiomics_joint_pca",
               "targets": "target_prioritization", "docking": "vina_structure_docking"}


def design_choice(project, ds: str, parent: str | None = None) -> str | None:
    if project is None:
        return None
    choice = decisions.find(project, f"{ds}:batch_confounded") or (
        decisions.find(project, f"{parent}:batch_confounded") if parent else None
    )
    return choice.get("chosen") if choice and choice.get("status") == "resolved" else None


def recipe_defaults(block: dict) -> dict:
    """Legacy recipes supply these cards only when the plan omits the step."""
    recipe = block.get("recipe")
    p = block.get("params") or {}
    if recipe == "bulk_condition":
        return {"qc": "bulk_qc_filter", "batch_correction": None, "de": "bulk_deseq2",
                "enrichment": "gsea_prerank", "activity": "tf_pathway_activity",
                "deconvolution": None, "ml_biomarkers": None, "survival": None,
                "prognostic_model": None}
    if recipe == "omics_condition":
        qc = "prot_qc_normalize" if block.get("modality") == "proteomics" else "metab_qc_normalize"
        return {"qc": qc, "impute": "impute_left_censored", "de": "limma_moderated_t",
                "enrichment": None}
    if recipe not in ("sc_condition", "spatial_condition"):
        return {}
    cards = {"qc": "qc_mad_filtering"}
    if recipe == "sc_condition":
        cards["doublets"] = "doublet_scrublet" if p.get("doublets", True) else None
    cards["normalize"] = "normalize_hvg_pca"
    if recipe == "sc_condition":
        cards["integration"] = "harmony_integration" if p.get("integrate") == "harmony" else None
        cards["annotation"] = "leiden_marker_annotation"
    else:
        cards[domain_step(block)] = "leiden_marker_annotation"
        cards["stats"] = "squidpy_spatial_stats"
    cards["de"] = "pseudobulk_deseq2" if p.get("de") is not None else None
    return {**cards, "composition": None, "enrichment": None, "activity": None}


def domain_step(block: dict) -> str:
    names = [s.get("step") for s in block.get("steps") or [] if isinstance(s, dict)]
    return "annotation" if "annotation" in names and "domains" not in names else "domains"


def card_for(block: dict, step: str, design=None):
    """An explicit null disables a default. A resolved integration decision takes precedence."""
    fallback = recipe_defaults(block).get(step)
    card = rules.card_for(block.get("steps"), step, fallback)
    if step == "integration" and design == "integrate" and card is None:
        return "harmony_integration"
    return card


def resolved_steps(block: dict, design=None):
    """Yield active defaults and all explicit choices, including disabled entries."""
    explicit = {s["step"]: s.get("card") for s in block.get("steps") or []}
    for name in dict.fromkeys([*recipe_defaults(block), *explicit]):
        card = card_for(block, name, design)
        if name not in explicit and card is None:
            continue
        origin = "plan" if name in explicit else "default"
        if name == "integration" and design == "integrate" and not explicit.get(name):
            origin = "decision"
        yield name, card, origin


def execution_blocks(blocks, only):
    if only is None:
        return list(blocks)
    requested = {only} if isinstance(only, str) else set(only)
    if not requested:
        raise ValueError("--only requires at least one dataset or contrast ID")
    ids = {b["id"] for b in blocks} | {b["source_dataset"] for b in blocks if b.get("source_dataset")}
    unknown = requested - ids
    if unknown:
        raise ValueError("unknown --only ID: " + ", ".join(sorted(unknown)))
    return [b for b in blocks if b["id"] in requested or b.get("source_dataset") in requested]


@dataclass
class PreparedRun:
    blocks: list[dict]
    execution: list[dict]
    problems: list[str]
    warnings: list[str]

    def preview(self) -> dict:
        return {"runnable": not self.problems, "problems": self.problems,
                "warnings": self.warnings, "execution": self.execution}


def prepare(plan: dict, project=None, *, only=None, force=False) -> PreparedRun:
    """Expand named contrasts, validate and resolve cards without importing their code or loading data."""
    from . import plan as plans
    from .provenance import card_version

    blocks, problems = plans.checked_blocks(plan, project, force=force)
    warnings = []
    if not blocks:
        return PreparedRun([], [], problems, warnings)
    try:
        blocks = execution_blocks(blocks, only)
    except ValueError as exc:
        return PreparedRun([], [], list(dict.fromkeys([*problems, str(exc)])), [])
    if any(problem != plans.APPROVAL_ERROR for problem in problems):
        return PreparedRun([], [], problems, warnings)
    blocks = [{**d, "params": d.get("params") or {}, "steps": d.get("steps") or []} for d in blocks]
    blocks.sort(key=lambda d: d["recipe"] != "sc_condition")

    requested = []
    cards = {}
    selected_ids = {b["id"] for b in blocks} | {b.get("source_dataset") for b in blocks}
    selected = list(blocks)
    if plan.get("joint") and only is None:
        selected.append({**plan["joint"], "id": "joint", "recipe": "joint"})
    for block in selected:
        ds, recipe = block["id"], block["recipe"]
        design = design_choice(project, ds, block.get("source_dataset")) if recipe != "joint" else None
        if design == "drop":
            warnings.append(f"{ds}: excluded by a resolved decision")
        params = block.get("params") or {}
        steps = []
        for name, card, origin in resolved_steps(block, design if recipe == "sc_condition" else None):
            key = "domains" if recipe == "spatial_condition" and name == "annotation" else name
            step = {"step": name, "card": card, "source": origin, "params": params.get(key, {})}
            if card == "adhoc" and project is not None:
                from .adhoc import step_dir
                step["card_version"] = card_version({"_dir": step_dir(project, name), "status": "adhoc_unverified"})
            elif card and card != "adhoc":
                if card not in cards:
                    try:
                        metadata = methods.get(card)
                        cards[card] = {"card_version": card_version(metadata), "defaults": methods.parameters(metadata)}
                    except (OSError, SyntaxError, KeyError, ValueError) as exc:
                        problems.append(f"{ds}: {name}: {exc}")
                        continue
                step.update(cards[card])
                if recipe != "joint" and name not in recipe_defaults(block):
                    warnings.append(f"{ds}: {name} is not handled by {recipe}")
            steps.append(step)
        depends_on = []
        if recipe == "bulk_condition" and card_for(block, "deconvolution") not in (None, "adhoc"):
            depends_on.append(params["deconvolution"]["reference"])
        if recipe == "spatial_condition" and params.get("signature_from"):
            depends_on.append(params["signature_from"])
        for other in depends_on:
            if other not in selected_ids:
                warnings.append(f"{ds}: {other} is outside this run; dependent results may be skipped")
        requested.append({"dataset": ds, "recipe": recipe, "contrast": block.get("contrast"),
                          "depends_on": depends_on, "steps": steps})
    return PreparedRun(blocks, requested, problems, warnings)


def format_preview(prepared: PreparedRun) -> str:
    lines = ["执行预览（未运行）"]
    for block in prepared.execution:
        lines.append(f"{block['dataset']}  {block['recipe']}")
        for step in block["steps"]:
            source = {"plan": "方案", "default": "默认", "decision": "已确认的决策"}[step["source"]]
            lines.append(f"  {step['step']}  {step['card'] or '关闭'}  [{source}]")
        if block["depends_on"]:
            lines.append("  依赖 " + ", ".join(block["depends_on"]))
    lines.extend(f"! {message}" for message in prepared.warnings)
    lines.extend(f"✗ {message}" for message in prepared.problems)
    return "\n".join(lines)


def release_completed(ctx, remaining, *, joint):
    parents = {d.get("source_dataset") for d in remaining}
    prefixes = ctx.get("contrast_prefixes", {})
    for key in list(prefixes):
        if key[0] not in parents:
            del prefixes[key]
    if joint:
        return
    refs = set()
    for block in remaining:
        params = block.get("params") or {}
        for ref in ((params.get("deconvolution") or {}).get("reference"), params.get("signature_from")):
            if isinstance(ref, str):
                refs.add(ref)
    for group in ("adata", "de", "contrast"):
        objects = ctx.get(group, {})
        for key in list(objects):
            if key not in refs and key not in parents:
                del objects[key]
