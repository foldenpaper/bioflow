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


def resolve_spatial_domain_params_with_errors(block: dict) -> tuple[dict, list[str]]:
    """Merge spatial `params.annotation` and `params.domains`, reporting conflicts or invalid `key`."""
    from .execution_audit import params_equal

    ds = block.get("id", "?") if isinstance(block, dict) else "?"
    raw_params = block.get("params") if isinstance(block, dict) else None
    if raw_params is not None and not isinstance(raw_params, dict):
        return {}, [f"{ds}: params must be a mapping"]
    raw_params = raw_params or {}
    errors: list[str] = []

    raw_ann = raw_params.get("annotation")
    raw_dom = raw_params.get("domains")
    if raw_ann is not None and not isinstance(raw_ann, dict):
        errors.append(f"{ds}: params.annotation must be a mapping")
    if raw_dom is not None and not isinstance(raw_dom, dict):
        errors.append(f"{ds}: params.domains must be a mapping")

    ann = dict(raw_ann) if isinstance(raw_ann, dict) else {}
    dom = dict(raw_dom) if isinstance(raw_dom, dict) else {}

    if isinstance(raw_ann, dict) and isinstance(raw_dom, dict):
        for k in sorted(set(ann) & set(dom), key=str):
            if not params_equal(dom[k], ann[k]):
                errors.append(
                    f"{ds}: conflicting {k!r} between params.annotation ({ann[k]!r}) and params.domains ({dom[k]!r})"
                )

    merged = {**ann, **dom}
    if "key" in merged:
        dkey = merged["key"]
        contrast = block.get("contrast") if isinstance(block, dict) and isinstance(block.get("contrast"), dict) else {}
        contrast_key = contrast.get("key") or "condition"
        reserved = {"sample", "condition", contrast_key, "zone", "library_id"}
        if not isinstance(dkey, str) or not dkey.strip():
            errors.append(f"{ds}: spatial domain key must be a nonempty string")
        elif dkey in reserved or dkey.strip() in reserved:
            errors.append(f"{ds}: spatial domain key {dkey!r} collides with reserved column")
    return merged, errors


def resolve_spatial_domain_params(block: dict) -> dict:
    """Resolve merged spatial domain/annotation parameters across `params.annotation` and `params.domains`."""
    return resolve_spatial_domain_params_with_errors(block)[0]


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


def _json_clean(value):
    from .provenance import redact_secrets

    def _norm(v):
        if isinstance(v, dict):
            return {str(k): _norm(val) for k, val in v.items()}
        if isinstance(v, (list, tuple)):
            return [_norm(x) for x in v]
        return v

    return redact_secrets(_norm(value))


def _resolve_step_params(
    plan: dict,
    block: dict,
    step_name: str,
    card_id: str,
    *,
    active_steps: dict[str, tuple[str | None, str]],
    defaults: dict | None,
    quick: bool = False,
) -> tuple[dict, dict, dict, dict, list[str], list[str]]:
    """Classify step parameters into default, plan, decision, and runtime sources.

    Only statically determinable parameters enter ``expected_params``; runtime-injected
    objects and auto-resolved sentinels are recorded in ``dynamic_params``.
    """
    recipe = block["recipe"]
    ds = block["id"]
    raw_params = block.get("params") or {}
    if recipe == "spatial_condition" and step_name in ("domains", "annotation"):
        explicit, dom_errors = resolve_spatial_domain_params_with_errors(block)
    else:
        raw_step = raw_params.get(step_name)
        explicit = dict(raw_step) if isinstance(raw_step, dict) else {}
        dom_errors = []

    expected: dict = {}
    sources: dict[str, str] = {}
    dynamic: dict[str, dict] = {}
    warnings: list[str] = []
    problems: list[str] = list(dom_errors)

    for k, v in (defaults or {}).items():
        expected[k] = v
        sources[k] = "default"

    seed_in_plan = isinstance(plan, dict) and "seed" in plan
    plan_seed = plan.get("seed", 0) if isinstance(plan, dict) else 0
    seed_src = "plan" if seed_in_plan else "default"
    contrast = block.get("contrast") or {}
    cond_key = contrast.get("key", "condition")
    cond_key_src = "plan" if "key" in contrast else "default"

    if card_id != "adhoc":
        if recipe == "sc_condition":
            if step_name == "normalize" and "seed" not in explicit:
                expected["seed"], sources["seed"] = plan_seed, seed_src
            elif step_name == "integration":
                if "batch_key" not in explicit:
                    expected["batch_key"], sources["batch_key"] = "batch", "default"
                if "seed" not in explicit:
                    expected["seed"], sources["seed"] = plan_seed, seed_src
            elif step_name == "annotation":
                integ_card, integ_origin = active_steps.get("integration", (None, "default"))
                if integ_card and integ_card != "adhoc" and "use_rep" not in explicit:
                    expected["use_rep"] = "X_pca_harmony" if integ_card == "harmony_integration" else "X_scVI"
                    sources["use_rep"] = (
                        "decision" if integ_origin == "decision" else ("plan" if integ_origin == "plan" else "default")
                    )
                if "seed" not in explicit:
                    expected["seed"], sources["seed"] = plan_seed, seed_src
            elif step_name == "de":
                if "exclude" not in explicit:
                    expected["exclude"], sources["exclude"] = ["Unassigned"], "default"
                expected["treated"], sources["treated"] = contrast.get("treated"), "plan"
                expected["reference"], sources["reference"] = contrast.get("reference"), "plan"
                expected["condition_key"], sources["condition_key"] = cond_key, cond_key_src
            elif step_name == "composition":
                de_cfg = raw_params.get("de") if isinstance(raw_params.get("de"), dict) else {}
                cov_src = "plan" if "covariates" in de_cfg else "default"
                if "covariates" not in explicit:
                    expected["covariates"], sources["covariates"] = list(de_cfg.get("covariates", ())), cov_src
                if "group_key" not in explicit:
                    expected["group_key"], sources["group_key"] = "cell_type", "default"
                if "treated" not in explicit:
                    expected["treated"], sources["treated"] = contrast.get("treated"), "plan"
                if "reference" not in explicit:
                    expected["reference"], sources["reference"] = contrast.get("reference"), "plan"
                if "condition_key" not in explicit:
                    expected["condition_key"], sources["condition_key"] = cond_key, cond_key_src
            elif step_name in ("enrichment", "activity"):
                expected["de_key"], sources["de_key"] = "pseudobulk_de", "default"
                if "organism" not in explicit:
                    org = block.get("organism")
                    expected["organism"], sources["organism"] = org, ("plan" if org is not None else "default")

        elif recipe == "spatial_condition":
            resolved_dom = resolve_spatial_domain_params(block)
            markers = resolved_dom.get("markers")
            has_grad = bool(raw_params.get("gradient")) and isinstance(markers, dict)
            domain_key = resolved_dom.get("key") or "domain"
            has_custom_key = "key" in resolved_dom
            dom_key_src = "plan" if has_custom_key else "default"
            grp, grp_src = ("zone", "plan") if has_grad else (domain_key, dom_key_src)
            if step_name == "normalize" and "seed" not in explicit:
                expected["seed"], sources["seed"] = plan_seed, seed_src
            elif step_name in ("domains", "annotation"):
                if "key" not in explicit:
                    expected["key"], sources["key"] = "domain", "default"
                if "seed" not in explicit:
                    expected["seed"], sources["seed"] = plan_seed, seed_src
            elif step_name == "stats":
                if "cluster_key" not in explicit:
                    expected["cluster_key"], sources["cluster_key"] = domain_key, dom_key_src
                if "library_key" not in explicit:
                    expected["library_key"], sources["library_key"] = "library_id", "default"
                if "seed" not in explicit:
                    expected["seed"], sources["seed"] = plan_seed, seed_src
                if quick:
                    expected["n_perms"], sources["n_perms"] = 20, "plan"
                elif "n_perms" not in explicit:
                    expected["n_perms"], sources["n_perms"] = 100, "default"
            elif step_name == "de":
                if "group_key" not in explicit:
                    expected["group_key"], sources["group_key"] = grp, grp_src
                if "exclude" not in explicit:
                    expected["exclude"], sources["exclude"] = ["Unassigned"], "default"
                expected["treated"], sources["treated"] = contrast.get("treated"), "plan"
                expected["reference"], sources["reference"] = contrast.get("reference"), "plan"
                expected["condition_key"], sources["condition_key"] = cond_key, cond_key_src
            elif step_name == "composition":
                de_cfg = raw_params.get("de") if isinstance(raw_params.get("de"), dict) else {}
                cov_src = "plan" if "covariates" in de_cfg else "default"
                if "covariates" not in explicit:
                    expected["covariates"], sources["covariates"] = list(de_cfg.get("covariates", ())), cov_src
                if "group_key" not in explicit:
                    expected["group_key"], sources["group_key"] = grp, grp_src
                if "treated" not in explicit:
                    expected["treated"], sources["treated"] = contrast.get("treated"), "plan"
                if "reference" not in explicit:
                    expected["reference"], sources["reference"] = contrast.get("reference"), "plan"
                if "condition_key" not in explicit:
                    expected["condition_key"], sources["condition_key"] = cond_key, cond_key_src
            elif step_name in ("enrichment", "activity"):
                expected["de_key"], sources["de_key"] = "pseudobulk_de", "default"
                if "organism" not in explicit:
                    org = block.get("organism")
                    expected["organism"], sources["organism"] = org, ("plan" if org is not None else "default")

        elif recipe == "bulk_condition":
            if step_name == "batch_correction" and "condition_key" not in explicit:
                expected["condition_key"], sources["condition_key"] = cond_key, cond_key_src
            elif step_name == "de":
                expected["treated"], sources["treated"] = contrast.get("treated"), "plan"
                expected["reference"], sources["reference"] = contrast.get("reference"), "plan"
                expected["condition_key"], sources["condition_key"] = cond_key, cond_key_src
            elif step_name in ("enrichment", "activity"):
                expected["de_key"], sources["de_key"] = "bulk_de", "default"
                if "organism" not in explicit:
                    org = block.get("organism")
                    expected["organism"], sources["organism"] = org, ("plan" if org is not None else "default")
                if step_name == "activity" and card_id == "netbid2_driver_activity":
                    if "treated" not in explicit:
                        expected["treated"], sources["treated"] = contrast.get("treated"), "plan"
                    if "reference" not in explicit:
                        expected["reference"], sources["reference"] = contrast.get("reference"), "plan"
                    if "condition_key" not in explicit:
                        expected["condition_key"], sources["condition_key"] = cond_key, cond_key_src
            elif step_name == "deconvolution":
                ref_id = explicit.get("reference")
                expected.pop("reference", None)
                sources["reference"] = "runtime"
                dynamic["reference"] = {
                    "source": f"upstream_dataset:{ref_id}" if ref_id else "upstream_dataset",
                    "kind": "upstream_dataset",
                    "dataset": ref_id,
                }
            elif step_name == "ml_biomarkers":
                if "treated" not in explicit:
                    expected["treated"], sources["treated"] = contrast.get("treated"), "plan"
                if "reference" not in explicit:
                    expected["reference"], sources["reference"] = contrast.get("reference"), "plan"
                if "condition_key" not in explicit:
                    expected["condition_key"], sources["condition_key"] = cond_key, cond_key_src

        elif recipe == "omics_condition":
            if step_name == "impute" and "seed" not in explicit:
                expected["seed"], sources["seed"] = plan_seed, seed_src
            elif step_name == "de":
                expected["treated"], sources["treated"] = contrast.get("treated"), "plan"
                expected["reference"], sources["reference"] = contrast.get("reference"), "plan"
                expected["condition_key"], sources["condition_key"] = cond_key, cond_key_src
            elif step_name == "enrichment":
                expected["de_key"], sources["de_key"] = "de", "default"
                if "organism" not in explicit:
                    org = block.get("organism")
                    expected["organism"], sources["organism"] = org, ("plan" if org is not None else "default")
                if "modality" not in explicit:
                    mod = block.get("modality")
                    expected["modality"], sources["modality"] = mod, ("plan" if mod is not None else "default")

        elif recipe == "joint":
            if step_name == "concordance":
                expected.pop("other", None)
                sources["other"] = "runtime"
                dynamic["other"] = {"source": "upstream_layers", "kind": "runtime_object"}
            elif step_name == "joint_pca":
                expected.pop("blocks", None)
                sources["blocks"] = "runtime"
                dynamic["blocks"] = {"source": "upstream_layers", "kind": "runtime_object"}
                if "seed" not in explicit:
                    expected["seed"], sources["seed"] = plan_seed, seed_src
            elif step_name == "targets":
                expected.pop("evidence", None)
                sources["evidence"] = "runtime"
                dynamic["evidence"] = {"source": "upstream_de_layers", "kind": "runtime_derived"}

    for k, v in explicit.items():
        if card_id != "adhoc":
            if recipe == "bulk_condition" and step_name == "deconvolution" and k == "reference":
                continue
            if recipe == "joint" and (step_name, k) in {
                ("concordance", "other"),
                ("joint_pca", "blocks"),
                ("joint_pca", "sample_map"),
                ("targets", "evidence"),
            }:
                continue
            if card_id == "bulk_wilcoxon" and step_name == "de" and k == "covariates":
                if v:
                    warnings.append(f"{ds}: de: covariates ignored by bulk_wilcoxon")
                continue
            if recipe == "spatial_condition" and step_name == "stats" and k == "n_perms" and quick:
                continue
            if (
                step_name == "de"
                and k in ("treated", "reference", "condition_key")
                and recipe in ("sc_condition", "spatial_condition", "bulk_condition", "omics_condition")
            ):
                if v != expected.get(k):
                    problems.append(f"{ds}: de: params.de.{k} ({v!r}) conflicts with contrast ({expected.get(k)!r})")
                continue
        expected[k] = v
        sources[k] = "plan"

    for k, v in list(expected.items()):
        if v == "auto" or (k == "n_cpus" and v is None):
            dynamic[k] = {"source": "runtime_auto", "kind": "auto_sentinel", "planned": v}

    return (
        _json_clean(explicit),
        _json_clean(expected),
        sources,
        _json_clean(dynamic),
        warnings,
        problems,
    )


def prefix_cache_key_data(block: dict, *, seed: int = 0, quick: bool = False, design=None) -> list:
    """Resolve effective prefix step cards and parameters for `contrast_prefix` cache keys."""
    from .execution_audit import PREFIX_STEPS

    recipe = block.get("recipe")
    prefix_names = PREFIX_STEPS.get(recipe, set())
    resolved_list = list(resolved_steps(block, design if recipe == "sc_condition" else None))
    active_steps = {n: (c, o) for n, c, o in resolved_list}
    plan = {"seed": seed}
    out = []
    for step_name, card_id, _origin in resolved_list:
        if step_name not in prefix_names:
            continue
        if card_id is None:
            out.append((step_name, None, {}))
            continue
        defaults = None
        if card_id != "adhoc":
            try:
                defaults = _json_clean(methods.parameters(methods.get(card_id)))
            except (OSError, SyntaxError, KeyError, ValueError):
                defaults = None
        _, expected_params, _, _, _, _ = _resolve_step_params(
            plan,
            block,
            step_name,
            card_id,
            active_steps=active_steps,
            defaults=defaults,
            quick=quick,
        )
        out.append((step_name, card_id, expected_params))
    return out


def prepare(plan: dict, project=None, *, only=None, force=False, quick: bool = False) -> PreparedRun:
    """Expand named contrasts, validate and resolve cards without importing their code or loading data."""
    from . import plan as plans
    from .provenance import card_version, redact_secrets

    blocks, problems = plans.checked_blocks(plan, project, force=force)
    warnings = []
    if not blocks:
        return PreparedRun([], [], [redact_secrets(p) for p in problems], warnings)
    try:
        blocks = execution_blocks(blocks, only)
    except ValueError as exc:
        return PreparedRun([], [], [redact_secrets(p) for p in dict.fromkeys([*problems, str(exc)])], [])
    if any(problem != plans.APPROVAL_ERROR for problem in problems):
        return PreparedRun([], [], [redact_secrets(p) for p in problems], warnings)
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
        resolved_list = list(resolved_steps(block, design if recipe == "sc_condition" else None))
        active_steps = {n: (c, o) for n, c, o in resolved_list}
        steps = []
        for name, card, origin in resolved_list:
            if recipe == "spatial_condition" and name in ("domains", "annotation"):
                raw_step = resolve_spatial_domain_params(block)
            else:
                raw_step = params.get(name)
            clean_explicit = _json_clean(raw_step if isinstance(raw_step, dict) else {})
            step = {"step": name, "card": card, "source": origin, "params": clean_explicit}
            defaults = None
            if card == "adhoc" and project is not None:
                from .adhoc import step_dir
                adhoc_meta = {"_dir": step_dir(project, name), "status": "adhoc_unverified", "language": "python"}
                step["card_version"] = card_version(adhoc_meta)
                defaults = _json_clean(methods.parameters(adhoc_meta))
                step["defaults"] = defaults
            elif card and card != "adhoc":
                if card not in cards:
                    try:
                        metadata = methods.get(card)
                        cards[card] = {
                            "card_version": card_version(metadata),
                            "defaults": _json_clean(methods.parameters(metadata)),
                        }
                    except (OSError, SyntaxError, KeyError, ValueError) as exc:
                        problems.append(f"{ds}: {name}: {exc}")
                        continue
                step.update(cards[card])
                defaults = cards[card]["defaults"]
                if recipe != "joint" and name not in recipe_defaults(block):
                    warnings.append(f"{ds}: {name} is not handled by {recipe}")
            if card is not None:
                clean_exp_in, expected_params, param_sources, dynamic_params, step_warns, step_probs = _resolve_step_params(
                    plan,
                    block,
                    name,
                    card,
                    active_steps=active_steps,
                    defaults=defaults,
                    quick=quick,
                )
                step["params"] = clean_exp_in
                step["expected_params"] = expected_params
                step["param_sources"] = param_sources
                if dynamic_params:
                    step["dynamic_params"] = dynamic_params
                warnings.extend(step_warns)
                problems.extend(step_probs)
            steps.append(step)
        depends_on = []
        if recipe == "bulk_condition" and card_for(block, "deconvolution") not in (None, "adhoc"):
            depends_on.append(params["deconvolution"]["reference"])
        if recipe == "spatial_condition" and params.get("signature_from"):
            depends_on.append(params["signature_from"])
        for other in depends_on:
            if other not in selected_ids:
                warnings.append(f"{ds}: {other} is outside this run; dependent results may be skipped")
        entry = {"dataset": ds, "recipe": recipe, "contrast": _json_clean(block.get("contrast")),
                 "depends_on": depends_on, "steps": steps}
        if block.get("source_dataset"):
            entry["source_dataset"] = block["source_dataset"]
        requested.append(entry)
    return PreparedRun(blocks, requested, [redact_secrets(p) for p in problems], [redact_secrets(w) for w in warnings])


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
