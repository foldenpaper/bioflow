"""Reconcile one resolved execution plan with the method calls recorded in steps.jsonl."""
from __future__ import annotations

import hashlib
import json
import math
from collections import Counter, defaultdict, deque
from pathlib import Path


# Only work inside contrast_prefix() can be attributed to a sibling comparison.
PREFIX_STEPS = {
    "bulk_condition": {"qc", "batch_correction"},
    "omics_condition": {"qc", "impute"},
    "sc_condition": {"qc", "doublets", "normalize", "integration", "annotation"},
    "spatial_condition": {"qc", "normalize", "domains", "annotation", "stats"},
}


def params_equal(expected, actual) -> bool:
    """Compare parameter structures ignoring dictionary key insertion order and tuple-vs-list JSON container kind."""
    if isinstance(expected, bool) or isinstance(actual, bool):
        return isinstance(expected, bool) and isinstance(actual, bool) and expected == actual
    if isinstance(expected, (int, float)) and isinstance(actual, (int, float)):
        if math.isnan(expected) and math.isnan(actual):
            return True
        return expected == actual
    if isinstance(expected, (list, tuple)) and isinstance(actual, (list, tuple)):
        return len(expected) == len(actual) and all(params_equal(x, y) for x, y in zip(expected, actual))
    if isinstance(expected, dict) and isinstance(actual, dict):
        if len(expected) != len(actual):
            return False
        exp_norm = {str(k): v for k, v in expected.items()}
        act_norm = {str(k): v for k, v in actual.items()}
        return set(exp_norm) == set(act_norm) and all(params_equal(exp_norm[k], act_norm[k]) for k in exp_norm)
    return type(expected) is type(actual) and expected == actual


def _audit_step_params(
    step: dict,
    calls: list[dict],
    *,
    parent_of: dict[str, str] | None = None,
) -> tuple[list[dict], dict, dict]:
    has_manifest = "expected_params" in step
    if has_manifest:
        expected = step.get("expected_params") or {}
        sources = step.get("param_sources") or {}
    elif isinstance(step.get("params"), dict) and step["params"]:
        expected = step["params"]
        sources = {k: "plan" for k in expected}
    else:
        expected, sources = {}, {}
    dynamic = step.get("dynamic_params") or {}
    strict_extra = has_manifest and ("defaults" in step)

    mismatches: list[dict] = []
    seen_mismatch: set[tuple[str, str]] = set()
    runtime_out: dict = {}
    unverifiable: dict = {}

    def _add_mismatch(field: str, source: str, exp_val, act_val, kind: str) -> None:
        sig = (field, kind)
        if sig not in seen_mismatch:
            seen_mismatch.add(sig)
            mismatches.append(
                {"field": field, "source": source, "expected": exp_val, "actual": act_val, "kind": kind}
            )

    for call in calls:
        actual = call.get("params")
        call_rt = call.get("runtime_params") if isinstance(call.get("runtime_params"), dict) else {}
        if not isinstance(actual, dict):
            for field, exp_val in expected.items():
                src = sources.get(field, "default")
                if src in ("plan", "decision"):
                    _add_mismatch(field, src, exp_val, None, "missing_recorded_params")
                else:
                    unverifiable[field] = {
                        "status": "unverifiable",
                        "reason": "unrecorded_params",
                        "source": src,
                    }
        else:
            for field, exp_val in expected.items():
                src = sources.get(field, "default")
                if field not in actual:
                    _add_mismatch(field, src, exp_val, None, "missing")
                elif not params_equal(exp_val, actual[field]):
                    _add_mismatch(field, src, exp_val, actual[field], "rewritten")
            for field, act_val in actual.items():
                if field in expected or field in dynamic or field in call_rt:
                    continue
                if strict_extra:
                    _add_mismatch(field, "unexpected", None, act_val, "unexpected")
                elif has_manifest:
                    unverifiable[field] = {
                        "status": "unverifiable",
                        "reason": "adhoc_defaults_unloaded",
                        "source": "adhoc",
                    }

        for field in dict.fromkeys([*dynamic, *call_rt]):
            spec = dynamic.get(field) or {}
            rt_entry = call_rt.get(field) if isinstance(call_rt.get(field), dict) else None
            has_rt = rt_entry is not None and "value" in rt_entry
            if has_rt:
                val = rt_entry["value"]
                src = rt_entry.get("source") or spec.get("source") or ""
            elif isinstance(actual, dict) and field in actual and spec.get("kind") != "auto_sentinel":
                val = actual[field]
                src = spec.get("source") or ""
            else:
                val, src = None, spec.get("source") or ""

            if has_rt or (val is not None and spec.get("kind") != "auto_sentinel"):
                runtime_out[field] = {"value": val, "source": src or "unknown"}

            if spec.get("kind") == "upstream_dataset" and spec.get("dataset"):
                expected_ds = spec["dataset"]
                actual_ds = val.get("dataset") if isinstance(val, dict) else None
                if actual_ds is not None:
                    is_valid = actual_ds == expected_ds or (parent_of or {}).get(actual_ds) == expected_ds
                    if not is_valid:
                        _add_mismatch(field, "plan", expected_ds, actual_ds, "rewritten")
                        continue
                    runtime_out[field] = {
                        **runtime_out.get(field, {}),
                        "value": val,
                        "source": src or f"upstream_dataset:{expected_ds}",
                        "requested_dataset": expected_ds,
                        "producer_dataset": actual_ds,
                    }

            if spec.get("kind") == "auto_sentinel" and not has_rt:
                unverifiable[field] = {
                    "status": "unverifiable",
                    "reason": "auto_sentinel_unresolved",
                    "source": src or "runtime_auto",
                }
            elif val is None or not src or src == "unknown":
                unverifiable[field] = {
                    "status": "unverifiable",
                    "reason": "missing_runtime_provenance",
                    "source": src or "unknown",
                }
            else:
                unverifiable[field] = {
                    "status": "unverifiable",
                    "reason": "runtime_derived",
                    "source": src,
                }

    return mismatches, runtime_out, unverifiable


def _call_status(step, calls, *, parent_of: dict[str, str] | None = None):
    if any(call.get("status") != "done" for call in calls):
        return "failed", [], {}, {}
    expected = (step.get("card_version") or {}).get("code")
    if expected and any((c.get("card_version") or {}).get("code") != expected for c in calls):
        return "changed", [], {}, {}
    mismatches, runtime_out, unverifiable = _audit_step_params(step, calls, parent_of=parent_of)
    if mismatches:
        return "param_mismatch", mismatches, runtime_out, unverifiable
    status = "reused" if all(c.get("reused_from") for c in calls) else "done"
    return status, [], runtime_out, unverifiable


def read_step_log(path: Path, *, parse: bool) -> tuple[list, str]:
    """Hash the exact bytes used for reconciliation. A run with no calls has no log."""
    digest = hashlib.sha256()
    calls = []
    try:
        stream = path.open("rb")
    except FileNotFoundError:
        return calls, digest.hexdigest()
    with stream:
        for number, line in enumerate(stream, 1):
            digest.update(line)
            if parse and line.strip():
                try:
                    calls.append(json.loads(line))
                except ValueError as exc:
                    raise ValueError(f"{path.name} line {number}: invalid JSON") from exc
    return calls, digest.hexdigest()


def reconcile(execution, calls, *, outcomes=None, prefix_sources=None, skips=None, parent_of=None):
    """One row per requested step, followed by unmatched calls. Never infer success from a summary."""
    outcomes = outcomes or {}
    prefix_sources = prefix_sources or {}
    skips = skips or {}
    merged_parent_of = {
        **{
            str(b["dataset"]): str(b["source_dataset"])
            for b in execution
            if isinstance(b, dict) and b.get("dataset") and b.get("source_dataset")
        },
        **{str(k): str(v) for k, v in (parent_of or {}).items() if k and v},
    }
    queues = defaultdict(deque)
    datasets = {b["dataset"] for b in execution}
    call_ids = set()
    for call in calls:
        call_id = call.get("id")
        if not isinstance(call_id, str) or not call_id or call_id in call_ids:
            raise ValueError(f"missing or duplicate step ID: {call_id!r}")
        call_ids.add(call_id)
        ds = call.get("dataset")
        # Multi-pair concordance records one call per pair, with a distinct dataset label.
        if ds not in datasets and str(ds).startswith("joint__") and call.get("card") == "multiomics_concordance":
            ds = "joint"
        queues[ds, call.get("card")].append(call)

    rows = []
    completed = {}
    call_map: dict[tuple[str, str, str | None], list[dict]] = {}
    for block in execution:
        ds = block["dataset"]
        for step in block["steps"]:
            name, card = step["step"], step["card"]
            row = {"dataset": ds, "step": name, "card": card, "call_ids": []}
            queue = queues[ds, f"adhoc:{name}" if card == "adhoc" else card]
            producer = prefix_sources.get(ds)
            prior_calls = call_map.get((producer, name, card)) if producer else None
            reason = skips.get(ds, {}).get(name)
            matched_calls = None
            if card is None:
                status = "disabled"
            elif queue:
                matched = [queue.popleft()]
                if block["recipe"] == "joint" and name == "concordance":
                    matched.extend(queue)
                    queue.clear()
                row["call_ids"] = [c["id"] for c in matched]
                status, mismatches, runtime_out, unverifiable = _call_status(
                    step, matched, parent_of=merged_parent_of
                )
                if mismatches:
                    row["param_mismatches"] = mismatches
                if runtime_out:
                    row["runtime_params"] = runtime_out
                if unverifiable:
                    row["unverifiable_params"] = unverifiable
                matched_calls = matched
            elif prior_calls and name in PREFIX_STEPS.get(block["recipe"], set()):
                row.update(call_ids=[c["id"] for c in prior_calls], reused_from=producer)
                status, mismatches, runtime_out, unverifiable = _call_status(
                    step, prior_calls, parent_of=merged_parent_of
                )
                if mismatches:
                    row["param_mismatches"] = mismatches
                if runtime_out:
                    row["runtime_params"] = runtime_out
                if unverifiable:
                    row["unverifiable_params"] = unverifiable
                if status == "done":
                    status = "reused"
                matched_calls = prior_calls
            elif reason:
                row["reason"] = reason
                status = "skipped"
            elif outcomes.get(ds) in ("paused", "dropped"):
                status = outcomes[ds]
            elif outcomes.get(ds) in ("failed", "not_started"):
                status = "not_run"
            else:
                status = "missing"
            if status in ("done", "reused"):
                completed[ds, name, card] = row["call_ids"]
                if matched_calls:
                    call_map[ds, name, card] = matched_calls
            rows.append({**row, "status": status})

    for queue in queues.values():
        for call in queue:
            rows.append({"dataset": call.get("dataset"), "step": None, "card": call.get("card"),
                         "status": "extra", "call_ids": [call["id"]]})
    failed = [ds for ds, outcome in outcomes.items() if outcome == "failed"]
    return {"counts": dict(Counter(r["status"] for r in rows)), "steps": rows, "failed_datasets": failed}


def latest_audits(project):
    """A partial rerun supersedes only its selected blocks within the same plan snapshot."""
    from .provenance import RUNS

    seen = set()
    plan_hash = None
    paths = sorted((Path(project) / RUNS).glob("*/run.json"), reverse=True)
    for path in paths:
        try:
            run = json.loads(path.read_text(encoding="utf-8"))
            if not isinstance(run, dict):
                raise ValueError("run.json must be a JSON object")
        except (OSError, ValueError) as exc:
            yield path, {"error": f"unreadable run.json ({type(exc).__name__}: {exc})"}, {"*"}
            continue
        if run.get("kind") != "plan":
            continue
        if not run.get("execution"):
            # Legacy runs had no execution manifest to reconcile.
            break
        if plan_hash is None:
            plan_hash = run.get("plan_sha256")
        if plan_hash != run.get("plan_sha256"):
            break
        selected = {block["dataset"] for block in run["execution"]}
        if selected - seen:
            audit = run.get("execution_audit")
            if run.get("status") == "running":
                audit = {"error": "run still in progress"}
            elif not audit:
                audit = {"error": "missing execution_audit"}
            elif "steps_sha256" in audit:
                _, actual = read_step_log(path.with_name("steps.jsonl"), parse=False)
                if actual != audit["steps_sha256"]:
                    audit = {"error": "steps.jsonl missing or changed after the run"}
            yield path, audit, selected - seen
        seen.update(selected)
        if not run.get("only"):
            break
