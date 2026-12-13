"""Reconcile one resolved execution plan with the method calls recorded in steps.jsonl."""
from __future__ import annotations

import hashlib
import json
from collections import Counter, defaultdict, deque
from pathlib import Path


# Only work inside contrast_prefix() can be attributed to a sibling comparison.
PREFIX_STEPS = {
    "bulk_condition": {"qc", "batch_correction"},
    "omics_condition": {"qc", "impute"},
    "sc_condition": {"qc", "doublets", "normalize", "integration", "annotation"},
    "spatial_condition": {"qc", "normalize", "domains", "annotation", "stats"},
}


def _call_status(step, calls):
    if any(call.get("status") != "done" for call in calls):
        return "failed"
    expected = (step.get("card_version") or {}).get("code")
    if expected and any((c.get("card_version") or {}).get("code") != expected for c in calls):
        return "changed"
    return "reused" if all(c.get("reused_from") for c in calls) else "done"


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


def reconcile(execution, calls, *, outcomes=None, prefix_sources=None, skips=None):
    """One row per requested step, followed by unmatched calls. Never infer success from a summary."""
    outcomes = outcomes or {}
    prefix_sources = prefix_sources or {}
    skips = skips or {}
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
    for block in execution:
        ds = block["dataset"]
        for step in block["steps"]:
            name, card = step["step"], step["card"]
            row = {"dataset": ds, "step": name, "card": card, "call_ids": []}
            queue = queues[ds, f"adhoc:{name}" if card == "adhoc" else card]
            producer = prefix_sources.get(ds)
            prior = completed.get((producer, name, card))
            reason = skips.get(ds, {}).get(name)
            if card is None:
                status = "disabled"
            elif queue:
                matched = [queue.popleft()]
                if block["recipe"] == "joint" and name == "concordance":
                    matched.extend(queue)
                    queue.clear()
                row["call_ids"] = [c["id"] for c in matched]
                status = _call_status(step, matched)
            elif prior and name in PREFIX_STEPS.get(block["recipe"], set()):
                row.update(call_ids=prior, reused_from=producer)
                status = "reused"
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
