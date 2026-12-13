"""Reconcile one resolved execution plan with the method calls recorded in steps.jsonl."""
from __future__ import annotations

import json
from collections import Counter, defaultdict, deque
from pathlib import Path


# Only work inside contrast_prefix() can be attributed to a sibling comparison.
PREFIX_STEPS = {
    "bulk_condition": {"qc"},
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


def reconcile(execution, calls, *, outcomes=None, prefix_sources=None, skips=None):
    """One row per requested step, followed by unmatched calls. Never infer success from a summary."""
    outcomes = outcomes or {}
    prefix_sources = prefix_sources or {}
    skips = skips or {}
    queues = defaultdict(deque)
    datasets = {b["dataset"] for b in execution}
    for call in calls:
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
        run = json.loads(path.read_text(encoding="utf-8"))
        if run.get("kind") != "plan":
            continue
        if "execution_audit" not in run:
            # Older runs have no per-step reconciliation. Don't judge them by newer rules.
            if run.get("status") == "running" and run.get("execution"):
                yield path, {"error": "run still in progress"}, set()
            break
        if plan_hash is None:
            plan_hash = run.get("plan_sha256")
        if plan_hash != run.get("plan_sha256"):
            break
        selected = {block["dataset"] for block in run["execution"]}
        if selected - seen:
            yield path, run["execution_audit"], selected - seen
        seen.update(selected)
        if not run.get("only"):
            break
