"""CI preflight, JUnit node coverage audit, environment summary, and method-card report (E4)."""
from __future__ import annotations

import argparse
import importlib.metadata
import json
import os
import platform
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

from . import methods, verify_official
from .testing import preflight_imports

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_COVERAGE = ROOT / "environments" / "ci-coverage.json"


def load_coverage_manifest(path: Path = DEFAULT_COVERAGE) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _classname_to_node_prefix(classname: str, repo_root: Path = ROOT) -> str:
    parts = [p for p in classname.split(".") if p]
    if not parts:
        return ""
    for idx in range(len(parts), 0, -1):
        candidate = repo_root / Path(*parts[:idx]).with_suffix(".py")
        if candidate.is_file():
            rel = "/".join(parts[:idx]) + ".py"
            rest = parts[idx:]
            return "::".join([rel, *rest]) if rest else rel
    if len(parts) >= 2 and parts[-1][:1].isupper():
        return "/".join(parts[:-1]) + ".py::" + parts[-1]
    return "/".join(parts) + ".py"


def parse_junit_xml(xml_path: Path, repo_root: Path = ROOT) -> tuple[dict[str, dict], list[str]]:
    """Parse pytest xunit2 JUnit XML into ``{nodeid: {status, message, time}}`` and suite errors."""
    tree = ET.parse(xml_path)
    root_el = tree.getroot()
    suites = [root_el] if root_el.tag == "testsuite" else list(root_el.findall("testsuite"))
    cases: dict[str, dict] = {}
    suite_errors: list[str] = []

    for suite in suites:
        for tc in suite.findall("testcase"):
            cname = (tc.attrib.get("classname") or "").strip()
            tname = (tc.attrib.get("name") or "").strip()
            elapsed = float(tc.attrib.get("time") or 0.0)
            prefix = _classname_to_node_prefix(cname, repo_root=repo_root) if cname else ""
            nodeid = f"{prefix}::{tname}" if (prefix and tname) else (prefix or tname or "<unknown>")

            skip_el = tc.find("skipped")
            fail_el = tc.find("failure")
            err_el = tc.find("error")
            if err_el is not None:
                status = "error"
                msg = (err_el.attrib.get("message") or (err_el.text or "")).strip()[:300]
            elif fail_el is not None:
                status = "failed"
                msg = (fail_el.attrib.get("message") or (fail_el.text or "")).strip()[:300]
            elif skip_el is not None:
                status = "skipped"
                msg = (skip_el.attrib.get("message") or (skip_el.text or "")).strip()[:300]
            else:
                status = "passed"
                msg = ""
            if not tname and status in ("error", "failed"):
                suite_errors.append(f"collection failure in {cname or '<suite>'}: {msg}")
            cases[nodeid] = {"status": status, "message": msg, "seconds": round(elapsed, 4)}

        declared_errs = int(suite.attrib.get("errors") or 0)
        recorded_errs = sum(1 for v in cases.values() if v["status"] == "error")
        if declared_errs > recorded_errs and not suite_errors:
            suite_errors.append(f"JUnit suite reported {declared_errs} error(s)")

    return cases, suite_errors


def diff_nodes(
    current_cases: dict[str, dict],
    baseline_nodes: list[str] | None,
    splits: dict[str, list[str]],
    baseline_skips: dict[str, str] | None = None,
) -> dict:
    cur_set = set(current_cases)
    skipped = {k: v["message"] for k, v in sorted(current_cases.items()) if v["status"] == "skipped"}

    if baseline_nodes is None:
        collection_compared = False
        collection_baseline_status = "not_compared"
        split_report: dict[str, dict] = {}
        added: list[str] = []
        deleted: list[str] = []
    else:
        collection_compared = True
        collection_baseline_status = "compared"
        base_set = set(baseline_nodes)
        split_report = {}
        all_split_targets: set[str] = set()
        active_splits: set[str] = set()
        for old_node, targets in sorted(splits.items()):
            if old_node not in base_set:
                continue
            active_splits.add(old_node)
            all_split_targets.update(targets)
            missing_targets = [t for t in targets if t not in cur_set]
            split_report[old_node] = {
                "targets": list(targets),
                "all_present": not missing_targets,
                "missing_targets": missing_targets,
            }

        added = sorted(cur_set - base_set - all_split_targets)
        deleted = sorted(base_set - cur_set - active_splits)

    if baseline_skips is None:
        skip_changes: dict = {
            "status": "not_compared",
            "compared": False,
            "newly_skipped": [],
            "newly_executed": [],
        }
    else:
        prev_skip_set = set(baseline_skips)
        cur_skip_set = set(skipped)
        newly_skipped = [
            {"nodeid": nid, "reason": skipped[nid]} for nid in sorted(cur_skip_set - prev_skip_set)
        ]
        newly_executed = [
            {"nodeid": nid, "reason": baseline_skips[nid], "status": "passed"}
            for nid in sorted(prev_skip_set)
            if current_cases.get(nid, {}).get("status") == "passed"
        ]
        skip_changes = {
            "status": "compared",
            "compared": True,
            "newly_skipped": newly_skipped,
            "newly_executed": newly_executed,
        }

    return {
        "collection_compared": collection_compared,
        "collection_baseline_status": collection_baseline_status,
        "added": added,
        "split": split_report,
        "deleted": deleted,
        "skipped": skipped,
        "skip_changes": skip_changes,
    }


def check_required_nodes(
    profile: str,
    current_cases: dict[str, dict],
    manifest: dict,
    node_diff: dict | None = None,
) -> tuple[list[str], dict[str, str]]:
    """Verify every required node owned by ``profile`` was collected and passed without skipping."""
    prof_cfg = manifest["profiles"][profile]
    owners_map: dict[str, list[str]] = manifest.get("required_node_owners") or {}
    owned_nodes = [node for node, owners in owners_map.items() if profile in owners]

    problems: list[str] = []
    verified: dict[str, str] = {}
    for req_node in owned_nodes:
        matches = [
            nid for nid in sorted(current_cases) if nid == req_node or nid.startswith(f"{req_node}[")
        ]
        if not matches:
            problems.append(f"{req_node} (owner={profile}): required test node was not collected")
            continue
        for nid in matches:
            st = current_cases[nid]["status"]
            msg = current_cases[nid]["message"]
            if st == "skipped":
                problems.append(
                    f"{nid} (owner={profile}): required test node was unexpectedly skipped ({msg})"
                )
            elif st != "passed":
                problems.append(f"{nid} (owner={profile}): required test node {st} ({msg})")
            else:
                verified[nid] = "passed"

    if prof_cfg.get("forbid_unexplained_deletions") and node_diff is not None:
        for old_node, sp_info in (node_diff.get("split") or {}).items():
            if sp_info["missing_targets"]:
                problems.append(
                    f"{old_node}: split target(s) missing from collection: {', '.join(sp_info['missing_targets'])}"
                )
        for del_node in node_diff.get("deleted") or []:
            problems.append(f"{del_node}: baseline test node deleted without split/retirement entry")

    return problems, verified


def summarize_method_cards(verify_json_paths: list[Path] | None = None) -> dict:
    """Summarize total cards, declared official-verification cards, executed/passed counts, and unexecuted examples."""
    all_cards = [c["id"] for c in methods.load_cards()]
    declared = verify_official.declared_cards()
    declared_set = set(declared)
    undeclared = [c for c in all_cards if c not in declared_set]

    static_unexecuted_examples: list[dict] = []
    known_issues_declared: list[dict] = []
    for cid in declared:
        spec = verify_official.load_spec(cid) or {}
        for ref in spec.get("reference") or []:
            rid = ref.get("id", "?")
            req_env = ref.get("requires_env")
            if req_env and not os.environ.get(req_env):
                static_unexecuted_examples.append(
                    {
                        "card": cid,
                        "reference": rid,
                        "reason": f"gated by environment variable {req_env} (unset)",
                    }
                )
            if ref.get("known_issue"):
                known_issues_declared.append(
                    {
                        "card": cid,
                        "reference": rid,
                        "known_issue": " ".join(str(ref["known_issue"]).split()),
                    }
                )

    category_rules = {
        "gate_passed_cards": "bool(entry.get('ok'))",
        "executed_cards": "any finding with level in ('ok', 'error', 'known', 'allowed')",
        "unexecuted_cards": "not executed (no finding with level in ('ok', 'error', 'known', 'allowed'))",
        "partial_cards": "executed and has not-run finding (level == 'skipped' or warn starting with 'not run:')",
        "known_issue_cards": "any finding with level == 'known'",
        "failed_cards": "not entry.get('ok') or any finding with level == 'error'",
        "passed_cards": "gate ok, executed, and no not-run, known-issue, or error findings (subset of executed_cards)",
    }

    runs: list[dict] = []
    for vpath in verify_json_paths or []:
        if not vpath.is_file():
            continue
        items = json.loads(vpath.read_text(encoding="utf-8"))
        gate_passed_cards: list[str] = []
        executed_cards: list[str] = []
        passed_cards: list[str] = []
        partial_cards: list[str] = []
        partial_execution: list[dict] = []
        unexecuted_cards: list[str] = []
        known_issue_cards: list[str] = []
        failed_cards: list[str] = []
        unexecuted: list[dict] = []
        known_findings: list[dict] = []

        for entry in items:
            cid = entry.get("card", "?")
            findings = entry.get("findings") or []
            gate_ok_entry = bool(entry.get("ok"))
            has_executed = any(f.get("level") in ("ok", "error", "known", "allowed") for f in findings)
            has_not_run = any(
                f.get("level") == "skipped"
                or (f.get("level") == "warn" and str(f.get("message") or "").startswith("not run:"))
                for f in findings
            )
            has_known = any(f.get("level") == "known" for f in findings)
            has_error = (not gate_ok_entry) or any(f.get("level") == "error" for f in findings)

            if gate_ok_entry:
                gate_passed_cards.append(cid)
            if has_executed:
                executed_cards.append(cid)
            else:
                unexecuted_cards.append(cid)
            if has_executed and has_not_run:
                partial_cards.append(cid)
                executed_checks = list(
                    dict.fromkeys(
                        str(f.get("check") or "")
                        for f in findings
                        if f.get("level") in ("ok", "error", "known", "allowed") and f.get("check")
                    )
                )
                unexecuted_checks = list(
                    dict.fromkeys(
                        str(f.get("check") or "")
                        for f in findings
                        if (
                            f.get("level") == "skipped"
                            or (f.get("level") == "warn" and str(f.get("message") or "").startswith("not run:"))
                        )
                        and f.get("check")
                    )
                )
                partial_execution.append(
                    {
                        "card": cid,
                        "executed_checks": executed_checks,
                        "unexecuted_checks": unexecuted_checks,
                    }
                )
            if has_known:
                known_issue_cards.append(cid)
            if has_error:
                failed_cards.append(cid)
            if gate_ok_entry and has_executed and not has_not_run and not has_known and not has_error:
                passed_cards.append(cid)

            for f in findings:
                lvl = f.get("level")
                msg = str(f.get("message") or "")
                if lvl == "skipped" or (lvl == "warn" and msg.startswith("not run:")):
                    unexecuted.append(
                        {
                            "card": cid,
                            "gate": f.get("gate"),
                            "check": f.get("check"),
                            "reason": msg,
                        }
                    )
                elif lvl == "known" and "/" not in str(f.get("check") or ""):
                    known_findings.append({"card": cid, "check": f.get("check"), "detail": msg})

        gate_ok = all(bool(e.get("ok")) for e in items)
        fully_verified = (
            bool(items)
            and len(passed_cards) == len(items)
            and not failed_cards
            and not partial_cards
            and not unexecuted_cards
            and not known_issue_cards
        )
        runs.append(
            {
                "source": vpath.name,
                "gate_ok": gate_ok,
                "fully_verified": fully_verified,
                "reported_count": len(items),
                "gate_passed_count": len(gate_passed_cards),
                "executed_count": len(executed_cards),
                "passed_count": len(passed_cards),
                "partial_count": len(partial_cards),
                "unexecuted_count": len(unexecuted_cards),
                "known_issue_count": len(known_issue_cards),
                "failed_count": len(failed_cards),
                "gate_passed_cards": gate_passed_cards,
                "executed_cards": executed_cards,
                "passed_cards": passed_cards,
                "partial_cards": partial_cards,
                "partial_execution": partial_execution,
                "unexecuted_cards": unexecuted_cards,
                "known_issue_cards": known_issue_cards,
                "failed_cards": failed_cards,
                "known_issues": known_findings,
                "unexecuted_examples": unexecuted,
                "category_rules": category_rules,
            }
        )

    return {
        "total_cards": len(all_cards),
        "declared_verify_count": len(declared),
        "undeclared_count": len(undeclared),
        "declared_verify_cards": declared,
        "undeclared_cards": undeclared,
        "declared_known_issues": known_issues_declared,
        "env_gated_reference_examples": static_unexecuted_examples,
        "verification_runs": runs,
    }


def collect_env_summary(
    profile: str,
    *,
    r_env_jsons: list[Path] | None = None,
    timings: dict[str, float] | None = None,
) -> dict:
    dists = sorted(
        ((d.metadata["Name"], d.version) for d in importlib.metadata.distributions() if d.metadata.get("Name")),
        key=lambda kv: kv[0].lower(),
    )
    py_packages = {name: ver for name, ver in dists}
    rscript = shutil.which("Rscript")
    r_version = None
    if rscript:
        proc = subprocess.run(
            [rscript, "--vanilla", "-e", "cat(R.version.string)"],
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode == 0:
            r_version = proc.stdout.strip()

    r_reports = []
    for rp in r_env_jsons or []:
        if rp.is_file():
            r_reports.append(json.loads(rp.read_text(encoding="utf-8")))

    return {
        "profile": profile,
        "os": platform.system(),
        "platform": platform.platform(),
        "machine": platform.machine(),
        "python_version": platform.python_version(),
        "python_executable": sys.executable,
        "isolation": {
            "PYTHONNOUSERSITE": os.environ.get("PYTHONNOUSERSITE", ""),
            "PYTHONPATH_set": bool(os.environ.get("PYTHONPATH")),
            "R_LIBS_USER": os.environ.get("R_LIBS_USER", ""),
        },
        "rscript": rscript,
        "r_version": r_version,
        "python_package_count": len(py_packages),
        "python_packages": py_packages,
        "r_profiles": r_reports,
        "timings_seconds": timings or {},
    }


def _resolve_manifest_path(raw: str | Path, *, manifest_path: Path, repo_root: Path) -> Path:
    p = Path(raw)
    if p.is_absolute():
        return p
    if (repo_root / p).is_file():
        return repo_root / p
    if (manifest_path.parent / p).is_file():
        return manifest_path.parent / p
    return repo_root / p


def _load_baseline_payload(
    profile: str,
    manifest: dict,
    *,
    manifest_path: Path,
    repo_root: Path,
    baseline_file: Path | None = None,
    baseline_skips_path: Path | None = None,
) -> tuple[list[str] | None, dict[str, str] | None, dict]:
    prof_cfg = manifest["profiles"][profile]
    chosen_path: Path | None = None
    explicit_or_configured = False
    baseline_nodes: list[str] | None = None
    baseline_skips: dict[str, str] | None = None
    baseline_source: dict | None = None

    if baseline_file is not None:
        explicit_or_configured = True
        bf = Path(baseline_file)
        if bf.is_absolute() or bf.is_file():
            chosen_path = bf
        elif (repo_root / bf).is_file():
            chosen_path = repo_root / bf
        else:
            chosen_path = bf
    else:
        manifest_bf = prof_cfg.get("baseline_file") or (manifest.get("baselines") or {}).get(profile)
        if manifest_bf:
            explicit_or_configured = True
            chosen_path = _resolve_manifest_path(manifest_bf, manifest_path=manifest_path, repo_root=repo_root)

    if explicit_or_configured:
        if chosen_path is not None and chosen_path.is_file():
            payload = json.loads(chosen_path.read_text(encoding="utf-8"))
            if isinstance(payload.get("nodes"), list):
                baseline_nodes = list(payload["nodes"])
            if isinstance(payload.get("skips"), dict):
                baseline_skips = {str(k): str(v) for k, v in payload["skips"].items()}
            if isinstance(payload.get("source"), dict):
                baseline_source = payload["source"]
    elif manifest.get("baseline_nodes") is not None:
        baseline_nodes = list(manifest["baseline_nodes"])
        if isinstance(manifest.get("baseline_skips"), dict):
            baseline_skips = {str(k): str(v) for k, v in manifest["baseline_skips"].items()}
        baseline_source = {"legacy_manifest": str(manifest_path)}

    if baseline_skips_path is not None:
        sp = Path(baseline_skips_path)
        if not sp.is_absolute() and not sp.is_file() and (repo_root / sp).is_file():
            sp = repo_root / sp
        if sp.is_file():
            skip_payload = json.loads(sp.read_text(encoding="utf-8"))
            if isinstance(skip_payload, dict) and isinstance(skip_payload.get("skips"), dict) and "nodes" in skip_payload:
                baseline_skips = {str(k): str(v) for k, v in skip_payload["skips"].items()}
            elif isinstance(skip_payload, dict):
                baseline_skips = {str(k): str(v) for k, v in skip_payload.items()}
            else:
                baseline_skips = None
        else:
            baseline_skips = None

    baseline_meta = {
        "profile": profile,
        "source": baseline_source,
        "collection_status": "compared" if baseline_nodes is not None else "not_compared",
        "collection_count": len(baseline_nodes) if baseline_nodes is not None else 0,
        "skip_status": "compared" if baseline_skips is not None else "not_compared",
        "skip_count": len(baseline_skips) if baseline_skips is not None else 0,
        "baseline_path": str(chosen_path) if chosen_path is not None else None,
    }
    return baseline_nodes, baseline_skips, baseline_meta


def run_audit(
    profile: str,
    junit_path: Path,
    *,
    manifest_path: Path = DEFAULT_COVERAGE,
    verify_jsons: list[Path] | None = None,
    r_env_jsons: list[Path] | None = None,
    baseline_file: Path | None = None,
    baseline_skips_path: Path | None = None,
    timings: dict[str, float] | None = None,
    repo_root: Path = ROOT,
) -> dict:
    manifest = load_coverage_manifest(manifest_path)
    if profile not in manifest.get("profiles", {}):
        raise KeyError(f"Unknown CI profile {profile!r}")

    cases, suite_errors = parse_junit_xml(junit_path, repo_root=repo_root)
    baseline_nodes, baseline_skips, baseline_meta = _load_baseline_payload(
        profile,
        manifest,
        manifest_path=manifest_path,
        repo_root=repo_root,
        baseline_file=baseline_file,
        baseline_skips_path=baseline_skips_path,
    )

    node_diff = diff_nodes(
        cases,
        baseline_nodes,
        manifest.get("splits") or {},
        baseline_skips=baseline_skips,
    )
    req_problems, verified_required = check_required_nodes(profile, cases, manifest, node_diff=node_diff)
    problems = [*suite_errors, *req_problems]

    counts = {"collected": len(cases), "passed": 0, "skipped": 0, "failed": 0, "error": 0}
    for info in cases.values():
        counts[info["status"]] = counts.get(info["status"], 0) + 1

    return {
        "ok": not problems and counts["failed"] == 0 and counts["error"] == 0,
        "profile": profile,
        "counts": counts,
        "problems": problems,
        "baseline": baseline_meta,
        "required_nodes_verified_count": len(verified_required),
        "required_nodes_verified": verified_required,
        "node_diff": node_diff,
        "method_cards": summarize_method_cards(verify_jsons),
        "environment": collect_env_summary(profile, r_env_jsons=r_env_jsons, timings=timings),
    }


def _parse_timings(items: list[str] | None) -> dict[str, float]:
    out: dict[str, float] = {}
    for item in items or []:
        if "=" not in item:
            continue
        k, v = item.split("=", 1)
        out[k.strip()] = round(float(v.strip()), 3)
    return out


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="BioFlow CI coverage & dependency preflight auditor")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_pre = sub.add_parser("preflight", help="Verify mandatory imports for a CI profile before running pytest")
    p_pre.add_argument("--profile", required=True)
    p_pre.add_argument("--manifest", type=Path, default=DEFAULT_COVERAGE)

    p_aud = sub.add_parser("audit", help="Audit JUnit XML against required node ownership and card coverage")
    p_aud.add_argument("--profile", required=True)
    p_aud.add_argument("--junit", type=Path, required=True)
    p_aud.add_argument("--manifest", type=Path, default=DEFAULT_COVERAGE)
    p_aud.add_argument("--verify-json", type=Path, action="append", default=[])
    p_aud.add_argument("--r-env-json", type=Path, action="append", default=[])
    p_aud.add_argument("--baseline-file", type=Path, default=None)
    p_aud.add_argument("--baseline-skips", type=Path, default=None)
    p_aud.add_argument("--timing", action="append", default=[])
    p_aud.add_argument("--out", type=Path, default=None)

    args = parser.parse_args(argv)
    manifest = load_coverage_manifest(args.manifest)
    if args.profile not in manifest.get("profiles", {}):
        sys.stderr.write(f"Unknown profile {args.profile!r}\n")
        return 2

    if args.cmd == "preflight":
        req_mods = manifest["profiles"][args.profile].get("required_imports") or []
        failures = preflight_imports(req_mods)
        if failures:
            for fail in failures:
                sys.stderr.write(f"PREFLIGHT FAIL [{args.profile}]: {fail}\n")
            return 1
        print(f"Preflight OK [{args.profile}]: {len(req_mods)} required module(s) imported cleanly")
        return 0

    if args.cmd == "audit":
        report = run_audit(
            args.profile,
            args.junit,
            manifest_path=args.manifest,
            verify_jsons=args.verify_json,
            r_env_jsons=args.r_env_json,
            baseline_file=args.baseline_file,
            baseline_skips_path=args.baseline_skips,
            timings=_parse_timings(args.timing),
        )
        if args.out:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        c = report["counts"]
        mc = report["method_cards"]
        b = report["baseline"]
        print(
            f"CI Audit [{args.profile}]: ok={report['ok']} | collected={c['collected']} "
            f"passed={c['passed']} skipped={c['skipped']} failed={c['failed']} error={c['error']} | "
            f"baseline={b['collection_status']}/{b['skip_status']} | "
            f"required_verified={report['required_nodes_verified_count']} | "
            f"cards={mc['total_cards']} (declared_verify={mc['declared_verify_count']})"
        )
        for vrun in mc.get("verification_runs") or []:
            print(
                f"  Verify Run [{vrun['source']}]: gate_ok={vrun['gate_ok']} "
                f"fully_verified={vrun['fully_verified']} | "
                f"gate_passed={vrun['gate_passed_count']}/{vrun['reported_count']} "
                f"executed={vrun['executed_count']} passed={vrun['passed_count']} "
                f"partial={vrun['partial_count']} unexecuted={vrun['unexecuted_count']} "
                f"known_issues={vrun['known_issue_count']} failed={vrun['failed_count']}"
            )
        if not report["ok"]:
            for prob in report["problems"]:
                sys.stderr.write(f"AUDIT FAIL [{args.profile}]: {prob}\n")
            return 1
        return 0

    return 2


if __name__ == "__main__":
    raise SystemExit(main())
