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
    baseline_nodes: list[str],
    splits: dict[str, list[str]],
    baseline_skips: dict[str, str] | None = None,
) -> dict:
    cur_set = set(current_cases)
    base_set = set(baseline_nodes)
    split_report: dict[str, dict] = {}
    all_split_targets: set[str] = set()
    for old_node, targets in sorted(splits.items()):
        all_split_targets.update(targets)
        missing_targets = [t for t in targets if t not in cur_set]
        split_report[old_node] = {
            "targets": list(targets),
            "all_present": not missing_targets,
            "missing_targets": missing_targets,
        }

    added = sorted(cur_set - base_set - all_split_targets)
    deleted = sorted(base_set - cur_set - set(splits))
    skipped = {k: v["message"] for k, v in sorted(current_cases.items()) if v["status"] == "skipped"}

    skip_changes: dict[str, list[str]] = {"newly_skipped": [], "newly_executed": []}
    if baseline_skips is not None:
        prev_skip_set = set(baseline_skips)
        cur_skip_set = set(skipped)
        skip_changes["newly_skipped"] = sorted(cur_skip_set - prev_skip_set)
        skip_changes["newly_executed"] = sorted((prev_skip_set & cur_set) - cur_skip_set)

    return {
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

    runs: list[dict] = []
    for vpath in verify_json_paths or []:
        if not vpath.is_file():
            continue
        items = json.loads(vpath.read_text(encoding="utf-8"))
        executed_cards: list[str] = []
        passed_cards: list[str] = []
        failed_cards: list[str] = []
        unexecuted: list[dict] = []
        known_findings: list[dict] = []
        for entry in items:
            cid = entry.get("card", "?")
            findings = entry.get("findings") or []
            has_ran = any(f.get("level") in ("ok", "error", "known", "allowed") for f in findings)
            if has_ran:
                executed_cards.append(cid)
            if entry.get("ok"):
                passed_cards.append(cid)
            else:
                failed_cards.append(cid)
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
        runs.append(
            {
                "source": vpath.name,
                "reported_count": len(items),
                "executed_count": len(executed_cards),
                "passed_count": len(passed_cards),
                "failed_count": len(failed_cards),
                "executed_cards": executed_cards,
                "passed_cards": passed_cards,
                "failed_cards": failed_cards,
                "known_issues": known_findings,
                "unexecuted_examples": unexecuted,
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


def run_audit(
    profile: str,
    junit_path: Path,
    *,
    manifest_path: Path = DEFAULT_COVERAGE,
    verify_jsons: list[Path] | None = None,
    r_env_jsons: list[Path] | None = None,
    baseline_skips_path: Path | None = None,
    timings: dict[str, float] | None = None,
    repo_root: Path = ROOT,
) -> dict:
    manifest = load_coverage_manifest(manifest_path)
    if profile not in manifest.get("profiles", {}):
        raise KeyError(f"Unknown CI profile {profile!r}")

    cases, suite_errors = parse_junit_xml(junit_path, repo_root=repo_root)
    baseline_skips = None
    if baseline_skips_path and baseline_skips_path.is_file():
        baseline_skips = json.loads(baseline_skips_path.read_text(encoding="utf-8"))

    node_diff = diff_nodes(
        cases,
        manifest.get("baseline_nodes") or [],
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
            baseline_skips_path=args.baseline_skips,
            timings=_parse_timings(args.timing),
        )
        if args.out:
            args.out.parent.mkdir(parents=True, exist_ok=True)
            args.out.write_text(json.dumps(report, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        c = report["counts"]
        mc = report["method_cards"]
        print(
            f"CI Audit [{args.profile}]: ok={report['ok']} | collected={c['collected']} "
            f"passed={c['passed']} skipped={c['skipped']} failed={c['failed']} error={c['error']} | "
            f"required_verified={report['required_nodes_verified_count']} | "
            f"cards={mc['total_cards']} (declared_verify={mc['declared_verify_count']})"
        )
        if not report["ok"]:
            for prob in report["problems"]:
                sys.stderr.write(f"AUDIT FAIL [{args.profile}]: {prob}\n")
            return 1
        return 0

    return 2


if __name__ == "__main__":
    raise SystemExit(main())
