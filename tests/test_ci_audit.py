"""Regression tests for CI preflight, JUnit node ownership, and method-card coverage audit (E4)."""
from __future__ import annotations

import json
from pathlib import Path

from bioflow import ci_audit


def _write_junit(path: Path, cases: list[tuple[str, str, str, str]]) -> Path:
    lines = ['<?xml version="1.0" encoding="utf-8"?><testsuites><testsuite name="pytest">']
    for classname, name, status, msg in cases:
        if status == "passed":
            lines.append(f'<testcase classname="{classname}" name="{name}" time="0.01" />')
        elif status == "skipped":
            lines.append(
                f'<testcase classname="{classname}" name="{name}" time="0.00">'
                f'<skipped message="{msg}" /></testcase>'
            )
        elif status == "failed":
            lines.append(
                f'<testcase classname="{classname}" name="{name}" time="0.01">'
                f'<failure message="{msg}">{msg}</failure></testcase>'
            )
    lines.append("</testsuite></testsuites>")
    path.write_text("".join(lines), encoding="utf-8")
    return path


def _sample_manifest(tmp_path: Path, *, forbid_deletions: bool = False) -> Path:
    manifest = {
        "schema_version": 1,
        "splits": {
            "tests/test_wechat_batch2.py::test_batch2_project_outputs_written": [
                "tests/test_wechat_batch2.py::test_batch2_commot_project_outputs_written",
                "tests/test_wechat_batch2.py::test_batch2_admet_project_outputs_written",
            ]
        },
        "profiles": {
            "mini": {
                "requires_r_stack": False,
                "forbid_unexplained_deletions": forbid_deletions,
                "required_imports": ["json", "bioflow"],
            }
        },
        "required_node_owners": {
            "tests/test_doctor.py::test_json_schema": ["mini"],
            "tests/test_wechat_batch2.py::test_batch2_admet_project_outputs_written": ["mini"],
        },
        "baseline_nodes": [
            "tests/test_doctor.py::test_json_schema",
            "tests/test_wechat_batch2.py::test_batch2_project_outputs_written",
            "tests/test_review.py::test_clean_project_passes_and_writes_latest",
        ],
    }
    mpath = tmp_path / "ci-coverage.json"
    mpath.write_text(json.dumps(manifest), encoding="utf-8")
    return mpath


def test_audit_passes_when_required_nodes_execute(tmp_path):
    mpath = _sample_manifest(tmp_path, forbid_deletions=True)
    jpath = _write_junit(
        tmp_path / "junit.xml",
        [
            ("tests.test_doctor", "test_json_schema", "passed", ""),
            ("tests.test_wechat_batch2", "test_batch2_commot_project_outputs_written", "skipped", "missing commot"),
            ("tests.test_wechat_batch2", "test_batch2_admet_project_outputs_written", "passed", ""),
            ("tests.test_review", "test_clean_project_passes_and_writes_latest", "passed", ""),
            ("tests.test_dependency_isolation", "test_new_case", "passed", ""),
        ],
    )
    out = tmp_path / "audit.json"
    rc = ci_audit.main(["audit", "--profile", "mini", "--junit", str(jpath), "--manifest", str(mpath), "--out", str(out)])
    assert rc == 0
    report = json.loads(out.read_text(encoding="utf-8"))
    assert report["ok"] is True
    assert report["node_diff"]["added"] == ["tests/test_dependency_isolation.py::test_new_case"]
    assert report["node_diff"]["deleted"] == []
    assert report["node_diff"]["split"]["tests/test_wechat_batch2.py::test_batch2_project_outputs_written"]["all_present"]
    assert report["method_cards"]["total_cards"] >= 60
    assert report["method_cards"]["declared_verify_count"] >= 19


def test_audit_fails_on_deleted_or_skipped_required_node(tmp_path):
    mpath = _sample_manifest(tmp_path, forbid_deletions=False)

    # Case 1: required node was deleted / not collected
    j_deleted = _write_junit(
        tmp_path / "deleted.xml",
        [("tests.test_doctor", "test_json_schema", "passed", "")],
    )
    rep_del = ci_audit.run_audit("mini", j_deleted, manifest_path=mpath)
    assert not rep_del["ok"]
    assert any("test_batch2_admet_project_outputs_written" in p and "not collected" in p for p in rep_del["problems"])

    # Case 2: required node was unexpectedly skipped
    j_skipped = _write_junit(
        tmp_path / "skipped.xml",
        [
            ("tests.test_doctor", "test_json_schema", "passed", ""),
            ("tests.test_wechat_batch2", "test_batch2_admet_project_outputs_written", "skipped", "missing rdkit"),
        ],
    )
    rep_skip = ci_audit.run_audit("mini", j_skipped, manifest_path=mpath)
    assert not rep_skip["ok"]
    assert any("unexpectedly skipped" in p and "missing rdkit" in p for p in rep_skip["problems"])

    # Case 3: preflight fails when target package is missing
    bad_manifest = json.loads(mpath.read_text(encoding="utf-8"))
    bad_manifest["profiles"]["mini"]["required_imports"].append("_bf_missing_required_pkg_e4")
    bad_mpath = tmp_path / "bad-manifest.json"
    bad_mpath.write_text(json.dumps(bad_manifest), encoding="utf-8")
    assert ci_audit.main(["preflight", "--profile", "mini", "--manifest", str(bad_mpath)]) == 1
    assert ci_audit.main(["preflight", "--profile", "mini", "--manifest", str(mpath)]) == 0


def test_audit_fails_on_unexplained_baseline_deletion_even_with_higher_pass_count(tmp_path):
    """Total pass count must not mask a dropped baseline test or missing split target."""
    mpath = _sample_manifest(tmp_path, forbid_deletions=True)
    # 5 passing tests (> baseline 3!), but test_clean_project_passes_and_writes_latest was silently dropped
    jpath = _write_junit(
        tmp_path / "inflated.xml",
        [
            ("tests.test_doctor", "test_json_schema", "passed", ""),
            ("tests.test_wechat_batch2", "test_batch2_commot_project_outputs_written", "passed", ""),
            ("tests.test_wechat_batch2", "test_batch2_admet_project_outputs_written", "passed", ""),
            ("tests.test_ci_audit", "test_extra_1", "passed", ""),
            ("tests.test_ci_audit", "test_extra_2", "passed", ""),
            ("tests.test_ci_audit", "test_extra_3", "passed", ""),
        ],
    )
    rep = ci_audit.run_audit("mini", jpath, manifest_path=mpath)
    assert not rep["ok"]
    assert rep["counts"]["passed"] == 6
    assert any(
        "tests/test_review.py::test_clean_project_passes_and_writes_latest" in p for p in rep["problems"]
    )
