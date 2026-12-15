"""Regression tests for CI preflight, JUnit node ownership, and method-card coverage audit (E4)."""
from __future__ import annotations

import json
from pathlib import Path
from xml.sax.saxutils import escape, quoteattr

from bioflow import ci_audit


def _write_junit(path: Path, cases: list[tuple[str, str, str, str]]) -> Path:
    lines = ['<?xml version="1.0" encoding="utf-8"?><testsuites><testsuite name="pytest">']
    for classname, name, status, msg in cases:
        c_attr = quoteattr(classname)
        n_attr = quoteattr(name)
        m_attr = quoteattr(msg)
        m_text = escape(msg)
        if status == "passed":
            lines.append(f'<testcase classname={c_attr} name={n_attr} time="0.01" />')
        elif status == "skipped":
            lines.append(
                f'<testcase classname={c_attr} name={n_attr} time="0.00">'
                f'<skipped message={m_attr} /></testcase>'
            )
        elif status == "failed":
            lines.append(
                f'<testcase classname={c_attr} name={n_attr} time="0.01">'
                f'<failure message={m_attr}>{m_text}</failure></testcase>'
            )
        elif status == "error":
            lines.append(
                f'<testcase classname={c_attr} name={n_attr} time="0.01">'
                f'<error message={m_attr}>{m_text}</error></testcase>'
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


def _nodeid_to_junit_tuple(nodeid: str, status: str = "passed", msg: str = "") -> tuple[str, str, str, str]:
    mod_part, test_name = nodeid.split("::", 1)
    classname = mod_part.removesuffix(".py").replace("/", ".")
    return (classname, test_name, status, msg)


def _write_baseline_file(
    path: Path,
    *,
    profile: str,
    nodes: list[str] | None,
    skips: dict[str, str] | None = None,
    source: dict | None = None,
) -> Path:
    payload: dict = {
        "schema_version": 1,
        "profile": profile,
        "source": source or {"commit": "synthetic", "ci_run_id": "1"},
    }
    if nodes is not None:
        payload["nodes"] = nodes
    if skips is not None:
        payload["skips"] = skips
    path.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return path


def test_summarize_method_cards_excludes_unexecuted_partial_known_and_failed_from_passed(tmp_path):
    vpath = tmp_path / "verify-mixed.json"
    vpath.write_text(
        json.dumps(
            [
                {
                    "card": "clean_card_ok",
                    "ok": True,
                    "findings": [
                        {"gate": "static", "level": "ok", "check": "declared_call", "message": "ok"},
                        {"gate": "paradigm", "level": "allowed", "check": "handrolled", "message": "allowed"},
                        {"gate": "paradigm", "level": "warn", "check": "input_size", "message": "small input"},
                    ],
                },
                {
                    "card": "unexecuted_warn_card",
                    "ok": True,
                    "findings": [
                        {
                            "gate": "reference",
                            "level": "warn",
                            "check": "big_ref",
                            "message": "not run: set BIOFLOW_BIG_REFERENCES",
                        }
                    ],
                },
                {
                    "card": "unexecuted_skipped_card",
                    "ok": True,
                    "findings": [
                        {"gate": "reference", "level": "skipped", "check": "opt_ref", "message": "skipped"}
                    ],
                },
                {
                    "card": "partial_card",
                    "ok": True,
                    "findings": [
                        {"gate": "reference", "level": "ok", "check": "check_a", "message": "ran"},
                        {"gate": "reference", "level": "warn", "check": "check_b", "message": "not run: unset env"},
                    ],
                },
                {
                    "card": "known_issue_card",
                    "ok": True,
                    "findings": [
                        {"gate": "reference", "level": "ok", "check": "vignette_main", "message": "ran"},
                        {"gate": "reference", "level": "known", "check": "vignette_fallback", "message": "known gap"},
                    ],
                },
                {
                    "card": "failed_card",
                    "ok": False,
                    "findings": [
                        {"gate": "paradigm", "level": "error", "check": "padj_bh", "message": "non-BH"},
                    ],
                },
                {
                    "card": "spoofed_ok_error_card",
                    "ok": True,
                    "findings": [
                        {"gate": "paradigm", "level": "error", "check": "bad_check", "message": "boom"},
                    ],
                },
            ]
        ),
        encoding="utf-8",
    )

    run = ci_audit.summarize_method_cards([vpath])["verification_runs"][0]
    assert run["gate_ok"] is False
    assert run["fully_verified"] is False
    assert run["reported_count"] == 7
    assert run["gate_passed_cards"] == [
        "clean_card_ok",
        "unexecuted_warn_card",
        "unexecuted_skipped_card",
        "partial_card",
        "known_issue_card",
        "spoofed_ok_error_card",
    ]
    assert run["executed_cards"] == [
        "clean_card_ok",
        "partial_card",
        "known_issue_card",
        "failed_card",
        "spoofed_ok_error_card",
    ]
    assert run["unexecuted_cards"] == ["unexecuted_warn_card", "unexecuted_skipped_card"]
    assert run["partial_cards"] == ["partial_card"]
    assert run["partial_execution"] == [
        {"card": "partial_card", "executed_checks": ["check_a"], "unexecuted_checks": ["check_b"]}
    ]
    assert run["known_issue_cards"] == ["known_issue_card"]
    assert run["failed_cards"] == ["failed_card", "spoofed_ok_error_card"]
    # Anti-trivial-fix: cleanly executed cards MUST pass, while unexecuted/partial/known/failed MUST NOT
    assert run["passed_cards"] == ["clean_card_ok"]
    assert set(run["passed_cards"]) <= set(run["executed_cards"])
    assert "category_rules" in run

    # Positive all-clean run -> fully_verified=True
    clean_path = tmp_path / "verify-all-clean.json"
    clean_path.write_text(
        json.dumps(
            [
                {
                    "card": "clean_a",
                    "ok": True,
                    "findings": [{"gate": "static", "level": "ok", "check": "c1", "message": "ok"}],
                },
                {
                    "card": "clean_b",
                    "ok": True,
                    "findings": [
                        {"gate": "static", "level": "allowed", "check": "c2", "message": "allowed"},
                        {"gate": "paradigm", "level": "warn", "check": "c3", "message": "small n"},
                    ],
                },
            ]
        ),
        encoding="utf-8",
    )
    clean_run = ci_audit.summarize_method_cards([clean_path])["verification_runs"][0]
    assert clean_run["gate_ok"] is True
    assert clean_run["fully_verified"] is True
    assert clean_run["passed_cards"] == ["clean_a", "clean_b"]
    assert clean_run["executed_cards"] == ["clean_a", "clean_b"]


def test_summarize_method_cards_strict_and_reference_ci_payload_counts(tmp_path, capsys):
    strict_cards = [
        {
            "card": f"card_{i:02d}",
            "ok": True,
            "findings": [
                {"gate": "static", "level": "ok", "check": "declared_call", "message": "ok"},
                *(
                    [{"gate": "paradigm", "level": "warn", "check": "signed_full_ranking", "message": "335 features"}]
                    if i == 0
                    else []
                ),
            ],
        }
        for i in range(23)
    ]
    ref_cards = [
        {
            "card": f"card_{i:02d}",
            "ok": True,
            "findings": [{"gate": "reference", "level": "ok", "check": f"ref_{i}", "message": "ran"}],
        }
        for i in range(20)
    ] + [
        {
            "card": "bayesprism_deconv",
            "ok": True,
            "findings": [
                {
                    "gate": "reference",
                    "level": "warn",
                    "check": "bayesprism_tutorial_gbm",
                    "message": "not run: set BIOFLOW_BIG_REFERENCES",
                }
            ],
        },
        {
            "card": "tf_upstream_regulators",
            "ok": True,
            "findings": [
                {"gate": "reference", "level": "ok", "check": "chea3_hallmark_regulators", "message": "ran"},
                {
                    "gate": "reference",
                    "level": "warn",
                    "check": "homer_hallmark_motifs",
                    "message": "not run: set BIOFLOW_HOMER",
                },
            ],
        },
        {
            "card": "bulk_deseq2",
            "ok": True,
            "findings": [
                {"gate": "reference", "level": "ok", "check": "pasilla_deseq2_vignette", "message": "ran"},
                {"gate": "reference", "level": "known", "check": "airway_pydeseq2_fallback", "message": "known gap"},
            ],
        },
    ]

    strict_path = tmp_path / "verify-strict.json"
    ref_path = tmp_path / "verify-reference.json"
    strict_path.write_text(json.dumps(strict_cards), encoding="utf-8")
    ref_path.write_text(json.dumps(ref_cards), encoding="utf-8")

    summary = ci_audit.summarize_method_cards([strict_path, ref_path])
    strict_run, ref_run = summary["verification_runs"]

    assert strict_run["reported_count"] == 23
    assert strict_run["gate_passed_count"] == 23
    assert strict_run["executed_count"] == 23
    assert strict_run["passed_count"] == 23
    assert strict_run["fully_verified"] is True

    assert ref_run["reported_count"] == 23
    assert ref_run["gate_passed_count"] == 23
    assert ref_run["executed_count"] == 22
    assert ref_run["passed_count"] == 20
    assert ref_run["partial_cards"] == ["tf_upstream_regulators"]
    assert ref_run["unexecuted_cards"] == ["bayesprism_deconv"]
    assert ref_run["known_issue_cards"] == ["bulk_deseq2"]
    assert ref_run["fully_verified"] is False
    assert set(ref_run["passed_cards"]) <= set(ref_run["executed_cards"])

    # Verify CLI output never claims partial/unexecuted/known-issue run is fully verified
    mpath = _sample_manifest(tmp_path, forbid_deletions=False)
    jpath = _write_junit(
        tmp_path / "junit.xml",
        [
            ("tests.test_doctor", "test_json_schema", "passed", ""),
            ("tests.test_wechat_batch2", "test_batch2_admet_project_outputs_written", "passed", ""),
        ],
    )
    rc = ci_audit.main(
        [
            "audit",
            "--profile",
            "mini",
            "--junit",
            str(jpath),
            "--manifest",
            str(mpath),
            "--verify-json",
            str(strict_path),
            "--verify-json",
            str(ref_path),
        ]
    )
    assert rc == 0
    stdout = capsys.readouterr().out
    assert "Verify Run [verify-strict.json]: gate_ok=True fully_verified=True" in stdout
    assert "Verify Run [verify-reference.json]: gate_ok=True fully_verified=False" in stdout
    assert "executed=22 passed=20 partial=1 unexecuted=1 known_issues=1" in stdout


def test_runtime_profile_scoped_baseline_has_zero_deletions_and_reproduces_old_full_mismatch(tmp_path):
    runtime_baseline_path = ci_audit.ROOT / "environments" / "ci-baselines" / "runtime.json"
    full_baseline_path = ci_audit.ROOT / "environments" / "ci-baselines" / "full.json"
    runtime_baseline = json.loads(runtime_baseline_path.read_text(encoding="utf-8"))
    manifest = ci_audit.load_coverage_manifest(ci_audit.DEFAULT_COVERAGE)
    runtime_required = {
        nid for nid, owners in (manifest.get("required_node_owners") or {}).items() if "runtime" in owners
    }

    # Simulate current runtime job executing its scoped suite (including newly added required tests)
    all_runtime_nodes = sorted(set(runtime_baseline["nodes"]) | runtime_required)
    cases = []
    for nid in all_runtime_nodes:
        if nid in runtime_baseline["skips"] and nid not in runtime_required:
            cases.append(_nodeid_to_junit_tuple(nid, "skipped", runtime_baseline["skips"][nid]))
        else:
            cases.append(_nodeid_to_junit_tuple(nid, "passed", ""))
    jpath = _write_junit(tmp_path / "runtime-junit.xml", cases)

    rep_runtime = ci_audit.run_audit("runtime", jpath, manifest_path=ci_audit.DEFAULT_COVERAGE)
    assert rep_runtime["ok"] is True, rep_runtime["problems"]
    assert rep_runtime["baseline"]["collection_status"] == "compared"
    assert rep_runtime["baseline"]["skip_status"] == "compared"
    assert rep_runtime["baseline"]["collection_count"] == 78
    assert rep_runtime["node_diff"]["deleted"] == []
    assert rep_runtime["node_diff"]["split"] == {}

    # Regression: forcing the full baseline onto the runtime JUnit reproduces >400 false deletions
    rep_wrong_baseline = ci_audit.run_audit(
        "runtime",
        jpath,
        manifest_path=ci_audit.DEFAULT_COVERAGE,
        baseline_file=full_baseline_path,
    )
    assert len(rep_wrong_baseline["node_diff"]["deleted"]) > 400


def test_compat_profile_scoped_baseline_has_zero_deletions(tmp_path):
    compat_baseline_path = ci_audit.ROOT / "environments" / "ci-baselines" / "compat.json"
    compat_baseline = json.loads(compat_baseline_path.read_text(encoding="utf-8"))
    cases = []
    for nid in compat_baseline["nodes"]:
        if nid in compat_baseline["skips"]:
            cases.append(_nodeid_to_junit_tuple(nid, "skipped", compat_baseline["skips"][nid]))
        else:
            cases.append(_nodeid_to_junit_tuple(nid, "passed", ""))
    jpath = _write_junit(tmp_path / "compat-junit.xml", cases)

    rep = ci_audit.run_audit("compat", jpath, manifest_path=ci_audit.DEFAULT_COVERAGE)
    assert rep["ok"] is True, rep["problems"]
    assert rep["baseline"]["collection_status"] == "compared"
    assert rep["baseline"]["collection_count"] == 10
    assert rep["baseline"]["skip_count"] == 5
    assert rep["node_diff"]["deleted"] == []
    assert rep["node_diff"]["split"] == {}


def test_optional_test_newly_skipped_records_reason_and_passes(tmp_path):
    mpath = _sample_manifest(tmp_path, forbid_deletions=True)
    bpath = _write_baseline_file(
        tmp_path / "base.json",
        profile="mini",
        nodes=[
            "tests/test_doctor.py::test_json_schema",
            "tests/test_wechat_batch2.py::test_batch2_admet_project_outputs_written",
            "tests/test_review.py::test_optional_case",
        ],
        skips={},
    )
    jpath = _write_junit(
        tmp_path / "junit.xml",
        [
            ("tests.test_doctor", "test_json_schema", "passed", ""),
            ("tests.test_wechat_batch2", "test_batch2_admet_project_outputs_written", "passed", ""),
            ("tests.test_review", "test_optional_case", "skipped", "missing optional foo"),
        ],
    )
    rep = ci_audit.run_audit("mini", jpath, manifest_path=mpath, baseline_file=bpath)
    assert rep["ok"] is True
    sc = rep["node_diff"]["skip_changes"]
    assert sc["compared"] is True
    assert sc["status"] == "compared"
    assert sc["newly_skipped"] == [{"nodeid": "tests/test_review.py::test_optional_case", "reason": "missing optional foo"}]
    assert sc["newly_executed"] == []


def test_previously_skipped_test_restored_to_passed_records_reason_and_status(tmp_path):
    mpath = _sample_manifest(tmp_path, forbid_deletions=False)
    bpath = _write_baseline_file(
        tmp_path / "base.json",
        profile="mini",
        nodes=[
            "tests/test_doctor.py::test_json_schema",
            "tests/test_wechat_batch2.py::test_batch2_admet_project_outputs_written",
            "tests/test_review.py::test_optional_case",
        ],
        skips={"tests/test_review.py::test_optional_case": "missing optional foo"},
    )
    jpath = _write_junit(
        tmp_path / "junit.xml",
        [
            ("tests.test_doctor", "test_json_schema", "passed", ""),
            ("tests.test_wechat_batch2", "test_batch2_admet_project_outputs_written", "passed", ""),
            ("tests.test_review", "test_optional_case", "passed", ""),
        ],
    )
    rep = ci_audit.run_audit("mini", jpath, manifest_path=mpath, baseline_file=bpath)
    assert rep["ok"] is True
    sc = rep["node_diff"]["skip_changes"]
    assert sc["newly_skipped"] == []
    assert sc["newly_executed"] == [
        {
            "nodeid": "tests/test_review.py::test_optional_case",
            "reason": "missing optional foo",
            "status": "passed",
        }
    ]


def test_deleted_uncollected_or_failed_previously_skipped_test_is_not_restored(tmp_path):
    mpath = _sample_manifest(tmp_path, forbid_deletions=False)
    bpath = _write_baseline_file(
        tmp_path / "base.json",
        profile="mini",
        nodes=[
            "tests/test_doctor.py::test_json_schema",
            "tests/test_wechat_batch2.py::test_batch2_admet_project_outputs_written",
            "tests/test_review.py::test_skip_deleted",
            "tests/test_review.py::test_skip_failed",
            "tests/test_review.py::test_skip_errored",
        ],
        skips={
            "tests/test_review.py::test_skip_deleted": "was skipped before deletion",
            "tests/test_review.py::test_skip_failed": "was skipped before failing",
            "tests/test_review.py::test_skip_errored": "was skipped before erroring",
        },
    )
    # test_skip_deleted is omitted (deleted/uncollected), test_skip_failed failed, test_skip_errored errored
    jpath = _write_junit(
        tmp_path / "junit.xml",
        [
            ("tests.test_doctor", "test_json_schema", "passed", ""),
            ("tests.test_wechat_batch2", "test_batch2_admet_project_outputs_written", "passed", ""),
            ("tests.test_review", "test_skip_failed", "failed", "assertion failed"),
            ("tests.test_review", "test_skip_errored", "error", "fixture crashed"),
        ],
    )
    rep = ci_audit.run_audit("mini", jpath, manifest_path=mpath, baseline_file=bpath)
    assert rep["ok"] is False
    assert rep["node_diff"]["skip_changes"]["newly_executed"] == []


def test_required_node_deleted_skipped_and_missing_import_exit_one(tmp_path):
    mpath = _sample_manifest(tmp_path, forbid_deletions=False)
    j_del = _write_junit(tmp_path / "del.xml", [("tests.test_doctor", "test_json_schema", "passed", "")])
    assert ci_audit.main(["audit", "--profile", "mini", "--junit", str(j_del), "--manifest", str(mpath)]) == 1

    j_skip = _write_junit(
        tmp_path / "skip.xml",
        [
            ("tests.test_doctor", "test_json_schema", "passed", ""),
            ("tests.test_wechat_batch2", "test_batch2_admet_project_outputs_written", "skipped", "missing dep"),
        ],
    )
    assert ci_audit.main(["audit", "--profile", "mini", "--junit", str(j_skip), "--manifest", str(mpath)]) == 1

    bad_manifest = json.loads(mpath.read_text(encoding="utf-8"))
    bad_manifest["profiles"]["mini"]["required_imports"].append("_bf_missing_dep_e4")
    bad_mpath = tmp_path / "bad.json"
    bad_mpath.write_text(json.dumps(bad_manifest), encoding="utf-8")
    assert ci_audit.main(["preflight", "--profile", "mini", "--manifest", str(bad_mpath)]) == 1


def test_missing_baseline_marks_not_compared_while_required_checks_still_run(tmp_path):
    missing_baseline = tmp_path / "does-not-exist.json"
    manifest = {
        "schema_version": 1,
        "splits": {},
        "profiles": {
            "mini": {
                "baseline_file": str(missing_baseline),
                "requires_r_stack": False,
                "forbid_unexplained_deletions": True,
                "required_imports": ["json"],
            }
        },
        "required_node_owners": {
            "tests/test_doctor.py::test_json_schema": ["mini"],
        },
    }
    mpath = tmp_path / "manifest.json"
    mpath.write_text(json.dumps(manifest), encoding="utf-8")

    # Passing required node -> ok=True, both collection and skips explicitly marked not_compared
    j_ok = _write_junit(tmp_path / "ok.xml", [("tests.test_doctor", "test_json_schema", "passed", "")])
    rep_ok = ci_audit.run_audit("mini", j_ok, manifest_path=mpath)
    assert rep_ok["ok"] is True
    assert rep_ok["baseline"]["collection_status"] == "not_compared"
    assert rep_ok["baseline"]["skip_status"] == "not_compared"
    assert rep_ok["node_diff"]["collection_compared"] is False
    assert rep_ok["node_diff"]["collection_baseline_status"] == "not_compared"
    assert rep_ok["node_diff"]["added"] == []
    assert rep_ok["node_diff"]["deleted"] == []
    assert rep_ok["node_diff"]["skip_changes"]["compared"] is False
    assert rep_ok["node_diff"]["skip_changes"]["status"] == "not_compared"
    assert not missing_baseline.exists()

    # Missing required node STILL fails even when baseline is missing
    j_missing_req = _write_junit(tmp_path / "missing_req.xml", [("tests.test_other", "test_something", "passed", "")])
    assert ci_audit.main(["audit", "--profile", "mini", "--junit", str(j_missing_req), "--manifest", str(mpath)]) == 1


def test_empty_and_unchanged_baselines_report_zero_diff_and_never_overwrite(tmp_path):
    mpath = _sample_manifest(tmp_path, forbid_deletions=True)
    empty_bpath = _write_baseline_file(tmp_path / "empty.json", profile="mini", nodes=[], skips={})
    jpath = _write_junit(
        tmp_path / "junit.xml",
        [
            ("tests.test_doctor", "test_json_schema", "passed", ""),
            ("tests.test_wechat_batch2", "test_batch2_admet_project_outputs_written", "passed", ""),
        ],
    )
    rep_empty = ci_audit.run_audit("mini", jpath, manifest_path=mpath, baseline_file=empty_bpath)
    assert rep_empty["ok"] is True
    assert rep_empty["baseline"]["collection_status"] == "compared"
    assert rep_empty["baseline"]["skip_status"] == "compared"
    assert rep_empty["node_diff"]["added"] == [
        "tests/test_doctor.py::test_json_schema",
        "tests/test_wechat_batch2.py::test_batch2_admet_project_outputs_written",
    ]
    assert rep_empty["node_diff"]["deleted"] == []
    assert rep_empty["node_diff"]["skip_changes"]["newly_skipped"] == []
    assert rep_empty["node_diff"]["skip_changes"]["newly_executed"] == []

    # Non-empty matching baseline -> 0 diff and file never auto-overwritten
    exact_bpath = _write_baseline_file(
        tmp_path / "exact.json",
        profile="mini",
        nodes=[
            "tests/test_doctor.py::test_json_schema",
            "tests/test_wechat_batch2.py::test_batch2_admet_project_outputs_written",
        ],
        skips={},
    )
    before_bytes = exact_bpath.read_bytes()
    rep_exact = ci_audit.run_audit("mini", jpath, manifest_path=mpath, baseline_file=exact_bpath)
    assert rep_exact["ok"] is True
    assert rep_exact["node_diff"]["added"] == []
    assert rep_exact["node_diff"]["deleted"] == []
    assert rep_exact["node_diff"]["skip_changes"]["newly_skipped"] == []
    assert rep_exact["node_diff"]["skip_changes"]["newly_executed"] == []
    assert exact_bpath.read_bytes() == before_bytes


def test_full_profile_forbids_unexplained_deletion_and_missing_split_target(tmp_path):
    mpath = _sample_manifest(tmp_path, forbid_deletions=True)
    # Split parent is in baseline_nodes; one split target (commot) is missing
    j_missing_split = _write_junit(
        tmp_path / "missing_split.xml",
        [
            ("tests.test_doctor", "test_json_schema", "passed", ""),
            ("tests.test_wechat_batch2", "test_batch2_admet_project_outputs_written", "passed", ""),
            ("tests.test_review", "test_clean_project_passes_and_writes_latest", "passed", ""),
        ],
    )
    rep_split = ci_audit.run_audit("mini", j_missing_split, manifest_path=mpath)
    assert rep_split["ok"] is False
    split_entry = rep_split["node_diff"]["split"]["tests/test_wechat_batch2.py::test_batch2_project_outputs_written"]
    assert split_entry["all_present"] is False
    assert split_entry["missing_targets"] == [
        "tests/test_wechat_batch2.py::test_batch2_commot_project_outputs_written"
    ]
    assert ci_audit.main(["audit", "--profile", "mini", "--junit", str(j_missing_split), "--manifest", str(mpath)]) == 1


def test_cli_baseline_file_and_baseline_skips_override_precedence(tmp_path):
    manifest_base = _write_baseline_file(
        tmp_path / "manifest-base.json",
        profile="mini",
        nodes=["tests/test_doctor.py::test_json_schema"],
        skips={"tests/test_review.py::test_opt": "old skip"},
    )
    override_base = _write_baseline_file(
        tmp_path / "override-base.json",
        profile="mini",
        nodes=[
            "tests/test_doctor.py::test_json_schema",
            "tests/test_wechat_batch2.py::test_batch2_admet_project_outputs_written",
        ],
        skips={"tests/test_review.py::test_opt": "override skip"},
    )
    manifest = {
        "schema_version": 1,
        "splits": {},
        "profiles": {
            "mini": {
                "baseline_file": str(manifest_base),
                "requires_r_stack": False,
                "forbid_unexplained_deletions": False,
                "required_imports": ["json"],
            }
        },
        "required_node_owners": {"tests/test_doctor.py::test_json_schema": ["mini"]},
    }
    mpath = tmp_path / "manifest.json"
    mpath.write_text(json.dumps(manifest), encoding="utf-8")
    jpath = _write_junit(
        tmp_path / "junit.xml",
        [
            ("tests.test_doctor", "test_json_schema", "passed", ""),
            ("tests.test_wechat_batch2", "test_batch2_admet_project_outputs_written", "passed", ""),
            ("tests.test_review", "test_opt", "passed", ""),
        ],
    )
    out = tmp_path / "out.json"
    rc = ci_audit.main(
        [
            "audit",
            "--profile",
            "mini",
            "--junit",
            str(jpath),
            "--manifest",
            str(mpath),
            "--baseline-file",
            str(override_base),
            "--baseline-skips",
            str(tmp_path / "missing-skips.json"),
            "--out",
            str(out),
        ]
    )
    assert rc == 0
    rep = json.loads(out.read_text(encoding="utf-8"))
    assert rep["baseline"]["collection_status"] == "compared"
    assert rep["baseline"]["collection_count"] == 2
    assert rep["baseline"]["skip_status"] == "not_compared"
    assert rep["node_diff"]["skip_changes"]["compared"] is False
