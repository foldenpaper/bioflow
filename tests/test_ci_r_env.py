"""Unit and integration tests for declarative R environment and cache isolation (E3)."""
from __future__ import annotations

import importlib.util
import json
from pathlib import Path
import shutil

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = ROOT / "scripts" / "ci_r_env.py"


def _load_ci_r_env():
    spec = importlib.util.spec_from_file_location("ci_r_env", SCRIPT_PATH)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def test_r_manifest_declares_single_pinned_estimate_and_all_profiles():
    mod = _load_ci_r_env()
    manifest = mod.load_manifest()
    assert set(manifest["profiles"]) == {"base", "minimal", "full", "reference"}
    full = manifest["profiles"]["full"]
    git_names = [g["name"] for g in [*full["pre_git_packages"], *full["git_packages"]]]
    assert git_names.count("estimate") == 1
    est = full["pre_git_packages"][0]
    assert est["commit"] == "3a1ebad0fdf9980d0f29589100d55450af96f67d"
    assert est["expected_version"] == "1.0.13"
    assert est["fixture"] == ["extdata", "sample_estimate.gct"]
    assert "EPIC" in manifest["excluded_packages"]


def test_cache_key_changes_on_manifest_script_runtime_os_or_arch(tmp_path):
    mod = _load_ci_r_env()
    m1 = tmp_path / "r-packages.json"
    s1 = tmp_path / "ci_r_env.py"
    raw_lf = (ROOT / "environments" / "r-packages.json").read_bytes().replace(b"\r\n", b"\n")
    m1.write_bytes(raw_lf)
    s1.write_bytes(SCRIPT_PATH.read_bytes().replace(b"\r\n", b"\n"))

    base_key = mod.compute_cache_key(
        "full", manifest_path=m1, script_path=s1, r_runtime="4-5.1-x86_64", os_name="linux", arch="x86_64"
    )
    # CRLF vs LF must produce the identical key across Windows and Linux checkouts
    m_crlf = tmp_path / "r-packages-crlf.json"
    m_crlf.write_bytes(raw_lf.replace(b"\n", b"\r\n"))
    assert (
        mod.compute_cache_key(
            "full", manifest_path=m_crlf, script_path=s1, r_runtime="4-5.1-x86_64", os_name="linux", arch="x86_64"
        )
        == base_key
    )

    # Modifying dependency manifest changes cache key
    data = json.loads(m1.read_text(encoding="utf-8"))
    data["profiles"]["full"]["required"].append("NewBiocPkg")
    m2 = tmp_path / "r-packages-modified.json"
    m2.write_text(json.dumps(data), encoding="utf-8")
    assert (
        mod.compute_cache_key(
            "full", manifest_path=m2, script_path=s1, r_runtime="4-5.1-x86_64", os_name="linux", arch="x86_64"
        )
        != base_key
    )

    # Modifying installer script changes cache key
    s2 = tmp_path / "ci_r_env_mod.py"
    s2.write_text(s1.read_text(encoding="utf-8") + "\n# change\n", encoding="utf-8")
    assert (
        mod.compute_cache_key(
            "full", manifest_path=m1, script_path=s2, r_runtime="4-5.1-x86_64", os_name="linux", arch="x86_64"
        )
        != base_key
    )

    # OS, arch, and R runtime isolation
    assert (
        mod.compute_cache_key(
            "full", manifest_path=m1, script_path=s1, r_runtime="4-5.2-x86_64", os_name="linux", arch="x86_64"
        )
        != base_key
    )
    assert (
        mod.compute_cache_key(
            "full", manifest_path=m1, script_path=s1, r_runtime="4-5.1-x86_64", os_name="windows", arch="x86_64"
        )
        != base_key
    )


def test_verify_profile_fails_and_names_missing_required_r_package(tmp_path):
    if not shutil.which("Rscript"):
        pytest.skip("Rscript not installed")
    mod = _load_ci_r_env()
    manifest = {
        "profiles": {
            "custom": {
                "pre_git_packages": [],
                "repo_batches": [],
                "git_packages": [],
                "required": ["Matrix", "DefinitelyMissingBioFlowRPkgE3"],
            }
        }
    }
    mpath = tmp_path / "manifest.json"
    mpath.write_text(json.dumps(manifest), encoding="utf-8")
    isolated_r_lib = tmp_path / "empty_r_lib"
    isolated_r_lib.mkdir()

    res = mod.verify_profile("custom", manifest_path=mpath, r_libs=isolated_r_lib)
    assert not res["ok"]
    assert "Matrix" in res["packages"]
    assert any("DefinitelyMissingBioFlowRPkgE3" in f for f in res["failures"]), res["failures"]
    assert mod.main(["verify", "--profile", "custom", "--manifest", str(mpath), "--r-libs", str(isolated_r_lib)]) == 1
