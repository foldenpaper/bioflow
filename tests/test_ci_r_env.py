"""Unit and integration tests for declarative R environment and cache isolation (E3)."""
from __future__ import annotations

import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT_PATH = ROOT / "scripts" / "ci_r_env.py"


def _load_ci_r_env():
    spec = importlib.util.spec_from_file_location("ci_r_env", SCRIPT_PATH)
    mod = importlib.util.module_from_spec(spec)
    assert spec.loader is not None
    spec.loader.exec_module(mod)
    return mod


def _make_git_r_pkg_repo(
    repo_dir: Path,
    *,
    pkg_name: str = "tinygitpkg",
    subdir: str = "pkg/tinygitpkg",
    version: str = "0.1.0",
    fixture_text: str = "v1\n",
    extra_desc: str = "",
) -> str:
    pkg_dir = repo_dir if subdir in ("", ".") else (repo_dir / subdir)
    (pkg_dir / "R").mkdir(parents=True, exist_ok=True)
    (pkg_dir / "inst" / "extdata").mkdir(parents=True, exist_ok=True)
    desc = (
        f"Package: {pkg_name}\n"
        "Type: Package\n"
        "Title: Minimal Git Probe Package\n"
        f"Version: {version}\n"
        "Author: BioFlow Test\n"
        "Maintainer: BioFlow Test <test@example.invalid>\n"
        "Description: Minimal pure-R package for git provenance testing.\n"
        "License: MIT\n"
    )
    if extra_desc:
        desc += extra_desc.rstrip("\n") + "\n"
    (pkg_dir / "DESCRIPTION").write_text(desc, encoding="utf-8")
    (pkg_dir / "NAMESPACE").write_text("export(probe_val)\n", encoding="utf-8")
    (pkg_dir / "R" / "hello.R").write_text("probe_val <- function() 42L\n", encoding="utf-8")
    (pkg_dir / "inst" / "extdata" / "fix.txt").write_text(fixture_text, encoding="utf-8")

    if not (repo_dir / ".git").exists():
        subprocess.run(["git", "init", "-q", str(repo_dir)], check=True)
        subprocess.run(["git", "-C", str(repo_dir), "config", "user.name", "BioFlow Test"], check=True)
        subprocess.run(["git", "-C", str(repo_dir), "config", "user.email", "test@example.invalid"], check=True)
    subprocess.run(["git", "-C", str(repo_dir), "add", "-A"], check=True)
    subprocess.run(["git", "-C", str(repo_dir), "commit", "-q", "-m", f"version {version}"], check=True)
    return subprocess.check_output(["git", "-C", str(repo_dir), "rev-parse", "HEAD"], text=True).strip()


def _write_git_manifest(
    path: Path,
    *,
    pkg_name: str,
    repo: str,
    commit: str,
    subdir: str = "pkg/tinygitpkg",
    expected_version: str = "0.1.0",
    fixture: list[str] | None = None,
    flags: list[str] | None = None,
    extra_required: list[str] | None = None,
) -> Path:
    spec = {
        "name": pkg_name,
        "repo": repo,
        "commit": commit,
        "subdir": subdir,
        "flags": ["--no-multiarch"] if flags is None else flags,
        "expected_version": expected_version,
        "fixture": ["extdata", "fix.txt"] if fixture is None else fixture,
    }
    manifest = {
        "profiles": {
            "probe": {
                "pre_git_packages": [],
                "repo_batches": [],
                "git_packages": [spec],
                "required": [pkg_name, *(extra_required or [])],
            }
        }
    }
    path.write_text(json.dumps(manifest), encoding="utf-8")
    return path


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


def test_git_receipt_helpers_and_digest_tamper_detection(tmp_path):
    mod = _load_ci_r_env()
    assert mod._normalize_subdir("") == "."
    assert mod._normalize_subdir(".") == "."
    assert mod._normalize_subdir("./") == "."
    assert mod._normalize_subdir("/pkg/estimate/") == "pkg/estimate"
    assert mod._normalize_subdir("pkg\\estimate\\") == "pkg/estimate"

    pkg_dir = tmp_path / "rlib" / "demo"
    (pkg_dir / "R").mkdir(parents=True)
    (pkg_dir / "DESCRIPTION").write_text("Package: demo\nVersion: 1.0.0\n", encoding="utf-8")
    (pkg_dir / "R" / "fn.R").write_text("f <- function() 1\n", encoding="utf-8")

    d0 = mod._package_dir_digest(pkg_dir)
    assert d0 == mod._package_dir_digest(pkg_dir)

    (pkg_dir / "R" / "fn.R").write_text("f <- function() 2\n", encoding="utf-8")
    d_mod = mod._package_dir_digest(pkg_dir)
    assert d_mod != d0

    (pkg_dir / "R" / "extra.R").write_text("g <- function() 3\n", encoding="utf-8")
    d_add = mod._package_dir_digest(pkg_dir)
    assert d_add != d_mod

    (pkg_dir / "R" / "extra.R").unlink()
    assert mod._package_dir_digest(pkg_dir) == d_mod


def test_verify_profile_mocked_git_provenance_and_shadow_library(tmp_path, monkeypatch):
    mod = _load_ci_r_env()
    r_libs = tmp_path / "r_libs"
    shadow_lib = tmp_path / "shadow_lib"
    pkg_dir = r_libs / "estimate"
    (pkg_dir / "R").mkdir(parents=True)
    (pkg_dir / "DESCRIPTION").write_text("Package: estimate\nVersion: 1.0.13\nRepository: R-Forge\n", encoding="utf-8")
    digest = mod._package_dir_digest(pkg_dir)

    commit = "a" * 40
    repo = "https://github.com/r-forge/estimate.git"
    mpath = _write_git_manifest(
        tmp_path / "manifest.json",
        pkg_name="estimate",
        repo=repo,
        commit=commit,
        subdir="pkg/estimate/",
        expected_version="1.0.13",
        fixture=[],
        extra_required=["stats"],
    )
    receipt = {
        "schema_version": 1,
        "package": "estimate",
        "kind": "git",
        "repo": repo,
        "commit": commit,
        "subdir": "pkg/estimate",
        "installed_version": "1.0.13",
        "installed_library": "/original/runner/path/r_libs",
        "content_sha256": digest,
        "installed_at": "2026-12-14T00:00:00Z",
    }
    receipt_path = r_libs / ".bioflow-receipts" / "estimate.json"
    receipt_path.parent.mkdir(parents=True)
    receipt_path.write_text(json.dumps(receipt), encoding="utf-8")

    probe_payload = {
        "r_runtime": "4-5.2-x86_64-pc-linux-gnu",
        "lib_paths": [str(r_libs.resolve()), "/usr/lib/R/library"],
        "failures": [],
        "packages": {
            "estimate": {
                "version": "1.0.13",
                "library": str(r_libs.resolve()),
                "pkg_path": str(pkg_dir.resolve()),
                "namespace_path": str(pkg_dir.resolve()),
                "description": {"Repository": "R-Forge", "biocViews": "", "RemoteUrl": "", "RemoteSha": "", "RemoteSubdir": "", "Priority": ""},
            },
            "stats": {
                "version": "4.5.2",
                "library": "/usr/lib/R/library",
                "pkg_path": "/usr/lib/R/library/stats",
                "namespace_path": "/usr/lib/R/library/stats",
                "description": {"Repository": "", "biocViews": "", "RemoteUrl": "", "RemoteSha": "", "RemoteSubdir": "", "Priority": "base"},
            },
        },
    }

    def fake_run(cmd, **kwargs):
        out_json = Path(cmd[-1])
        out_json.write_text(json.dumps(probe_payload), encoding="utf-8")
        return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")

    monkeypatch.setattr(mod, "find_rscript", lambda: "Rscript")
    monkeypatch.setattr(mod.subprocess, "run", fake_run)

    # Relocated cache (installed_library differs from live r_libs) + Repository: R-Forge still passes via receipt
    res = mod.verify_profile("probe", manifest_path=mpath, r_libs=r_libs)
    assert res["ok"], res["failures"]
    est = res["packages"]["estimate"]
    assert est["expected"] == est["observed"]
    assert est["source"] == f"git+{repo}@{commit}"
    assert res["packages"]["stats"]["source"] == "R-base"

    # Shadow library detection when R loads from another library
    shadow_pkg = shadow_lib / "estimate"
    shadow_pkg.mkdir(parents=True)
    probe_payload["packages"]["estimate"]["library"] = str(shadow_lib.resolve())
    probe_payload["packages"]["estimate"]["pkg_path"] = str(shadow_pkg.resolve())
    probe_payload["packages"]["estimate"]["namespace_path"] = str(shadow_pkg.resolve())
    res_shadow = mod.verify_profile("probe", manifest_path=mpath, r_libs=r_libs)
    assert not res_shadow["ok"]
    assert any("shadow library" in f for f in res_shadow["failures"]), res_shadow["failures"]
    assert not res_shadow["packages"]["estimate"]["source"].startswith("pinned-git@")


def test_install_git_pkg_mocked_cache_hit_and_invalidation(tmp_path, monkeypatch):
    mod = _load_ci_r_env()
    r_libs = tmp_path / "r_libs"
    pkg_dir = r_libs / "demopkg"
    (pkg_dir / "R").mkdir(parents=True)
    (pkg_dir / "DESCRIPTION").write_text("Package: demopkg\nVersion: 0.1.0\n", encoding="utf-8")
    digest = mod._package_dir_digest(pkg_dir)

    commit = "b" * 40
    repo = "https://example.invalid/demopkg.git"
    spec = {
        "name": "demopkg",
        "repo": repo,
        "commit": commit,
        "subdir": ".",
        "expected_version": "0.1.0",
        "fixture": ["extdata", "fix.txt"],
    }
    receipt_path = r_libs / ".bioflow-receipts" / "demopkg.json"
    receipt_path.parent.mkdir(parents=True)
    receipt_path.write_text(
        json.dumps(
            {
                "schema_version": 1,
                "package": "demopkg",
                "kind": "git",
                "repo": repo,
                "commit": commit,
                "subdir": ".",
                "installed_version": "0.1.0",
                "installed_library": str(r_libs.resolve()),
                "content_sha256": digest,
                "installed_at": "2026-12-14T00:00:00Z",
            }
        ),
        encoding="utf-8",
    )

    calls: list[list[str]] = []

    def fake_run_cached(cmd, **kwargs):
        calls.append(list(cmd))
        if cmd[0] == "git" or (len(cmd) >= 3 and cmd[1:3] == ["CMD", "INSTALL"]):
            raise AssertionError(f"Unexpected clone/install on cache hit: {cmd}")
        p_norm = str(pkg_dir.resolve()).replace("\\", "/")
        lib_norm = str(r_libs.resolve()).replace("\\", "/")
        return subprocess.CompletedProcess(
            cmd,
            0,
            stdout=f"BIOFLOW_PROBE\t1\t{p_norm}\t{lib_norm}\t{p_norm}\t0.1.0\t1\n",
            stderr="",
        )

    monkeypatch.setattr(mod.subprocess, "run", fake_run_cached)
    assert mod._install_git_pkg(spec, r_libs=r_libs, rscript="Rscript", env=dict(os.environ)) == "cached"
    assert len(calls) == 1

    # Tampered package invalidates cache, triggers clone + commit check + R CMD INSTALL, and rewrites receipt
    (pkg_dir / "R" / "tamper.R").write_text("x <- 1\n", encoding="utf-8")
    calls.clear()

    def fake_run_reinstall(cmd, **kwargs):
        calls.append(list(cmd))
        if cmd[0] == "Rscript" and "BIOFLOW_PROBE" in cmd[-1]:
            p_norm = str(pkg_dir.resolve()).replace("\\", "/")
            lib_norm = str(r_libs.resolve()).replace("\\", "/")
            return subprocess.CompletedProcess(
                cmd, 0, stdout=f"BIOFLOW_PROBE\t1\t{p_norm}\t{lib_norm}\t{p_norm}\t0.1.0\t1\n", stderr=""
            )
        if cmd[:2] == ["git", "clone"]:
            Path(cmd[-1]).mkdir(parents=True, exist_ok=True)
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        if cmd[0] == "git" and "checkout" in cmd:
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        if cmd[0] == "git" and "rev-parse" in cmd:
            return subprocess.CompletedProcess(cmd, 0, stdout=f"{commit}\n", stderr="")
        if len(cmd) >= 3 and cmd[1:3] == ["CMD", "INSTALL"]:
            assert not pkg_dir.exists()
            (pkg_dir / "R").mkdir(parents=True)
            (pkg_dir / "DESCRIPTION").write_text("Package: demopkg\nVersion: 0.1.0\n", encoding="utf-8")
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        if cmd[0] == "Rscript" and "BIOFLOW_VER" in cmd[-1]:
            return subprocess.CompletedProcess(cmd, 0, stdout="BIOFLOW_VER\t0.1.0\n", stderr="")
        raise AssertionError(f"Unexpected command: {cmd}")

    monkeypatch.setattr(mod.subprocess, "run", fake_run_reinstall)
    assert mod._install_git_pkg(spec, r_libs=r_libs, rscript="Rscript", env=dict(os.environ)) == "installed"
    assert any(c[:2] == ["git", "clone"] for c in calls)
    assert any(len(c) >= 3 and c[1:3] == ["CMD", "INSTALL"] for c in calls)
    repaired = json.loads(receipt_path.read_text(encoding="utf-8"))
    assert repaired["content_sha256"] == mod._package_dir_digest(pkg_dir)
    assert not (pkg_dir / "R" / "tamper.R").exists()

    # Mismatched git rev-parse HEAD must fail before R CMD INSTALL
    receipt_path.unlink()

    def fake_run_bad_sha(cmd, **kwargs):
        if cmd[0] == "Rscript" and "BIOFLOW_PROBE" in cmd[-1]:
            return subprocess.CompletedProcess(cmd, 0, stdout="BIOFLOW_PROBE\tMISSING\n", stderr="")
        if cmd[:2] == ["git", "clone"]:
            Path(cmd[-1]).mkdir(parents=True, exist_ok=True)
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        if cmd[0] == "git" and "checkout" in cmd:
            return subprocess.CompletedProcess(cmd, 0, stdout="", stderr="")
        if cmd[0] == "git" and "rev-parse" in cmd:
            return subprocess.CompletedProcess(cmd, 0, stdout=("c" * 40) + "\n", stderr="")
        raise AssertionError(f"Should not reach install on commit mismatch: {cmd}")

    monkeypatch.setattr(mod.subprocess, "run", fake_run_bad_sha)
    with pytest.raises(RuntimeError, match="does not match expected"):
        mod._install_git_pkg(spec, r_libs=r_libs, rscript="Rscript", env=dict(os.environ))


def test_real_r_git_install_receipt_verify_and_relocated_cache(tmp_path, monkeypatch):
    if not shutil.which("Rscript"):
        pytest.skip("Rscript not installed")
    mod = _load_ci_r_env()
    repo_dir = tmp_path / "repo_a"
    sha_a = _make_git_r_pkg_repo(repo_dir, subdir="pkg/tinygitpkg", version="0.1.0")
    repo_uri = repo_dir.as_uri()
    mpath = _write_git_manifest(
        tmp_path / "manifest.json",
        pkg_name="tinygitpkg",
        repo=repo_uri,
        commit=sha_a,
        subdir="pkg/tinygitpkg/",
        expected_version="0.1.0",
    )
    r_libs = tmp_path / "r_libs"

    # Case 1: Fresh install writes receipt & verify_profile matches expected == observed
    res1 = mod.install_profile("probe", r_libs=r_libs, manifest_path=mpath)
    assert res1["ok"], res1["failures"]
    assert res1["actions"] == [{"kind": "git", "package": "tinygitpkg", "state": "installed"}]
    pkg_info = res1["packages"]["tinygitpkg"]
    assert pkg_info["expected"] == pkg_info["observed"]
    assert pkg_info["expected"]["subdir"] == "pkg/tinygitpkg"
    assert pkg_info["source"] == f"git+{repo_uri}@{sha_a}"
    receipt_path = r_libs / ".bioflow-receipts" / "tinygitpkg.json"
    receipt = json.loads(receipt_path.read_text(encoding="utf-8"))
    assert receipt["schema_version"] == 1
    assert receipt["commit"] == sha_a
    assert receipt["subdir"] == "pkg/tinygitpkg"
    assert receipt["content_sha256"] == mod._package_dir_digest(r_libs / "tinygitpkg")

    # Case 8: Second install_profile uses cache without invoking git or R CMD INSTALL
    orig_run = subprocess.run

    def guarded_run(cmd, *args, **kwargs):
        if cmd and (cmd[0] == "git" or (len(cmd) >= 3 and cmd[1:3] == ["CMD", "INSTALL"])):
            raise AssertionError(f"Cache hit must not run git or R CMD INSTALL: {cmd}")
        return orig_run(cmd, *args, **kwargs)

    monkeypatch.setattr(mod.subprocess, "run", guarded_run)
    res2 = mod.install_profile("probe", r_libs=r_libs, manifest_path=mpath)
    assert res2["ok"], res2["failures"]
    assert res2["actions"] == [{"kind": "git", "package": "tinygitpkg", "state": "cached"}]

    # Relocated cache directory remains valid even when installed_library records old path
    relocated = tmp_path / "relocated_libs"
    shutil.copytree(r_libs, relocated)
    res_reloc = mod.install_profile("probe", r_libs=relocated, manifest_path=mpath)
    assert res_reloc["ok"], res_reloc["failures"]
    assert res_reloc["actions"] == [{"kind": "git", "package": "tinygitpkg", "state": "cached"}]


def test_real_r_git_rejects_wrong_repo_and_wrong_commit_and_reinstalls(tmp_path):
    if not shutil.which("Rscript"):
        pytest.skip("Rscript not installed")
    mod = _load_ci_r_env()
    repo_a = tmp_path / "repo_a"
    repo_b = tmp_path / "repo_b"
    sha_a1 = _make_git_r_pkg_repo(repo_a, subdir=".", version="0.1.0", fixture_text="a1\n")
    sha_b1 = _make_git_r_pkg_repo(repo_b, subdir=".", version="0.1.0", fixture_text="b1\n")
    r_libs = tmp_path / "r_libs"

    manifest_b = _write_git_manifest(
        tmp_path / "m_b.json",
        pkg_name="tinygitpkg",
        repo=repo_b.as_uri(),
        commit=sha_b1,
        subdir=".",
        expected_version="0.1.0",
    )
    assert mod.install_profile("probe", r_libs=r_libs, manifest_path=manifest_b)["ok"]

    # Case 2: Wrong repo rejected by verify_profile, then repaired by install_profile
    manifest_a1 = _write_git_manifest(
        tmp_path / "m_a1.json",
        pkg_name="tinygitpkg",
        repo=repo_a.as_uri(),
        commit=sha_a1,
        subdir=".",
        expected_version="0.1.0",
    )
    bad_repo = mod.verify_profile("probe", manifest_path=manifest_a1, r_libs=r_libs)
    assert not bad_repo["ok"]
    assert bad_repo["packages"]["tinygitpkg"]["observed"]["repo"] == repo_b.as_uri()
    assert any("expected repo" in f for f in bad_repo["failures"]), bad_repo["failures"]

    fixed_repo = mod.install_profile("probe", r_libs=r_libs, manifest_path=manifest_a1)
    assert fixed_repo["ok"], fixed_repo["failures"]
    assert fixed_repo["actions"][0]["state"] == "installed"
    assert (r_libs / "tinygitpkg" / "extdata" / "fix.txt").read_text(encoding="utf-8") == "a1\n"

    # Case 3: Same repo, wrong commit SHA rejected by verify_profile, then repaired by install_profile
    sha_a2 = _make_git_r_pkg_repo(repo_a, subdir=".", version="0.2.0", fixture_text="a2\n")
    manifest_a2 = _write_git_manifest(
        tmp_path / "m_a2.json",
        pkg_name="tinygitpkg",
        repo=repo_a.as_uri(),
        commit=sha_a2,
        subdir=".",
        expected_version="0.2.0",
    )
    bad_commit = mod.verify_profile("probe", manifest_path=manifest_a2, r_libs=r_libs)
    assert not bad_commit["ok"]
    assert bad_commit["packages"]["tinygitpkg"]["observed"]["commit"] == sha_a1
    assert any("expected commit" in f for f in bad_commit["failures"]), bad_commit["failures"]

    fixed_commit = mod.install_profile("probe", r_libs=r_libs, manifest_path=manifest_a2)
    assert fixed_commit["ok"], fixed_commit["failures"]
    assert fixed_commit["actions"][0]["state"] == "installed"
    assert fixed_commit["packages"]["tinygitpkg"]["expected"] == fixed_commit["packages"]["tinygitpkg"]["observed"]
    assert (r_libs / "tinygitpkg" / "extdata" / "fix.txt").read_text(encoding="utf-8") == "a2\n"


def test_real_r_git_rejects_missing_git_metadata_and_stats_counterexample(tmp_path):
    if not shutil.which("Rscript"):
        pytest.skip("Rscript not installed")
    mod = _load_ci_r_env()

    # Case 4a: Base R stats pinned as git must fail and never fabricate pinned-git@ source
    stats_manifest = _write_git_manifest(
        tmp_path / "stats.json",
        pkg_name="stats",
        repo="https://example.invalid/mock.git",
        commit="0" * 40,
        subdir=".",
        expected_version="",
        fixture=[],
    )
    res_stats = mod.verify_profile("probe", manifest_path=stats_manifest)
    assert not res_stats["ok"]
    assert res_stats["packages"]["stats"]["source"] == "R-base"
    assert res_stats["packages"]["stats"]["observed"]["commit"] is None
    assert any("missing install receipt" in f for f in res_stats["failures"]), res_stats["failures"]

    # Case 4b: Local package installed via R CMD INSTALL without receipt (even with RemoteSha in DESCRIPTION)
    local_src = tmp_path / "local_pkg"
    fake_sha = "d" * 40
    repo_url = "https://example.invalid/local.git"
    _make_git_r_pkg_repo(
        local_src,
        pkg_name="localnoprov",
        subdir=".",
        version="0.1.0",
        extra_desc=f"RemoteUrl: {repo_url}\nRemoteSha: {fake_sha}\n",
    )
    r_libs = tmp_path / "r_libs"
    r_libs.mkdir()
    r_bin = mod.find_r_bin(mod.find_rscript())
    subprocess.run([r_bin, "CMD", "INSTALL", "--no-multiarch", "-l", str(r_libs), str(local_src)], check=True)
    local_manifest = _write_git_manifest(
        tmp_path / "local_manifest.json",
        pkg_name="localnoprov",
        repo=repo_url,
        commit=fake_sha,
        subdir=".",
        expected_version="0.1.0",
    )
    res_local = mod.verify_profile("probe", manifest_path=local_manifest, r_libs=r_libs)
    assert not res_local["ok"]
    assert any("missing install receipt" in f for f in res_local["failures"]), res_local["failures"]


def test_real_r_git_repairs_missing_corrupt_receipt_and_tampered_package(tmp_path):
    if not shutil.which("Rscript"):
        pytest.skip("Rscript not installed")
    mod = _load_ci_r_env()
    repo_dir = tmp_path / "repo"
    sha = _make_git_r_pkg_repo(repo_dir, subdir=".", version="0.1.0", fixture_text="clean\n")
    mpath = _write_git_manifest(
        tmp_path / "manifest.json",
        pkg_name="tinygitpkg",
        repo=repo_dir.as_uri(),
        commit=sha,
        subdir=".",
        expected_version="0.1.0",
    )
    r_libs = tmp_path / "r_libs"
    assert mod.install_profile("probe", r_libs=r_libs, manifest_path=mpath)["ok"]
    receipt_path = r_libs / ".bioflow-receipts" / "tinygitpkg.json"

    # Case 5a: Missing receipt
    receipt_path.unlink()
    res_missing = mod.verify_profile("probe", manifest_path=mpath, r_libs=r_libs)
    assert not res_missing["ok"]
    assert any("missing install receipt" in f for f in res_missing["failures"]), res_missing["failures"]
    repaired_missing = mod.install_profile("probe", r_libs=r_libs, manifest_path=mpath)
    assert repaired_missing["ok"] and repaired_missing["actions"][0]["state"] == "installed"

    # Case 5b: Corrupted receipt
    receipt_path.write_text("{corrupt json", encoding="utf-8")
    res_corrupt = mod.verify_profile("probe", manifest_path=mpath, r_libs=r_libs)
    assert not res_corrupt["ok"]
    assert any("corrupted install receipt" in f for f in res_corrupt["failures"]), res_corrupt["failures"]
    repaired_corrupt = mod.install_profile("probe", r_libs=r_libs, manifest_path=mpath)
    assert repaired_corrupt["ok"] and repaired_corrupt["actions"][0]["state"] == "installed"

    # Case 6: Modified installed package contents detected by digest mismatch and repaired
    fix_file = r_libs / "tinygitpkg" / "extdata" / "fix.txt"
    fix_file.write_text("tampered\n", encoding="utf-8")
    res_tampered = mod.verify_profile("probe", manifest_path=mpath, r_libs=r_libs)
    assert not res_tampered["ok"]
    assert any("digest mismatch" in f for f in res_tampered["failures"]), res_tampered["failures"]
    repaired_tampered = mod.install_profile("probe", r_libs=r_libs, manifest_path=mpath)
    assert repaired_tampered["ok"] and repaired_tampered["actions"][0]["state"] == "installed"
    assert fix_file.read_text(encoding="utf-8") == "clean\n"


def test_real_r_git_detects_shadow_library(tmp_path, monkeypatch):
    if not shutil.which("Rscript"):
        pytest.skip("Rscript not installed")
    mod = _load_ci_r_env()
    repo_a = tmp_path / "repo_a"
    repo_b = tmp_path / "repo_b"
    sha_a = _make_git_r_pkg_repo(repo_a, subdir=".", version="0.1.0", fixture_text="from_a\n")
    sha_b = _make_git_r_pkg_repo(repo_b, subdir=".", version="0.1.0", fixture_text="from_b\n")

    r_libs = tmp_path / "r_libs"
    shadow_lib = tmp_path / "shadow_lib"
    m_a = _write_git_manifest(
        tmp_path / "m_a.json",
        pkg_name="tinygitpkg",
        repo=repo_a.as_uri(),
        commit=sha_a,
        subdir=".",
        expected_version="0.1.0",
    )
    m_b = _write_git_manifest(
        tmp_path / "m_b.json",
        pkg_name="tinygitpkg",
        repo=repo_b.as_uri(),
        commit=sha_b,
        subdir=".",
        expected_version="0.1.0",
    )
    assert mod.install_profile("probe", r_libs=r_libs, manifest_path=m_a)["ok"]
    assert mod.install_profile("probe", r_libs=shadow_lib, manifest_path=m_b)["ok"]

    # Case 7: Higher-priority R_LIBS shadows r_libs
    monkeypatch.setenv("R_LIBS", str(shadow_lib))
    res_shadow = mod.verify_profile("probe", manifest_path=m_a, r_libs=r_libs)
    assert not res_shadow["ok"]
    assert any("shadow library" in f for f in res_shadow["failures"]), res_shadow["failures"]
