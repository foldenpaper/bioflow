"""Declarative R environment installer, cache-key generator, and post-cache verifier (E3)."""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
import platform
import re
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = ROOT / "environments" / "r-packages.json"
RECEIPTS_DIRNAME = ".bioflow-receipts"
_SHA40_RE = re.compile(r"^[0-9a-f]{40}$")


def _lf_sha256(path: Path) -> str:
    raw = path.read_bytes().replace(b"\r\n", b"\n").replace(b"\r", b"\n")
    return hashlib.sha256(raw).hexdigest()


def find_rscript() -> str | None:
    return shutil.which("Rscript")


def find_r_bin(rscript: str) -> str:
    r_candidate = Path(rscript).with_name("R.exe" if os.name == "nt" else "R")
    if r_candidate.is_file():
        return str(r_candidate)
    return shutil.which("R") or "R"


def load_manifest(path: Path = DEFAULT_MANIFEST) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def _r_env(r_libs: Path | None) -> dict[str, str]:
    env = dict(os.environ)
    if r_libs is not None:
        r_libs.mkdir(parents=True, exist_ok=True)
        existing = env.get("R_LIBS_USER", "").strip()
        sep = ";" if os.name == "nt" else ":"
        parts = [str(r_libs.resolve())]
        if existing:
            for item in existing.split(sep):
                if item and Path(item).resolve() != r_libs.resolve():
                    parts.append(item)
        env["R_LIBS_USER"] = sep.join(parts)
    return env


def query_r_runtime(rscript: str | None = None) -> str:
    exe = rscript or find_rscript()
    if not exe:
        raise RuntimeError("Rscript is not available on PATH")
    expr = "cat(R.version$major, R.version$minor, R.version$platform, sep='-')"
    proc = subprocess.run([exe, "--vanilla", "-e", expr], capture_output=True, text=True, check=False)
    if proc.returncode != 0 or not proc.stdout.strip():
        raise RuntimeError(f"Failed querying R runtime: {proc.stderr or proc.stdout}")
    return proc.stdout.strip()


def compute_cache_key(
    profile: str,
    *,
    manifest_path: Path = DEFAULT_MANIFEST,
    script_path: Path | None = None,
    r_runtime: str | None = None,
    os_name: str | None = None,
    arch: str | None = None,
) -> str:
    manifest = load_manifest(manifest_path)
    if profile not in manifest.get("profiles", {}):
        raise KeyError(f"Unknown R profile {profile!r}")
    script_file = script_path or Path(__file__).resolve()
    rt = (r_runtime or query_r_runtime()).replace(" ", "_")
    sys_os = (os_name or platform.system()).lower()
    sys_arch = (arch or platform.machine()).lower()
    m_hash = _lf_sha256(manifest_path)[:16]
    s_hash = _lf_sha256(script_file)[:16]
    return f"bioflow-r-{profile}-{sys_os}-{sys_arch}-R{rt}-{m_hash}-{s_hash}"


def install_apt(profile: str, *, manifest_path: Path = DEFAULT_MANIFEST) -> None:
    if platform.system().lower() != "linux":
        return
    manifest = load_manifest(manifest_path)
    prof = manifest["profiles"][profile]
    group = prof.get("apt_group")
    if not group:
        return
    pkgs = manifest["ubuntu_apt"][group]
    prefix = ["sudo"] if os.geteuid() != 0 and shutil.which("sudo") else []
    subprocess.run([*prefix, "apt-get", "update"], check=True)
    subprocess.run([*prefix, "apt-get", "install", "-y", *pkgs], check=True)


def _package_specs(prof: dict) -> dict[str, dict]:
    specs: dict[str, dict] = {}
    for g in [*(prof.get("pre_git_packages") or []), *(prof.get("git_packages") or [])]:
        specs[g["name"]] = g
    return specs


def _normalize_subdir(subdir: str | None) -> str:
    raw = (subdir or "").strip().replace("\\", "/")
    while raw.startswith("./"):
        raw = raw[2:]
    raw = raw.strip("/")
    return "." if not raw or raw == "." else raw


def _receipt_path(r_libs: Path, pkg_name: str) -> Path:
    return r_libs / RECEIPTS_DIRNAME / f"{pkg_name}.json"


def _same_path(a: str | Path | None, b: str | Path | None) -> bool:
    if not a or not b:
        return False
    try:
        return Path(a).resolve() == Path(b).resolve()
    except OSError:
        return os.path.normcase(os.path.abspath(str(a))) == os.path.normcase(os.path.abspath(str(b)))


def _package_dir_digest(pkg_dir: Path) -> str:
    if not pkg_dir.is_dir():
        raise FileNotFoundError(f"Package directory does not exist: {pkg_dir}")
    h = hashlib.sha256()
    files = sorted(
        (p for p in pkg_dir.rglob("*") if p.is_file()),
        key=lambda p: p.relative_to(pkg_dir).as_posix(),
    )
    for fp in files:
        rel = fp.relative_to(pkg_dir).as_posix()
        file_hash = hashlib.sha256(fp.read_bytes()).hexdigest()
        h.update(f"{rel}\t{file_hash}\n".encode("utf-8"))
    return h.hexdigest()


def _read_receipt(path: Path) -> tuple[dict | None, str | None]:
    if not path.is_file():
        return None, "missing"
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return None, "corrupted"
    if not isinstance(data, dict):
        return None, "corrupted"
    return data, None


def _desc_source(desc: dict) -> str:
    if desc.get("Repository"):
        return str(desc["Repository"])
    if desc.get("biocViews"):
        return "Bioconductor"
    if desc.get("RemoteSha"):
        return f"git@{desc['RemoteSha']}"
    if desc.get("Priority"):
        return f"R-{desc['Priority']}"
    return "unknown"


def verify_profile(
    profile: str,
    *,
    manifest_path: Path = DEFAULT_MANIFEST,
    r_libs: Path | None = None,
    rscript: str | None = None,
) -> dict:
    t0 = time.monotonic()
    exe = rscript or find_rscript()
    if not exe:
        return {
            "ok": False,
            "profile": profile,
            "r_runtime": None,
            "failures": ["Rscript: missing executable on PATH"],
            "packages": {},
            "seconds": round(time.monotonic() - t0, 3),
        }
    manifest = load_manifest(manifest_path)
    if profile not in manifest.get("profiles", {}):
        raise KeyError(f"Unknown R profile {profile!r}")
    prof = manifest["profiles"][profile]
    specs = _package_specs(prof)
    required_pkgs = list(dict.fromkeys([*(prof.get("required") or []), *specs.keys()]))
    checks = []
    for pkg in required_pkgs:
        sp = specs.get(pkg) or {}
        checks.append(
            {
                "name": pkg,
                "expected_version": sp.get("expected_version") or "",
                "fixture": sp.get("fixture") or [],
            }
        )

    r_code = r"""
args <- commandArgs(trailingOnly = TRUE)
req_file <- args[[1]]
out_file <- args[[2]]
raw <- readLines(req_file, warn = FALSE, encoding = "UTF-8")
# Parse simple tab-separated check rows without requiring jsonlite before verification
lines <- raw[nzchar(raw)]
failures <- character(0)
pkg_lines <- character(0)
esc <- function(x) {
  if (is.null(x) || length(x) == 0 || is.na(x[[1]])) return("")
  x <- as.character(x[[1]])
  x <- gsub("\\\\", "\\\\\\\\", x)
  x <- gsub("\"", "\\\\\"", x)
  x <- gsub("\t", " ", x)
  x <- gsub("\n", " ", x)
  x <- gsub("\r", " ", x)
  x
}
desc_field <- function(d, key) {
  if (!is.list(d)) return("")
  val <- d[[key]]
  if (is.null(val) || length(val) == 0 || is.na(val[[1]])) return("")
  paste(as.character(val), collapse = " ")
}
for (ln in lines) {
  parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
  nm <- parts[[1]]
  exp_ver <- if (length(parts) >= 2) parts[[2]] else ""
  fix_rel <- if (length(parts) >= 3) parts[[3]] else ""
  pkg_path <- system.file(package = nm)
  if (!nzchar(pkg_path)) {
    failures <- c(failures, paste0(nm, ": package not installed"))
    next
  }
  ok_load <- tryCatch(requireNamespace(nm, quietly = TRUE), error = function(e) FALSE)
  if (!isTRUE(ok_load)) {
    failures <- c(failures, paste0(nm, ": failed requireNamespace load check"))
    next
  }
  ver <- as.character(utils::packageVersion(nm))
  if (nzchar(exp_ver) && ver != exp_ver) {
    failures <- c(failures, paste0(nm, ": expected version ", exp_ver, ", found ", ver))
  }
  if (nzchar(fix_rel)) {
    fparts <- strsplit(fix_rel, "/", fixed = TRUE)[[1]]
    fpath <- do.call(system.file, c(as.list(fparts), list(package = nm)))
    if (!nzchar(fpath) || !file.exists(fpath)) {
      failures <- c(failures, paste0(nm, ": missing fixture ", fix_rel))
    }
  }
  pkg_path_norm <- normalizePath(pkg_path, winslash = "/", mustWork = FALSE)
  lib_dir <- normalizePath(dirname(pkg_path), winslash = "/", mustWork = FALSE)
  ns_path <- tryCatch(
    normalizePath(getNamespaceInfo(asNamespace(nm), "path"), winslash = "/", mustWork = FALSE),
    error = function(e) ""
  )
  desc <- utils::packageDescription(nm)
  desc_json <- sprintf(
    "{\"Repository\":\"%s\",\"biocViews\":\"%s\",\"RemoteUrl\":\"%s\",\"RemoteSha\":\"%s\",\"RemoteSubdir\":\"%s\",\"Priority\":\"%s\"}",
    esc(desc_field(desc, "Repository")),
    esc(desc_field(desc, "biocViews")),
    esc(desc_field(desc, "RemoteUrl")),
    esc(desc_field(desc, "RemoteSha")),
    esc(desc_field(desc, "RemoteSubdir")),
    esc(desc_field(desc, "Priority"))
  )
  pkg_lines <- c(pkg_lines, sprintf(
    "\"%s\":{\"version\":\"%s\",\"library\":\"%s\",\"pkg_path\":\"%s\",\"namespace_path\":\"%s\",\"description\":%s}",
    esc(nm), esc(ver), esc(lib_dir), esc(pkg_path_norm), esc(ns_path), desc_json
  ))
}
fail_json <- if (length(failures)) paste0("\"", vapply(failures, esc, character(1)), "\"", collapse = ",") else ""
rt <- paste(R.version$major, R.version$minor, R.version$platform, sep = "-")
libs_json <- paste0("\"", vapply(normalizePath(.libPaths(), winslash = "/", mustWork = FALSE), esc, character(1)), "\"", collapse = ",")
json_txt <- sprintf(
  "{\"r_runtime\":\"%s\",\"lib_paths\":[%s],\"failures\":[%s],\"packages\":{%s}}",
  esc(rt), libs_json, fail_json, paste(pkg_lines, collapse = ",")
)
writeLines(json_txt, out_file, useBytes = TRUE)
"""
    with tempfile.TemporaryDirectory(prefix="bioflow_r_verify_") as tmp:
        w = Path(tmp)
        req_txt = "\n".join(
            "\t".join(
                [
                    c["name"],
                    c["expected_version"],
                    "/".join(c["fixture"]),
                ]
            )
            for c in checks
        )
        (w / "checks.tsv").write_text(req_txt + "\n", encoding="utf-8")
        (w / "verify.R").write_text(r_code, encoding="utf-8")
        out_file = w / "result.json"
        proc = subprocess.run(
            [exe, "--vanilla", str(w / "verify.R"), str(w / "checks.tsv"), str(out_file)],
            env=_r_env(r_libs),
            capture_output=True,
            text=True,
            check=False,
        )
        if proc.returncode != 0 or not out_file.is_file():
            return {
                "ok": False,
                "profile": profile,
                "r_runtime": None,
                "failures": [f"R verification runner failed: {(proc.stderr or proc.stdout).strip()}"],
                "packages": {},
                "seconds": round(time.monotonic() - t0, 3),
            }
        parsed = json.loads(out_file.read_text(encoding="utf-8"))

    failures = list(parsed.get("failures") or [])
    raw_packages = parsed.get("packages") or {}
    packages: dict[str, dict] = {}

    for nm, raw_pkg in raw_packages.items():
        ver = str(raw_pkg.get("version") or "")
        lib_dir = str(raw_pkg.get("library") or "")
        pkg_path = str(raw_pkg.get("pkg_path") or "")
        ns_path = str(raw_pkg.get("namespace_path") or "")
        desc = dict(raw_pkg.get("description") or {})

        if pkg_path and ns_path and not _same_path(ns_path, pkg_path):
            failures.append(f"{nm}: shadow namespace path {ns_path!r} != package path {pkg_path!r}")

        if nm in specs:
            sp = specs[nm]
            expected = {
                "repo": sp.get("repo") or "",
                "commit": sp.get("commit") or "",
                "subdir": _normalize_subdir(sp.get("subdir")),
                "version": sp.get("expected_version") or "",
            }
            if r_libs is not None and not _same_path(lib_dir, r_libs):
                failures.append(
                    f"{nm}: shadow library load path {lib_dir!r} != expected r_libs {str(r_libs.resolve())!r}"
                )

            receipt_file = _receipt_path(Path(lib_dir), nm) if lib_dir else None
            receipt, r_err = _read_receipt(receipt_file) if receipt_file else (None, "missing")
            if r_err == "missing":
                failures.append(f"{nm}: missing install receipt at {receipt_file}")
            elif r_err == "corrupted":
                failures.append(f"{nm}: corrupted install receipt at {receipt_file}")
            elif receipt is not None:
                if (
                    receipt.get("package") != nm
                    or receipt.get("kind") != "git"
                    or receipt.get("schema_version") != 1
                ):
                    failures.append(f"{nm}: invalid install receipt metadata in {receipt_file}")
                    receipt = None

            if receipt is not None:
                obs_repo = receipt.get("repo")
                obs_commit = receipt.get("commit")
                obs_subdir = _normalize_subdir(receipt.get("subdir")) if receipt.get("subdir") is not None else None
                obs_inst_ver = receipt.get("installed_version")
                obs_digest = receipt.get("content_sha256")
                if obs_repo != expected["repo"]:
                    failures.append(f"{nm}: expected repo {expected['repo']!r}, found {obs_repo!r}")
                if obs_commit != expected["commit"]:
                    failures.append(f"{nm}: expected commit {expected['commit']!r}, found {obs_commit!r}")
                if obs_subdir != expected["subdir"]:
                    failures.append(f"{nm}: expected subdir {expected['subdir']!r}, found {obs_subdir!r}")
                if obs_inst_ver != ver:
                    failures.append(f"{nm}: receipt installed_version {obs_inst_ver!r} != loaded version {ver!r}")
                try:
                    actual_digest = _package_dir_digest(Path(pkg_path)) if pkg_path else ""
                except FileNotFoundError:
                    actual_digest = ""
                if not obs_digest or actual_digest != obs_digest:
                    failures.append(
                        f"{nm}: installed package digest mismatch (expected {obs_digest!r}, actual {actual_digest!r})"
                    )
                observed = {
                    "repo": obs_repo,
                    "commit": obs_commit,
                    "subdir": obs_subdir,
                    "version": obs_inst_ver or ver,
                }
                src = f"git+{obs_repo}@{obs_commit}" if (obs_repo and obs_commit) else _desc_source(desc)
            else:
                observed = {
                    "repo": desc.get("RemoteUrl") or None,
                    "commit": desc.get("RemoteSha") or None,
                    "subdir": _normalize_subdir(desc["RemoteSubdir"]) if desc.get("RemoteSubdir") else None,
                    "version": ver,
                }
                src = _desc_source(desc)

            packages[nm] = {
                "version": ver,
                "source": src,
                "library": lib_dir,
                "pkg_path": pkg_path,
                "namespace_path": ns_path,
                "expected": expected,
                "observed": observed,
                "description": desc,
            }
        else:
            receipt_file = _receipt_path(Path(lib_dir), nm) if lib_dir else None
            src = _desc_source(desc)
            if receipt_file and receipt_file.is_file():
                if r_libs is not None and not _same_path(lib_dir, r_libs):
                    failures.append(
                        f"{nm}: shadow library load path {lib_dir!r} != expected r_libs {str(r_libs.resolve())!r}"
                    )
                receipt, r_err = _read_receipt(receipt_file)
                if r_err == "corrupted":
                    failures.append(f"{nm}: corrupted install receipt at {receipt_file}")
                elif receipt is not None:
                    try:
                        actual_digest = _package_dir_digest(Path(pkg_path)) if pkg_path else ""
                    except FileNotFoundError:
                        actual_digest = ""
                    if receipt.get("package") != nm or receipt.get("installed_version") != ver or actual_digest != receipt.get("content_sha256"):
                        failures.append(f"{nm}: install receipt mismatch at {receipt_file}")
                    elif receipt.get("repo") and receipt.get("commit"):
                        src = f"git+{receipt['repo']}@{receipt['commit']}"

            packages[nm] = {
                "version": ver,
                "source": src,
                "library": lib_dir,
                "pkg_path": pkg_path,
                "namespace_path": ns_path,
                "description": desc,
            }

    return {
        "ok": not failures,
        "profile": profile,
        "r_runtime": parsed.get("r_runtime"),
        "lib_paths": parsed.get("lib_paths") or [],
        "failures": failures,
        "packages": packages,
        "seconds": round(time.monotonic() - t0, 3),
    }


def _git_cache_is_valid(
    spec: dict,
    *,
    r_libs: Path,
    rscript: str,
    env: dict[str, str],
) -> bool:
    name = spec["name"]
    exp_repo = spec["repo"]
    exp_commit = spec["commit"]
    norm_subdir = _normalize_subdir(spec.get("subdir"))
    exp_ver = spec.get("expected_version") or ""
    fix_rel = "/".join(spec.get("fixture") or [])

    probe_expr = (
        f"nm <- '{name}'; fix_rel <- '{fix_rel}'; "
        "p <- system.file(package = nm); "
        "if (!nzchar(p)) { cat('BIOFLOW_PROBE\\tMISSING\\n') } else { "
        "p_norm <- normalizePath(p, winslash = '/', mustWork = FALSE); "
        "lib_norm <- normalizePath(dirname(p), winslash = '/', mustWork = FALSE); "
        "ok_load <- isTRUE(tryCatch(requireNamespace(nm, quietly = TRUE), error = function(e) FALSE)); "
        "ns_p <- tryCatch(normalizePath(getNamespaceInfo(asNamespace(nm), 'path'), winslash = '/', mustWork = FALSE), error = function(e) ''); "
        "ver <- tryCatch(as.character(utils::packageVersion(nm)), error = function(e) ''); "
        "fix_ok <- TRUE; "
        "if (nzchar(fix_rel)) { "
        "fp <- do.call(system.file, c(as.list(strsplit(fix_rel, '/', fixed = TRUE)[[1]]), list(package = nm))); "
        "fix_ok <- nzchar(fp) && file.exists(fp); "
        "}; "
        "cat('BIOFLOW_PROBE', if (ok_load) '1' else '0', p_norm, lib_norm, ns_p, ver, if (fix_ok) '1' else '0', sep = '\\t'); "
        "cat('\\n') }"
    )
    chk = subprocess.run([rscript, "--vanilla", "-e", probe_expr], env=env, capture_output=True, text=True, check=False)
    if chk.returncode != 0:
        return False
    probe_line = next((ln for ln in chk.stdout.splitlines() if ln.startswith("BIOFLOW_PROBE\t")), None)
    if not probe_line:
        return False
    parts = probe_line.split("\t")
    if len(parts) < 2 or parts[1] == "MISSING" or len(parts) < 7:
        return False
    _, ok_load, p_norm, lib_norm, ns_p, ver, fix_ok = parts[:7]
    if ok_load != "1":
        return False
    if not _same_path(lib_norm, r_libs):
        return False
    if ns_p and not _same_path(ns_p, p_norm):
        return False
    if exp_ver and ver != exp_ver:
        return False
    if fix_rel and fix_ok != "1":
        return False

    receipt_file = _receipt_path(r_libs, name)
    receipt, r_err = _read_receipt(receipt_file)
    if r_err or receipt is None:
        return False
    if receipt.get("schema_version") != 1 or receipt.get("kind") != "git" or receipt.get("package") != name:
        return False
    if receipt.get("repo") != exp_repo or receipt.get("commit") != exp_commit:
        return False
    if receipt.get("subdir") is None or _normalize_subdir(receipt.get("subdir")) != norm_subdir:
        return False
    if receipt.get("installed_version") != ver:
        return False
    installed_pkg_dir = r_libs / name
    if not installed_pkg_dir.is_dir():
        return False
    return _package_dir_digest(installed_pkg_dir) == receipt.get("content_sha256")


def _install_git_pkg(spec: dict, *, r_libs: Path, rscript: str, env: dict[str, str]) -> str:
    r_libs.mkdir(parents=True, exist_ok=True)
    name = spec["name"]
    exp_repo = spec["repo"]
    exp_commit = spec["commit"]
    norm_subdir = _normalize_subdir(spec.get("subdir"))

    if _git_cache_is_valid(spec, r_libs=r_libs, rscript=rscript, env=env):
        return "cached"

    installed_pkg_dir = r_libs / name
    receipt_file = _receipt_path(r_libs, name)
    if installed_pkg_dir.exists():
        shutil.rmtree(installed_pkg_dir)
    if receipt_file.exists():
        receipt_file.unlink()

    r_bin = find_r_bin(rscript)
    with tempfile.TemporaryDirectory(prefix=f"bioflow_rgit_{name}_") as tmp:
        repo_dir = Path(tmp) / "src"
        subprocess.run(
            ["git", "clone", "-q", "--filter=blob:none", "--no-checkout", exp_repo, str(repo_dir)],
            check=True,
        )
        subprocess.run(["git", "-C", str(repo_dir), "checkout", "-q", "--detach", exp_commit], check=True)
        rev = subprocess.run(
            ["git", "-C", str(repo_dir), "rev-parse", "HEAD"],
            capture_output=True,
            text=True,
            check=True,
        )
        actual_commit = rev.stdout.strip()
        if not _SHA40_RE.fullmatch(actual_commit) or actual_commit != exp_commit:
            raise RuntimeError(
                f"{name}: checked out git commit {actual_commit!r} does not match expected {exp_commit!r}"
            )
        pkg_dir = repo_dir if norm_subdir == "." else (repo_dir / norm_subdir)
        if not pkg_dir.is_dir():
            raise RuntimeError(f"{name}: package subdir {norm_subdir!r} missing in {exp_repo}@{actual_commit}")
        flags = list(spec.get("flags") or [])
        subprocess.run([r_bin, "CMD", "INSTALL", "-l", str(r_libs), *flags, str(pkg_dir)], env=env, check=True)

    if not installed_pkg_dir.is_dir():
        raise RuntimeError(f"{name}: installed package directory missing at {installed_pkg_dir}")

    lib_r = str(r_libs.resolve()).replace("\\", "/")
    ver_expr = f"cat('BIOFLOW_VER\\t', as.character(utils::packageVersion('{name}', lib.loc = '{lib_r}')), '\\n', sep = '')"
    ver_proc = subprocess.run([rscript, "--vanilla", "-e", ver_expr], env=env, capture_output=True, text=True, check=False)
    ver_line = next((ln for ln in ver_proc.stdout.splitlines() if ln.startswith("BIOFLOW_VER\t")), None)
    if ver_proc.returncode != 0 or not ver_line:
        raise RuntimeError(
            f"{name}: failed reading installed version in {r_libs}: {(ver_proc.stderr or ver_proc.stdout).strip()}"
        )
    actual_ver = ver_line.split("\t", 1)[1].strip()
    digest = _package_dir_digest(installed_pkg_dir)
    receipt = {
        "schema_version": 1,
        "package": name,
        "kind": "git",
        "repo": exp_repo,
        "commit": actual_commit,
        "subdir": norm_subdir,
        "installed_version": actual_ver,
        "installed_library": str(r_libs.resolve()),
        "content_sha256": digest,
        "installed_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
    }
    receipt_file.parent.mkdir(parents=True, exist_ok=True)
    receipt_file.write_text(json.dumps(receipt, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    return "installed"


def _install_repo_batch(batch: dict, *, manifest: dict, r_libs: Path, rscript: str, env: dict[str, str], ncpus: int) -> list[str]:
    pkgs = list(batch["packages"])
    quoted = ",".join(f"'{p}'" for p in pkgs)
    miss_expr = (
        f"pkgs <- c({quoted}); "
        "need <- Filter(function(p) !(nzchar(system.file(package=p)) && "
        "isTRUE(tryCatch(requireNamespace(p, quietly=TRUE), error=function(e) FALSE))), pkgs); "
        "cat(need, sep='\\n')"
    )
    chk = subprocess.run([rscript, "--vanilla", "-e", miss_expr], env=env, capture_output=True, text=True, check=False)
    if chk.returncode != 0:
        raise RuntimeError(f"Failed probing R batch {pkgs}: {chk.stderr or chk.stdout}")
    missing_pkgs = [x.strip() for x in chk.stdout.splitlines() if x.strip()]
    if not missing_pkgs:
        return []

    repo_urls = [manifest["repositories"][r] for r in batch["repos"]]
    repos_r = ",".join(f"'{u}'" for u in repo_urls)
    miss_r = ",".join(f"'{p}'" for p in missing_pkgs)
    lib_r = str(r_libs.resolve()).replace("\\", "/")
    if batch.get("bioc_manager_fallback"):
        install_expr = (
            f"options(Ncpus = {int(ncpus)}); "
            f"if (grepl('^5\\\\.', R.version$minor)) {{ "
            f"install.packages(c({miss_r}), lib = '{lib_r}', repos = c({repos_r})); "
            f"}} else {{ "
            f"if (!requireNamespace('BiocManager', quietly = TRUE)) "
            f"install.packages('BiocManager', lib = '{lib_r}', repos = 'https://cloud.r-project.org'); "
            f"BiocManager::install(c({miss_r}), lib = '{lib_r}', update = FALSE, ask = FALSE); "
            f"}}"
        )
    else:
        install_expr = (
            f"options(Ncpus = {int(ncpus)}); "
            f"install.packages(c({miss_r}), lib = '{lib_r}', repos = c({repos_r}))"
        )
    subprocess.run([rscript, "--vanilla", "-e", install_expr], env=env, check=True)
    return missing_pkgs


def install_profile(
    profile: str,
    *,
    r_libs: Path,
    manifest_path: Path = DEFAULT_MANIFEST,
    with_apt: bool = False,
    ncpus: int = 4,
    rscript: str | None = None,
) -> dict:
    t0 = time.monotonic()
    if with_apt:
        install_apt(profile, manifest_path=manifest_path)
    exe = rscript or find_rscript()
    if not exe:
        raise RuntimeError("Rscript is not available on PATH")
    manifest = load_manifest(manifest_path)
    prof = manifest["profiles"][profile]
    r_libs.mkdir(parents=True, exist_ok=True)
    env = _r_env(r_libs)

    actions: list[dict] = []
    for spec in prof.get("pre_git_packages") or []:
        state = _install_git_pkg(spec, r_libs=r_libs, rscript=exe, env=env)
        actions.append({"kind": "git", "package": spec["name"], "state": state})
    for batch in prof.get("repo_batches") or []:
        installed = _install_repo_batch(batch, manifest=manifest, r_libs=r_libs, rscript=exe, env=env, ncpus=ncpus)
        actions.append({"kind": "repos", "requested": batch["packages"], "installed": installed})
    for spec in prof.get("git_packages") or []:
        state = _install_git_pkg(spec, r_libs=r_libs, rscript=exe, env=env)
        actions.append({"kind": "git", "package": spec["name"], "state": state})

    ver = verify_profile(profile, manifest_path=manifest_path, r_libs=r_libs, rscript=exe)
    ver["install_seconds"] = round(time.monotonic() - t0, 3)
    ver["actions"] = actions
    return ver


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="BioFlow declarative R environment helper")
    sub = parser.add_subparsers(dest="cmd", required=True)

    p_apt = sub.add_parser("install-apt", help="Install Ubuntu apt prerequisites for an R profile")
    p_apt.add_argument("--profile", required=True)
    p_apt.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)

    p_key = sub.add_parser("cache-key", help="Print isolated cache key for an R profile")
    p_key.add_argument("--profile", required=True)
    p_key.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    p_key.add_argument("--github-output", type=Path, default=None)

    p_inst = sub.add_parser("install", help="Install missing R packages for a profile and verify all")
    p_inst.add_argument("--profile", required=True)
    p_inst.add_argument("--r-libs", type=Path, required=True)
    p_inst.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    p_inst.add_argument("--with-apt", action="store_true")
    p_inst.add_argument("--ncpus", type=int, default=4)
    p_inst.add_argument("--json", type=Path, default=None)

    p_ver = sub.add_parser("verify", help="Verify all required R packages, versions, and fixtures")
    p_ver.add_argument("--profile", required=True)
    p_ver.add_argument("--r-libs", type=Path, default=None)
    p_ver.add_argument("--manifest", type=Path, default=DEFAULT_MANIFEST)
    p_ver.add_argument("--json", type=Path, default=None)

    args = parser.parse_args(argv)
    if args.cmd == "install-apt":
        install_apt(args.profile, manifest_path=args.manifest)
        return 0

    if args.cmd == "cache-key":
        key = compute_cache_key(args.profile, manifest_path=args.manifest)
        print(key)
        if args.github_output:
            with args.github_output.open("a", encoding="utf-8") as fh:
                fh.write(f"key={key}\n")
        return 0

    if args.cmd == "install":
        res = install_profile(
            args.profile,
            r_libs=args.r_libs,
            manifest_path=args.manifest,
            with_apt=args.with_apt,
            ncpus=args.ncpus,
        )
        if args.json:
            args.json.parent.mkdir(parents=True, exist_ok=True)
            args.json.write_text(json.dumps(res, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        if not res["ok"]:
            for fail in res["failures"]:
                sys.stderr.write(f"ERROR: {fail}\n")
            return 1
        print(
            f"R profile '{args.profile}' ready ({len(res['packages'])} packages verified in "
            f"{res['install_seconds']:.2f}s)"
        )
        return 0

    if args.cmd == "verify":
        res = verify_profile(args.profile, manifest_path=args.manifest, r_libs=args.r_libs)
        if args.json:
            args.json.parent.mkdir(parents=True, exist_ok=True)
            args.json.write_text(json.dumps(res, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
        if not res["ok"]:
            for fail in res["failures"]:
                sys.stderr.write(f"ERROR: {fail}\n")
            return 1
        print(f"R profile '{args.profile}' verified ({len(res['packages'])} packages, {res['seconds']:.2f}s)")
        return 0

    return 2


if __name__ == "__main__":
    raise SystemExit(main())
