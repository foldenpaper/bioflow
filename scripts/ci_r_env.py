"""Declarative R environment installer, cache-key generator, and post-cache verifier (E3)."""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DEFAULT_MANIFEST = ROOT / "environments" / "r-packages.json"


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
    checks = []
    for pkg in prof["required"]:
        sp = specs.get(pkg) or {}
        checks.append(
            {
                "name": pkg,
                "expected_version": sp.get("expected_version") or "",
                "fixture": sp.get("fixture") or [],
                "pinned_commit": sp.get("commit") or "",
                "pinned_repo": sp.get("repo") or "",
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
  x <- gsub("\\\\", "\\\\\\\\", as.character(x))
  x <- gsub("\"", "\\\\\"", x)
  x <- gsub("\n", " ", x)
  x <- gsub("\r", " ", x)
  x
}
for (ln in lines) {
  parts <- strsplit(ln, "\t", fixed = TRUE)[[1]]
  nm <- parts[[1]]
  exp_ver <- if (length(parts) >= 2) parts[[2]] else ""
  fix_rel <- if (length(parts) >= 3) parts[[3]] else ""
  pin_sha <- if (length(parts) >= 4) parts[[4]] else ""
  if (!nzchar(system.file(package = nm))) {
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
  desc <- utils::packageDescription(nm)
  src <- if (!is.null(desc$Repository) && nzchar(desc$Repository)) {
    desc$Repository
  } else if (!is.null(desc$biocViews) && nzchar(desc$biocViews)) {
    "Bioconductor"
  } else if (!is.null(desc$RemoteSha) && nzchar(desc$RemoteSha)) {
    paste0("git@", desc$RemoteSha)
  } else if (nzchar(pin_sha)) {
    paste0("pinned-git@", pin_sha)
  } else if (!is.null(desc$Priority) && nzchar(desc$Priority)) {
    paste0("R-", desc$Priority)
  } else {
    "source/local"
  }
  lib_dir <- dirname(system.file(package = nm))
  pkg_lines <- c(pkg_lines, sprintf(
    "\"%s\":{\"version\":\"%s\",\"source\":\"%s\",\"library\":\"%s\"}",
    esc(nm), esc(ver), esc(src), esc(lib_dir)
  ))
}
fail_json <- if (length(failures)) paste0("\"", vapply(failures, esc, character(1)), "\"", collapse = ",") else ""
rt <- paste(R.version$major, R.version$minor, R.version$platform, sep = "-")
libs_json <- paste0("\"", vapply(.libPaths(), esc, character(1)), "\"", collapse = ",")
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
                    c["pinned_commit"],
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
    return {
        "ok": not failures,
        "profile": profile,
        "r_runtime": parsed.get("r_runtime"),
        "lib_paths": parsed.get("lib_paths") or [],
        "failures": failures,
        "packages": parsed.get("packages") or {},
        "seconds": round(time.monotonic() - t0, 3),
    }


def _install_git_pkg(spec: dict, *, r_libs: Path, rscript: str, env: dict[str, str]) -> str:
    name = spec["name"]
    exp_ver = spec.get("expected_version") or ""
    fix_rel = "/".join(spec.get("fixture") or [])
    check_expr = (
        f"ok <- nzchar(system.file(package='{name}')) && "
        f"isTRUE(tryCatch(requireNamespace('{name}', quietly=TRUE), error=function(e) FALSE)); "
        + (f"ok <- ok && as.character(packageVersion('{name}')) == '{exp_ver}'; " if exp_ver else "")
        + (
            "ok <- ok && nzchar(do.call(system.file, c(as.list(strsplit('%s', '/', fixed=TRUE)[[1]]), list(package='%s')))); "
            % (fix_rel, name)
            if fix_rel
            else ""
        )
        + "cat(if (ok) 'READY' else 'NEED')"
    )
    chk = subprocess.run([rscript, "--vanilla", "-e", check_expr], env=env, capture_output=True, text=True, check=False)
    if chk.returncode == 0 and chk.stdout.strip() == "READY":
        return "cached"

    r_bin = find_r_bin(rscript)
    with tempfile.TemporaryDirectory(prefix=f"bioflow_rgit_{name}_") as tmp:
        repo_dir = Path(tmp) / "src"
        subprocess.run(
            ["git", "clone", "-q", "--filter=blob:none", "--no-checkout", spec["repo"], str(repo_dir)],
            check=True,
        )
        subprocess.run(["git", "-C", str(repo_dir), "checkout", "-q", "--detach", spec["commit"]], check=True)
        pkg_dir = repo_dir if spec.get("subdir", ".") in (".", "") else (repo_dir / spec["subdir"])
        flags = list(spec.get("flags") or [])
        subprocess.run([r_bin, "CMD", "INSTALL", "-l", str(r_libs), *flags, str(pkg_dir)], env=env, check=True)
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
