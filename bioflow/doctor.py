"""Read-only diagnostics for the environment, method registry, and a project or sub-topic."""
from __future__ import annotations

import importlib.metadata
import importlib.util
import json
import os
import re
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import yaml

from . import bench, colab_monitor, drive_sync, gate, methods, plan, project, provenance

_SKIP_DIRS = {"data", ".git", ".venv", "__pycache__", "node_modules", ".cache"}
_CONFLICT_RE = re.compile(r" \(\d+\)\.[A-Za-z0-9]+$")


def _find_sync_conflicts(location: Path, max_depth: int = 4) -> list[str]:
    if not location.exists():
        return []
    found: list[str] = []
    base_parts = len(location.parts)
    for cur, dirs, files in os.walk(location, followlinks=False):
        cur_p = Path(cur)
        depth = len(cur_p.parts) - base_parts
        dirs[:] = [
            d for d in dirs
            if d not in _SKIP_DIRS and depth < max_depth and not (cur_p / d).is_symlink()
        ]
        for fname in files:
            low = fname.lower()
            if "conflicted copy" in low or "sync-conflict" in low or _CONFLICT_RE.search(fname):
                found.append(str(cur_p / fname))
    return sorted(found)


def inspect(path=None) -> list[dict]:
    items = []

    def item(name, ok, detail, fix, severity="WARN"):
        items.append({
            "name": name,
            "status": "PASS" if ok else severity,
            "detail": str(detail),
            "fix": "" if ok else fix,
        })

    root = Path(__file__).resolve().parents[1]
    topic = Path(path).resolve() if path else None
    prog = project.program_of(topic) if topic else None
    base = prog.parent if prog is not None else project.default_base()

    item("python", sys.version_info >= (3, 10), sys.version.split()[0], "python3.12 -m venv .venv", "FAIL")
    try:
        url = json.loads(importlib.metadata.distribution("bioflow").read_text("direct_url.json") or "{}")
    except (ValueError, importlib.metadata.PackageNotFoundError):
        url = {}
    item("editable", bool(url.get("dir_info", {}).get("editable")), root, "python -m pip install -e .")

    if shutil.which("git"):
        git = ["git", "-C", str(root)]
        rev = subprocess.run([*git, "rev-parse", "--short", "HEAD"], capture_output=True, text=True)
        state = subprocess.run([*git, "status", "--porcelain"], capture_output=True, text=True)
        item(
            "git",
            rev.returncode == state.returncode == 0 and not state.stdout,
            rev.stdout.strip() + (" (dirty)" if state.stdout else ""),
            "git status --short",
        )
    else:
        item("git", False, "missing", "git --version")

    core_pkgs = {"filelock", "pandas", "numpy", "matplotlib", "yaml", "requests"}
    if sys.platform == "win32":
        core_pkgs.add("psutil")
    checked_pkgs = (
        *(("psutil",) if sys.platform == "win32" else ()),
        "filelock", "pandas", "numpy", "matplotlib", "yaml", "requests",
        "scanpy", "anndata", "pydeseq2", "decoupler", "squidpy",
        "harmonypy", "scvi", "liana", "celltypist", "cell2location",
        "infercnvpy", "banksy", "rdkit", "commot",
    )
    for name in checked_pkgs:
        present = importlib.util.find_spec(name) is not None
        dist = {"yaml": "pyyaml", "scvi": "scvi-tools", "banksy": "pybanksy"}.get(name, name)
        fix_cmd = (
            'python -m pip install -c environments/compat-py312.txt -e ".[compat]"'
            if name == "commot"
            else f"python -m pip install {dist}"
        )
        item(
            name,
            present,
            "installed" if present else "missing",
            fix_cmd,
            "FAIL" if name in core_pkgs else "WARN",
        )

    for tool, fix in {
        "pandoc": "conda install -c conda-forge pandoc",
        "Rscript": "conda install -c conda-forge r-base",
        "rclone": "conda install -c conda-forge rclone",
    }.items():
        exe = shutil.which(tool)
        item(tool, bool(exe), exe or "missing", fix)

    cbin = colab_monitor.colab_bin()
    item("colab", bool(cbin), cbin or "missing", "uv tool install google-colab-cli")
    remote = drive_sync.check()
    item("gdrive", bool(remote["ok"]), remote["why"] or "configured", "rclone config")
    item("projects", base.is_dir(), base, "mkdir -p " + shlex.quote(str(base)))

    ancestor = next(p for p in [base, *base.parents] if p.exists())
    free = shutil.disk_usage(ancestor).free
    item("disk", free > 1024**3, f"{free / 1024**3:.1f} GiB free", "df -h")

    location = topic if topic is not None else base
    conflicts = _find_sync_conflicts(location)
    item("sync conflicts", not conflicts, conflicts or "clean", "ls -lt " + shlex.quote(str(location)))

    cards = methods.check_all()
    item("method cards", not cards, cards or "valid", "python -m bioflow methods --check", "FAIL")
    bad = [
        x["card"]
        for x in bench.coverage()
        if x["default"] and (x["grade"] == "fail" or (x["status"] == "verified" and x["grade"] != "pass"))
    ]
    item("benchmarks", not bad, bad or "pass", "python -m bioflow bench --tier toy,trap")

    if topic is not None and prog is not None:
        arg = shlex.quote(str(topic))
        # plan.yaml & progress.md live in the topic; datasets.yaml lives in the big project (prog)
        try:
            _ = (topic / "plan.yaml").read_text(encoding="utf-8")
            plan_issues = plan.check(plan.load(topic), topic)
        except (ValueError, OSError, TypeError, AttributeError, KeyError, yaml.YAMLError) as exc:
            plan_issues = [str(exc)]
        item("plan.yaml", not plan_issues, plan_issues or "valid", f"python -m bioflow plan {arg}", "FAIL")

        ds_file = prog / "datasets.yaml"
        try:
            ds_parsed = yaml.safe_load(ds_file.read_text(encoding="utf-8"))
            ds_issues = [] if isinstance(ds_parsed, (dict, list)) else ["expected YAML collection"]
        except (ValueError, OSError, yaml.YAMLError) as exc:
            ds_issues = [str(exc)]
        item("datasets.yaml", not ds_issues, ds_issues or "valid", f"vi {shlex.quote(str(ds_file))}", "FAIL")

        dec_issues = []
        dec_files = [p for p in dict.fromkeys([prog / "decisions.yaml", topic / "decisions.yaml"]) if p.exists()]
        for df in dec_files:
            try:
                parsed = yaml.safe_load(df.read_text(encoding="utf-8"))
                if parsed is not None and (
                    not isinstance(parsed, list) or not all(isinstance(x, dict) for x in parsed)
                ):
                    dec_issues.append(f"{df.name}: expected list of decision mappings")
            except (ValueError, OSError, yaml.YAMLError) as exc:
                dec_issues.append(str(exc))
        item(
            "decisions.yaml",
            not dec_issues,
            dec_issues or ("valid" if dec_files else "none yet"),
            f"vi {shlex.quote(str(topic / 'decisions.yaml'))}",
            "FAIL",
        )

        try:
            prog_md = (topic / "progress.md").read_text(encoding="utf-8")
            prog_issues = [] if prog_md.strip() else ["empty"]
        except OSError as exc:
            prog_issues = [str(exc)]
        item("progress.md", not prog_issues, prog_issues or "valid", f"vi {shlex.quote(str(topic / 'progress.md'))}", "FAIL")

        try:
            blocks = gate.open_blocks(topic)
        except (ValueError, OSError, KeyError, TypeError, AttributeError) as exc:
            blocks = [str(exc)]
        item("gate", not blocks, blocks or "no open blocks", f"python -m bioflow gate {arg}", "FAIL")

        run_files = sorted((topic / provenance.RUNS).glob("*/run.json"), reverse=True)
        if not run_files:
            item("provenance", False, "no runs recorded", f"python -m bioflow run {arg}")
        else:
            latest = run_files[0]
            problems = []
            try:
                rec = json.loads(latest.read_text(encoding="utf-8"))
                if not isinstance(rec, dict) or rec.get("id") != latest.parent.name or rec.get("status") != "done":
                    problems.append(latest.parent.name)
                for entry in provenance._jsonl(latest.parent / "outputs.jsonl"):
                    if not isinstance(entry, dict) or not (topic / entry.get("path", "")).is_file():
                        problems.append(str(entry.get("path", latest.parent.name)))
            except (ValueError, OSError, KeyError, TypeError, AttributeError) as exc:
                problems.append(str(exc))
            item("provenance", not problems, problems or "inspected", f"python -m bioflow run {arg}")

    return items
