"""Generate universal Python 3.12 constraint files under environments/ via uv."""
from __future__ import annotations

import shutil
import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ENV_DIR = ROOT / "environments"
TARGETS = (
    ("runtime.in", "runtime-py312.txt", 'python -m pip install -c environments/runtime-py312.txt -e ".[dev]" anndata'),
    (
        "full.in",
        "full-py312.txt",
        'python -m pip install -c environments/full-py312.txt -e ".[dev,sc,paper,multiomics]" pybanksy infercnvpy rdkit',
    ),
    (
        "compat.in",
        "compat-py312.txt",
        'python -m pip install -c environments/compat-py312.txt -e ".[dev,compat]"',
    ),
)


def compile_one(uv_bin: str, in_name: str, out_name: str, install_cmd: str) -> None:
    in_path = ENV_DIR / in_name
    out_path = ENV_DIR / out_name
    cmd = [
        uv_bin,
        "pip",
        "compile",
        "--universal",
        "--no-annotate",
        "--no-header",
        "--python-version",
        "3.12",
        str(in_path),
    ]
    proc = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, check=False)
    if proc.returncode != 0:
        sys.stderr.write(f"Failed compiling {in_name}:\n{proc.stderr or proc.stdout}\n")
        raise SystemExit(proc.returncode)
    header = "\n".join(
        [
            f"# Resolved constraints for {out_name} (target: CPython 3.12, universal platform markers).",
            f"# Direct dependencies remain in pyproject.toml; generated from environments/{in_name} via:",
            f"#   uv pip compile --universal --no-annotate --no-header --python-version 3.12 environments/{in_name}",
            f"# Standard installation entrypoint:",
            f"#   {install_cmd}",
            "",
        ]
    )
    lines = [line.rstrip() for line in proc.stdout.splitlines() if line.strip()]
    out_path.write_text(header + "\n".join(lines) + "\n", encoding="utf-8")


def main() -> int:
    uv_bin = shutil.which("uv")
    if not uv_bin:
        sys.stderr.write("uv is required to regenerate environments/*-py312.txt\n")
        return 1
    for in_name, out_name, install_cmd in TARGETS:
        compile_one(uv_bin, in_name, out_name, install_cmd)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
