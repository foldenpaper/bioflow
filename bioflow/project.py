"""Create a per-topic project folder and record reproducibility manifests."""
from __future__ import annotations

import json
import platform
import re
import sys
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

LAYOUT = ["data/raw", "data/processed", "results/tables", "results/figures",
          "results/figures/plot_data", "literature", "report"]


def slugify(text: str) -> str:
    s = re.sub(r"[^\w]+", "_", text.strip().lower(), flags=re.UNICODE).strip("_")
    return s[:60] or "project"


def init_project(topic: str, base: str | Path = "projects") -> Path:
    root = Path(base) / slugify(topic)
    for d in LAYOUT:
        (root / d).mkdir(parents=True, exist_ok=True)
    meta = root / "project.json"
    if not meta.exists():
        meta.write_text(json.dumps({
            "topic": topic,
            "created": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "status": "intake",
        }, ensure_ascii=False, indent=2), encoding="utf-8")
    return root


def write_manifest(project: str | Path, seed: int, packages=None, extra: dict | None = None) -> Path:
    packages = packages or ["scanpy", "anndata", "squidpy", "decoupler", "liana",
                            "pandas", "numpy", "matplotlib", "bioflow"]
    versions = {}
    for p in packages:
        try:
            versions[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            versions[p] = None
    out = Path(project) / "results" / "run_manifest.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps({
        "time": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "python": sys.version.split()[0],
        "platform": platform.platform(),
        "seed": seed,
        "packages": versions,
        **(extra or {}),
    }, indent=2), encoding="utf-8")
    return out
