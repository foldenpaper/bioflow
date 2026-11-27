"""Report: create from template and check that every number in the text comes from results."""
from __future__ import annotations

import json
import re
from datetime import date
from pathlib import Path

import pandas as pd

from . import __version__

TEMPLATE = Path(__file__).resolve().parent / "templates" / "report.md"
NUM = re.compile(r"(?<![\w.])[-−]?\d+(?:[.,]\d+)?(?:\s?[eE×x]\s?(?:10\^?)?[-−]?\d+)?%?")
SKIP_CONTEXT = re.compile(r"(PMID|doi|GSE|GSM|PRJ|SRR|CRA|HRA|Fig(?:ure)?\.?|Table|n\s?=|step|v\d)\s*[:#]?\s*$", re.I)


def new_report(project: str | Path, title: str) -> Path:
    project = Path(project)
    meta = json.loads((project / "project.json").read_text(encoding="utf-8"))
    out = project / "report" / "report.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    if not out.exists():
        text = (TEMPLATE.read_text(encoding="utf-8").replace("{{TITLE}}", title)
                .replace("{{TOPIC}}", meta["topic"]).replace("{{DATE}}", date.today().isoformat())
                .replace("{{VERSION}}", __version__))
        out.write_text(text, encoding="utf-8")
    return out


def _to_float(tok: str) -> tuple[float, int] | None:
    t = tok.replace("−", "-").replace(",", ".").replace(" ", "").rstrip("%")
    m = re.match(r"^(-?\d+(?:\.\d+)?)(?:[eE×x](?:10\^?)?(-?\d+))?$", t)
    if not m:
        return None
    mant, exp = m.group(1), m.group(2)
    decimals = len(mant.split(".")[1]) if "." in mant else 0
    val = float(mant) * (10 ** int(exp) if exp else 1)
    return val, decimals


def _table_values(tables_dir: Path) -> list[float]:
    vals: list[float] = []
    for p in list(tables_dir.rglob("*.csv")) + list(tables_dir.rglob("*.tsv")):
        df = pd.read_csv(p, sep="\t" if p.suffix == ".tsv" else ",")
        vals.extend(pd.to_numeric(df.select_dtypes("number").to_numpy().ravel(), errors="coerce"))
        vals.append(len(df))  # row counts ("312 DE genes") are legitimate numbers
    return [v for v in vals if v == v]


def check_numbers(project: str | Path, report: str | Path | None = None) -> list[str]:
    """List numbers in the report body that match no value in results/tables (after rounding).

    Ignores the References section, years, accession/PMID contexts, figure/table numbers
    and small integers (<= 20) that are usually counts written in prose.
    """
    project = Path(project)
    text = Path(report or project / "report" / "report.md").read_text(encoding="utf-8")
    text = re.split(r"^##\s*References", text, flags=re.M | re.I)[0]
    text = re.sub(r"`[^`]*`", "", text)  # code and file names
    text = re.sub(r"\]\([^)]*\)", "]", text)  # link targets
    text = re.sub(r"^#.*$", "", text, flags=re.M)  # headings
    values = _table_values(project / "results" / "tables")
    unmatched = []
    for m in NUM.finditer(text):
        before = text[max(0, m.start() - 12):m.start()]
        if SKIP_CONTEXT.search(before):
            continue
        parsed = _to_float(m.group())
        if not parsed:
            continue
        val, dec = parsed
        pct = m.group().endswith("%")
        if dec == 0 and (abs(val) <= 20 or 1900 <= val <= 2100):
            continue
        tol = 0.5 * 10 ** (-dec) if "e" not in m.group().lower() and "×" not in m.group() else abs(val) * 0.05
        cands = [(val, tol)] + ([(val / 100, tol / 100)] if pct else [])
        if not any(abs(v - c) <= t for c, t in cands for v in values):
            line = text[:m.start()].count("\n") + 1
            unmatched.append(f"line {line}: {m.group()!r} not found in results/tables")
    return unmatched
