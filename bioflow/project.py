"""A topic project: folder layout, intake (literature + datasets -> plan), run manifest."""
from __future__ import annotations

import contextlib
import contextvars

import json
import os
import platform
import re
import sys
from datetime import date, datetime, timezone
from importlib import metadata
from pathlib import Path

import pandas as pd

from . import search

LAYOUT = ["data/raw", "data/processed", "results/tables", "results/figures",
          "results/figures/plot_data", "results/figures/scripts", "literature", "report"]
ROOT = Path(__file__).resolve().parent.parent  # the tool repository


def default_base() -> Path:
    """Projects live OUTSIDE the tool repo: $BIOFLOW_PROJECTS, else Drive on Colab, else the
    Google Drive for Desktop mirror on a Mac (MyDrive/bioflow_projects), else ~/bioflow_projects."""
    if os.environ.get("BIOFLOW_PROJECTS"):
        return Path(os.environ["BIOFLOW_PROJECTS"])
    drive = Path("/content/drive/MyDrive")
    if drive.exists():
        return drive / "bioflow_projects"
    mirror = sorted(Path.home().glob("Library/CloudStorage/GoogleDrive-*/*/bioflow_projects"))
    if mirror:
        return mirror[0]
    return Path.home() / "bioflow_projects"


def slugify(text: str) -> str:
    s = re.sub(r"[^\w]+", "_", text.strip().lower(), flags=re.UNICODE).strip("_")
    return s[:60] or "project"


def init_project(topic: str, base: str | Path | None = None) -> Path:
    base = Path(base) if base else default_base()
    if base.resolve().is_relative_to(ROOT.resolve()):
        raise ValueError(f"projects must live outside the tool repository ({ROOT}); "
                         "set BIOFLOW_PROJECTS or pass base=")
    root = base / slugify(topic)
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


_OUTPUT_GROUP = contextvars.ContextVar("bioflow_output_group", default="")


@contextlib.contextmanager
def output_group(name: str | None):
    """Write tables and plot data of the enclosed steps under a subfolder (one per dataset),
    so two datasets in one project never overwrite each other's results.
    methods.run(..., dataset=...) opens this group for you."""
    token = _OUTPUT_GROUP.set(str(name) if name else "")
    try:
        yield
    finally:
        _OUTPUT_GROUP.reset(token)


def grouped(name: str) -> str:
    """'<group>/<name>' inside an output_group, else name."""
    g = _OUTPUT_GROUP.get()
    return f"{g}/{name}" if g else name


def table_path(project: str | Path, name: str) -> Path:
    """results/tables/[<dataset>/]<name>.csv inside a project (created if needed)."""
    p = Path(project) / "results" / "tables" / f"{grouped(name)}.csv"
    p.parent.mkdir(parents=True, exist_ok=True)
    return p


def write_manifest(project: str | Path, seed: int, packages=None, extra: dict | None = None) -> Path:
    packages = packages or ["scanpy", "anndata", "squidpy", "decoupler", "liana",
                            "pandas", "numpy", "matplotlib", "bioflow"]
    versions = {}
    for p in packages:
        try:
            versions[p] = metadata.version(p)
        except metadata.PackageNotFoundError:
            continue
    from . import __version__
    versions["bioflow"] = __version__  # the source tree, not a stale installed copy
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


TEMPLATES = Path(__file__).resolve().parent / "templates"


def _paper_lines(papers) -> str:
    if not papers:
        return "_No results._"
    return "\n".join(f"- {p.authors} ({p.year}). {p.title}. *{p.journal}*. "
                     f"[PMID {p.pmid}]({p.url})" + (f" doi:{p.doi}" if p.doi else "")
                     for p in papers)


def run_intake(topic: str, query: str, modalities=("scRNA-seq", "snRNA-seq", "spatial"),
               organisms=("Homo sapiens", "Mus musculus"), base=None,
               n_reviews: int = 10, n_recent: int = 20, require_any=None) -> Path:
    """Create the project folder and fill literature/, data/datasets.csv and analysis_plan.md."""
    root = init_project(topic, base)

    reviews = search.search_pubmed(query, n_reviews, years=5, reviews_only=True)
    omics_q = f"({query}) AND (single-cell OR single-nucleus OR spatial transcriptomics)"
    recent = search.search_pubmed(omics_q, n_recent, years=3, sort="pub_date")
    (root / "literature" / "papers.json").write_text(json.dumps(
        {"query": query, "reviews": [p.to_dict() for p in reviews],
         "recent_omics": [p.to_dict() for p in recent]}, ensure_ascii=False, indent=2),
        encoding="utf-8")

    geo = search.discover(query, modalities, organisms)
    df = pd.DataFrame([g.to_dict() for g in geo])
    if not df.empty:
        df["pubmed_ids"] = df["pubmed_ids"].apply(lambda x: ";".join(x))
        # GEO full-text search is loose (e.g. "liver" in a kidney study's summary).
        # Flag series whose title/summary do not mention any required term.
        if require_any:
            pat = "|".join(re.escape(t) for t in require_any)
            text = df["title"] + " " + df["summary"]
            df["on_topic"] = text.str.contains(pat, case=False, regex=True)
        else:
            df["on_topic"] = True
        df = df.sort_values(["on_topic", "modality", "n_samples"], ascending=[False, True, False])
    df.to_csv(root / "data" / "datasets.csv", index=False)

    off = df[~df["on_topic"]] if not df.empty else df
    df = df[df["on_topic"]] if not df.empty else df
    if df.empty:
        table = "_No GEO series found. Broaden the query._"
    else:
        cols = ["accession", "modality", "organism", "n_samples", "date", "title"]
        rows = [f"| [{r.accession}]({r.url}) | {r.modality} | {r.organism} | {r.n_samples} | "
                f"{r.date} | {r.title[:90]} |" for r in df.itertuples()]
        table = "| " + " | ".join(cols) + " |\n|" + "---|" * len(cols) + "\n" + "\n".join(rows)

    tpl = (TEMPLATES / "plan.md").read_text(encoding="utf-8")
    plan = (tpl.replace("{{TOPIC}}", topic).replace("{{QUERY}}", query)
               .replace("{{DATE}}", date.today().isoformat())
               .replace("{{REVIEWS}}", _paper_lines(reviews))
               .replace("{{RECENT}}", _paper_lines(recent))
               .replace("{{DATASETS}}", table)
               .replace("{{N_DATASETS}}", str(len(df)))
               .replace("{{OFF_TOPIC}}", ", ".join(off["accession"]) if len(off) else "none"))
    out = root / "plan.md"
    out.write_text(plan, encoding="utf-8")
    _seed_notebook(root, df)
    return out


def _seed_notebook(root: Path, df: pd.DataFrame) -> None:
    """Project notebook: candidate datasets from intake, a todo to approve the plan."""
    from . import notebook
    first = not (root / "todo.md").exists()
    items = [{"id": r.accession, "title": r.title, "modality": r.modality, "organism": r.organism,
              "samples": int(r.n_samples) if pd.notna(r.n_samples) else None, "design": "",
              "source": "GEO", "url": r.url, "role": "", "status": "candidate", "notes": ""}
             for r in df.itertuples()] if not df.empty else []
    notebook.init_notebook(root, items)
    known = {str(d["id"]) for d in notebook.read_datasets(root)}
    for it in items:  # a re-run of intake adds new hits but keeps the user's edits
        if it["id"] not in known:
            notebook.upsert_dataset(root, it["id"], **{k: v for k, v in it.items() if k != "id"})
    notebook.log(root, f"课题拆解完成：{len(items)} 个候选数据集写入 datasets.yaml")
    if first:
        notebook.add_todo(root, "审阅 plan.md，确定主数据集和验证集（在台账里填 role）", important=True)
