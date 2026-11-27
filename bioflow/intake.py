"""Topic intake: literature background + public dataset discovery -> analysis plan draft.

The agent then reads the generated files, writes the reasoning sections of
analysis_plan.md and asks the user to approve it before any analysis runs.
"""
from __future__ import annotations

import json
import re
from datetime import date
from pathlib import Path

import pandas as pd

from . import datasets, literature
from .project import init_project

TEMPLATES = Path(__file__).resolve().parent.parent / "templates"


def _paper_lines(papers) -> str:
    if not papers:
        return "_No results._"
    return "\n".join(f"- {p.authors} ({p.year}). {p.title}. *{p.journal}*. "
                     f"[PMID {p.pmid}]({p.url})" + (f" doi:{p.doi}" if p.doi else "")
                     for p in papers)


def run_intake(topic: str, query: str, modalities=("scRNA-seq", "snRNA-seq", "spatial"),
               organisms=("Homo sapiens", "Mus musculus"), base="projects",
               n_reviews: int = 10, n_recent: int = 20, require_any=None) -> Path:
    """Create the project folder and fill literature/, data/datasets.csv and analysis_plan.md."""
    root = init_project(topic, base)

    reviews = literature.search_pubmed(query, n_reviews, years=5, reviews_only=True)
    omics_q = f"({query}) AND (single-cell OR single-nucleus OR spatial transcriptomics)"
    recent = literature.search_pubmed(omics_q, n_recent, years=3, sort="pub_date")
    (root / "literature" / "papers.json").write_text(json.dumps(
        {"query": query, "reviews": [p.to_dict() for p in reviews],
         "recent_omics": [p.to_dict() for p in recent]}, ensure_ascii=False, indent=2),
        encoding="utf-8")

    geo = datasets.discover(query, modalities, organisms)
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

    tpl = (TEMPLATES / "analysis_plan.md").read_text(encoding="utf-8")
    plan = (tpl.replace("{{TOPIC}}", topic).replace("{{QUERY}}", query)
               .replace("{{DATE}}", date.today().isoformat())
               .replace("{{REVIEWS}}", _paper_lines(reviews))
               .replace("{{RECENT}}", _paper_lines(recent))
               .replace("{{DATASETS}}", table)
               .replace("{{N_DATASETS}}", str(len(df)))
               .replace("{{OFF_TOPIC}}", ", ".join(off["accession"]) if len(off) else "none"))
    out = root / "analysis_plan.md"
    out.write_text(plan, encoding="utf-8")
    return out
