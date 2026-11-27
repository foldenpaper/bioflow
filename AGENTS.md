# BioFlow agent rules (shared by Claude, Codex, Antigravity/Gemini)

This file is the single source of truth for every AI agent working in this repository.
`CLAUDE.md` and `GEMINI.md` only point here. Edit rules here, never in those files.

## What this repository is

A topic-driven bioinformatics workbench. The user gives a research topic
(for example "mechanisms of hepatic ischemia-reperfusion injury") and the agent
returns a standardized, professional analysis: background, data, methods,
results with figures, key findings, candidate targets, next experiments and references.

Runtime is **Google Colab** (Python first; R through rpy2 only when a method has no
Python equivalent). Every analysis must run top to bottom in a fresh Colab session.

## The workflow (always in this order)

1. **Topic intake** — load `skills/topic-intake/SKILL.md`.
   Decompose the topic, search literature, discover public datasets, write
   `analysis_plan.md` from `templates/analysis_plan.md`.
   **Stop and ask the user to approve the plan before running any analysis.**
2. **Method choice** — before writing analysis code, look up `methods/catalog.yaml`
   (`python -m bioflow.cli methods --modality scRNA-seq`) and pick cards whose
   `when_to_use` matches and whose `when_not_to_use` does not. Do not fall back to
   memory-only defaults when a card exists.
3. **Analysis** — use the functions in `bioflow/` and the card's `recipe`.
   Keep compute and plotting separate: compute writes tables to `results/tables/`,
   plotting reads them and writes to `results/figures/`.
4. **Figures** — every figure goes through `bioflow.style` (`apply_style()`,
   `palette()`, `save_figure()`). Never hard-code colors or fonts in analysis code.
5. **Report** — load `skills/report-writer/SKILL.md` and fill `templates/report.md`.
6. **Learning** — when the user shares a paper, repo or method, load
   `skills/method-card-ingest/SKILL.md` and turn it into a method card.

## Hard rules

- Never change scientific values, thresholds or ordering to make a figure look nicer.
- Never invent a citation, DOI, GEO accession or package API. Verify against PubMed,
  GEO or the package docs; mark anything unverified as `UNVERIFIED`.
- Statistics across conditions use the biological replicate (donor/animal/sample)
  as the unit, not the cell or spot. Prefer pseudobulk for condition-level DE.
- Keep cell-cell communication (slot 05) separate from spatial domain analysis (slot 06).
- Record every package version and random seed in `results/run_manifest.json`
  (`bioflow.project.write_manifest`).
- Raw data and results never go into git. Only code, cards, templates and skills.
- Ask the user only at three points: plan approval (step 1), adding a new method card,
  and before pushing to a shared remote. Do not ask for routine coding or plotting.

## Repository map

| Path | Purpose |
| --- | --- |
| `bioflow/` | Python package: project setup, literature and dataset search, method catalog, style, report |
| `methods/cards/<slot>/<id>.yaml` | Method cards (one method per file) |
| `methods/catalog.yaml` | Generated index of all cards (`python -m bioflow.cli build-catalog`) |
| `skills/` | Agent SOPs in plain Markdown, readable by any agent |
| `style/style_lock.json` | The only place colors, fonts and sizes are defined |
| `templates/` | Analysis plan and report templates |
| `notebooks/` | Colab entry notebooks |
