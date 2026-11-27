# BioFlow agent rules (shared by Claude, Codex, Antigravity/Gemini)

The single source of truth for every agent. `CLAUDE.md` and `GEMINI.md` only point here.

## What this is

A topic-driven bioinformatics workbench on **Google Colab**. The user gives a research
topic; the agent returns a standardized analysis: background, data, methods, results
with figures, key findings, candidate targets, next experiments and references.

## Before anything

Read `LESSONS.md`. Lessons there override defaults in method cards.

## Workflow (always in this order)

| Step | Do | Read | Command |
| --- | --- | --- | --- |
| 1 Intake | Literature + public datasets -> `plan.md`. **Stop for user approval.** | `skills/intake.md` | `python -m bioflow intake` |
| 2 Methods | Pick cards whose `when_to_use` fits and `when_not_to_use` does not. Default cards are starred. | `methods/*.yaml` | `python -m bioflow methods --modality <m>` |
| 3 Analysis | Compute writes `results/tables/`; plotting reads tables, writes `results/figures/`. | the card's `recipe` | |
| 4 Figures | `apply_style()`, `palette()`, `save_figure()`. Fix every issue in `<fig>.check.json`. | `style.json` | |
| 5 Report | Fill the template; every number must pass the check. | `skills/report.md` | `python -m bioflow report <project> --check` |
| 6 Learn | New paper or method -> new or updated card. After a project, propose lessons; append only those the user confirms. | `skills/learn.md` | `python -m bioflow methods --check` |

## Hard rules

- Never change scientific values, thresholds or ordering to make a figure look nicer.
- Never invent a citation, DOI, accession or package API. Verify; mark the rest `UNVERIFIED`.
- Literature and data tools: if the environment has literature or database plugins
  (PubMed, bioRxiv, Consensus, OpenAlex, ClinicalTrials, ChEMBL, Open Targets MCP servers or
  Antigravity extensions), use them first for searching, reading abstracts and full text,
  and verifying references. Use `bioflow.search` only as the fallback when no plugin is
  available, and always for `intake`, which needs reproducible files on disk. Record which
  tool found each source in `literature/papers.json` (`found_by`).
- Condition comparisons use the biological replicate (animal, donor, sample) as the unit;
  pseudobulk for condition-level DE. Never claim a condition effect from cell-level p-values.
- Cell-cell communication (slot 05) and spatial domains (slot 06) stay separate analyses.
- Never hard-code colors or fonts; everything visual comes from `style.json`.
- Record versions and seed with `bioflow.project.write_manifest`.
- Raw data and results never go into git.
- Ask the user only at: plan approval, adding a method card, confirming lessons,
  and pushing to a shared remote. Do not ask during routine coding or plotting.

## Map

| Path | Purpose |
| --- | --- |
| `LESSONS.md` | User-confirmed lessons, read first |
| `skills/` | Step procedures: `intake.md`, `report.md`, `learn.md` |
| `methods/` | One YAML card per method; `_template.yaml` for new ones |
| `style.json` | Fonts, sizes, palettes, export settings |
| `bioflow/` | `search` (PubMed, GEO) · `project` (intake, layout, manifest) · `methods` · `figures` (style + check) · `report` (template + number check) · `cli` |
| `notebooks/` | Colab entry notebooks |
