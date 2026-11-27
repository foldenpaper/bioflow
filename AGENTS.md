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
| 2 Methods | Pick cards whose `when_to_use` fits and `when_not_to_use` does not. Default cards are starred. Prefer `verified` over `contract`. | `methods/<id>/card.yaml` | `python -m bioflow methods --modality <m>` |
| 3 Analysis | Run cards with `bioflow.methods.run(id, adata, project, **params)`; it checks `requires` first. Compute writes `results/tables/` and the exact figure data to `results/figures/plot_data/`. | `methods/<id>/run.py` | |
| 4 Figures | Plan the story, draw only from plot_data (`bioflow.plots`), compose with `layout()`, fix every issue in `<fig>.check.json`, then look at the PNG. | `skills/figures.md`, `style.json` | |
| 5 Report | Fill the template; numbers, up/down directions and statistical units must all pass. | `skills/report.md` | `python -m bioflow report <project> --check` |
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
- Projects live outside this repository (`$BIOFLOW_PROJECTS`, `MyDrive/bioflow_projects`
  on Colab, else `~/bioflow_projects`). Raw data and results never go into git.
- Colors for a category (cell type, condition, cluster) come from the project's
  `palette_lock.json`, so the same cell type has the same color in every figure.
- A `contract` card that you run successfully on real data is not `verified`: only a
  toy-data test in `tests/` with known answers promotes a card.
- Ask the user only at: plan approval, adding a method card, confirming lessons,
  and pushing to a shared remote. Do not ask during routine coding or plotting.

## Map

| Path | Purpose |
| --- | --- |
| `LESSONS.md` | User-confirmed lessons, read first |
| `skills/` | Step procedures: `intake.md`, `figures.md`, `report.md`, `learn.md` |
| `methods/<id>/` | `card.yaml` (metadata, status, requires) + `run.py` (`run(adata, project=None, **params)`); `run.R` reserved for R methods, runner not implemented yet; `_template.yaml` for new cards |
| `style.json` | Fonts, sizes, palettes, export settings |
| `bioflow/` | `search` (PubMed, GEO) · `project` (intake, layout, manifest) · `methods` (cards, requires, runner) · `figures` (style, layout, check, plot_data, palette lock) · `plots` (UMAP, dotplot, composition, volcano, per-sample box, spatial, heatmap) · `report` (template, number/direction/unit checks) · `toydata` (synthetic data with known answers) · `cli` |
| `notebooks/` | Colab entry notebooks |
