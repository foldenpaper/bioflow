---
name: bioflow-core
description: Entry point for the BioFlow bioinformatics workbench (topic -> literature, datasets, plan, Colab analysis, figures, report). Use whenever the user works on a BioFlow project or bioflow_projects folder, asks for a topic-driven omics analysis, or mentions bioflow, plan.yaml, decisions or method cards. Says where the rules live, which other BioFlow skills to load, and how the commands, MCP tools and hooks fit together.
---

# BioFlow in Claude

BioFlow is a topic-driven bioinformatics workbench. The rules that decide results live in the BioFlow
repository, not in this plugin. When this skill and the repository disagree, the repository wins.

## Where the repository is

`$BIOFLOW_DIR`, else `~/code/bioflow` (Mac), `~/.gemini/antigravity/scratch/bioflow` or `~/bioflow`.
Run commands there with its own interpreter: `.venv/bin/python -m bioflow …` (Windows `.venv\Scripts\python.exe -X utf8`).
Projects live outside the repository (`$BIOFLOW_PROJECTS`, `MyDrive/bioflow_projects`, else `~/bioflow_projects`).

## Before anything

1. Read the repository's `AGENTS.md` (hard rules, the nine verbs, when to ask) and `LESSONS.md` (overrides card defaults).
2. If the session began with a 【BioFlow 开工快照】, that is `bioflow status` already: do not run it again.
   Handle unread notebook edits, pending `ask` decisions and `!` todos first.
3. Load the skill of each data type in the plan, and the workflow section you need:

| Need | Skill |
| --- | --- |
| Bulk RNA-seq | `bioflow-bulk` |
| scRNA-seq / snRNA-seq | `bioflow-single-cell` |
| Spatial (Visium, Xenium, CosMx) | `bioflow-spatial` |
| Proteomics / metabolomics | `bioflow-proteomics-metabolomics` |
| Several layers or cohorts | `bioflow-multiomics` |
| Six steps, compute routing, decisions, provenance | `bioflow-workflow` |
| New topic: literature + datasets + plan | `topic-intake` (stop for user approval) |
| Running on Colab | `bioflow-colab`, `bioflow-colab-reference` |
| Figures | `figures`, `bioinfo-plot-atlas` |
| Report / manuscript | `report-writer`, `paper-writer` |
| Literature watch, method cards, lessons | `method-card-ingest` |
| Baidu Netdisk, old projects | `bioflow-baidu-sync`, `bioflow-import` |

Paths these skills mention (`methods/…`, `skills/…`, `style.json`, `docs/map.md`) are relative to the repository.

## Tools in this plugin

- **Commands**: `/bioflow:status`, `/bioflow:plan`, `/bioflow:run`, `/bioflow:decide`, `/bioflow:review`, `/bioflow:report`.
  Each wraps one of the nine verbs; the CLI has only those (`python -m bioflow` lists them).
- **MCP server `bioflow`**: `status` (and `edits`), `decide`, `review`, `cards` / `method_card` are read-only or only write
  check records: use them freely. `propose_lesson` and `add_todo` write files: the user confirms each call.
  The cockpit tools (`notebook`, `open_notebook`, views, `handoff`) are for Antigravity's side pane; in Claude they only return text.
- **Hooks**: the session-start snapshot above, and a hard-rule check before shell commands and edits. It asks the user
  before changing `style.json`/`styles/`, method cards, `LESSONS.md`, `decisions.yaml`, `rules.py`, before `git push`,
  `colab stop` or deleting project data, and refuses `--transfer upload`. When it asks, say why the change is needed and wait.

## Done

Done has one meaning: `python -m bioflow review <project> --step <step>` exits 0. Before telling the user you are done,
run `review <project> --claims answer.md` with your answer and fix every block, or say why you cannot.
After every `bioflow run`, relay each "[needs your choice]" item with its options and the recommended one, and record
the user's answer with `decide <project> --resolve KEY OPTION`.

## Colab

Long jobs: `python -m bioflow colab run <session> <script> --project P --detach`, tell the user it is running, end the turn.
Never auto-stop or release a named runtime. Never fall back to `--transfer upload`.

## Without the repository (Claude app upload)

If no BioFlow repository is reachable (for example the skills were uploaded to the Claude app), use these skills as
analysis knowledge only: plan methods, explain choices, review scripts and figures. Do not claim that a `bioflow`
command, card or run exists or ran; say that the step needs the workbench on the user's machine.
Hard rules still hold: replicate-level units and pseudobulk for condition effects, no invented citations, accessions
or package APIs (mark them `UNVERIFIED`), no changing values or thresholds to make a figure look better.

Reply in Chinese unless the user writes in another language: conclusion first, then the evidence (numbers and paths).
