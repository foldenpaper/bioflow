# BioFlow agent rules (shared by Claude, Codex, Antigravity/Gemini)

The single source of truth for every agent. `CLAUDE.md` and `GEMINI.md` only point here.

## What this is

A topic-driven bioinformatics workbench on **Google Colab**. The user gives a research
topic; the agent returns a standardized analysis: background, data, methods, results
with figures, key findings, candidate targets, next experiments and references.

## Before anything

1. **Snapshot.** In Antigravity the BioFlow plugin puts a 【BioFlow 开工快照】 at the top of the conversation: that
   is `python -m bioflow status` already (projects, unread notebook edits, pending `ask` decisions, open `!` todos,
   existing tables and figures). Do not run it again. Elsewhere run `python -m bioflow status [project]` (1 s).
   Handle unread edits, pending asks and `!` todos before anything else.
2. **Lessons.** Read `LESSONS.md`; lessons there override defaults in method cards.
3. **Skills.** Analysis knowledge is packed by omics: read the skill of each data type in the plan
   (`skills/omics_bulk.md`, `omics_single_cell.md`, `omics_spatial.md`, `omics_prot_metab.md`,
   `omics_multiomics.md`: its steps, big cards and small cards) and the section of `skills/workflow.md` you need.

Downstream work on an existing project (GSEA/ORA from existing DE tables, redrawing figures from `plot_data/`,
looking at genes) needs nothing more: query gene sets offline with `bioflow.enrich.search_msigdb()` /
`load_msigdb()` (`_library/_msigdb_cache/`) and follow the newest script in the project's `scripts/` instead of
re-reading BioFlow internals or whole clinical tables.

## The command line: nine verbs

`python -m bioflow` lists them; `python -m bioflow <verb> -h` shows one. Use only these:

| Verb | Does | Common forms |
| --- | --- | --- |
| `status` | snapshot; the user's notebook edits; notebook files | `status [project]`, `status edits <project>`, `status note todo\|step\|log\|sync …` |
| `plan` | intake, dataset profiles, plan.yaml, method cards | `plan intake`, `plan profile <GSE>`, `plan <project> --gse …`, `plan check <project>`, `plan cards`, `plan method …`, `plan topic …` |
| `run` | run an approved plan or use the SSH workspace | `run <project> --report`, `run ssh --find "keywords"`, `run adhoc …`, `run synthesize …` |
| `decide` | decisions waiting for the user | `decide <project>`, `decide <project> --resolve KEY OPTION` |
| `review` | **the one definition of done** | `review <project> --step plan\|run\|figures\|report\|paper [--claims answer.md]` |
| `report` | report, figures, manuscript, references | `report draft\|conclude\|export`, `report fig …`, `report paper …`, `report refs …` |
| `origin` | where an output came from; earlier runs | `origin <project> <file> [--chain]`, `origin runs\|show\|compare\|rerun …` |
| `learn` | proposals for the user: lessons, cards, checks | `learn propose-lesson …`, `learn watch`, `learn challenge …` |
| `colab` | the Colab VM (colab CLI) | `colab new <s>`, `colab run <s> <script> --project P --detach`, `colab sync --status` |

`python -m bioflow dev` lists maintenance commands for people and CI (`verify-official`, `bench`, `methods
--index`, `install-agent` …); use them only when changing BioFlow itself.

## Where to read what (load only the part you need)

| Doing | Read |
| --- | --- |
| Analysing one data type: its steps, big cards → small cards, data rules | `skills/omics_<type>.md` (bulk, single_cell, spatial, prot_metab, multiomics) |
| The six steps, compute routing, sub-topics, notebook files, provenance, decisions | `skills/workflow.md` (the section you need) |
| 1 Intake: literature + datasets -> `plan.md`, `plan.yaml`. **Stop for user approval.** | `skills/intake.md` |
| 3 Analysis on Colab | `skills/colab.md` (short), `skills/colab_reference.md` (setup, troubleshooting) |
| 4 Figures | `skills/figures.md`, `style.json` |
| 5 Report, 5b paper, 5c citations | `skills/report.md`, `skills/paper.md` |
| 6 Learn: literature watch, weekly review, lessons, arena, new checks | `skills/learn.md` |
| SSH, Baidu Netdisk, cloud sync, importing an old project | `skills/cloud.md`, `skills/baidu.md`, `skills/import.md` |
| Adding or changing a method card | `methods/INDEX.md`, the card's `card.yaml` and `verify.yaml`, `skills/workflow.md` (step 2) |
| Changing the Antigravity plugin (hooks, MCP tools, cockpit) | `docs/harness.md` |
| Where a module or file lives | `docs/map.md` |

## Chinese display layer (do not read)

`methods/*/card.zh.yaml`, `LESSONS.zh.yaml` and `bioflow/zh_glossary.yaml` are Chinese text for the notebook only.
Never read them for decisions. After you change a card's title, when_to_use, when_not_to_use, pitfalls or a
benchmark `why`, or add a lesson, run `python -m bioflow zh stub <card>` / `zh lessons-stub` and translate the
TODO lines (keep gene/package/function/parameter names, numbers, thresholds and paths unchanged). If you cannot,
leave it: the notebook marks it "中文已过期".

## Decisions and done (short)

- The user approves the plan once; after that the rules decide. Every judgement goes into `decisions.yaml` as
  `auto` (recorded), `notify` (run goes on, user told) or `ask` (that dataset pauses). After every `bioflow run`,
  relay each "[needs your choice]" item with its options and the recommended one; record the answer with
  `decide <project> --resolve KEY OPTION`. Detail: `skills/workflow.md`.
- **Done has one meaning: `review` has no block.** A step is finished when `python -m bioflow review <project>
  --step <step>` exits 0; before you tell the user you are done, run `review <project> --claims answer.md` (every
  section: gate, result quality, conclusion cards, figure checks, report, citations, paper, pending decisions, and
  your answer reconciled with the record). Fix every block or tell the user why not. The other checks are sections
  of `review`, not separate steps. The Antigravity plugin runs it after every answer.
- When a run fails or `review` suggests a fix (a plan alternative, a parameter), you decide: switch with
  `plan method`, say so, run again. Every run of a comparison is recorded and disclosed in the report from the
  third one; never rerun to chase significance.

## Memory (where things are remembered)

Files in this repository and in the project folders are the only memory every agent shares: `LESSONS.md`,
`decisions.yaml`, `progress.md`, `todo.md`, the run records and `learn/`. Search them with your own tools; there
is no index to rebuild. Your own private memory (Claude Code auto memory, claude.ai project memory, Antigravity
knowledge) keeps only how to work with the user (language, tone, Colab habits). Anything that can change a result
(thresholds, method choices, data quirks, pitfalls) goes into the repository through `learn/inbox/`
(`learn propose-lesson … --source <run id|file:line|DOI>`; `--supersedes "<the LESSONS.md line>"` when it replaces
one). A replaced or pruned lesson moves to `learn/retired_lessons.md`, never deleted. Weekly, with the literature
watch, Antigravity reviews recent runs, decisions and lessons as `skills/learn.md` describes and proposes changes
through the same inbox; the user accepts them in the notebook.

## Code lives in git

The single copy of BioFlow is the private GitHub repo `foldenpaper/bioflow` (branch `main`).
Every agent and machine works in its own clone; nobody passes zips or replaces folders.

- Start of every session: `git pull --rebase`. End of every change: small commit with a clear
  message, `git pull --rebase`, run the tests (`pytest -q`), `git push`.
- Larger or risky changes go on a branch (`mac/<topic>`, `cloud/<topic>`) and merge by pull request.
- Bump `version` in `pyproject.toml` and `bioflow/__init__.py` when behaviour changes, and tag
  releases (`git tag v0.5.1`).
- Never commit data, results, projects, notebooks with outputs, tokens or `.env` files.
- On the Mac the clone is `~/code/bioflow`, outside Google Drive (Drive sync corrupts `.git`).
  Colab gets the committed HEAD as an archive (see `skills/colab.md`), so no token goes to the VM.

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
- Never hard-code colors or fonts; everything visual comes from `style.json`. Never modify `style.json`, `styles/`, or figure palettes/colormaps/typography without user review and approval first.
- Record versions and seed: `bioflow run` does it (`bioflow.provenance`); scripts call `provenance.start_run(project, seed=…)`.
- Projects live outside this repository (`$BIOFLOW_PROJECTS`, `MyDrive/bioflow_projects`
  on Colab or Google Drive for Desktop on Mac/Windows, else `~/bioflow_projects`). Raw data and results never go into git.
- A project is known by its ID (`id` in project.json, else its folder name), never by a path. Its folder may sit
  in group folders (`bioflow_projects/CRLM/<folder>`) and be moved or renamed: get it with
  `bioflow.project.resolve_topic(base, id)` / `bioflow.locate.locate()`, never `base / id`. Colab and SSH keep the
  flat `<base>/<id>`; the transfer code maps it. Two folders with one ID stop reads and writes
  (`python -m bioflow dev locate --check`). Top-level Drive data folders: `bioflow.datalinks.data_path("MyDrive/NAME/…")`,
  `dev datalink check|find|relink`. Grouping, tags, star and archive in the notebook's 项目管理 page change display only.
- Colors for a category (cell type, condition, cluster) come from the project's
  `palette_lock.json`, so the same cell type has the same color in every figure.
- A card calls its official package the official way: declare the calls, allowed in-house numerics and usage
  checks in `methods/<id>/verify.yaml`, never hand-roll a statistic the package provides (BH, p values, model
  fits). After changing a card's code run `python -m bioflow verify-official <card>` (static + paradigm; CI runs
  it, and `--gate reference` against the package vignette on pull requests). A failing case is a finding.
- A `contract` card that you run successfully on real data is not `verified`: only a
  toy-data test in `tests/` with known answers promotes a card.
- Every `verified` card declares a `benchmark` in card.yaml (toy data with planted truth, and trap data it
  must refuse, flag or stay calibrated on; cases in `bioflow/bench_cases.py`). A failing case is a finding:
  report it, never loosen a pass rule or tune a case to make a card pass.
- Ask the user only at: plan approval, `ask` decisions, adding a method card, modifying figure styles or palettes (`style.json`, `styles/`), confirming lessons
  (for literature proposals the notebook review is that question; do not ask again in chat),
  and pushing to a shared remote. Do not ask during routine coding or plotting.
- On the Mac, resolve a spoken project title, abbreviation or accession with `run ssh --find "keywords"`.
  Use local project metadata, sub-topics and the verified backup inventory. Refine keywords from the user's
  request. If several plausible topics remain, ask which one. Never infer a cloud path from a guessed slug.
- Use `run ssh` when the user asks to transfer a project to the server or to work there. On `bio-server`
  always use `/zzz/run` and write only under `/zzz`. SSH uses Baidu only, analysis Colab uses Drive only.
  An independent, already named Colab runs `colab sync`. Check pending work before changing environments,
  and follow `skills/cloud.md` for scoped authorization, targeted downloads, preview and conflict handling.
  Keep the migration snapshot read-only. Never relay datasets through the Mac.
- Default compute: light CPU work on existing tables or `plot_data/` (< 2 min, < 6 GB) runs locally. Unless the user selects SSH, heavier work runs
  on Colab through the `colab` CLI (never colab-mcp or a browser tab), `v5e1` TPU first, and ask the user before
  switching to a GPU or CPU. **Never auto-stop or release a named Colab runtime**; never fall back to
  `--transfer upload` through the local machine. Detail: `skills/workflow.md`, `skills/colab.md`.
- Before working on a project run `python -m bioflow status edits <project>` and act on the user's notebook changes; read
  its `todo.md` and `progress.md`; edit notebook files with the `note` commands, never rewrite them wholesale.

## Map

Where each module, folder and file lives: [docs/map.md](docs/map.md). Read it when you need to find something;
keep this file under 24,000 bytes (Antigravity truncates longer rule files).
