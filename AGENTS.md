# BioFlow agent rules (shared by Claude, Codex, Antigravity/Gemini)

The single source of truth for every agent. `CLAUDE.md` and `GEMINI.md` only point here.

## What this is

A topic-driven bioinformatics workbench on **Google Colab**. The user gives a research
topic; the agent returns a standardized analysis: background, data, methods, results
with figures, key findings, candidate targets, next experiments and references.

## Before anything

Read `LESSONS.md`. Lessons there override defaults in method cards. Run `python -m bioflow status [project]` for a fast 1-second read-only snapshot of projects, unread edits, open todos, existing DE tables, figures, scripts, `_library` and `rclone` status before exploring files manually.

- **Incremental analysis fast-track**: When a project already has `results/tables/` or `data/processed/` and the request only runs downstream GSEA/ORA, adds/redraws figures from existing tables or `plot_data/`, or inspects specific genes (without editing method cards or `style.json`), startup is just 2 calls: read `LESSONS.md` + run `python -m bioflow status <project>` (if `status` reports `unread_edits`, open `!` todos, or pending `ask` decisions, read/handle them before running). Query gene sets offline via `bioflow.enrich.search_msigdb()` / `load_msigdb()` (`_library/_msigdb_cache/`) and follow the newest script in `scripts/` instead of re-reading BioFlow source internals or full clinical tables.
- **Full workflow** (new topics, `plan.yaml` changes, method-card edits, or cross-project reviews): also run `python -m bioflow memory brief "<topic, step or card>"` (use `--project <name>` to scope to one project + repo rules, or `--repo-only` when no Drive scan is needed) and follow the corresponding `skills/*.md` procedure. A lesson you relied on that the search did not return: `memory cite-lesson <id>`.

## Memory (where things are remembered)

Files in this repository and in the project folders are the only memory every agent shares; the SQLite
index (`bioflow memory`) is a rebuildable cache. Your own private memory (Claude Code auto memory,
claude.ai project memory, Antigravity knowledge) keeps only how to work with the user (language, tone,
Colab habits). Anything that can change a result (thresholds, method choices, data quirks, pitfalls)
goes into the repository through `learn/inbox/` (`learn propose-lesson … --source <run id|file:line|DOI>`;
`--supersedes <lesson id>` when it replaces one). A replaced or pruned lesson moves to
`learn/retired_lessons.md`, never deleted. Weekly, with the literature watch, Antigravity runs the memory
review `python -m bioflow memory dream` (`skills/learn.md`): it queues proposals and writes
`learn/dreams/<date>.md`; the user accepts them in the notebook.

## Compute routing & Running on Colab

Route BioFlow execution in two tiers (user rule, 2026-12-03):

- **Tier 1 — Local Python / `.venv` direct run (~1–2 min)**: Pure-CPU lightweight downstream tasks (expected < 2 min, < 6 GB RAM) reusing existing DE tables or `plot_data/`: pre-ranked GSEA/ORA (using offline `_library/_msigdb_cache/`), figure redraws/supplements, and gene-level summaries. Still run under `provenance.start_run()`, `.check.json`, and visual PNG inspection.
- **Tier 2 — Colab `v5e1` TPU / GPU**: Full-cohort PyDESeq2, scRNA-seq QC/integration/annotation/CellTypist/scVI, spatial deconvolution (Cell2location), downloading large GEO/PRIDE/Baidu datasets, any heavy job (> 2 min or > 6 GB RAM), or whenever the user explicitly asks for Colab (or an active named Colab session is already online and convenient).

For Tier 2 / Colab jobs, every agent drives Colab via the `colab` CLI (google-colab-cli), never with
colab-mcp or a browser tab (reuse an active named session via `colab sessions` when available).
Follow `skills/colab.md`: request `--tpu v5e1` first
(`colab_monitor new <s>`; if `v5e1` is unavailable, ask the user before switching to T4/L4 GPU or CPU),
push this repo from the local git clone with `colab upload` (`git archive HEAD`), and run with
`colab_monitor run <s> <script> --project P [--pull data/…]`: with the rclone remote `gdrive` the VM copies
inputs from and results to Drive directly inside Google's network (`bioflow.drive_sync`: copy, never sync;
notebook files only via `note sync`; **never** fall back to `--transfer upload` through the local machine due to a local
proxy error, because `rclone` runs on the VM, not locally).
**Never auto-stop or release a named Colab runtime** (omit `--stop` and do not call `colab stop` automatically
after runs or failures); keep the machine online until the user explicitly decides to delete it.
Exception: `python -m bioflow baidu ls|pull` only moves files, so it starts a CPU runtime
without asking (`skills/baidu.md`).
Mounting Drive on the VM (`colab drivemount`) needs the user's click, so use it only when no
`gdrive` remote exists. Generic CLI help: `colab skill`.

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

## Workflow (always in this order)

| Step | Do | Read | Command |
| --- | --- | --- | --- |
| 1 Intake | Literature + public datasets -> `plan.md`; profile datasets; draft `plan.yaml`. **Stop for user approval.** | `skills/intake.md` | `python -m bioflow intake`, `profile`, `plan` |
| 2 Methods | `plan` picks one card per step by the rules in `bioflow/rules.py` (replicates, batches, GPU, cell count) and writes card, why and alternatives into `plan.yaml`. Change a step only to an offered alternative (`bioflow method`, or the notebook select). New cards: `when_to_use` fits, `when_not_to_use` does not, prefer `verified` over `contract`. Each step shows its card's benchmark score (`bioflow.bench`): after changing a card's code or its package versions run `bench <card>`; a default card whose benchmark fails does not pass `methods --check`. | `methods/<id>/card.yaml`, `methods/<id>/scores.json` | `python -m bioflow methods --modality <m>`, `method <project> <dataset> <step> <card>`, `bench [card …] [--tier toy,trap,public]`, `bench --list` |
| 3 Analysis | Approved `plan.yaml`: `python -m bioflow run <project> --report` runs every dataset through its recipe (cards, figures, report draft) plus bounded reflection/retry (`bioflow.reflect`: <= 2 error retries from plan alternatives, <= 1 legal quality retry, 0 retries for scientific contradictions; `results/runs/<id>/reflection.json`). Outside the recipes, run cards with `bioflow.methods.run(id, adata, project, **params)`; it checks `requires` first. When no card covers a non-DE step (`card: adhoc`), write `<topic>/adhoc/<step>/run.py` via `bioflow adhoc init`, smoke-test on toy data, run under `provenance`/`gate` (tagged `notify` + unverified), and promote passing benchmarked scripts via `bioflow adhoc promote` into `learn/inbox/` (`status: draft`). Compute writes `results/tables/` and the exact figure data to `results/figures/plot_data/`. | `methods/<id>/run.py` | `python -m bioflow reflect <project> [--propose]` · `python -m bioflow adhoc init|test|promote` |
| 4 Figures | Result checks run first (`bioflow.gate`: replicates, batch vs condition, multiple-testing correction, pseudoreplication); a block pauses the dataset as an `ask` decision, a warning goes into the caption and report. Then plan the story, draw only from plot_data (`bioflow.plots`), compose with `layout()`, fix every issue in `<fig>.check.json`, then look at the PNG. User visual box annotations and versioned redraws use `bioflow fig comments|save`. | `skills/figures.md`, `style.json` | `python -m bioflow gate <project>` · `python -m bioflow fig list|comments|save|redraw <project>` |
| 5 Report | `draft` fills data, methods, results and captions from the run; you finish every `<!-- AGENT -->` item; numbers, up/down directions and statistical units must all pass. | `skills/report.md` | `python -m bioflow draft`, `report <project> --check`, `export --to docx` |
| 5b Paper | After the report, `paper draft` builds v001 of a manuscript in `<topic>/paper/`; you fill its AGENT items. The user comments in the notebook (selected text or a paragraph) and asks for a revision; any agent then revises: read `paper comments`, save a new version that closes and answers each comment. Versions are never overwritten. | `skills/paper.md` | `python -m bioflow paper draft`, `comments`, `save`, `check`, `export` |
| 5c Citations | Every citation is a `[@key]` from the big project's `literature/library.json`, added only by a PMID/DOI that PubMed or Crossref resolves; `refs check` must be clean and each citing sentence judged against the abstract (`refs support`, `refs judge`). BibTeX/RIS export, optional Zotero sync. | `skills/paper.md` (Citations) | `python -m bioflow refs add`, `check`, `support`, `judge`, `export`; `paper cite` |
| 6 Learn | Weekly literature watch and memory review `memory dream` (Antigravity searches; `learn ingest` drops repeats and cross-checks for misses), write proposals to `learn/inbox/` (draft cards, lessons); the user accepts or rejects them in the notebook. Never edit `methods/`, `LESSONS.md` or `rules.py` from a watch. After a project, propose lessons; append only those the user confirms. | `skills/learn.md` | `python -m bioflow learn window`, `learn seen`, `learn ingest`, `learn check`, `methods --check` |

## Big projects and sub-topics

A project can hold many sub-topics. The project folder ("big project") keeps what they share:
the research question, `datasets.yaml`, `data/processed/` (processed objects) and the data
decisions (sample, QC, design). Each sub-topic lives in `<project>/topics/<slug>/` with its own
question, `plan.yaml`, `progress.md`, `todo.md`, `decisions.yaml`, `results/` and `report/`.
Every older project is a big project whose own plan is its main topic; nothing is migrated.

- New sub-topic: `python -m bioflow topic new <project> "<question>" [--datasets ID …]
  [--from <topic> --result results/tables/… --note …]`. Its plan starts as a draft copy of the
  source plan; write its own `hypothesis` and get it approved like any plan. `topic list <project>`
  shows topics, where each came from, and the shared processed objects.
- Run a sub-topic like any project: `bioflow run <project>/topics/<slug>` (on Colab
  `BIOFLOW_PROJECT=<project>/<slug>`). Download → annotation are stored once per settings in
  `<project>/data/processed/` (`bioflow.shared`); a topic with the same samples, cards and
  parameters reuses them (its progress notes say "复用共用数据"), a topic that changes one of
  them computes its own version and affects no other topic.
- Sample, QC and design decisions are answered once for the big project; method and hypothesis
  decisions stay in the topic.

## Project notebook (keep it current)

Every project folder holds three plain-text files that the user reads in a local web view
(`python -m bioflow notebook`, http://127.0.0.1:8765; or `--tailscale [--token] [--readonly]` for mobile access over Tailscale). They are the shared record across agents:

- `datasets.yaml`: dataset ledger (id, title, modality, organism, samples, design, source, url,
  role, status = candidate/downloaded/analyzing/done/excluded, notes). `intake` fills candidates.
- `progress.md`: one table per dataset, one row per step (00 data … 10 report), plus a log.
  `methods.run(..., dataset="GSE…")` marks its step done or failed by itself and writes that
  dataset's tables and plot data into `results/tables/<dataset>/` and
  `results/figures/plot_data/<dataset>/`, so several datasets share one project safely. Steps that are not
  method cards (download, figures, report, R scripts) are marked with
  `python -m bioflow note step <project> <dataset> <NN> <done|running|failed|skip> --method … --note …`.
- `todo.md`: `- [ ] text  @YYYY-MM-DD  !`. Add follow-ups you leave for the user with `note todo`.

Before working on a project, run `python -m bioflow edits <project>`: it prints what the user changed
in the notebook page since an agent last read it (time, topic, item, before and after) and marks it read
(`--peek` leaves it unread, `--all` shows the whole log, `--agent <name>` keeps a separate marker). Act on
those changes; they are the user's newest instructions. The log is `<big project>/edits.jsonl`; only saves
made in the page are logged, so a file the user changed by hand shows only as its new content.
Then read its `todo.md` (the user's open items, important `!` first) and `progress.md`,
and tick a todo (`- [x]`) when you finish it. Edit these files with the `note` commands or by hand; never rewrite them wholesale. After a Colab
run, bring results back with `python -m bioflow note sync <unpacked> <projects>` (see `skills/colab.md`),
which merges progress instead of overwriting it.

## Reproducibility and provenance (automatic)

Every run is recorded in `<topic>/results/runs/<run_id>/` (`bioflow.provenance`): seed, code version
(bioflow + git commit; on Colab the commit `git archive` writes into `bioflow/_commit.txt`), Python, OS,
GPU/TPU, pinned packages (`requirements.txt`, full `freeze.txt`), the plan as it ran, every input file
with its sha256, every method-card step (card checksum and parameters) and every table, plot-data file
and figure (checksum, the step that wrote it, the plot data a figure read). `bioflow run`, `methods.run`,
`io.download`, `save_plot_data`, `load_plot_data` and `save_figure` record by themselves; a hand-written
script calls `provenance.start_run(project, seed=…)` first so its run has a seed. One folder per run, so
Colab and local runs never overwrite each other on `note sync`.

- `python -m bioflow trace <project> <file>`: figure → plot data → step, card version, changed parameters
  → earlier steps → raw inputs → run environment. A file edited after its run is flagged.
- `python -m bioflow repro runs|show|env|compare|rerun <project> …`: list runs, compare the environment
  now with a run's, check that two runs gave the same results (checksums, then numbers; figures by their
  plot data), or rerun a recorded plan with its seed and settings and compare.
- The notebook shows the runs on each topic page, a run page (environment, comparison with the previous
  run, inputs, steps, outputs) and a 溯源 link on every figure and on each step's outputs.

## Decisions: automatic by default, ask only for exceptions

Every judgement the pipeline makes goes into the project's `decisions.yaml` (`bioflow.decisions`):

- `auto`: routine and computed from the data (mt cap, method picked by a rule). Recorded only.
- `notify`: the run goes on with the recommended option and the user is told; they can change it
  later (mt cap at its ceiling, a sample loses > 30 % of its cells or has high mt).
- `ask`: that dataset pauses until the user chooses (batch fully confounded with condition,
  a sample does not match its files, a result contradicts `plan.yaml` `hypothesis`).

The user confirms the plan once (notebook "确认方案" or status `approved`); after that do not ask
about anything the rules decide. After every `bioflow run`, read
`python -m bioflow decisions <project>` and relay each "[needs your choice]" item to the user
with its options and the recommended one, and the "[done, you can change it]" items in one line.
Record a relayed answer with `python -m bioflow decisions <project> --resolve KEY OPTION`, then
run again: answered decisions are not asked twice. The report appends the decision log by itself.

## One review (审稿) before you say you are done

`python -m bioflow review <project> [--claims answer.md] [--since T] [--commands cmds.txt]` reads every
check in one place and prints one list (block / warn / note): result gate, figure checks, report checks,
citations, the paper draft, the latest run reflection and decisions waiting for the user. With `--claims`
it also reconciles your answer with the record (对账): numbers, up/down directions and statistical units
against `results/tables/`, "I ran it" against run records and the commands run, file names against the
project, citations against `literature/library.json`, "all done" against `progress.md`, and "checks pass"
against the other checks. It writes `results/review/latest.json` (shown in the notebook, the cockpit and
`status`). Run it before you report results; fix every block or tell the user plainly why you cannot.
The Antigravity plugin runs it by itself when an answer ends. `gate`, `report --check`, `refs check` and
`paper check` still work alone; `review` does not replace them, it reads them.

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
- Colors for a category (cell type, condition, cluster) come from the project's
  `palette_lock.json`, so the same cell type has the same color in every figure.
- A `contract` card that you run successfully on real data is not `verified`: only a
  toy-data test in `tests/` with known answers promotes a card.
- Every `verified` card declares a `benchmark` in card.yaml (toy data with planted truth, and trap data it
  must refuse, flag or stay calibrated on; cases in `bioflow/bench_cases.py`). A failing case is a finding:
  report it, never loosen a pass rule or tune a case to make a card pass.
- Ask the user only at: plan approval, `ask` decisions, adding a method card, modifying figure styles or palettes (`style.json`, `styles/`), confirming lessons
  (for literature proposals the notebook review is that question; do not ask again in chat),
  and pushing to a shared remote. Do not ask during routine coding or plotting.

## Map

| Path | Purpose |
| --- | --- |
| `LESSONS.md` | User-confirmed lessons, read first |
| `skills/` | Step procedures: `intake.md`, `figures.md`, `report.md`, `paper.md`, `learn.md`; `colab.md` for running on Colab via the CLI; `baidu.md` for Baidu Netdisk -> Drive cloud sync; `import.md` for adopting irregular legacy projects |
| `methods/<id>/` | `card.yaml` (metadata, status, requires, benchmark) + `scores.json` (latest benchmark result, `bioflow bench`) + `run.py` (`run(adata, project=None, **params)`); `run.R` reserved for R methods, runner not implemented yet; `_template.yaml` for new cards |
| `learn/` | Literature watch and memory review: `watch.yaml` (topics, priorities, search asks), `seen.json` (every screened paper), `state.json` (last runs), `inbox/` (proposals waiting for review), `digests/`, `dreams/` (weekly memory review reports), `retired_lessons.md` (pruned or replaced lessons, kept for audit), `review_log.jsonl` |
| `style.json` | Fonts, sizes, palettes, export settings |
| `docs/baseline.md` | Which standard workflows (plugin skills, scverse) each step follows, and what BioFlow adds |
| `bioflow/` | `review` (one review over every check + reconciling an agent answer with the record, `results/review/latest.json`) · `bench` + `bench_cases` (method-card benchmarks on toy and trap data, scores per card) · `reflect` (post-run evaluator, bounded error/quality retries, attempt disclosure, recurring lessons) · `adhoc` (temporary `<topic>/adhoc/<step>/run.py` runner, toy smoke test, guardrails, benchmark-gated promotion to `learn/inbox/`) · `memory` (rebuildable SQLite FTS5 index over `.md`/`.yaml`/`.json` files with `source_file:line`, `brief` recall, cross-project card history, stale `LESSONS.md` pruning proposals) · `dream` (weekly memory review: recurring problems, overridden recommendations, stale/unsourced/duplicate lessons, private notes to move into the repo → `learn/inbox/`, `learn/dreams/`) · `gate` (result checks before figures and report: replicates, batch, multiple testing, pseudoreplication; `results/gate/`) · `provenance` (run records, environment lock, lineage, `trace`, `repro`) · `shared` (processed objects reused across sub-topics) · `drive_sync` (rclone VM ↔ Drive data route for `colab_monitor run`) · `envinspect` + `_envprobe` (notebook 环境 pane: a few-KB object inventory of the Colab kernel after each run or on 刷新, each method step's returned AnnData in `steps.jsonl`, linked to its step and Drive archive; `colab_monitor env <s>`) · `decisions` (auto/notify/ask log, `decisions.yaml`) · `learn` (literature watch, proposals, review) · `rules` (method choice per step from data features) · `search` (PubMed, GEO) · `geo` (series profile: design, replicates, formats, score, sample sheet) · `plan` (plan.yaml draft/check) · `recipes` (`sc_condition`, `spatial_condition`, `run_plan`) · `recipes_bulk` (`bulk_condition`) · `recipes_omics` (`omics_condition`: proteomics, metabolomics) · `omics` (sample QC, limma moderated t, DE outputs shared by protein/metabolite layers) · `repos` (PRIDE and Metabolomics Workbench profiles) · `enrich` (gene-set networks, BH) · `draft` (report draft, docx export) · `io` (download, 10x matrix, Visium h5 + spatial, bulk count tables incl. GEO NCBI-generated counts, MaxQuant/DIA-NN protein tables, MWB matrices → AnnData) · `project` (intake, layout, manifest, `output_group`) · `methods` (cards, requires, runner) · `figures` (style, layout, check, plot_data, palette lock) · `plots` (UMAP, dotplot, composition, volcano, per-sample box, spatial, heatmap, PCA, enrichment bars) · `report` (template, number/direction/unit checks) · `toydata` (synthetic data with known answers) · `cli` |
| `notebooks/` | Colab entry notebooks; `run_plan.py` runs any approved plan (Colab one-command entry); `02_ir_liver_gse315482.py` is the hand-written example the recipes were generalized from |
| `bioflow/notebook.py`, `notebook_server.py`, `notebook_studio.py`, `templates/` | Project notebook files, local web view, and Studio views (`templates/assets/`) |
| `bioflow/library.py` | `_library/` user resource library for curated gene sets, reference papers, GMT/XLSX/ZIP import, `library:<id>` in enrichment, CLI `python -m bioflow library`, notebook `资料库` tab |
| `bioflow/refs.py` | Reference library (`literature/library.json`, `support.json`), PubMed/Crossref verification, `[@key]` citations, numbering, BibTeX/RIS, Zotero (`python -m bioflow refs`) |
| `bioflow/paper.py`, `bundle.py` | Manuscript versions, user comments, revisions (`<topic>/paper/`, `python -m bioflow paper`), and journal submission bundles (`paper bundle`) |
| `bioflow/figure_review.py` | Figure visual box annotations, immutable version snapshots, and Figure Studio bundles (`results/figures/review/`, `python -m bioflow fig`) |
| `bioflow/archive.py` | Reversible archiving of superseded figures, tables, and plot_data into `results/_archive/<bundle>/` out of main view (`python -m bioflow archive list\|put\|restore`, Notebook archive drawer) |
| `bioflow/edits.py` | Edit log of the user's saves in the page (`edits.jsonl`, `python -m bioflow edits`) |
| `bioflow/baidu_sync.py` | Zero-local-traffic Baidu Netdisk -> Google Drive cloud pull via Colab CPU (`python -m bioflow baidu`) |
| `bioflow/doctor.py` | Read-only environment, method-card, benchmark, and project/sub-topic health diagnostics (`python -m bioflow doctor`) |
| `bioflow/status.py` | Fast 1-second read-only workspace and project overview (`python -m bioflow status [project]`) |
| `bioflow/synthesis.py` | Cross-cohort DerSimonian-Laird and sample-size-weighted signed Stouffer meta-analysis (`python -m bioflow synthesize`) |
