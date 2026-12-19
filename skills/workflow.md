---
name: bioflow-workflow
description: The BioFlow workflow in detail — the six steps with their commands, compute routing (local vs Colab), big projects and sub-topics, the project notebook files, provenance and the auto/notify/ask decisions. Read the section you need before running or changing an analysis step; AGENTS.md has only the index and hard rules.
---

# BioFlow workflow (detail for AGENTS.md)

Moved here from AGENTS.md on 2026-12-06 so every conversation loads less; nothing in it was dropped.

## Compute routing & Running on Colab

For explicit server work use the SSH/Baidu route in [cloud.md](cloud.md). For an existing project, resolve
the title and check the cross-cloud queue before changing environments. Reserve the independent sync Colab
for transfers. The two default analysis tiers remain:

- **Tier 1 — Local Python / `.venv` direct run (~1–2 min)**: Pure-CPU lightweight downstream tasks (expected < 2 min, < 6 GB RAM) reusing existing DE tables or `plot_data/`: pre-ranked GSEA/ORA (using offline `_library/_msigdb_cache/`), figure redraws/supplements, and gene-level summaries. Still run under `provenance.start_run()`, `.check.json`, and visual PNG inspection.
- **Tier 2 — Colab `v5e1` TPU / GPU**: Full-cohort PyDESeq2, scRNA-seq QC/integration/annotation/CellTypist/scVI, spatial deconvolution (Cell2location), downloading large GEO/PRIDE/Baidu datasets, any heavy job (> 2 min or > 6 GB RAM), or whenever the user explicitly asks for Colab (or an active named Colab session is already online and convenient).

For Tier 2 / Colab jobs, every agent drives Colab via the `colab` CLI (google-colab-cli), never with
colab-mcp or a browser tab (reuse an active named session via `colab sessions` when available).
Follow `skills/colab.md`: request `--tpu v5e1` first
(`bioflow colab new <s>`; if `v5e1` is unavailable, ask the user before switching to T4/L4 GPU or CPU),
push this repo from the local git clone with `colab upload` (`git archive HEAD`), and run with
`bioflow colab run <s> <script> --project P [--pull data/…]`: with the rclone remote `gdrive` the VM copies
inputs from and results to Drive directly inside Google's network (`bioflow.drive_sync`: copy, never sync;
notebook files only via `note sync`; **never** fall back to `--transfer upload` through the local machine due to a local
proxy error, because `rclone` runs on the VM, not locally).
**Never auto-stop or release a named Colab runtime** (omit `--stop` and do not call `colab stop` automatically
after runs or failures); keep the machine online until the user explicitly decides to delete it.
Exception: `python -m bioflow baidu ls|pull` only moves files, so it starts a CPU runtime
without asking (`skills/baidu.md`).
Mounting Drive on the VM (`colab drivemount`) needs the user's click, so use it only when no
`gdrive` remote exists. Generic CLI help: `colab skill`.

Multi-core: every multi-core step takes its worker count from `bioflow.methods.default_n_cpus()` (explicit
`n_cpus` param, else `BIOFLOW_N_CPUS`, else every available core but one, cgroup quota respected; one core for
tiny inputs). PyDESeq2 uses it directly; R cards get it as `params$n_cpus` and `bioflow_bpparam()` (BiocParallel
MulticoreParam, serial on Windows) in `official.R` (fgsea, GSVA). A parallel card must give the same numbers on
1 and many cores (tests/test_parallel.py).

Big cards and small cards: a slot is a big card (one analysis step); its cards are small cards. A card may list
`parts` (small analyses inside it, each `default`/`required`); switch them per dataset in plan.yaml with
`parts: {id: false}` (or a list of ids) in that step's params. Every part calls an official package. `tunable`
in card.yaml names the key parameters to adjust per project; `bioflow plan cards --tuning <card>` lists the value
each project used, so a lesson can be proposed once a pattern shows across projects.

## Workflow (always in this order)

| Step | Do | Read | Command |
| --- | --- | --- | --- |
| 1 Intake | Literature + public datasets -> `plan.md`; profile datasets; draft `plan.yaml`. **Stop for user approval.** | `skills/intake.md` | `python -m bioflow plan intake`, `plan profile`, `plan <project>`; done: `review --step plan` |
| 2 Methods | `plan` picks one card per step by the rules in `bioflow/rules.py` (replicates, batches, GPU, cell count) and writes card, why and alternatives into `plan.yaml`. Change a step only to an offered alternative (`bioflow plan method`, or the notebook select). Which cards exist for a data type: its omics skill (`skills/omics_*.md`). New cards: `when_to_use` fits, `when_not_to_use` does not, prefer `verified` over `contract`. Each step shows its card's benchmark score (`bioflow.bench`): after changing a card's code or its package versions run `bench <card>`; a default card whose benchmark fails does not pass `methods --check`. New code for a benchmarked card goes through the arena: `learn challenge <card>`, edit the copy in `learn/inbox/`, `bench --arena <card>`; only a `win` (nothing breaks, traps pass, something improves) can be accepted. A flaw found in review becomes a benchmark case: `learn propose-check` (`skills/learn.md`). | `skills/omics_<type>.md`, then `methods/<id>/card.yaml` | `python -m bioflow plan cards --modality <m>`, `plan method <project> <dataset> <step> <card>`; card authors: `dev bench …`, `dev verify-official …` |
| 3 Analysis | Approved `plan.yaml`: `python -m bioflow run <project> --report` runs every dataset through its recipe (cards, figures, report draft). It does not retry by itself: when a dataset fails or `review --step run` lists a result-quality fix (a plan alternative, a parameter), you decide, switch with `plan method` or edit the plan, tell the user, and run again; every run of a comparison is recorded in `results/attempts.jsonl` and the report lists them from the third. Never rerun to chase significance; a contradiction with the hypothesis is an `ask` decision. Outside the recipes, run cards with `bioflow.methods.run(id, adata, project, **params)`; it checks `requires` first. When no card covers a non-DE step (`card: adhoc`), write `<topic>/adhoc/<step>/run.py` via `bioflow run adhoc init`, smoke-test on toy data, run under `provenance`/`gate` (tagged `notify` + unverified), and promote passing benchmarked scripts via `bioflow run adhoc promote` into `learn/inbox/` (`status: draft`). Compute writes `results/tables/` and the exact figure data to `results/figures/plot_data/`. | `methods/<id>/run.py`, the omics skill | `python -m bioflow run <project> --report` · `run adhoc init|test|promote`; done: `review --step run` |
| 4 Figures | Result checks run first (`bioflow.gate`: replicates, batch vs condition, multiple-testing correction, pseudoreplication); a block pauses the dataset as an `ask` decision, a warning goes into the caption and report. Then plan the story, draw only from plot_data (`bioflow.plots`), compose with `layout()`, fix every issue in `<fig>.check.json`, then look at the PNG. User visual box annotations and versioned redraws use `bioflow report fig comments|save`. | `skills/figures.md`, `style.json` | `python -m bioflow report fig list|comments|save|redraw <project>`; done: `review --step figures` |
| 5 Report | Write each key finding as a conclusion card in `<topic>/conclusions.yaml` (claim, genes, up/down); `report conclude` scores it against every DE table (strong, moderate, weak, mixed, contradicted, untested). `report draft` fills data, methods, results, captions and the findings table from the run; you finish every `<!-- AGENT -->` item; numbers, up/down directions and statistical units must all pass. Never report a contradicted card; weak ones only as trends. | `skills/report.md` | `python -m bioflow report draft <project>`, `report conclude`, `report export --to docx`; done: `review --step report` |
| 5b Paper | After the report, `paper draft` builds v001 of a manuscript in `<topic>/paper/`; you fill its AGENT items. The user comments in the notebook (selected text or a paragraph) and asks for a revision; any agent then revises: read `paper comments`, save a new version that closes and answers each comment. Versions are never overwritten. | `skills/paper.md` | `python -m bioflow report paper draft`, `comments`, `save`, `export`; done: `review --step paper` |
| 5c Citations | Every citation is a `[@key]` from the big project's `literature/library.json`, added only by a PMID/DOI that PubMed or Crossref resolves; `refs check` must be clean and each citing sentence judged against the abstract (`refs support`, `refs judge`). BibTeX/RIS export, optional Zotero sync. | `skills/paper.md` (Citations) | `python -m bioflow report refs add`, `support`, `judge`, `export`; `report paper cite`; checked in `review` (citations) |
| 6 Learn | Weekly literature watch and memory review (Antigravity searches and reads recent runs, decisions and lessons; `learn ingest` drops repeats and cross-checks for misses), write proposals to `learn/inbox/` (draft cards, lessons); the user accepts or rejects them in the notebook. Never edit `methods/`, `LESSONS.md` or `rules.py` from a watch. After a project, propose lessons; append only those the user confirms. | `skills/learn.md` | `python -m bioflow learn window`, `learn seen`, `learn ingest`, `learn propose-lesson`, `learn check` |

## Big projects and sub-topics

A project can hold many sub-topics. The project folder ("big project") keeps what they share:
the research question, `datasets.yaml`, `data/processed/` (processed objects) and the data
decisions (sample, QC, design). Each sub-topic lives in `<project>/topics/<slug>/` with its own
question, `plan.yaml`, `progress.md`, `todo.md`, `decisions.yaml`, `results/` and `report/`.
Every older project is a big project whose own plan is its main topic; nothing is migrated.

- New sub-topic: `python -m bioflow plan topic new <project> "<question>" [--datasets ID …]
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
  `python -m bioflow status note step <project> <dataset> <NN> <done|running|failed|skip> --method … --note …`.
- `todo.md`: `- [ ] text  @YYYY-MM-DD  !`. Add follow-ups you leave for the user with `note todo`.

Before working on a project, run `python -m bioflow status edits <project>`: it prints what the user changed
in the notebook page since an agent last read it (time, topic, item, before and after) and marks it read
(`--peek` leaves it unread, `--all` shows the whole log, `--agent <name>` keeps a separate marker). Act on
those changes; they are the user's newest instructions. The log is `<big project>/edits.jsonl`; only saves
made in the page are logged, so a file the user changed by hand shows only as its new content.
Then read its `todo.md` (the user's open items, important `!` first) and `progress.md`,
and tick a todo (`- [x]`) when you finish it. Edit these files with the `note` commands or by hand; never rewrite them wholesale. After a Colab
run, bring results back with `python -m bioflow status note sync <unpacked> <projects>` (see `skills/colab.md`),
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

Before starting compute, use `python -m bioflow run <project> --dry-run` to inspect the selected
datasets, dependencies, default cards and decisions. Add `--json` for card versions, declared defaults
and plan parameters. A draft still shows the preview but exits nonzero. With `--only`, a parent ID
selects all its named contrasts, a contrast ID selects just that block, and joint analysis is omitted.
An unknown ID stops the entire request before the notebook or run directory is created.

For plan runs, `run.json` stores the requested steps in `execution` and links them to actual call IDs
in `execution_audit`. Read `steps.jsonl` for effective parameters. A reused prefix points to the calls
that produced it. A deliberate skip includes its reason. Run `review <project> --step run` to check
for missing, extra, failed or changed calls. A partial rerun replaces only the selected blocks in
  the review of the same plan snapshot. New audits record the SHA-256 of the exact step log.
  A missing or changed log blocks review. Restore the original file from that run or rerun the
  affected datasets. Older runs without an execution manifest keep the existing checks.

- `python -m bioflow origin runs|show|env|compare|rerun <project> …`: list runs, compare the environment
  now with a run's, check that two runs gave the same results (checksums, then numbers; figures by their
  plot data), or rerun a recorded plan with its seed and settings and compare.
- `python -m bioflow origin <project> <file>`: the 出处 of one output in one view (run, the script as it ran,
  steps, inputs, environment, review); the Antigravity file viewer shows it as tabs with the agent conversation.
  `--chain` prints only the derivation chain (figure → plot data → step, card version, changed parameters →
  earlier steps → raw inputs → run environment; a file edited after its run is flagged). `origin trace` = `origin --chain`.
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
`python -m bioflow decide <project>` and relay each "[needs your choice]" item to the user
with its options and the recommended one, and the "[done, you can change it]" items in one line.
Record a relayed answer with `python -m bioflow decide <project> --resolve KEY OPTION`, then
run again: answered decisions are not asked twice. The report appends the decision log by itself.
