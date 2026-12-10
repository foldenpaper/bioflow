---
name: method-card-ingest
description: Literature watch (PubMed + bioRxiv -> proposals waiting for review) and turning a paper, repo or method into a validated method card. Use for the periodic watch, or when the user shares a new method.
---

# Method card ingest (how the workbench learns)

## Literature watch (weekly, run by Antigravity)
The user chose (2026-11-29): **once a week, Antigravity searches with its own Google model**; no
scheduled job on the Mac and no Claude quota. BioFlow's part is to stop repeats and catch misses.
New methods arrive as **proposals that wait for the user**; nothing found here changes `methods/`,
`LESSONS.md` or `bioflow/rules.py` by itself.

The user starts it with: **“按 skills/learn.md 做本周文献追踪”**. Then:

1. `git pull --rebase`; `python -m bioflow learn window` prints the dates to cover (from the last
   run minus 3 days of overlap, so a skipped week leaves no gap).
2. **Search every topic in `learn/watch.yaml`** with your own web search, using its `ask` text and
   the window: PubMed, bioRxiv/medRxiv, journal sites (Nature Methods, Nature Biotechnology,
   Genome Biology, Bioinformatics, NAR, Cell Systems) and GitHub releases of tools already in
   `methods/`. Priority 1 topics (single cell, spatial) get the most effort. Before reading a
   paper closely, `python -m bioflow learn seen <doi|pmid|title> ...` tells you whether it was
   already screened.
3. Write every relevant paper you found (also ones you will not propose) to a JSON list, e.g.
   `/tmp/found.json`: `[{"title", "doi" or "pmid", "journal", "date", "url", "topic": <watch.yaml id>}]`.
   Only real identifiers you opened; never guess a DOI.
4. `python -m bioflow learn ingest /tmp/found.json --found-by "Antigravity (Gemini + Google Search)"`.
   It drops papers already screened (by DOI, PMID or title, so a preprint and its journal version
   count once), records the new ones in `learn/seen.json`, runs a PubMed + bioRxiv cross-check over
   the same window and lists what **you missed**, and names topics you returned nothing for.
   Review the missed list and the empty topics too (search those topics again).
5. Keep only methods that solve something no card does, benchmarks that change which card is
   right, or pitfalls reviewers will raise. Usually 0 to 5 per week; skip applied studies that
   merely use a tool. Write each with `bioflow.learn.propose_card(card, found_by, evidence, why)`
   (`updates="<id>"` to revise an existing card) or `propose_lesson(...)`. Status `draft` unless
   you wrote `run.py` against the real, checked API (`contract`); never `verified`, never
   `default`; preprints say so in `pitfalls`; anything unverified (package, API, repo) is `UNVERIFIED`.
6. `python -m bioflow learn check` must pass. Commit `learn/` on branch `mac/learn-<date>` and open
   a pull request `learn: <date> literature watch` that lists the proposals.
7. The user reviews in the notebook (知识库 → 待审核) or with `python -m bioflow learn
   accept|reject card|lesson|check <id>`. Accepting moves the card into `methods/<id>/` (status kept,
   `default: false`) or prepends the lesson to `LESSONS.md`; rejecting deletes the proposal and the
   paper is not proposed again. These edits sit uncommitted in the user's clone; the next agent
   session commits them.
8. A reviewed card becomes a default or an offered alternative only when someone edits
   `bioflow/rules.py` in a pull request, ideally after a toy-data test promotes it to `verified`.

Without a web-search agent, `python -m bioflow learn watch` runs the script search alone.

## Memory review (weekly, same session as the literature watch)
Look back over the week's work and turn what repeats into lessons the user reviews. No Claude quota;
Antigravity does it right after the watch, before the pull request, with its own file tools (there is no
index or review command: the records are plain files).

1. Read, for the last 7 days, in each project under `$BIOFLOW_PROJECTS`: `results/runs/*/run.json` (failed
   runs), `results/attempts.jsonl` (comparisons run again and again), `results/review/history.jsonl` and
   `latest.json` (blocks that come back), `decisions.yaml` (recommendations the user overrode, and how) and
   `edits.jsonl` (what the user corrected by hand). Then read `LESSONS.md` and `learn/retired_lessons.md`.
2. A problem or a user correction that repeats in two or more topics becomes a lesson proposal:
   `python -m bioflow learn propose-lesson "<lesson>" --why "<evidence>" --applies-to "<card or step>"
   --source "<run id | file:line | DOI>" --found-by "Antigravity memory review"`. When new evidence contradicts
   a lesson, add `--supersedes "<the exact LESSONS.md line>"`. A lesson without a source or verified date,
   two lessons that say the same thing, or one nothing has touched in 90 days: propose a merged or replacing
   lesson (`--supersedes`) so the user decides; never delete one.
3. A mistake a card could make again becomes a new benchmark case (`learn propose-check`, below).
4. Never edit `LESSONS.md`, `methods/` or `rules.py` here. A lesson the user keeps overriding in
   `rules.py` becomes a pull request to change the default only after the user accepts the lesson.
5. Write what you found to `learn/dreams/<date>.md` (the week's activity, what you proposed and why) and commit
   `learn/` in the same `learn: <date>` pull request; list the new proposals in its description.

## Improving tools: the arena and new checks
Borrowed from Tencent's Hyra 2.0 (2026): a tool gets better only when the evidence says so, and every
flaw found once becomes an automatic check. Both arrive as proposals the user accepts in the notebook.

**Arena (an improved card must beat the current one).** When a card fails a benchmark case, a review or
a run or `review` shows it misbehaves, or a paper gives a better way to do the same step:
1. `python -m bioflow learn challenge <card> --why "<failing case or finding>"` copies the card to
   `learn/inbox/<card>/` as version + 1.
2. Edit that copy's `run.py` (and `pitfalls`). Change the method for a reason that holds beyond the
   toy data; never fit it to one case. You may add benchmark cases; never drop or loosen one.
3. `python -m bioflow bench --arena <card>` (add `--tier toy,trap,public` where data can be fetched)
   runs both versions on every case and writes `arena.json`. Only `win` can be accepted: no case goes
   from pass to fail, every trap passes, at least one case gets better. Report `lose`, `no_gain` or
   `invalid` plainly; a failed attempt is a finding, not something to hide.
4. The user accepts it in 知识库 → 待审核. The old version moves to `methods/<card>/history/v<N>/`,
   the card gets `version` + 1 and a `changelog` entry. Editing the copy after the arena means running
   the arena again.

**New checks (a flaw becomes a benchmark case).** When `review`, a user note or the weekly
memory review shows a mistake a card could make again:
1. Write `case.py`: one `@case("<name>")` function in the style of `bioflow/bench_cases.py` that builds
   data where the mistake shows and returns metrics. Write `check.yaml`: `case`, `tier` (usually
   `trap`), `why`, `origin` (review | reflection | user | bench | literature | dream), `source` (run id,
   file:line, review file) and `applies_to: {<card>: {pass: {metric: "<= x"}}}`. Set the pass rules
   from the card's existing standard or the science before you run it, not from the result.
2. `python -m bioflow learn propose-check check.yaml case.py` runs it on each target card and queues
   it in `learn/inbox/checks/<name>/` with a preview of which cards it catches.
3. Accepting it (notebook or `learn accept check <name>`) installs `bioflow/bench_extra/<name>.py` and
   appends the case to each target card (and to a pending challenger of that card). Cards it catches
   now show a failed benchmark; fix them through the arena.

## Filter first
Only methods that solve something the existing cards cannot become new cards.
Routine steps (basic QC, PCA/UMAP, GO enrichment) are covered by existing cards;
update those cards instead of adding duplicates.

## Steps
1. **Verify the source.** Real title, journal, year, DOI or PMID, and the official
   repository. Check the package's current docs for the real function names.
   Never guess an API from a screenshot or a social media post.
2. **Ask the user once:** add to the shared catalog, or keep as a personal draft
   (file name starting with `_draft_`, ignored by the index).
3. **Choose a slot** from `bioflow/methods.py` SLOTS. Communication (05) and
   spatial domain (06) stay separate.
4. **Write the card**: copy `methods/_template.yaml` to `methods/<id>/card.yaml` and fill
   `when_to_use`, `when_not_to_use`, structured `requires` and `pitfalls` (what reviewers
   will question). Write `methods/<id>/run.py` with `run(adata, project=None, **params)`
   against the package's current real API; write tables with `table_path` and figure data
   with `save_plot_data`. R-only methods get `language: r` and a `run.R`; the R runner is
   reserved and not implemented yet, so say so to the user.
5. **Set the status honestly:** `draft` (idea, no code), `contract` (run.py written against
   the real API, not run), `verified` (a test in `tests/test_methods.py` runs it on
   `bioflow.toydata` or a tiny public subset and checks a known answer; fill `receipts`).
6. **Validate and index:** `python -m bioflow plan cards --check`. It must pass.
7. If the new method replaces an older default, add `supersedes: <old id>` and tell
   the user; do not delete the old card.

## Lessons after a project
At the end of each project, propose 1 to 5 lessons (what failed, what the user corrected,
what worked better than the card's default). Ask the user to confirm, then append the
confirmed ones to the top of `LESSONS.md` in its format. Never append unconfirmed lessons.
If `LESSONS.md` has 30 or more entries, do the promote-and-prune pass described in its header.
