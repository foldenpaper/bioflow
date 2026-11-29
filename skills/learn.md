---
name: method-card-ingest
description: Literature watch (PubMed + bioRxiv -> proposals waiting for review) and turning a paper, repo or method into a validated method card. Use for the periodic watch, or when the user shares a new method.
---

# Method card ingest (how the workbench learns)

## Literature watch (periodic, any agent)
New methods arrive as **proposals that wait for the user**; nothing an agent finds changes
`methods/`, `LESSONS.md` or `bioflow/rules.py` by itself.

1. `git pull --rebase`, then `python -m bioflow learn watch` (default window `learn/watch.yaml`
   `window_days`). It screens PubMed and bioRxiv by the topics in `learn/watch.yaml` (priority 1:
   single cell, spatial; 2: bulk, proteomics, metabolomics, multi-omics; 3: docking), skips papers in
   `learn/seen.json`, and writes `learn/digests/<date>.md`. If PubMed / bioRxiv plugins are available,
   use them to read abstracts and full text of the top candidates (and record that in `found_by`);
   the script itself stays the reproducible fallback.
2. Read the top candidates. Keep only methods that solve something no card does, benchmarks that
   change which card is right, or pitfalls reviewers will raise. Usually 0 to 5 per run; skip
   applied studies that merely use a tool.
3. Write each keeper with `bioflow.learn.propose_card(card, found_by, evidence, why)` (new card;
   `updates="<id>"` for a revision of an existing card) or `propose_lesson(...)`. Rules:
   status `draft` unless you wrote `run.py` against the real, checked API (`contract`); never
   `verified`, never `default`; preprints say so in `pitfalls`; anything you could not verify
   (package name, API, repo) is written `UNVERIFIED`.
4. `python -m bioflow learn check` must pass. Commit `learn/` on a branch and open a pull request
   titled `learn: <date> literature watch`, listing the proposals. The user reviews them in the
   notebook (知识库 → 待审核) or with `python -m bioflow learn accept|reject card|lesson <id>`.
5. Accepting moves the card into `methods/<id>/` (status kept, `default: false`, `review.state:
   accepted`) or prepends the lesson to `LESSONS.md`; rejecting deletes the proposal and records
   the paper as rejected so it is not proposed again. These edits happen in the user's clone; the
   next agent session commits them (`git status` shows them under `methods/`, `LESSONS.md`, `learn/`).
6. A reviewed card becomes a default or an offered alternative only when someone edits
   `bioflow/rules.py` in a pull request, ideally after a toy-data test promotes it to `verified`.

## Weekly routine (Antigravity by default)
The user chose a **weekly** watch run by Antigravity (2026-11-29), not by Claude.
- The Mac screens automatically every Monday 09:00 (`python -m bioflow learn schedule`, launchd,
  no LLM): it writes `learn/digests/<date>.md` and shows a notification with the count.
- Then, in Antigravity, the user says: **“按 skills/learn.md 做本周文献追踪”**. The agent does
  steps 2–4 above on the newest digest (watch already ran; run it only if the newest digest is
  older than 7 days), commits `learn/` on a branch `mac/learn-<date>` and opens a pull request.
- Any other agent follows the same steps when asked; none of them runs the watch on its own schedule.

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
6. **Validate and index:** `python -m bioflow methods --check`. It must pass.
7. If the new method replaces an older default, add `supersedes: <old id>` and tell
   the user; do not delete the old card.

## Lessons after a project
At the end of each project, propose 1 to 5 lessons (what failed, what the user corrected,
what worked better than the card's default). Ask the user to confirm, then append the
confirmed ones to the top of `LESSONS.md` in its format. Never append unconfirmed lessons.
If `LESSONS.md` has 30 or more entries, do the promote-and-prune pass described in its header.
