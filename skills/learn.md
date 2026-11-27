---
name: method-card-ingest
description: Turn a paper, GitHub repo or method description into a validated method card in methods/cards. Use when the user shares a new method or a literature watch finds one.
---

# Method card ingest (how the workbench learns)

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
