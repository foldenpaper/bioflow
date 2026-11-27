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
4. **Write the card** by copying `methods/_template.yaml` to `methods/<id>.yaml`. Fill
   `when_to_use`, `when_not_to_use`, `requires`, `recipe` (minimal working code
   using the real API) and `pitfalls` (what reviewers will question).
5. **Set the tier honestly:** T0 concept only, T1 verified code and docs but not run
   here, T2 run end to end in this repo (link the notebook in `receipts`).
6. **Validate and index:** `python -m bioflow methods --check`. It must pass.
7. If the new method replaces an older default, add `supersedes: <old id>` and tell
   the user; do not delete the old card.

## Lessons after a project
At the end of each project, propose 1 to 5 lessons (what failed, what the user corrected,
what worked better than the card's default). Ask the user to confirm, then append the
confirmed ones to the top of `LESSONS.md` in its format. Never append unconfirmed lessons.
