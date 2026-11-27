---
name: report-writer
description: Write the final standardized report for a topic from results tables, figures and the approved plan. Use after analysis is complete.
---

# Report writer

1. Create the report: `python -m bioflow report <project> --title "..."`.
2. Fill every section from files, not memory: numbers from `results/tables/`,
   figures from `results/figures/`, versions from `results/run_manifest.json`,
   references from `literature/papers.json` plus any you verified during the work.
3. Writing style: plain, specific, past tense for what was done, present tense for
   what the data show. No hype words ("groundbreaking", "novel insights", "comprehensive").
   Every claim has a number, a figure panel or a citation.
4. Candidate targets table: rank by consistency across datasets, not by fold change alone.
   Mark a target "docking ready" only if a structure exists (PDB or AlphaFold) and
   the binding site is known.
5. Limitations are mandatory and specific.
6. Run `python -m bioflow report <project> --check`. It checks three things; fix every hit:
   - numbers: each must appear in `results/tables/` (after rounding);
   - directions: up/down wording must match the sign of log2FoldChange in `de_*.csv`;
   - units: P values and significance must rest on biological replicates, never
     n = cells or spots.
7. Every figure referenced must have a `.check.json` with `"ok": true`.
