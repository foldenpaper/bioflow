---
name: report-writer
description: Write the final standardized report for a topic from results tables, figures and the approved plan. Use after analysis is complete.
---

# Report writer

1. Draft the report from the run: `python -m bioflow report draft <project> --title "..."` (`bioflow run --report`
   already did this). It fills data, methods, results and captions; you finish every `<!-- AGENT -->` item.
   `bioflow report <project>` without `--check` only writes an empty template: use it only when there is no run.
2. Fill every section from files, not memory: numbers from `results/tables/`,
   figures from `results/figures/`, versions from `results/run_manifest.json`,
   references from `literature/papers.json` plus any you verified during the work.
3. Writing style: plain, specific, past tense for what was done, present tense for
   what the data show. No hype words ("groundbreaking", "novel insights", "comprehensive").
   Every claim has a number, a figure panel or a citation.
4. Key findings: write each one as a conclusion card first (`kind`: `de` | `composition` | `pathway` | `multiomics`; optional `design_type: timecourse|spatial|perturbation` or `evidence_tier: T1..T4`) using `python -m bioflow report conclude <project> --add "<claim>" --genes A B --direction up` or editing `conclusions.yaml`. Then `python -m bioflow report conclude <project>` scores every card against DE, `composition_test.csv`, GSEA/pathway/TF activity, or multi-omics concordance tables and assigns causal tier `T1` (single-cohort observational) through `T4` (perturbation/causal).
   Report strong and moderate cards as results, weak ones only as trends, explain mixed ones, never report a contradicted one. Keep `T1`–`T2` observational findings hedged ("correlates with", "may", "suggests") rather than using unhedged causal verbs ("drives", "causes"), or `report check` will warn on `overclaiming_causality`.
   `draft` puts the scored table into section 5 when `conclusions.yaml` exists.
   Candidate targets table: rank by consistency across datasets, not by fold change alone.
   Mark a target "docking ready" only if a structure exists (PDB or AlphaFold) and
   the binding site is known.
5. Limitations are mandatory and specific.
6. Run `python -m bioflow review <project> --step report`. Its report section checks four things; fix every hit:
   - numbers: each must appear in `results/tables/` (after rounding);
   - directions: up/down wording must match the sign of log2FoldChange in `de_*.csv`;
   - units: P values and significance must rest on biological replicates, never
     n = cells or spots;
   - result checks: no dataset may still be blocked by `bioflow.gate` (see `skills/figures.md` §0).
   The gate's warnings are already listed under Limitations; keep them and explain each one.
7. Every figure referenced must have a `.check.json` with `"ok": true`.
8. Last, run `python -m bioflow review <project>` (add `--claims` with your summary to the user). It
   reads the gate, figures, report, citations, paper and pending decisions in one list and reconciles
   what you wrote with the record. Hand over only when it shows no block, or say plainly which block
   remains and why.
