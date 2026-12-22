---
name: topic-intake
description: Turn a research topic into a literature summary, a list of public datasets and an analysis plan for user approval. Use at the start of every new topic.
---

# Topic intake

## When
The user names a research topic ("explore hepatic IR injury", "macrophages in MASH")
rather than a single file. This is always step 1.

## Steps

1. **Translate the topic into an English search query.** Use MeSH-style terms and
   synonyms joined with OR, e.g.
   `("ischemia reperfusion" OR "ischemia-reperfusion") AND (liver OR hepatic)`.
   Show the query to the user in your reply.
2. **Run intake:**
   ```bash
   python -m bioflow plan intake "<topic>" --query '<query>' --require <organ terms, e.g. liver hepat>
   ```
   This creates `projects/<slug>/` with `literature/papers.json`,
   `data/datasets.csv` and a drafted `plan.md`.
3. **Read the literature and build the 5 + 20 genealogy.** Start by anchoring **≤5 Genesis** mainline papers (any year, not limited to the last 5 years—trace foundational citations from reviews or textbooks to capture *What / Why / How / biological invariant*) plus **~10–20 Spark** branch papers (each adding a new dimension or leaving an explicit gap). Then inspect abstracts and full texts of the recent studies using literature plugins first (`PubMed`, `bioRxiv`, `Consensus` MCP or Antigravity extensions); add any important missed paper to `papers.json` with `found_by`. Fall back to `python -m bioflow pubmed` without plugins. Keep each search and tool output small: narrow terms, print only the lines or section you need, widen only if the first look misses. Note where papers disagree (direction, model, dose, time point) instead of keeping only the agreeing ones. Fill Sections 1 and 2 of `plan.md`, declaring `Objective function`, `Gap design` (Type A Capability vs Type B Cognitive switches across the 9 dimensions), and `Ideal-to-feasible downgrade`. Every mechanism bullet carries a PMID in `papers.json`.
4. **Screen datasets in 2D (`Readiness × Scientific Leverage`).** Profile every shortlisted series instead of judging by eye:
   `python -m bioflow plan profile GSE… GSE… --organism "Mus musculus"`. It reports both the technical readiness `score` (0–100: files, replicates, batch) and `scientific_leverage` (`timecourse`, `perturbation`, `multimodal_paired`, `spatial_structure`, `clinical_extreme` + quadrant).
   - Keep datasets with the right model/tissue and `>= 2` biological replicates per comparison group (plus downloadable counts or raw reads if the user accepts realignment).
   - Prioritize `primary_high_leverage` and `high_leverage_needs_prep` (do NOT drop multi-batch/timecourse/perturbation/paired spatial series solely because technical readiness is below 70—use clean single-timepoint `validation_clean` datasets as external validation cohorts rather than the primary discovery core). Fill "Selected datasets" and "Exclusion notes".
5. **Draft the executable plan.**
   `python -m bioflow plan <project> --gse <chosen GSEs> --organism "<organism>" --topic "<topic>"`
   writes `plan.yaml`: one block per dataset with its sample sheet, contrast, recipe
   (`sc_condition`, `spatial_condition`, `bulk_condition`, `omics_condition`) and default parameters. Record optional `design` metadata (`objective_tier`, `cognitive_dims`, `ideal_to_feasible`, `genesis_papers`) in `plan.yaml` when planning a mechanism/high-impact study; `python -m bioflow plan <project> --check` prints non-blocking `advisories` (such as `mechanical_scan_risk` if `tier_a` has zero cognitive switches and zero leverage tags). Then fill what only you can
   judge: `annotation.markers` / `domains.markers` for this tissue (a dict or a built-in set),
   condition labels if the short ones are unclear, `de.exclude` for contaminant cell types,
   a spatial `gradient` if the tissue has one (liver zonation, cortex layers, crypt–villus).
   Bulk RNA-seq blocks need raw counts: the profile prefers GEO's NCBI-generated counts (one pipeline,
   columns = GSM), then an author count table, then per-sample counts files; FPKM/TPM tables are refused
   and raw-only series go to nf-core/rnaseq first (`nextflow-development` skill). Check the drafted
   `de.covariates` (batch, and factors crossed with the condition such as tissue or donor) and, when the
   plan has a same-tissue sc dataset, `deconvolution.reference`.
   Proteomics and metabolomics come from PRIDE (`--gse PXD…`) and Metabolomics Workbench (`--gse ST…`):
   the profile picks the protein table (MaxQuant proteinGroups LFQ, DIA-NN pg_matrix; UniProt accessions
   are mapped to gene names) or the MWB data matrix, reads groups from the SDRF or MWB factors and marks
   pooled QC samples. When a PRIDE project has no SDRF and opaque column names, the design is unknown:
   fill each sample's `condition` from the paper before approval. Check `omics.enrichment.sets` for
   metabolomics (ORA needs named metabolite sets; leave None to skip enrichment).
   `python -m bioflow plan <project> --check` must list only the approval line. For steps
   no recipe covers, pick cards with `python -m bioflow plan cards --modality <m> --slot <slot>`;
   if no card fits, say so and propose one (see `skills/learn.md`). Fill sections 4 and 5 of plan.md.
6. **Stop.** Send the user the plan with a 5 line summary (`plan --check` prints one) and ask
   for approval. Do not download data or run analysis before approval. After approval set
   `status: approved` in plan.yaml and run it: `python -m bioflow run <project> --report`
   (on Colab: `skills/colab.md` step 4c). Then finish every `<!-- AGENT: … -->` in
   `report/report.md`, run `python -m bioflow review <project> --step report`, and
   `python -m bioflow report export <project> --to docx`.

## Quality bar
- No invented accessions or PMIDs: everything comes from the generated files or a live lookup.
- State the statistical unit (animal, donor, sample) for each comparison.
- Prefer the same species across datasets; flag cross-species steps explicitly.
