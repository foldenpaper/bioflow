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
   python -m bioflow intake "<topic>" --query '<query>' --require <organ terms, e.g. liver hepat>
   ```
   This creates `projects/<slug>/` with `literature/papers.json`,
   `data/datasets.csv` and a drafted `plan.md`.
3. **Read the literature.** For the top reviews and recent studies, read abstracts and,
   where possible, full text. Use literature plugins first (PubMed, bioRxiv, Consensus MCP
   or Antigravity extensions); add any important paper they find that intake missed to
   `papers.json` with `found_by`. Fall back to `python -m bioflow pubmed` without plugins. Fill section 1 of the plan.
   Every mechanism bullet carries a PMID that is in `papers.json`.
4. **Screen datasets.** Open each candidate GEO page or its summary and keep only those with:
   the right model or tissue, at least 2 biological replicates per group where a
   condition comparison is planned, and downloadable counts (or raw reads if the user
   accepts realignment). Fill "Selected datasets" and "Exclusion notes".
   Profile every shortlisted series instead of judging by eye:
   `python -m bioflow profile GSE… GSE… --organism "Mus musculus"`. It reads the full GEO
   record and reports per modality the condition and batch factors, biological replicates
   with usable files, which `bioflow.io` reader opens them, and a 0–100 score with reasons.
   Samples without per-sample files (series-only archives, SRA reads only) are listed.
5. **Draft the executable plan.**
   `python -m bioflow plan <project> --gse <chosen GSEs> --organism "<organism>" --topic "<topic>"`
   writes `plan.yaml`: one block per dataset with its sample sheet, contrast, recipe
   (`sc_condition`, `spatial_condition`, `bulk_condition`, `omics_condition`) and default parameters. Then fill what only you can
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
   no recipe covers, pick cards with `python -m bioflow methods --modality <m> --slot <slot>`;
   if no card fits, say so and propose one (see `skills/learn.md`). Fill sections 4 and 5 of plan.md.
6. **Stop.** Send the user the plan with a 5 line summary (`plan --check` prints one) and ask
   for approval. Do not download data or run analysis before approval. After approval set
   `status: approved` in plan.yaml and run it: `python -m bioflow run <project> --report`
   (on Colab: `skills/colab.md` step 4c). Then finish every `<!-- AGENT: … -->` in
   `report/report.md`, run `python -m bioflow report check <project>`, and
   `python -m bioflow report export <project> --to docx`.

## Quality bar
- No invented accessions or PMIDs: everything comes from the generated files or a live lookup.
- State the statistical unit (animal, donor, sample) for each comparison.
- Prefer the same species across datasets; flag cross-species steps explicitly.
