# Baseline: which standard workflows BioFlow builds on

BioFlow does not reinvent the standard steps. Each step below follows a published or
plugin-provided workflow; BioFlow adds only what that workflow lacks for topic-driven,
multi-dataset, report-ready work. Plugin skills are Apache-2.0 (Claude bio-research and
PIASO plugins); we borrow procedures and thresholds, not code, unless noted. The December 2026
review of public agent skills (GPTomics bioSkills, K-Dense, mianaz sc-skills and others) and what it
changed is in `docs/external_skills_review.md`.

| BioFlow step | Standard it follows | What BioFlow adds |
| --- | --- | --- |
| GEO metadata, sample grouping | `nextflow-development` (`sra_geo_fetch.py info/groups`, `ncbi_utils.group_samples_by_type`, `sample_inference.py`): E-utilities with rate limiting, group runs by library strategy, infer replicate numbers from names | `bioflow.geo.profile`: parses the full GEO SOFT record (characteristics, supplementary files), finds the condition and batch factors, counts biological replicates per group, detects processed-file formats, scores the dataset and writes a sample sheet for `bioflow.io` readers. FASTQ re-alignment (nf-core) stays the fallback when only raw reads exist. |
| Cell QC | `single-cell-rna-qc` (scverse best practices, Heumos 2023): MAD 5 on log counts / log genes / top-20 %, MAD 3 on mt % plus a hard cap, per sample | Already identical in `qc_mad_filtering`; adds ribosomal and hemoglobin metrics (from the plugin), a warning when the mt prefix matches no gene (PIASO gotcha), and per-sample before/after table for the report. |
| Doublets | `single-cell-rna-qc` next steps, PIASO step 3 (Scrublet per library), Germain et al. 2022 (`scDblFinder`) | `doublet_scrublet` per sample; `doublet_scdblfinder` (`language: r` via `r_runner.R`) offered for higher heterotypic doublet recall. |
| Normalize, HVG, PCA, Leiden, UMAP | scanpy standard; PIASO end-to-end steps 4–5 | Seeded, writes plot data for figures. |
| Integration | `scvi-tools` (scVI/scANVI, `integrate_datasets.py`), Harmony | Chosen by plan only when batches exist; scVI routes to CUDA GPU or Colab TPU (`scvi-tools[tpu]`). |
| Annotation | PIASO steps 6–8 (markers per cluster, flag artefact clusters, name cell types via marker DB), `scvi-tools` label transfer | Marker sets live in `plan.yaml` so the agent writes them per topic; clusters below a score stay `Unassigned`. |
| Condition DE | scverse pseudobulk guidance; PyDESeq2 | Hard rule: replicate is the unit; multi-core inference + apeGLM shrunk LFC (`log2FC_shrunk`) alongside unbiased MLE `log2FoldChange`. |
| Spatial | PIASO spatial workflow (coverage check, clusters on tissue, several sections), squidpy, BANKSY (Singhal et al. 2024) | Per-section stats and strictly isolated spatial neighbor graphs (`banksy_spatial_domains`, `squidpy_spatial_stats`); when clusters follow the condition, compare inside a score gradient instead. |
| Deconvolution | `scvi-tools` `spatial_deconvolution.md`, cell2location | contract card, CUDA GPU only. |
| Cell communication | CellChat v2 (Jin, Plikus & Nie, Nat Protoc 2024); LIANA on request | `cellchat_v2_ccc` (default, the user's choice; per-condition objects and CellChat's own compare and native figures); kept separate from spatial domains (hard rule). |
| Bulk RNA-seq counts | `nextflow-development` (nf-core/rnaseq for FASTQ; GEO/SRA fetch) | Prefers GEO's NCBI-generated raw counts (same HISAT2 + featureCounts pipeline for every series), then author tables; refuses FPKM/TPM; nf-core/rnaseq only when reads are all there is. |
| Bulk QC and DE | DESeq2 vignette (PCA of 500 most variable genes), edgeR QL F-test (Chen et al. 2016; InMoose Colange et al. 2025), PyDESeq2 | `bulk_qc_filter` flags (never drops) outliers; `bulk_deseq2` (default) + `bulk_edger_qlf` (InMoose pure-Python edgeR QL-F) + `bulk_wilcoxon` (>= 8 per group, Li et al. 2022). |
| Enrichment | decoupler (GSEA on Hallmark, ULM with CollecTRI and PROGENy), NetBID2 (Dong et al. 2023), Bora et al. 2026 ORA guidelines | HGNC alias + 1:1 ortholog resolution (`bioflow.genes`), ORA fold enrichment & odds ratio + background universe gate, optional Jaccard pathway deduplication. |
| Proteomics | limma (moderated t, Smyth 2004), Lazar 2016 imputation review | `prot_qc_normalize` (log2, ≥70 % valid per group, median centring) → `impute_left_censored` (MinProb; share imputed per gene kept in the DE table) → `limma_moderated_t` (numpy eBayes, checked against inmoose) → Hallmark GSEA. Accession-only tables mapped to genes via UniProt. |
| Metabolomics | MetaboAnalyst 5.0 conventions; PQN (Dieterle 2006); QC-RSD filter (Broadhurst/Bijlsma) | `metab_qc_normalize` (pooled-QC RSD ≤ 30 %, 80 % rule, PQN, log2, QC dropped before stats) → imputation → limma → `ora_hypergeom` with the measured background. |
| Bulk deconvolution | Avila Cobos 2020 benchmark (linear-scale regression) | `bulk_deconvolution_nnls` builds its signature from the plan's own annotated sc dataset, so bulk and sc share cell-type names and colours. |
| Clinical survival | Cox proportional hazards (Cox 1972; `statsmodels` `PHReg`), Mantel-Cox log-rank, Altman et al. 1994 continuous predictor guideline | `survival_cox_km`: patient-level KM + multivariable Cox PH (continuous 1-SD scale with BH correction, never cutpoint-scanned) + proportional-hazards time-interaction check. |

What none of the plugins provide, and BioFlow does:
1. Topic to datasets: literature plus GEO search, dataset scoring, plan for approval.
2. One executable `plan.yaml` per project and `bioflow run`, so every agent runs the same steps.
3. Publication figures from a single style file, with automatic layout checks and user lessons.
4. A report whose numbers, directions and units are checked against the result tables.
5. A project notebook (datasets, progress, todos) shared by every agent and Colab run.
