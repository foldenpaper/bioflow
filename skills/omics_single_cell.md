---
name: bioflow-single-cell
description: scRNA-seq and snRNA-seq analysis in BioFlow - QC, doublets, normalization, integration, annotation, pseudobulk differential expression, composition, trajectory and cell-cell communication, with the big cards and small cards to use. Use whenever a plan has a single-cell or single-nucleus dataset.
---

# Single-cell and single-nucleus RNA-seq

Recipe `sc_condition` (`bioflow/recipes.py`). The general workflow (plan approval, decisions, Colab, done =
`review`) is in `bioflow-workflow`; this skill is what is specific to single-cell data.

## Input

- 10x matrices (tar of `matrix.mtx`/`features`/`barcodes`, `.h5`) or an `.h5ad`; one sample per animal or donor.
- Sample sheet with `sample`, `condition` and `batch` when there is one. Marker sets for the tissue go into the
  plan (`params.annotation.markers`); the agent fills them, citing their source.

## Steps the rules pick (`bioflow/rules.py`)

| Step (big card) | Default | When the rules change it |
| --- | --- | --- |
| qc (01) | `qc_mad_filtering` | mt cap from the data (median + 3 MAD, 10–50 %); 5 % for nuclei |
| doublets (01) | `doublet_scrublet` (partial removal, said in the report) | `doublet_scdblfinder` alternative (R) |
| normalize (01) | `normalize_hvg_pca` | |
| integration (02) | `harmony_integration` with ≥ 2 batches | none with one batch; none when each batch holds one condition (decision logged); `scvi_integration` with ≥ 50,000 cells and a GPU/TPU |
| annotation (03) | `leiden_marker_annotation` from the plan markers | `celltypist_reference_annotation` for human data with a matching model |
| de (04) | `pseudobulk_deseq2`, samples as replicates | ≥ 3 samples per group for a test; 2 = exploratory; 1 = descriptive only |
| composition (04) | `composition_clr_limma` | ≥ 3 independent samples per group |
| enrichment, activity (11) | from the pseudobulk statistic | only when DE ran and the organism has curated sets |

Optional analyses outside the default plan: trajectory (08), cell-cell communication (05, `cellchat_v2_ccc`;
`liana_consensus_ccc` only when the user asks for it), CNV, potency and cluster purity (03). Add them as plan
steps only when the question needs them.

## Single-cell rules

- The unit of a condition comparison is the biological replicate (animal, donor, sample): pseudobulk for
  condition-level DE, never cell-level p values for a condition effect.
- Cell-cell communication (slot 05) and spatial domains (slot 06) stay separate analyses.
- `review --step run`: the quality section flags > 30 % Unassigned cells, clusters that follow batch without
  integration, and a fixed mt cap that removed > 30 % of a sample.
- Colours for cell types come from the project's `palette_lock.json`.

## Pitfalls that pass every QC plot (external review, 2026-12)

Each of these leaves a tidy UMAP behind, so check them on purpose. Sources and the review are in
`docs/external_skills_review.md`.

- **Order.** Cell calling, ambient correction, QC and doublets run per sample (capture lane) before merging or
  integrating. Ambient correction needs the raw matrix, so it comes before QC filtering, and it comes before
  any CCC: soup inflates secreted ligands (Alb, Saa1, Apoa1 in liver; hemoglobin in blood).
- **Mito is biology too.** Hepatocytes, cardiomyocytes and muscle are healthy at 20-40 % mito. Keep the data-driven
  cap, compute it per sample, and look at which cell types the filter removed before accepting it. Nuclei sit
  near 0 % mito; there, counts and genes outliers carry the QC.
- **Dissociation stress.** Fos, Jun, Junb, Egr1, Hspa1a/b and Dusp1 at normal counts make a "stressed" cluster
  that passes every filter. Score the module per cell and flag that cluster; do not name it as a state. In
  ischemia or injury models the same genes are also real biology, so report both readings.
- **HVG input.** `seurat_v3` and Pearson residuals read raw counts (`layer='counts'`); `seurat` and
  `cell_ranger` read log-normalized data. The wrong input runs silently and returns noise genes.
- **No reflexive regress_out** of total counts or mito: both track real cell states (cycling, secretory cells).
  Batch goes to integration, not to linear regression.
- **Integration.** Keep the uncorrected embedding next to the corrected one and check that rare or
  condition-specific populations survive. Never run DE on corrected expression; DE stays pseudobulk on counts.
- **Markers are descriptive.** Cluster markers test the clusters that the same genes defined (double dipping):
  quote them as labels, never as proof that a cluster is real. Many markers between two look-alike clusters
  means over-clustering (`cluster_purity_rogue`).
- **Reference annotation is closed-world.** A cell type missing from the reference is forced onto the nearest
  label. Keep an unassigned bin, check the matched-gene fraction (symbols vs Ensembl IDs) and CellTypist's
  CP10k log1p input, and report fine labels as hypotheses.
- **Pseudobulk.** Sum raw counts per sample x cell type (never average normalized values); drop units under 10
  cells. A condition "DE" list can be a composition shift: read it next to `composition_clr_limma`.
- **Gene sets.** Never invent a gene set from familiar genes. Score a complete published set (cite the table or
  database version) or a set derived by a recorded DE rule, and report how many of its genes were measured.

## Cell-cell communication (05)

- Default `cellchat_v2_ccc` (the user's choice): one CellChat object per condition (`split_by`), compared with
  CellChat's own lift / merge / compare functions; its native figures (`netVisual_*`, signaling-role
  heatmaps) are drawn by CellChat with colours from `palette_lock.json`.
- An interaction is a co-expression hypothesis. A headline pair needs receiver-side evidence (target genes, TF
  activity), protein, spatial proximity or perturbation, and the CellChatDB version goes in the methods.
- Interaction counts scale with cell numbers and depth: a condition difference from pooled cells is
  descriptive until it holds per sample or in replicate-level pseudobulk DE of the ligand and receptor.

## Cards

<!-- cards: generated by `python -m bioflow methods --index` from card.yaml; do not edit by hand -->

`*` = default card of its big card; status: verified (benchmarked) > contract > draft. Full card: `python -m bioflow plan cards` or `methods/<id>/card.yaml`.

**01_qc_preprocessing**: QC, ambient RNA, doublets, normalization

- *`normalize_hvg_pca` (verified, official): Log normalization, HVG selection and PCA. Use when: Standard preprocessing before graph building, clustering and visualization.
- *`qc_mad_filtering` (verified, official): Adaptive MAD-based cell QC. Use when: Default first step for any droplet sc/snRNA dataset.
- `ambient_decontx` (contract, wrapper): Bayesian ambient RNA decontamination with decontX. Use when: Droplet scRNA-seq or snRNA-seq libraries with lysed-cell ambient RNA soup (e.g., damaged or ischemic parenchymal tissue releasing Alb/Saa1/S100a8/Hba into immu…
- `cell_calling_emptydrops` (contract, wrapper): EmptyDrops raw droplet cell calling. Use when: Unfiltered raw droplet count matrices (e.g., 10x Cell Ranger raw_feature_bc_matrix or DNBelab C4 raw barcode matrices) before QC filtering, especially in tissu…
- `doublet_scdblfinder` (contract, wrapper): scDblFinder per-sample doublet detection. Use when: Droplet scRNA-seq or snRNA-seq datasets (10x Chromium, DNBelab C4, Drop-seq) after cell calling, run strictly per sample (capture lane) on raw integer counts b…
- `doublet_scrublet` (contract, official): Scrublet doublet detection per sample. Use when: Droplet data, after QC, run per sample (batch_key) before integration.

**02_integration**: Batch correction and data integration

- *`harmony_integration` (verified, official): Harmony integration on PCA. Use when: Several samples or batches of the same tissue with moderate batch effects;
- `scvi_integration` (contract, official): scVI probabilistic integration. Use when: Combining sc and sn data, multiple studies, or strong batch effects;

**03_annotation**: Clustering and cell type annotation

- *`leiden_marker_annotation` (verified, official): Leiden clustering with marker-based annotation. Use when: Always, as the transparent baseline annotation;
- `celltypist_reference_annotation` (contract, official): CellTypist automated annotation. Use when: Human immune or tissue data with a matching CellTypist model;
- `cluster_purity_rogue` (verified, wrapper): Entropy-based single-cell cluster purity and over-clustering test (ROGUE). Use when: Quantifying single-cell cluster homogeneity (0-1 purity score) to justify clustering resolution and detect over-clustering (ROGUE >= 0.90 indicates a pure clus…
- `cnv_malignancy_inference` (verified, official): Single-cell chromosomal CNV inference and diploid-calibrated malignancy calling. Use when: Inferring large-scale chromosomal copy-number gains and losses across scRNA-seq cells relative to diploid non-malignant reference populations (using chromosome…

**04_differential**: Condition-level differential expression and composition

- *`composition_clr_limma` (verified, wrapper): Sample-level centered log-ratio composition test. Use when: Compare relative abundance of cell types or domains across independent samples or paired donors.
- *`pseudobulk_deseq2` (verified, official): Pseudobulk differential expression with PyDESeq2. Use when: Any two-group condition comparison (treated vs reference) within a cell type, with at least 2 (better 3+) biological replicates per group.

**05_cell_communication**: Ligand-receptor and cell-cell communication

- *`cellchat_v2_ccc` (contract, wrapper): CellChat v2 ligand-receptor communication probability and signaling roles. Use when: Default cell-cell communication for annotated sc/snRNA-seq of human or mouse: communication probability per ligand-receptor pair and per signaling pathway (law…
- `liana_consensus_ccc` (contract, official): LIANA consensus ligand-receptor inference. Use when: Only when the user asks for LIANA or a cross-method consensus check next to cellchat_v2_ccc (the default): aggregates several methods (CellPhoneDB, CellChat-li…

**08_trajectory**: Trajectory, pseudotime, RNA velocity

- *`paga_dpt_trajectory` (verified, official): PAGA graph abstraction with diffusion pseudotime. Use when: Continuous processes within one lineage (e.g.
- `cytotrace2_potency` (verified, official): Single-cell developmental potential and potency estimation (CytoTRACE 2 / GCS). Use when: Predicting per-cell developmental potency scores (0 = terminally differentiated to 1 = totipotent) and potency categories without prior root specification usin…
- `trajectory_slingshot_tradeseq` (contract, wrapper): Multi-lineage Slingshot pseudotime curves and tradeSeq B-spline dynamic DE tests. Use when: Reconstructing branching multi-lineage differentiation trajectories (Slingshot MST + simultaneous principal curves) from an explicit start_cluster root and tes…

**11_enrichment**: Gene set enrichment, pathway and transcription-factor activity

- *`gsea_prerank` (verified, wrapper): Pre-ranked gene set enrichment (GSEA) on the DE statistic. Use when: After any condition-level DE (bulk, pseudobulk per cell type, proteomics), ranking all tested genes by the Wald / t statistic and tests gene sets (MSigDB Hallm…
- *`tf_pathway_activity` (verified, official): Transcription-factor and pathway activity from the DE statistic (decoupler ULM). Use when: The default after condition-level DE, for any dataset size: summarise thousands of genes into the activity change of transcription factors (CollecTRI regulons)… Parts: contrast, samples.
- `sc_geneset_scoring` (verified, wrapper): Single-cell rank-based gene signature scoring (UCell and AUCell). Use when: Scoring functional gene signatures, cell-state programs, or metabolic gene sets per cell or spot independently of dataset cell composition (UCell Mann-Whitney…
- `tf_upstream_regulators` (verified, official): Upstream transcription factors of DE genes (ChEA3, HOMER known motifs). Use when: A DE gene list (up and down queried separately) when the question is which transcription factors might sit upstream of the change, e.g. Parts: chea3, homer (off).

**12_composition**: Cell-type composition of bulk samples (deconvolution)

- `bayesprism_deconv` (contract, wrapper): Bayesian cell-type fraction and expression deconvolution (BayesPrism). Use when: Deconvolving bulk RNA-seq raw or linear counts against a single-cell reference using a two-stage Bayesian multinomial-Dirichlet Gibbs sampler (initial cell-typ…

**17_phenotype_link**: Linking bulk phenotypes or outcomes to single-cell subpopulations

- `scissor_phenotype_cells` (verified, wrapper): Bulk phenotype-to-single-cell subpopulation mapping (Scissor). Use when: Identifying phenotype-associated single-cell subpopulations (Scissor+ and Scissor- cells) by integrating single-cell transcriptomes with bulk RNA-seq clinical…

**19_network**: Protein-protein interaction networks and hub genes

- *`ppi_stringdb_hubs` (verified, wrapper): STRING protein-protein interaction network and hub genes (STRINGdb + igraph). Use when: A DE gene list (bulk, pseudobulk or proteomics;

<!-- /cards -->
