# External skill review (2026-12-22)

Public agent skills for bioinformatics and multi-omics were read and judged against BioFlow's rules
(`AGENTS.md`: replicate as unit, official package called the official way, mature packages only, style lock)
and the user's standing choices (mature, widely used R/Python packages combined; CellChat v2, not LIANA, for
cell-cell communication; official plotting functions over hand-drawn ones). Nothing was copied verbatim: the
ideas below were rewritten in BioFlow's own words and checked against BioFlow's existing cards. No external
code was run or vendored.

## Skills reviewed

| Skill (source) | Licence | Verdict | Reason |
| --- | --- | --- | --- |
| single-cell/preprocessing (GPTomics/bioSkills) | MIT | adapt | Per-sample QC before merge, high-mito parenchyma, dissociation-stress module, HVG input per flavour, no reflexive regress_out. BioFlow's `qc_mad_filtering` already matches the thresholds; the pitfalls went into `omics_single_cell.md`. |
| single-cell/batch-integration (GPTomics) | MIT | adapt | Keep the uncorrected embedding, check rare populations survive, no DE on corrected expression. |
| single-cell/markers-annotation, cell-annotation (GPTomics) | MIT | adapt | Marker p values are double dipping; reference annotation is closed-world (unassigned bin, gene-ID space, CellTypist input). Package suggestions (scSHC, ClusterDE, presto) not adopted. |
| single-cell/differential-abundance (GPTomics) | MIT | adapt (rules only) | "DE" from a composition shift; joint-composition tests. scCODA / sccomp / Milo not added: BioFlow keeps `composition_clr_limma`. |
| single-cell/cell-communication (GPTomics) | MIT | adapt, default rejected | Its LIANA-consensus default conflicts with the user's choice. Kept: co-expression is a hypothesis, the database decides as much as the method, abundance and depth inflate counts, ambient and stress genes fake ligands. |
| spatial-domains, spatial-deconvolution, spatial-communication (GPTomics) | MIT | adapt | Region vs cell type vs niche, the spatial-weight knob, reference-driven deconvolution, spot is not a cell, segmentation spillover, panel coverage. Directly relevant to the IR MainFig3 issues (threshold-named domains, "IR-specific" from sig vs not sig). |
| differential-expression/deseq2-basics, batch-correction (GPTomics) | MIT | adapt | Explicit contrasts, shrunken LFC vs Wald p, TREAT for thresholded claims, batch in the design and never DE on a corrected matrix. |
| pathway-analysis/gsea, go-enrichment (GPTomics) | MIT | adapt | Signed ranking statistic, gene-permutation optimism (confirm with camera), reporting, leading-edge size, ORA universe and fold enrichment. BioFlow's `gsea_prerank` and `ora_hypergeom` already do the mechanics. |
| multi-omics-integration/integration-design, mofa-integration (GPTomics) | MIT | adapt | Name the correspondence, variance imbalance, n far below p needs an independent cohort, batch factors. MOFA2 card not added (BioFlow has MFA). |
| proteomics/differential-abundance (GPTomics) | MIT | adapt | Imputation feeding a variance test, removeBatchEffect before testing, FC + padj double filter. Found a gap: `limma_moderated_t` uses `eBayes()` without `trend=TRUE` (see Proposed). DEqMS / proDA / msqrob2 not added. |
| metabolomics/statistical-analysis (GPTomics) | MIT | adapt | PLS-DA needs permutation Q2, PCA beside it, scaling sensitivity. |
| workflows/scrnaseq-pipeline (GPTomics) | MIT | reject | Duplicates BioFlow's `sc_condition` recipe. |
| sc-cellchat (mianaz/sc-skills) | MIT | adapt | CellChat v2 with its native displays, one object per condition then lift / merge / compare, no custom difference plots. Basis of the new `cellchat_v2_ccc` card. |
| sc-conventions + gene-sets reference (mianaz) | MIT | adapt | Official plotting functions, never invent a gene set, record source and coverage. Seurat-as-source-of-truth not adopted (BioFlow is AnnData-first). |
| sc-pseudobulk (mianaz) | MIT | adapt | Sum raw counts, drop units under 10 cells, composition beside DE. Already BioFlow's rule; small additions. |
| sc-spatial (mianaz) | MIT | reject | Shorter version of what the GPTomics spatial skills and BioFlow already cover. |
| scanpy, anndata, pydeseq2, scvi-tools, scvelo, bulk-rnaseq, pathway-enrichment, cellxgene-census (K-Dense-AI/scientific-agent-skills) | MIT (skills; the packages keep their own licences) | reject as skills | API guides for single packages, Python only; BioFlow cards already call these packages and check the calls with `verify-official`. Useful as API references when writing a card. |
| scientific-visualization, statistical-analysis (K-Dense) | MIT | reject | Generic matplotlib / test-selection guides; BioFlow's style lock, `review` and the gate are stricter. |
| single-cell-rna-qc, scvi-tools (Anthropic bio-research plugin, installed copy) | Apache-2.0 | already followed | `docs/baseline.md` already lists them as the QC and integration baseline. |
| piaso + gotchas (genecell/PIASO-for-agents) | BSD-3-Clause (skill folder) | reject | Tied to the PIASO package, which is niche; its useful gotcha (mt prefix matching no gene) is already in `qc_mad_filtering`. |
| sc-de, spatial-condition (TianGzlab/OmicsClaw) | Apache-2.0 | reject | Wraps OmicsClaw's own scripts; the marker vs pseudobulk split it teaches is already a BioFlow rule. |
| single_cell_annotation know-how (snap-stanford/Biomni) | CC BY 4.0 (per file) | reject | Overlaps the GPTomics annotation points; no new rule. |
| deg-screening-analysis (aipoch/medical-research-skills) | MIT | reject | Templated limma two-group script; BioFlow's bulk cards cover it with replicate checks. |
| theislab/single-cell-best-practices | Apache-2.0 | reference | The book the skills above are checked against; not a skill. |
| travisvn and ComposioHQ awesome-claude-skills, openai/skills, QING1105/ezST, JimLiu/science-skills, several small CellChat or Seurat skill repos | no licence found | not used | No licence, so nothing was adapted. |

## Opus 5.6 guidance (Anthropic, "Getting the most out of Opus 5.6", 2026-12-21)

| Idea | Verdict | Where |
| --- | --- | --- |
| Give the outcome and how it is checked, not fixed steps | already BioFlow's design | Plan approval plus `review` (done = no block) is exactly that check. |
| Rough version end to end, then a fresh subagent critiques like a picky expert, rounds capped | adopt for figures | `skills/figures.md` section 4: two rounds at most. |
| End by saying what is still weak or unchecked | adopt | `AGENTS.md` Working habits; Claude workbench skill. |
| "Do what I asked; list other work at the end" | adopt | `AGENTS.md` Working habits. |
| Cap test reruns (changed tests once, full suite once) | adopt, with the risky-change exception | `AGENTS.md` Working habits; complements "never rerun to chase significance". |
| "Do independent thinking, don't blindly trust other bots" | adopt | `AGENTS.md`: Codex, Antigravity and other sessions' reports are claims to check against files and `review`. |
| Tell me what doesn't match across sources | adopt | `AGENTS.md`, `skills/intake.md`, `skills/omics_multiomics.md`. |
| Short progress updates at major steps | adopt | `AGENTS.md`; Claude workbench skill. |
| Keep tool outputs small in research | adopt for literature work only | `skills/intake.md` (the article advises against it for coding). |
| Time targets, effort levels, API settings (max_tokens, compaction, cache), mouse and animation work | not adopted | Harness or model settings, not BioFlow rules. |
| Audit old writing rules such as "sacrifice grammar" | checked | No such rule in `AGENTS.md` or `skills/`. |

## What changed

- New card `cellchat_v2_ccc` (contract, R CellChat via `official.R`): the default for slot 05. Organism must be
  given; one object per condition; tables for pairs, pathways, networks and roles; CellChat objects saved as
  `.rds`; optional native CellChat figures with `palette_lock` colours and `style.json` fonts.
- `liana_consensus_ccc` stays available, used only when the user asks for it.
- Pitfall sections in `omics_single_cell.md`, `omics_spatial.md`, `omics_bulk.md`, `omics_prot_metab.md`,
  `omics_multiomics.md`; official-plots-first and capped review rounds in `figures.md`; Working habits in
  `AGENTS.md`.

## Proposed, not made (need a benchmark or the user's call)

1. Run `cellchat_v2_ccc` on Colab with CellChat installed, add toy and trap benchmarks (reuse the
   `ccc_planted_pair` / `ccc_no_specific_pair` / `ccc_requires_resource` designs) and a `verify.yaml`, then
   promote to verified.
2. `limma_moderated_t` / `bioflow/r/limma_de.R`: `eBayes(trend = TRUE, robust = TRUE)` for label-free
   intensities, behind a parameter and a benchmark, since it changes a verified card's numbers.
3. A dissociation-stress score (per-cell module score) as a flag in `review --step run` for sc data.
4. A spatial check in `review` that refuses "condition-specific" claims built from significant-in-one-group vs
   not-significant-in-the-other.

## Credits

Ideas adapted (rewritten, not copied) from GPTomics/bioSkills (MIT), mianaz/sc-skills (MIT),
K-Dense-AI/scientific-agent-skills (MIT), and Anthropic's Opus 5.6 article. Their licences allow reuse with
attribution; no file from them is included in this repository.
