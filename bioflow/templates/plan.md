# Analysis plan: {{TOPIC}}

Date: {{DATE}} · Search query: `{{QUERY}}` · Status: **DRAFT, awaiting user approval**

> Sections marked AGENT are written by the agent after reading the lists below.
> No analysis runs until the user approves this plan.

## 1. Topic decomposition (AGENT)

- **Objective function:** target tier (`tier_a` mechanism/high-impact | `tier_b` clinical/biomarker | `tier_c` method/framework) and 2nd-order reusable assets (reference panel, method card, benchmark).
- **Biological question:** one sentence.
- **Known mechanisms:** 3 to 6 bullets, each with a PMID from section 2.
- **Gap design (Capability vs Cognitive):**
  - Path: Type A (Capability Gap: extreme scale/resolution/cohort) or Type B (Cognitive Gap: dimension switch on public data).
  - Cognitive switches (check all that apply): `[ ] control` (perturbation/intervention), `[ ] causality`, `[ ] tail_extreme` (rare subpopulation/extreme phenotype), `[ ] lagrangian_time` (longitudinal/trajectory), `[ ] competing_threshold` (antagonistic switch/tipping point), `[ ] designed_system`, `[ ] spatial_geometry` (zonation/niche topology), `[ ] cross_domain_iso`, `[ ] ai_paradigm`.
- **Ideal-to-feasible downgrade:** what infinite resources would require, how chosen public data approximate it, and what remains outside public-data reach.
- **Hypotheses to test:** numbered, each falsifiable with the chosen data.

## 2. Literature

### Genealogy: Genesis (<=5) & Spark (~20) (AGENT)

| Role | Paper / PMID | What (intuition) | Why (bottleneck solved) | How / Invariant or New Dimension | Remaining gap |
|---|---|---|---|---|---|
| Genesis | | | | | |
| Spark | | | | | |

### Reviews (last 5 years)
{{REVIEWS}}

### Recent single-cell / spatial studies (last 3 years)
{{RECENT}}

## 3. Candidate public datasets ({{N_DATASETS}} found in GEO)

{{DATASETS}}

Auto-flagged as off-topic (required terms not in title/summary): {{OFF_TOPIC}}

### Selected datasets (AGENT)

| Accession | Modality | Model / tissue | Groups and replicates | Readiness / Leverage quadrant | Question it answers | Why chosen |
|---|---|---|---|---|---|---|

Exclusion notes: datasets rejected and why (wrong model, no replicates, no raw counts).

## 4. Analysis route (AGENT)

For each step: method card id from `methods/catalog.yaml`, input, output, figure.

| # | Step | Method card | Input | Output | Figure |
|---|---|---|---|---|---|

Cross-dataset logic: how single-cell, single-nucleus and spatial results connect
(for example cell types from scRNA mapped onto spatial spots, then niche-level communication).

## 5. Risks and decisions for the user (AGENT)

- Statistical unit and replicate count per group.
- Species or model mismatch between datasets.
- Anything that needs the user's own data.

## 6. Approval

- [ ] User approved on: ____ · Changes requested: ____
