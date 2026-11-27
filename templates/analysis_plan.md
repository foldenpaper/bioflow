# Analysis plan: {{TOPIC}}

Date: {{DATE}} · Search query: `{{QUERY}}` · Status: **DRAFT, awaiting user approval**

> Sections marked AGENT are written by the agent after reading the lists below.
> No analysis runs until the user approves this plan.

## 1. Topic decomposition (AGENT)

- **Biological question:** one sentence.
- **Known mechanisms:** 3 to 6 bullets, each with a PMID from section 2.
- **Open gaps the data can address:** 2 to 4 bullets.
- **Hypotheses to test:** numbered, each falsifiable with the chosen data.

## 2. Literature

### Reviews (last 5 years)
{{REVIEWS}}

### Recent single-cell / spatial studies (last 3 years)
{{RECENT}}

## 3. Candidate public datasets ({{N_DATASETS}} found in GEO)

{{DATASETS}}

Auto-flagged as off-topic (required terms not in title/summary): {{OFF_TOPIC}}

### Selected datasets (AGENT)

| Accession | Modality | Model / tissue | Groups and replicates | Question it answers | Why chosen |
|---|---|---|---|---|---|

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
