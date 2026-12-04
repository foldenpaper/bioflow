---
name: co-scientist-workbench
description: Multi-agent scientific hypothesis generation, peer critique, proximity clustering, Elo debate tournament, evolution, meta-review, inline provenance, and steerable compute inside BioFlow.
---

# Co-Scientist Workbench

Adapted from Google's AI Co-Scientist & Co-Scientist Workbench paradigm (Gottweis et al., *Nature*; Google Labs) into BioFlow's cross-agent, plain-file, verifiable architecture.

## When to use

- **Before `plan.yaml` approval (Step 1b)**: turn a broad topic and literature (`literature/library.json`, `papers.json`) into competing, falsifiable, literature-grounded hypotheses, debate and evolve them, then promote the winner into `plan.yaml`.
- **After `bioflow run` (Step 3b)**: seed data-driven hypotheses from `results/tables/`, empirically verify existing hypotheses against DE/enrichment/composition outputs, resolve contradictions, and spawn validation sub-topics (`cosci spawn`).
- **During wet-lab ↔ computational collaboration**: read the user's live steering directives (`co_scientist/workbench.yaml`) and hypothesis comments before running another reasoning cycle.

## Shared files on disk (`<topic>/co_scientist/`)

Every agent (Claude, Codex, Antigravity) and the notebook web UI (`#/p/<topic>/workbench`) share the same plain files:

- `workbench.yaml`: research goal, steerable compute (`effort`: `quick` / `standard` / `deep`; `compute_tier`: `auto` / `local` / `colab`), `focus_areas`, `constraints`, `avoid`, and collaborator `steering_notes`.
- `hypotheses.json`: structured hypotheses (`H1`, `H2`, ...), Elo ratings, W-L-D records, lineage (`parents`, `evolution_mode`), inline `evidence` (`literature`, `table`, `figure`, `database`), structured testable `predictions`, and empirical verification status.
- `reviews.jsonl`: multi-axis peer critiques from the Reflection role or human teammates (`novelty`, `plausibility`, `testability`, `grounding`, 1–5).
- `debates.jsonl`: pairwise tournament debates and Elo history (`K = 32`).
- `proximity.json`: similarity graph, clusters, and near-duplicate flags (`>= 0.65`).
- `meta_review.md`: high-level synthesis of tournament patterns, blind spots, and next computational + wet-lab experiments.

## Steerable effort calibration

Read `python -m bioflow cosci status <project>` first and honor the user's `effort` setting:

| Effort | Target hypotheses | Reviews / hyp | Elo rounds | Evolution rounds | Typical routing |
| --- | --- | --- | --- | --- | --- |
| `quick` | 3 | 1 | 1 | 0 | Tier-1 local fast scan |
| `standard` | 5 | 1 | 2 | 1 | Auto (local + Colab if heavy) |
| `deep` | 8 | 2 | 3 | 2 | Tier-2 Colab + cross-cohort checks |

## The 6-role multi-agent loop

Run roles sequentially or in parallel (using subagents where available). Always start each role by fetching its steering-aware brief: `python -m bioflow cosci brief <project> <role>`.

1. **Initialize & Steer**:
   ```bash
   python -m bioflow cosci init <project> --goal "<research goal>" --effort standard
   python -m bioflow cosci steer <project> --focus "SPP1+ macrophages" --constraint "druggable targets"
   ```
   Optional: seed data-driven hypotheses from existing tables/literature:
   ```bash
   python -m bioflow cosci seed <project>
   ```

2. **Generation Agent (`generate`)**:
   - Inspect `cosci brief <project> generate` (includes verified `literature/library.json` keys, `results/tables/`, and active wet-lab steering notes).
   - Propose distinct, falsifiable mechanistic hypotheses with inline `[@key]` citations and structured testable predictions:
   ```bash
   python -m bioflow cosci add <project> \
     --title "SPP1+ macrophage-HSC fibrotic axis" \
     --statement "SPP1+ macrophages activate hepatic stellate cells via CD44/integrin signaling [@key2025]." \
     --mechanism "Paracrine SPP1 -> CD44/ITGAV -> COL1A1/ACTA2" \
     --genes "SPP1,CD44,COL1A1,ACTA2" --pathways "ECM_REMODELING" --cell-types "Macrophage,HSC" \
     --predict "gene:SPP1:up:Macrophage" --predict "gene:COL1A1:up:HSC" \
     --cite key2025 --evidence results/tables/GSE1_scRNA/de_Macrophage.csv
   ```

3. **Empirical Verification (when `results/` exists)**:
   ```bash
   python -m bioflow cosci verify <project>
   ```
   Checks every `expression`, `pathway`, and `fraction` prediction directly against `results/tables/` and `results/summary/` (BH `padj < 0.05`) and attaches verified table attributions.

4. **Reflection / Critique Agent (`reflect`)**:
   - Inspect `cosci brief <project> reflect`.
   - Score each unreviewed hypothesis (1–5) on novelty, plausibility, testability, and grounding; flag confounders, unverified citations, or weak experimental designs:
   ```bash
   python -m bioflow cosci review <project> H1 \
     --novelty 4 --plausibility 4.5 --testability 5 --grounding 4 \
     --verdict strong --strength "Matched across scRNA and bulk" \
     --weakness "Does not separate resident Kupffer cells from monocyte-derived macrophages" \
     --suggestion "Test spatial co-localization of SPP1+ Mac and HSC in Visium injury zones"
   ```

5. **Proximity Agent (`proximity`)**:
   ```bash
   python -m bioflow cosci proximity <project>
   ```
   Clusters hypotheses by shared genes, pathways, cell types, and mechanism tokens, and flags near-duplicates (`>= 0.65`) to preserve exploration diversity.

6. **Ranking / Tournament Agent (`rank`)**:
   - Get Swiss + cross-cluster matchups: `python -m bioflow cosci match <project> -n 4`.
   - Debate each pair head-to-head on mechanism, falsifiability, empirical support, and steering fit; record the winner (or `draw`) to update Elo ratings:
   ```bash
   python -m bioflow cosci debate <project> H1 H2 \
     --winner H1 \
     --rationale "H1 has direct pseudobulk + spatial support and concrete druggable receptor CD44, whereas H2 relies on unverified correlation." \
     --diff "H1 specifies ligand-receptor pair; H2 lacks causal readout"
   ```
   (For offline/reproducible baseline ranking from empirical checks + review scores, `python -m bioflow cosci auto-tournament <project>` is also available.)

7. **Evolution Agent (`evolve`)**:
   - Take the top-Elo hypotheses plus Reflection critiques and refine, combine, or pose a sharp contrasting hypothesis:
   ```bash
   python -m bioflow cosci evolve <project> H1 H3 --mode combine \
     --title "Zonation-gated SPP1+ Mac-HSC remodeling" \
     --statement "Pericentral hypoxia recruits monocyte-derived SPP1+ macrophages that activate peri-lesional HSCs [@key2025]."
   ```
   Re-run `cosci verify`, `cosci proximity`, and another round of `cosci debate`.

8. **Meta-Review Agent (`meta_review`)**:
   - Synthesize tournament dynamics, recurring weaknesses, blind spots, and next computational + wet-lab experiments:
   ```bash
   python -m bioflow cosci meta-review <project> --draft   # deterministic synthesis
   # or write a richer agent synthesis via --file <path>
   ```

## Promoting winners to BioFlow execution

- **Write predictions into `plan.yaml`**:
  ```bash
  python -m bioflow cosci promote <project> H1
  ```
  Adds testable predictions to `plan.yaml`'s `hypothesis:` list (checked automatically during `bioflow run` by `recipes.check_hypotheses`) and logs a decision.
- **Spawn a validation sub-topic**:
  ```bash
  python -m bioflow cosci spawn <project> H1 --note "Validate SPP1-CD44 spatial co-localization"
  ```
  Creates `<program>/topics/<slug>/` linked back to `co_scientist/hypotheses.json#H1`, reusing shared `data/processed/`.

## Quality bar

- Every literature citation in a hypothesis, review, debate, or meta-review must be a real `[@key]` in `literature/library.json` (verified via `bioflow refs add` / `refs verify`); never invent PMIDs or DOIs.
- Never alter empirical numbers, `padj`, or directions to rescue a favored hypothesis — if `cosci verify` marks a hypothesis `contradicted`, record it honestly in the tournament and Meta-Review.
- Respect all active human/wet-lab `steering_notes` in `workbench.yaml`, and mark them `addressed` once incorporated.
