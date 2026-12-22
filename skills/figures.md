---
name: figures
description: Plan, draw, compose and check publication figures; evolve the house style. Use whenever a figure is made or the user comments on how figures look.
---

# Figures

## 0. Result checks come first (`bioflow.gate`)
Every recipe passes its results through `gate.guard()` before the figure is drawn. It reads
the plan's sample sheet, the run summary and `results/tables/<dataset>/` and decides:

| Check | Block (no figure, dataset paused) | Warn (figure drawn, caveat in caption + report) |
|---|---|---|
| Multiple testing | DE or enrichment table without `padj`; `padj` = raw P; `padj` < P | `padj` not monotone in P (corrected in parts) |
| Unit of replication | sc/spatial DE without sample counts (cell-level test); more replicates than samples | several samples from one donor/animal |
| Sample size | a test with 1 replicate in a group | 2 replicates per group (exploratory) |
| Batch | batch = condition with a test and no answer yet (user may accept) | batch strongly tied to condition; batch not in the design |
| Plausibility | | > 50 % of tested genes significant; omics hits resting on imputed values; spatial clusters that follow condition |

A block is an `ask` decision (`<dataset>:gate:<check>`): "fixed, check again" (asked again if the
problem is still there), "go on and label the caveat" (soft blocks only), or "drop this dataset".
The verdict is in `results/gate/<dataset>.json` and on the notebook page (结果把关).
`python -m bioflow review gate <project>` re-checks from files. Never edit a table or a threshold to get
past the gate; fix the analysis.

## 1. Plan the story before drawing
For each main figure write one sentence: the claim the figure proves. Then list panels in
the order a reader needs them: context (what cells/regions exist) -> comparison (what
changes) -> evidence at the right unit (per-sample values) -> location or mechanism.
A panel that does not support the claim goes to the supplement.

## 2. Pick the right plot
| Question | Plot (`bioflow.plots`) | Plot data written by |
|---|---|---|
| What cell types are there? | `embedding(legend="on_data")` | leiden_marker_annotation (`umap`) |
| Are the labels justified? | `dotplot` | leiden_marker_annotation (`marker_dotplot`) |
| Does composition change? | `composition` | `umap` |
| Which genes change in a cell type? | `volcano` | pseudobulk_deseq2 (`volcano_<ct>`) |
| Is the change consistent across animals? | `sample_expression` (one dot per sample) | pseudobulk_deseq2 (`pseudobulk_<ct>`) |
| Where is it in tissue? | `spatial` | squidpy_spatial_stats (`spatial_clusters`) |
| Which clusters neighbour each other? | `heatmap(center=0)` | squidpy_spatial_stats (`nhood_enrichment_z`) |
| Do multiple signature scores differ across regions/groups? | `faceted_group_boxplot` | `plots.faceted_boxplot(adata, project, group_key=…, score_cols=[…])` (`<prefix>_scores`, `<prefix>_stats`) |
| How do gene programs unfold or bifurcate along pseudotime? | `branched_fate_heatmap` (`Pre-branch` center -> left/right fates) or pseudotime cascade heatmap (with top cell-state bar) | `bioflow/r/monocle_branched_heatmap.R` (`monocle` BEAM) / `monocle3` / `trajectory_slingshot_tradeseq` |
| How do individual key genes diverge across trajectory branches? | Embedding with principal curves + dual-branch smoothers (`plotSmoothers` / `plot_genes_branched_pseudotime`) | `trajectory_slingshot_tradeseq` / `monocle` |

Condition effects are always shown at the replicate level (`sample_expression`), never as
cell-level violins with P values.
Always use canonical literature and official-package plot paradigms (see `bioinfo-plot-atlas` skill); never invent collapsed 1D peak-time dot/dumbbell plots or collapse diverging branches onto one 1D axis with overlapping multi-program curves.

**Official plotting functions first (user rule).** When the package that produced a result has its own plot
for that readout, draw with it and pass it through `layout` / `save_figure`, so the style lock still applies:
`sc.pl.umap` / `dotplot` / `violin` / `embedding_density`, `sq.pl.spatial_scatter`, fgsea `plotEnrichment`,
tradeSeq `plotSmoothers`, CellChat `netVisual_*` and `netAnalysis_signalingRole_heatmap` (drawn by
`cellchat_v2_ccc` with `palette_lock.json` colours). Draw with `bioflow.plots` only where no official plot
exists, and say so in the script. Hand-set axis ranges or hidden points that change what a panel shows are
changes to the result, not styling.

## 3. Compose
```python
from bioflow import plots
from bioflow.figures import layout, save_figure
fig, ax = layout("AAABBBCC;DDDEEEFF", width="double", height_mm=135)   # single | one_and_half | double
plots.embedding(proj, ax=ax["A"], legend="on_data")
...
save_figure(fig, proj / "results/figures/Figure1")   # letters a, b, c placed and aligned here
```
One character per panel, `;` between rows, `.` for empty space. Repeat a character to make
a panel wider. Keep height <= 247 mm.

**Proportions first (user rule, 2026-12-10).** Never stretch or squash a panel to make a row flush.
Give each panel its natural shape with `aspects` (data-area width / height) and the room its labels,
legend or colorbar need with `extra_mm`; `layout` then sizes each row from its panels, leaves a short
row's right side empty and locks every axes with `set_box_aspect`. The figure height is computed.
```python
fig, ax = layout("ABC;DEF", aspects={"A": 1.2, "B": 1.4, "C": 1.4, "D": 1, "E": 1, "F": 1},
                 extra_mm={"B": (26, 24), "E": (24, 26)}, max_row_mm=45)
```
Typical aspects: PCA, UMAP, heatmaps, outlier maps 1.0; per-sample bars or boxes about 0.14 x samples
(1.0 to 2.4); volcano 1.0-1.2; dot plots by their grid. `recipes_bulk.bulk_qc_figure` is the example.

## 4. Check, look, fix
`save_figure` writes `<name>.check.json`. Fix every issue (text overlap, small fonts,
off-palette colors, grayscale collisions, width, panel letters) and re-save.
Then open the PNG and look at it: the check cannot judge balance or empty space.

For a main figure, treat the first complete version as a draft: have a fresh reviewer that did not draw it (a
subagent or a new session) critique it like a picky referee (claim vs panel, unit of replication, labels,
truthful axes, what looks hand-made), fix the worst points, and stop after two rounds. End by telling the user
what is still weak or unchecked.
Typical fixes: change the mosaic or height, shorten labels, move legends with `legend="on_data"`.

What the user checks when looking (see LESSONS.md):
- Points: dense layers are small and slightly translucent, not blobs; labelled points stay findable.
- Space: panels sit close; no large gaps inside a row. White space at the end of a short row is
  fine: each panel keeps its own proportions (`aspects`) rather than being stretched to fill the row.
- Dot plots: dashed guides between rows and marker blocks.
- Labels: every data label sits near its point (leader line only when moved), none overlap.

## 5. Evolve the style
All look-and-feel lives in `style.json`. **Never modify `style.json`, `styles/`, palettes, colormaps, or typography without presenting the proposed change for user review and approval first.** When the user likes or dislikes something
("make it look like this Nature figure", "colors too dark") or approves a proposed style change:
1. Change only `style.json` (palette, sizes, spacing). Never hard-code in plotting code.
2. Bump `version` and add a `changelog` line saying what changed and why.
3. Re-run the plots on the toy project (notebook 01) or affected figures and show before/after for user confirmation.
4. If the user confirms, record the preference in `LESSONS.md`.
Projects that already have `palette_lock.json` keep their colors; call
`palette_lock(..., refresh=True)` only if the user wants the old project restyled.
Colour presets (`styles/*.json`: `ocean`, `terracotta`, `okabe_ito` colour-blind safe; same typography,
only palettes differ, added at the user's request 2026-12-10): `bioflow report fig style` lists them,
`bioflow report fig style <project> <name>` picks one for a project (`default` resets) and `bioflow report fig redraw
<project>` applies it from `plot_data/` with no recompute. `palette_lock.json` stays in default-style terms
and each locked colour moves to the same slot of the preset; hand-picked colours stay.
When adapting a palette from a paper figure, keep the first 8 categorical colors at a
luminance gap >= 0.03 (the check enforces it per panel).

## 6. Visual review, annotations and versions
Every `save_figure` into `results/figures/` automatically archives an immutable snapshot in
`results/figures/review/<stem>/versions/v001.png` (plus `.check.json` and `.caption.md`).
In the project notebook (`#/p/<topic>/fig/<stem>`), the user can drag boxes over specific
regions (saved to `comments.json`), inspect `plot_data`, lineage, and checks, compare
versions side-by-side or with a curtain slider, and request a revision:
1. Read open annotations and spatial coordinates: `python -m bioflow report fig comments <project> [figure]`.
2. Fix the layout/plotting script or `style.json` / `palette_lock.json` and redraw from
   `results/figures/plot_data/` without recomputing (`python -m bioflow report fig redraw <project>`).
3. Record the new version and close addressed comments:
   `python -m bioflow report fig save <project> <figure> --done c1,c2 --reply c1="..." --note "..."`.
