# Lessons learned

Agents read this file before starting any topic. After each project, append only
lessons the user has confirmed, newest first, one bullet each, with the project and date.
Format: `- [YYYY-MM-DD · project] lesson. Why: ... Applies to: ... Source: <run id | file:line | DOI>. Verified: YYYY-MM-DD.`
Lessons arrive through `learn/inbox/` (`learn propose-lesson`); accepting one writes `Source` and `Verified`.
A lesson that new evidence contradicts is replaced (`--supersedes`), not edited; the old line goes to
`learn/retired_lessons.md`.

**Keep it under 30 entries.** When it reaches 30, promote and prune (with the user's OK):
a general workflow rule moves into `AGENTS.md` or a `skills/` file; a method-specific pitfall
moves into that card's `when_not_to_use` or `pitfalls`; outdated or duplicated lessons move to
`learn/retired_lessons.md`. Note each promotion in the commit message.

- [2026-11-28 · IR liver GSE315482] Dense scatter (UMAP, volcano) uses small, slightly translucent points; never big blobs. Why: the user reviewed Figure 1 and asked for finer texture. Applies to: every scatter; keep `point_size(n, ax)` and `point_alpha(n)` from style.json, and outline only the labelled points.
- [2026-11-28 · IR liver GSE315482] Dot plots get dashed guides: horizontal between groups, vertical between each group's marker block. Why: the user asked for it so the marker diagonal reads at a glance. Applies to: `plots.dotplot(grid=True)`; the plot data carries `marker_of`.
- [2026-11-28 · IR liver GSE315482] Panels in a row are wide and close together; a wide panel with long labels (dot plot) gets its own row so it does not squeeze the others. Why: the user found the panels too narrow and far apart. Applies to: `layout(rows="independent")`, the default; after saving, look for empty gaps and fix the mosaic or width ratios.
- [2026-11-28 · IR liver GSE315482] Colors are changed only in `style.json` (all projects) or the project's `palette_lock.json` (one project), then figures are redrawn from plot_data without recomputing. Why: the user wants to adjust colors later easily. Applies to: every figure; never set colors in plotting code.
