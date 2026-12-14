"""Standard figures drawn ONLY from plot_data CSVs (never from AnnData).

Every function takes `ax=None`:
- ax=None: draw a stand-alone figure, save PDF+PNG with the automatic check, return paths.
- ax given: draw into that panel of a layout() figure and return the Axes.

Colors for categories come from the project's palette_lock.json, so a cell type or
condition has the same color in every figure. Restyle by editing style.json and re-running.
"""
from __future__ import annotations

import re
from pathlib import Path

import matplotlib.patheffects as pe
from matplotlib.colors import to_rgba as mpl_colors_to_rgba
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .figures import (apply_style, cmap, fig_size, gene_label, load_plot_data, lock, palette,
                      palette_lock, point_alpha, point_size, root_figure, save_figure,
                      _luminance)


def _start(ax, width="single", height_mm=60):
    apply_style()
    if ax is not None:
        return root_figure(ax), ax, False
    fig, ax = plt.subplots(figsize=fig_size(width, height_mm), layout="constrained")
    return fig, ax, True


def _split_panel(ax, nrows: int, ncols: int, width="double", height_mm=65,
                 width_ratios=None, height_ratios=None):
    apply_style()
    if ax is None:
        fig = plt.figure(figsize=fig_size(width, height_mm), layout="constrained")
        gs = fig.add_gridspec(nrows, ncols, width_ratios=width_ratios, height_ratios=height_ratios)
        axes = [fig.add_subplot(gs[r, c]) for r in range(nrows) for c in range(ncols)]
        return fig, axes, True
    fig = root_figure(ax)
    parent = ax.figure
    spec = ax.get_subplotspec()
    letter_axes = getattr(fig, "_bioflow_letter_axes", None)
    idx = letter_axes.index(ax) if letter_axes and ax in letter_axes else None
    ax.remove()
    gs = spec.subgridspec(nrows, ncols, width_ratios=width_ratios, height_ratios=height_ratios)
    axes = [parent.add_subplot(gs[r, c]) for r in range(nrows) for c in range(ncols)]
    if idx is not None:
        letter_axes[idx] = axes[0]
    return fig, axes, False


def _matrix_df(df: pd.DataFrame) -> pd.DataFrame:
    if len(df.columns) > 1 and not pd.api.types.is_numeric_dtype(df.iloc[:, 0]):
        df = df.set_index(df.columns[0]).rename_axis(None)
    return df


def _finish(fig, ax, own, project, name):
    if not own:
        return ax
    out = save_figure(fig, Path(project) / "results" / "figures" / name)
    plt.close(fig)
    return out


def _ref_line(ax, orientation, value):
    ln = lock()["lines"]
    kw = dict(lw=ln["reference_line_pt"], ls=(0, (3, 2)), color=ln["reference_line_color"], zorder=0)
    (ax.axvline if orientation == "v" else ax.axhline)(value, **kw)


def _legend_right(ax, **kw):
    ax.legend(loc="center left", bbox_to_anchor=(1.0, 0.5), markerscale=kw.pop("markerscale", 2.5),
              **kw)


def _place_labels(ax, items, fontsize, pad_px=2.0, leader=True, center_first=False):
    """Place text labels near their points without overlapping each other, the legend or
    the axes edge.

    items: [(x, y, text)] in data coordinates, most important first. Greedy search over
    offsets around each point; a thin leader line is drawn when a label had to move away.
    Placement runs at save time (figures.save_figure), after the layout is final, because
    constrained layout still resizes panels while other panels are added.
    """
    fig = root_figure(ax)
    jobs = fig.__dict__.setdefault("_bioflow_deferred", [])
    jobs.append(lambda: _place_labels_now(ax, items, fontsize, pad_px, leader, center_first))


def _place_labels_now(ax, items, fontsize, pad_px, leader, center_first):
    fig = root_figure(ax)
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    box = ax.get_window_extent(r)
    placed = []
    leg = ax.get_legend()
    if leg is not None:
        b = leg.get_window_extent(r)
        placed.append((b.x0, b.y0, b.x1, b.y1))
    for t in ax.texts:  # fixed annotations (e.g. the volcano's corner counts) are obstacles too
        if getattr(t, "_bioflow_keepout", False):
            b = t.get_window_extent(r)
            placed.append((b.x0, b.y0, b.x1, b.y1))
    dot = 4.0 * fig.dpi / 72  # labelled points stay visible: no label may cover one
    for x, y, _ in items:
        qx, qy = ax.transData.transform((x, y))
        placed.append((qx - dot, qy - dot, qx + dot, qy + dot))
    dirs = ((0, 1), (1, 0), (-1, 0), (1, 1), (-1, 1), (0, -1), (1, -1), (-1, -1))
    steps = ([(0, 0)] if center_first or not leader else []) + [
        (dx * k, dy * k) for k in (0.6, 1, 1.5, 2, 3, 4, 6, 8) for dx, dy in dirs]
    for x, y, text in items:
        px, py = ax.transData.transform((x, y))
        t = ax.text(x, y, text, fontsize=fontsize, ha="center", va="center", zorder=5,
                    path_effects=[pe.withStroke(linewidth=1.6, foreground="white")])
        w, h = (lambda b: (b.width, b.height))(t.get_window_extent(r))
        best = None
        for dx, dy in steps:  # nearest free spot wins, so labels stay close to their points
            cx = min(max(px + dx * (w * 0.55 + 3), box.x0 + w / 2 + pad_px), box.x1 - w / 2 - pad_px)
            cy = min(max(py + dy * (h + 1), box.y0 + h / 2 + pad_px), box.y1 - h / 2 - pad_px)
            ox, oy = cx - px, cy - py  # shifted back inside the panel near its edges
            b = (cx - w / 2 - pad_px, cy - h / 2 - pad_px, cx + w / 2 + pad_px, cy + h / 2 + pad_px)
            inside = b[0] >= box.x0 and b[2] <= box.x1 and b[1] >= box.y0 and b[3] <= box.y1
            free = all(b[2] < o[0] or b[0] > o[2] or b[3] < o[1] or b[1] > o[3] for o in placed)
            d = (ox ** 2 + oy ** 2) ** 0.5
            if inside and free and (best is None or d < best[4] - 1e-6):
                best = (cx, cy, b, d > 1.6 * h, d)
        if best is None:
            t.remove()
            continue
        cx, cy, b, moved, _ = best
        t.set_position(ax.transData.inverted().transform((cx, cy)))
        placed.append(b)
        if moved and leader:
            ax.annotate("", (x, y), xytext=ax.transData.inverted().transform((cx, cy)),
                        arrowprops=dict(arrowstyle="-", lw=lock()["lines"]["reference_line_pt"],
                                        color=lock()["lines"]["reference_line_color"], shrinkA=4, shrinkB=1))
    return placed


def embedding(project, data="umap", color="cell_type", x="UMAP1", y="UMAP2", ax=None,
              name=None, legend="right", title=None):
    """UMAP/tSNE colored by a category. legend: 'right', 'on_data' (labels at centroids) or None."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 65)
    cats = sorted(df[color].astype(str).unique())
    pal = palette_lock(project, color, cats)
    s = point_size(len(df), ax)
    order = np.random.default_rng(0).permutation(len(df))  # no category drawn entirely on top
    d = df.iloc[order]
    ax.scatter(d[x], d[y], s=s, c=[pal[str(v)] for v in d[color]], linewidths=0,
               alpha=point_alpha(len(df)), rasterized=len(df) > 5000)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.set_aspect("equal", adjustable="datalim")
    if legend == "on_data":
        counts = df[color].astype(str).value_counts()
        items = [(*df.loc[df[color].astype(str) == c, [x, y]].median(), c) for c in counts.index]
        _place_labels(ax, items, lock()["fonts"]["size_pt"]["annotation"], center_first=True)
        ax._bioflow_direct_labels = True
    elif legend == "right":
        for c in cats:
            ax.scatter([], [], s=12, color=pal[c], label=c, linewidths=0)
        _legend_right(ax, markerscale=1)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or f"{data}_{color}")


def dotplot(project, data="marker_dotplot", ax=None, name=None, group="cell_type", gene="gene",
            mean="mean_expr", frac="frac_expr", max_size=40, grid=True):
    """Marker dot plot: color = scaled mean expression, size = fraction of cells expressing.

    grid=True draws dashed reference lines between rows (groups) and between the gene
    blocks of each group (column 'marker_of' if present, else the group where each gene
    is highest), so the diagonal of markers reads at a glance."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 55)
    groups = list(dict.fromkeys(df[group].astype(str)))
    genes = list(dict.fromkeys(df[gene].astype(str)))
    df = df.assign(_g=df[group].astype(str), _x=df[gene].astype(str))
    df["_scaled"] = df.groupby("_x")[mean].transform(lambda v: (v - v.min()) / (v.max() - v.min() + 1e-9))
    xi = {g: i for i, g in enumerate(genes)}
    yi = {g: i for i, g in enumerate(groups)}
    shown = df[df[frac].fillna(0) > 0]
    ax._bioflow_continuous = True
    sc_ = ax.scatter(shown["_x"].map(xi), shown["_g"].map(yi),
                     s=shown[frac].clip(0, 1) * max_size,
                     c=shown["_scaled"], cmap=cmap("dotplot"), vmin=0, vmax=1,
                     edgecolors="none", linewidths=0)
    if grid:
        ln = lock()["lines"]
        kw = dict(lw=ln["reference_line_pt"], ls=(0, (3, 2)), color=ln["reference_line_color"], zorder=0)
        if "marker_of" in df:
            owner = df.drop_duplicates("_x").set_index("_x")["marker_of"].astype(str)
        else:
            owner = df.loc[df.groupby("_x")[mean].idxmax()].set_index("_x")["_g"]
        blocks = [owner.get(g) for g in genes]
        for i in range(1, len(genes)):
            if blocks[i] != blocks[i - 1]:
                ax.axvline(i - 0.5, **kw)
        for j in range(1, len(groups)):
            ax.axhline(j - 0.5, **kw)
    ax.set_xticks(range(len(genes)), [gene_label(g) for g in genes], rotation=90)
    ax.set_yticks(range(len(groups)), groups)
    ax.set_xlim(-0.6, len(genes) - 0.4)
    ax.set_ylim(len(groups) - 0.5, -0.5)
    ax.spines[["left", "bottom"]].set_visible(False)
    ax.tick_params(length=0)
    cb = ax.figure.colorbar(sc_, ax=ax, shrink=0.45, aspect=8, pad=0.02, anchor=(0, 1.0),
                            ticks=[0, 0.5, 1])
    cb.set_label("Scaled\nmean", labelpad=2)
    cb.outline.set_linewidth(0.4)
    for f in (0.25, 0.5, 1.0):
        ax.scatter([], [], s=f * max_size, color="#6E6E6E", edgecolors="none", linewidths=0,
                   label=f"{int(f * 100)}%", gid="neutral")
    ax.legend(title="Expressing", loc="lower left", bbox_to_anchor=(1.02, 0.0), labelspacing=0.5,
              alignment="left")
    return _finish(fig, ax, own, project, name or data)


def composition(project, data="umap", group="sample", color="cell_type", by="condition", ax=None,
                name=None, weight=None, ylabel=None):
    """Stacked bars of category proportions per sample, samples ordered by condition.

    weight=None counts rows (one row per cell); weight='fraction' uses precomputed fractions
    (e.g. bulk deconvolution, one row per sample x cell type)."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 55)
    if weight:
        tab = df.pivot_table(index=group, columns=color, values=weight, aggfunc="sum").fillna(0)
        tab = tab.div(tab.sum(axis=1), axis=0)
    else:
        tab = pd.crosstab(df[group], df[color], normalize="index")
    if by in df:
        cond = df.groupby(group)[by].first()
        tab = tab.loc[cond.sort_values(kind="stable").index]
    cats = sorted(tab.columns.astype(str))
    pal = palette_lock(project, color, cats)
    bottom = np.zeros(len(tab))
    for c in cats:
        ax.bar(range(len(tab)), tab[c].values, bottom=bottom, color=pal[c], width=0.8, label=c,
               linewidth=0)
        bottom += tab[c].values
    ax.set_xticks(range(len(tab)), tab.index, rotation=90)
    ax.set_ylabel(ylabel or ("Estimated fraction" if weight else "Fraction of cells"))
    ax.set_ylim(0, 1)
    ax.set_yticks([0, 0.5, 1])
    ax.spines["bottom"].set_visible(False)
    ax.tick_params(axis="x", length=0)
    if by in df:
        cpal = palette_lock(project, by, sorted(df[by].astype(str).unique()))
        for i, s in enumerate(tab.index):
            ax.add_patch(plt.Rectangle((i - 0.4, 1.03), 0.8, 0.04, color=cpal[str(cond[s])],
                                       transform=ax.get_xaxis_transform(), clip_on=False, linewidth=0))
    _legend_right(ax, markerscale=1)
    return _finish(fig, ax, own, project, name or f"composition_{color}")


def volcano(project, data, lfc=1.0, padj=0.05, label_top=6, ax=None, name=None, title=None, italic=True):
    df = load_plot_data(project, data).dropna(subset=["log2FoldChange", "padj"])
    fig, ax, own = _start(ax, "single", 60)
    df["nlp"] = -np.log10(df["padj"].clip(lower=1e-300))
    up = (df.log2FoldChange >= lfc) & (df.padj < padj)
    down = (df.log2FoldChange <= -lfc) & (df.padj < padj)
    pal = palette_lock(project, "regulation", ["Up", "Down", "NS"])
    # genes are many and mostly overlapping: small points, NS lighter and drawn first
    s = min(max(point_size(len(df), ax) * 3, 1.5), 4.0)
    for mask, lab in ((~(up | down), "NS"), (down, "Down"), (up, "Up")):
        ax.scatter(df.loc[mask, "log2FoldChange"], df.loc[mask, "nlp"], s=s, linewidths=0,
                   color=pal[lab], alpha=0.6 if lab == "NS" else 0.9,
                   rasterized=len(df) > 5000)
    lim = max(abs(df.log2FoldChange).max(), lfc) * 1.18
    y_top = df["nlp"].max() * 1.22 + 0.1  # headroom for the corner counts
    # the up and down zones as a faint wash of their colour (behind the points), counts in the top corners
    ax.axvspan(lfc, lim, color=pal["Up"], alpha=0.07, lw=0, zorder=0)
    ax.axvspan(-lim, -lfc, color=pal["Down"], alpha=0.07, lw=0, zorder=0)
    fs = lock()["fonts"]["size_pt"]["annotation"]
    for xx, ha, txt, col in ((0.03, "left", f"{int(down.sum())} down", pal["Down"]),
                             (0.97, "right", f"{int(up.sum())} up", pal["Up"])):
        ax.text(xx, 0.97, txt, transform=ax.transAxes, ha=ha, va="top", color=col, fontsize=fs)._bioflow_keepout = True
    _ref_line(ax, "v", lfc)
    _ref_line(ax, "v", -lfc)
    _ref_line(ax, "h", -np.log10(padj))
    ax.set_xlim(-lim, lim)
    ax.set_ylim(-0.035 * y_top, y_top)
    top = pd.concat([df[up].nlargest(label_top - label_top // 2, "nlp"),
                     df[down].nlargest(label_top // 2, "nlp")]).sort_values("nlp", ascending=False)
    for lab in ("Up", "Down"):  # labelled genes: slightly larger, outlined, so they stay findable
        t = top[(top.log2FoldChange > 0) == (lab == "Up")]
        ax.scatter(t["log2FoldChange"], t["nlp"], s=s * 2.5, color=pal[lab], edgecolors="black",
                   linewidths=lock()["lines"]["min_width_pt"] + 0.05, zorder=4)
    _place_labels(ax, [(r["log2FoldChange"], r["nlp"], gene_label(r["gene"]) if italic else str(r["gene"]))
                       for _, r in top.iterrows()],
                  lock()["fonts"]["size_pt"]["annotation"])
    ax.set_xlabel(r"log$_2$ fold change")
    ax.set_ylabel(r"$-$log$_{10}$ adjusted $P$")
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data)


def sample_expression(project, data, genes=None, condition="condition", ax=None, name=None,
                      value="log_cpm", ylabel=r"log$_2$ CPM (pseudobulk)", italic=True):
    """Per-sample pseudobulk expression: box + one dot per biological replicate.

    Shows the statistical unit honestly (n = samples, not cells)."""
    df = load_plot_data(project, data)
    if genes is not None:
        df = df[df["gene"].isin(genes)]
    genes = list(dict.fromkeys(df["gene"]))
    fig, ax, own = _start(ax, "single", 55)
    conds = list(dict.fromkeys(df.sort_values(condition, key=lambda c: c.ne(c.iloc[0]))[condition].astype(str)))
    ref = [c for c in conds if c in lock()["palettes"]["condition"] and c in ("Sham", "Control", "WT")]
    conds = ref + [c for c in conds if c not in ref]
    pal = palette_lock(project, condition, conds)
    width = 0.8 / len(conds)
    rng = np.random.default_rng(0)
    for gi, g in enumerate(genes):
        for ci, c in enumerate(conds):
            v = df[(df["gene"] == g) & (df[condition].astype(str) == c)][value].values
            x = gi - 0.4 + width * (ci + 0.5)
            ax.boxplot([v], positions=[x], widths=width * 0.8, showfliers=False, patch_artist=True,
                       boxprops=dict(facecolor="none", edgecolor="black", linewidth=0.6),
                       medianprops=dict(color="black", linewidth=0.8),
                       whiskerprops=dict(linewidth=0.6), capprops=dict(linewidth=0.6))
            ax.scatter(x + rng.uniform(-width * 0.18, width * 0.18, len(v)), v,
                       s=lock()["markers"]["strip_size"], color=pal[c], linewidths=0, zorder=3,
                       label=c if gi == 0 else None)
    ax.set_xticks(range(len(genes)), [gene_label(g) if italic else g for g in genes])
    ax.set_xlim(-0.6, len(genes) - 0.4)
    ax.set_ylabel(ylabel)
    n = df.groupby(condition)["sample"].nunique() if "sample" in df else None
    labels = [f"{c} (n = {n[c]})" if n is not None else c for c in conds]
    handles = [plt.Line2D([], [], ls="", marker="o", ms=3.5, color=pal[c]) for c in conds]
    ax.legend(handles, labels, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=len(conds),
              borderaxespad=0.2)
    return _finish(fig, ax, own, project, name or f"{data}_box")


def spatial(project, data="spatial_clusters", color="leiden", ax=None, name=None, title=None,
            spot="auto", where=None, legend=True, palette_key=None):
    """Spatial map colored by a category.

    spot='auto': spot-based data (<= 20,000 spots, e.g. Visium) is drawn as hexagons sized in
    data units from the spot spacing, so spots tile correctly at any panel size; cell-level
    data is drawn as small points. where={"sample": "S1"} draws one section of a multi-section
    table; colors stay locked across sections."""
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import RegularPolygon
    from scipy.spatial import cKDTree

    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 65)
    continuous = pd.api.types.is_float_dtype(df[color])
    if continuous:  # a score: shared colour scale across sections (robust 1-99 % range)
        import matplotlib as mpl
        lo, hi = np.nanpercentile(df[color], [1, 99])
        norm = mpl.colors.Normalize(lo, hi)
        cm = mpl.colormaps[cmap("sequential")]
    else:
        cats = sorted(df[color].astype(str).unique())
        pal = palette_lock(project, palette_key or color, cats)
    for k, v in (where or {}).items():
        df = df[df[k].astype(str) == str(v)]
    xy = df[["x", "y"]].to_numpy(float)
    colors = cm(norm(df[color].to_numpy(float))) if continuous else [pal[str(v)] for v in df[color]]
    ax._bioflow_continuous = continuous
    if spot == "hex" or (spot == "auto" and len(df) <= 20000):
        d, _ = cKDTree(xy).query(xy, k=2)
        spacing = float(np.median(d[:, 1]))
        hexes = [RegularPolygon(p, 6, radius=spacing / np.sqrt(3) * 0.98) for p in xy]
        ax.add_collection(PatchCollection(hexes, facecolors=colors, linewidths=0))
        ax.set_xlim(xy[:, 0].min() - spacing, xy[:, 0].max() + spacing)
        ax.set_ylim(xy[:, 1].min() - spacing, xy[:, 1].max() + spacing)
        marker = "h"
    else:
        ax.scatter(xy[:, 0], xy[:, 1], s=point_size(len(df), ax), c=colors, linewidths=0,
                   alpha=point_alpha(len(df)), rasterized=len(df) > 5000)
        marker = "o"
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.axis("off")
    if legend and continuous:
        import matplotlib as mpl
        cb = fig.colorbar(mpl.cm.ScalarMappable(norm=norm, cmap=cm), ax=ax, fraction=0.04, pad=0.02)
        cb.set_label(legend if isinstance(legend, str) else color)
        cb.outline.set_visible(False)
    elif legend:
        for c in cats:
            ax.scatter([], [], s=14, color=pal[c], label=c, marker=marker, linewidths=0)
        _legend_right(ax, markerscale=1)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or f"{data}_{color}".replace("/", "_"))


def heatmap(project, data, ax=None, name=None, center=0.0, label="z-score", annotate=False,
            annot=None, annot_data=None, annot_key="sample", kind=None, transpose=False, italic_cols=False,
            pretty_names=False, show_cols=True, title=None, show_rows=True):
    """Matrix heatmap (rows x columns from the CSV). Strict 1:1 square cells and style.json diverging palette.
    annot="condition" (with annot_data, a plot-data table that has annot_key and that column) draws a
    colour strip above the columns, coloured from the project's palette lock. show_cols=False hides the
    column names (e.g. sample ids beside a condition strip); with a title the strip's key goes below."""
    df = _matrix_df(load_plot_data(project, data))
    if transpose:  # e.g. genes x samples stored, drawn samples x genes (a wide panel; strip on the rows)
        df = df.T
    if pretty_names:  # MSigDB-style names (HALLMARK_TNFA_SIGNALING_VIA_NFKB) -> "TNFA signaling via NFKB"
        nice = lambda t: _pretty_term(t) if str(t).isupper() and len(str(t)) > 3 else str(t)  # noqa: E731
        df = df.rename(index=nice, columns=nice)
    fig, ax, own = _start(ax, "single", 55)
    vals = df.apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    kind = kind or "diverging"
    cm = plt.get_cmap(cmap(kind.removesuffix("_r")))
    if kind.endswith("_r"):  # e.g. distances: small (similar) = strongest colour
        cm = cm.reversed()
    cm = cm.with_extremes(bad=lock()["palettes"].get("empty_group", "#EFEFEF"))
    border = lock()["palettes"].get("grid_border", "#FFFFFF")
    if center is not None:
        lim = float(np.nanmax(np.abs(vals - center))) if np.isfinite(vals).any() else 1.0
        lim = max(lim, 1e-12)
        vmin, vmax = center - lim, center + lim
    elif np.isfinite(vals).any():
        vmin, vmax = float(np.nanmin(vals)), float(np.nanmax(vals))
        if vmax <= vmin:
            vmin, vmax = vmin - 0.5, vmax + 0.5
    else:
        vmin, vmax = 0.0, 1.0
    ax._bioflow_continuous = True
    mesh = ax.pcolormesh(np.ma.masked_invalid(vals), cmap=cm, vmin=vmin, vmax=vmax,
                         edgecolors=border, linewidth=0.5)
    ax.set_aspect("equal")
    ax.invert_yaxis()
    if show_cols:
        import textwrap
        cols = [gene_label(c) for c in df.columns.astype(str)] if italic_cols else \
            ["\n".join(textwrap.wrap(c, 22)) if len(c) > 26 else c for c in df.columns.astype(str)]
        ax.set_xticks(np.arange(df.shape[1]) + 0.5, cols, rotation=90)
    else:
        ax.set_xticks([])
    if show_rows:
        ax.set_yticks(np.arange(df.shape[0]) + 0.5, df.index.astype(str))
    else:
        ax.set_yticks([])
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    if annot and annot_data is not None:
        meta = load_plot_data(project, annot_data) if isinstance(annot_data, str) else annot_data
        grp = meta.set_index(meta[annot_key].astype(str))[annot].astype(str)
        cats = list(dict.fromkeys(grp))
        pal = palette_lock(project, annot, cats)
        if transpose:
            for i, row in enumerate(df.index.astype(str)):
                if row in grp:
                    ax.add_patch(plt.Rectangle((-0.62, i + 0.06), 0.42, 0.88, color=pal[grp[row]], clip_on=False,
                                               linewidth=0))
            ax.set_xlim(-0.7, df.shape[1])
        else:
            for j, col in enumerate(df.columns.astype(str)):
                if col in grp:
                    ax.add_patch(plt.Rectangle((j + 0.06, -0.62), 0.88, 0.42, color=pal[grp[col]], clip_on=False,
                                               linewidth=0))
            ax.set_ylim(df.shape[0], -0.7)
        for c in cats:
            ax.scatter([], [], marker="s", s=25, color=pal[c], label=c)
        below = bool(title) and not show_cols and not transpose
        ax.legend(loc="upper left" if below else "lower left", bbox_to_anchor=(0, -0.02) if below else (0, 1.0),
                  ncol=len(cats), frameon=False, handletextpad=0.2, columnspacing=0.8, borderaxespad=0.1)
    if title:
        ax.set_title(title)
    cb = ax.figure.colorbar(mesh, ax=ax, shrink=0.6, aspect=10, pad=0.03)
    cb.set_label(label, labelpad=2)
    cb.outline.set_linewidth(0.4)
    return _finish(fig, ax, own, project, name or data)


SHAPES = ("o", "s", "^", "D", "v", "P", "X", "<", ">", "h")


def pca(project, data="pca", color="condition", label="sample", ax=None, name=None, title=None, shape=None,
        x=None, y=None, legend=True):
    """Samples in PC1/PC2 (axis titles carry the % variance), one labelled dot per biological sample.
    shape= a second column (batch, donor) drawn as marker shapes, so both groupings show at once."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 60)
    x = x or next(c for c in df.columns if c.startswith("PC1"))  # x= / y= for UMAP or t-SNE coordinates
    y = y or next(c for c in df.columns if c.startswith("PC2"))
    cats = list(dict.fromkeys(df[color].astype(str)))
    pal = palette_lock(project, color, cats)
    ms = lock()["markers"]["strip_size"] * 2.2
    shapes = {}
    if shape and shape in df and df[shape].nunique() <= len(SHAPES):
        shapes = {v: SHAPES[i] for i, v in enumerate(dict.fromkeys(df[shape].astype(str)))}
    for c in cats:
        d = df[df[color].astype(str) == c]
        if shapes:
            for v, m in shapes.items():
                dd = d[d[shape].astype(str) == v]
                ax.scatter(dd[x], dd[y], s=ms, color=pal[c], marker=m, linewidths=0.4, edgecolors="white", zorder=3)
            ax.scatter([], [], s=ms, color=pal[c], marker="o", label=c)
        else:
            ax.scatter(d[x], d[y], s=ms, color=pal[c], linewidths=0.4, edgecolors="white", label=c, zorder=3)
    if shapes:
        na = lock()["palettes"]["na"]
        ax.scatter([], [], s=0, label=shape)
        for v, m in shapes.items():
            ax.scatter([], [], s=ms, color=na, marker=m, label=v)
    if label and label in df and len(df) <= 12:  # more labels than that only hide the points
        _place_labels(ax, [(r[x], r[y], str(r[label])) for _, r in df.iterrows()],
                      lock()["fonts"]["size_pt"]["annotation"])
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    pad = lambda v: (v.max() - v.min()) * 0.15 + 1e-9  # noqa: E731
    ax.set_xlim(df[x].min() - pad(df[x]), df[x].max() + pad(df[x]))
    ax.set_ylim(df[y].min() - pad(df[y]), df[y].max() + pad(df[y]))
    if legend:
        _legend_right(ax, markerscale=1)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or f"{data}_{color}".replace("/", "_"))


def enrichment(project, data, ax=None, name=None, title=None, term="term", score="score", padj="padj",
               top=10, alpha=0.05, xlabel="Score", pretty=False, legend=True):
    """Horizontal bars of signed enrichment / activity scores, top terms by padj.

    Bars use the 'regulation' palette (Up / Down; non-significant terms in NS grey);
    term names lose a leading HALLMARK_ prefix."""
    df = load_plot_data(project, data).head(top)
    df = df.iloc[np.argsort(df[score].values)]
    fig, ax, own = _start(ax, "single", 55)
    pal = palette_lock(project, "regulation", ["Up", "Down", "NS"])
    cols = [pal["NS"] if p >= alpha else pal["Up"] if v > 0 else pal["Down"]
            for v, p in zip(df[score], df[padj])]
    ax.barh(range(len(df)), df[score], color=cols, height=0.7, linewidth=0)
    names = [_pretty_term(t) if pretty or str(t).startswith("HALLMARK_") or ("_" in str(t) and str(t).isupper())
             else str(t) for t in df[term]]
    ax.set_yticks(range(len(df)), names)
    ax.axvline(0, color=lock()["lines"]["reference_line_color"], lw=lock()["lines"]["reference_line_pt"])
    ax.set_xlabel(xlabel)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, color=pal[k]) for k in ("Up", "Down", "NS")]
    if legend:  # outside the bars, so long bars never run under the legend
        ax.legend(handles, ["Up", "Down", f"padj ≥ {alpha}"], loc="center left", bbox_to_anchor=(1.02, 0.5),
                  handlelength=0.8, frameon=False)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data.replace("/", "_"))


def ora_dotplot(project, data, ax=None, name=None, title=None, x="gene_ratio", size="overlap", padj="padj",
                top=8, wrap=34, max_size=60):
    """Over-representation dot plot (clusterProfiler/enrichplot style): one row per term, x = gene ratio
    (hits in the term / hits tested), dot size = overlapping genes, colour = -log10 padj. With up and down
    hits tested apart (direction column) the up terms sit above the down terms, split by a dashed line and
    labelled in the regulation colours."""
    import textwrap
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 60)
    pal = palette_lock(project, "regulation", ["Up", "Down", "NS"])
    dirs = [d for d in ("up", "down", "all") if "direction" in df and (df["direction"] == d).any()] or ["all"]
    blocks = []
    for d in dirs:
        sub = df[df["direction"] == d] if "direction" in df else df
        blocks.append((d, sub.sort_values(padj, kind="stable").head(top)))
    rows, labels, starts = [], [], []   # display order, top to bottom: each block by padj
    for d, sub in blocks:
        starts.append((d, len(rows), len(sub)))
        for _, r in sub.iterrows():
            t = str(r.get("description", r.get("term", "")))
            t = _pretty_term(t) if t.isupper() and "_" in t else t[:1].upper() + t[1:]
            rows.append(r)
            labels.append(textwrap.shorten(t, width=wrap, placeholder="…"))
    n = len(rows)
    ys = np.arange(n)[::-1].astype(float)   # row i is drawn at y = n - 1 - i
    d_all = pd.DataFrame(rows).reset_index(drop=True)
    yv = ys
    nl = -np.log10(np.clip(d_all[padj].to_numpy(dtype=float), 1e-300, 1))
    sz = d_all[size].to_numpy(dtype=float)
    smax = max(sz.max(), 1.0)
    ax._bioflow_continuous = True
    sc = ax.scatter(d_all[x].to_numpy(dtype=float), yv, s=sz / smax * max_size + 4, c=nl, cmap=cmap("sequential"),
                    vmin=0, edgecolors="none", zorder=3)
    ax.set_yticks(yv, labels)
    ax.tick_params(axis="y", length=0)
    ax.set_ylim(-0.7, n - 0.3)
    lo, hi = float(d_all[x].min()), float(d_all[x].max())
    pad = (hi - lo) * 0.15 or hi * 0.15 or 0.05
    ax.set_xlim(max(0.0, lo - pad), hi + pad)
    ax.set_xlabel("Gene ratio" if x == "gene_ratio" else x)
    ln = lock()["lines"]
    fs = lock()["fonts"]["size_pt"]["annotation"]
    if len(blocks) > 1:
        for d, s0, k in starts[1:]:
            ax.axhline(ys[s0] + 0.5, color=ln["reference_line_color"], lw=ln["reference_line_pt"], ls="--")
        for d, s0, k in starts:
            if k:
                ax.text(1.015, (ys[s0] - (k - 1) / 2 + 0.7) / n, d.capitalize(), transform=ax.transAxes,
                        ha="left", va="center", color=pal["Up" if d == "up" else "Down"], fontsize=fs,
                        rotation=-90)
    cb = root_figure(ax).colorbar(sc, ax=ax, shrink=0.45, aspect=12, pad=0.12 if len(blocks) > 1 else 0.04,
                                  anchor=(0.0, 0.0))
    cb.set_label(r"$-$log$_{10}$ padj")
    vals = sorted({int(round(v)) for v in np.quantile(sz, [0.0, 0.5, 1.0])})
    handles = [ax.scatter([], [], s=v / smax * max_size + 4, color=ln.get("reference_line_color", "grey"))
               for v in vals]
    ax.legend(handles, [str(v) for v in vals], title="Genes", loc="upper left",
              bbox_to_anchor=(1.16 if len(blocks) > 1 else 1.04, 1.0),
              frameon=False, handletextpad=0.2, labelspacing=0.6, borderaxespad=0)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data.replace("/", "_"))



def gsea_curves(project, prefix="gsea", ax=None, name=None, title=None, n_up=2, n_down=1, comparison=None):
    """Compact GSEA enrichment plot for a composite: running enrichment score of the top up (and down) sets
    by padj in one panel, with each set's hit barcode below the curves (fgsea plotEnrichment style).
    Colours come from the project's 'pathway' palette lock; the key (name, NES) sits in headroom above the curves."""
    import textwrap
    stats = load_plot_data(project, f"{prefix}_stats")
    curves = load_plot_data(project, f"{prefix}_curves")
    ticks = load_plot_data(project, f"{prefix}_ticks")
    cmp_ = comparison or str(stats["comparison"].iloc[0])
    st = stats[stats["comparison"].astype(str) == cmp_].sort_values("padj", kind="stable")
    pws = list(st[st["nes"] > 0]["pathway"].head(n_up)) + list(st[st["nes"] < 0]["pathway"].head(n_down))
    fig, ax, own = _start(ax, "single", 55)
    pal = palette_lock(project, "pathway", pws)
    ln = lock()["lines"]
    cv = curves[curves["comparison"].astype(str) == cmp_]
    tk = ticks[ticks["comparison"].astype(str) == cmp_]
    lo = min(0.0, float(cv[cv["pathway"].isin(pws)]["es"].min()))
    hi = max(0.0, float(cv[cv["pathway"].isin(pws)]["es"].max()))
    span = hi - lo or 1.0
    band = span * 0.09   # height of one barcode row under the curves
    for i, pw in enumerate(pws):
        c = cv[cv["pathway"] == pw].sort_values("rank")
        r = st[st["pathway"] == pw].iloc[0]
        ax.plot(c["rank"], c["es"], color=pal[pw], lw=ln.get("data_line_pt", 1.0),
                label=f"{textwrap.shorten(_pretty_term(pw), width=18, placeholder='…')} {r['nes']:.2f}")
        y0 = lo - span * 0.06 - (i + 1) * band
        ax.vlines(tk[tk["pathway"] == pw]["rank"], y0 + band * 0.15, y0 + band * 0.85, color=pal[pw], lw=0.3)
    ax.axhline(0, color=ln["reference_line_color"], lw=ln["reference_line_pt"])
    ax.set_ylim(lo - span * 0.06 - (len(pws) + 0.2) * band, hi + span * (0.15 + 0.22 * len(pws)))
    yt = [t for t in ax.get_yticks() if lo - 1e-9 <= t <= hi + 1e-9]   # no ticks in the key or barcode rows
    ax.set_yticks(yt)
    ax.set_xlim(0, float(cv["rank"].max()))
    ax.set_xlabel("Gene rank")
    ax.set_ylabel("Enrichment score")
    # the key (name, NES) goes in headroom above the curves, so it costs no width in a composite row
    ax.legend(loc="upper right", frameon=False, handlelength=0.8, handletextpad=0.4, borderaxespad=0.1,
              labelspacing=0.2,
              fontsize=lock()["fonts"]["size_pt"]["annotation"])
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or f"{prefix}_curves_panel")


def lollipop(project, data, ax=None, name=None, title=None, term="term", score="score", padj="padj",
             top=10, alpha=0.05, xlabel="Score", legend=True):
    """Lollipops of signed activity / enrichment scores (stem from 0, dot at the score), top terms by padj;
    regulation palette (Up / Down, NS grey)."""
    df = load_plot_data(project, data).head(top)
    df = df.iloc[np.argsort(df[score].values)]
    fig, ax, own = _start(ax, "single", 55)
    pal = palette_lock(project, "regulation", ["Up", "Down", "NS"])
    cols = [pal["NS"] if p >= alpha else pal["Up"] if v > 0 else pal["Down"] for v, p in zip(df[score], df[padj])]
    y = np.arange(len(df))
    ax.hlines(y, 0, df[score], color=cols, lw=lock()["lines"].get("data_line_pt", 1.0))
    ax.scatter(df[score], y, color=cols, s=22, zorder=3, edgecolors="none")
    names = [_pretty_term(t) if "_" in str(t) and str(t).isupper() else str(t) for t in df[term]]
    ax.set_yticks(y, names)
    ax.set_ylim(-0.7, len(df) - 0.3)
    ax.axvline(0, color=lock()["lines"]["reference_line_color"], lw=lock()["lines"]["reference_line_pt"])
    ax.set_xlabel(xlabel)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    if legend:
        handles = [plt.Line2D([], [], marker="o", ls="", color=pal[k]) for k in ("Up", "Down", "NS")]
        ax.legend(handles, ["Up", "Down", f"padj ≥ {alpha}"], loc="center left", bbox_to_anchor=(1.02, 0.5),
                  handletextpad=0.2, frameon=False)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data.replace("/", "_"))


def activity_bubbles(project, data, ax=None, name=None, title=None, term="term", score="score", padj="padj",
                     top=10, xlabel="Score", max_size=70):
    """Signed activity as bubbles: x = score, colour = score on the diverging map (centred at 0),
    size = -log10 padj; the first `top` rows of the table (by padj), ordered by score."""
    df = load_plot_data(project, data).head(top)
    df = df.iloc[np.argsort(df[score].values)]
    fig, ax, own = _start(ax, "single", 55)
    v = df[score].to_numpy(dtype=float)
    nl = -np.log10(np.clip(df[padj].to_numpy(dtype=float), 1e-300, 1))
    m = float(np.abs(v).max()) or 1.0
    smax = max(nl.max(), 1.0)
    y = np.arange(len(df))
    ln = lock()["lines"]
    ax._bioflow_continuous = True
    ax.scatter(v, y, s=nl / smax * max_size + 6, c=v, cmap=cmap("diverging"), vmin=-m, vmax=m,
               edgecolors=ln["reference_line_color"], linewidths=0.3, zorder=3)
    ax.set_yticks(y, [str(t) for t in df[term]])
    ax.set_ylim(-0.7, len(df) - 0.3)
    ax.set_xlim(-m * 1.15, m * 1.15)
    ax.axvline(0, color=ln["reference_line_color"], lw=ln["reference_line_pt"])
    for yy in y:
        ax.axhline(yy, color=ln["reference_line_color"], lw=0.3, ls=":", zorder=0)
    ax.set_xlabel(xlabel)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    vals = sorted({max(1, int(round(q))) for q in np.quantile(nl, [0.5, 1.0])})
    handles = [ax.scatter([], [], s=q / smax * max_size + 6, color=ln["reference_line_color"]) for q in vals]
    ax.legend(handles, [str(q) for q in vals], title=r"$-$log$_{10}$ padj", loc="center left",
              bbox_to_anchor=(1.02, 0.5), frameon=False, handletextpad=0.2, labelspacing=0.8)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data.replace("/", "_"))



def group_boxes(project, data, method=None, test=None, ax=None, name=None, title=None, feature="cell_type",
                group="condition", value="score", zscore=True, ylabel=None, order=None):
    """Per-feature box plots by group with the samples as points (e.g. one box per condition for each immune cell
    type). zscore=True scales each feature across samples first, so features on their own scales (MCP-counter)
    share one axis; the shape and the test are unchanged by it. test: a plot-data table (method, cell_type, padj)
    whose BH padj is written above each feature."""
    df = load_plot_data(project, data)
    if method is not None:
        df = df[df["method"] == method]
    df = df.dropna(subset=[group])
    feats = [f for f in order if f in set(df[feature].astype(str))] if order else \
        list(dict.fromkeys(df[feature].astype(str)))
    df = df[df[feature].astype(str).isin(feats)]
    if zscore:
        df = df.copy()
        df[value] = df.groupby(feature)[value].transform(lambda v: (v - v.mean()) / (v.std(ddof=1) or 1.0))
    groups = list(dict.fromkeys(df[group].astype(str)))
    pal = palette_lock(project, group, groups)
    fig, ax, own = _start(ax, "double", 55)
    ln = lock()["lines"]
    w = 0.8 / max(len(groups), 1)
    rng = np.random.default_rng(0)
    for gi, g in enumerate(groups):
        pos = np.arange(len(feats)) - 0.4 + w * (gi + 0.5)
        vals = [df[(df[feature].astype(str) == f) & (df[group].astype(str) == g)][value].to_numpy(dtype=float)
                for f in feats]
        bp = ax.boxplot(vals, positions=pos, widths=w * 0.8, patch_artist=True, showfliers=False,
                        medianprops=dict(color=pal[g], lw=ln["data_line_pt"] * 1.4),
                        whiskerprops=dict(color=pal[g], lw=ln["data_line_pt"]),
                        capprops=dict(color=pal[g], lw=ln["data_line_pt"]),
                        boxprops=dict(edgecolor=pal[g], lw=ln["data_line_pt"]))
        for b in bp["boxes"]:
            b.set_facecolor(mpl_colors_to_rgba(pal[g], 0.25))
        for x, v in zip(pos, vals):
            ax.scatter(x + rng.uniform(-w * 0.2, w * 0.2, len(v)), v, s=6, color=pal[g], zorder=3,
                       edgecolors="none")
        ax.scatter([], [], marker="s", s=25, color=pal[g], label=g)
    if test is not None:
        t = load_plot_data(project, test)
        if method is not None and "method" in t:
            t = t[t["method"] == method]
        pmap = dict(zip(t["cell_type"].astype(str), t["padj"]))
        lo, hi = (float(np.nanmin(df[value])), float(np.nanmax(df[value]))) if len(df) else (0.0, 1.0)
        span = (hi - lo) or 1.0
        for i, f in enumerate(feats):
            pv = pmap.get(f)
            if pv is not None and np.isfinite(pv):
                ax.text(i, hi + span * 0.06, _fmt_fdr(float(pv)), ha="center", va="bottom",
                        fontsize=lock()["fonts"]["size_pt"]["annotation"], rotation=90 if len(feats) > 3 else 0)
        ax.set_ylim(top=hi + span * (0.45 if len(feats) > 3 else 0.2))
    ax.set_xticks(range(len(feats)), feats, rotation=45 if len(feats) > 2 else 0,
                  ha="right" if len(feats) > 2 else "center", rotation_mode="anchor")
    ax.set_xlim(-0.6, len(feats) - 0.4)
    ax.set_ylabel(ylabel or ("Score (z)" if zscore else value))
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, handletextpad=0.2, borderaxespad=0)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or f"{data}_{method or 'all'}_boxes".replace("/", "_"))


def fraction_bars(project, data, method, ax=None, name=None, title=None, samples=None, other_last=True):
    """Stacked cell-type fractions per sample (quanTIseq, EPIC, CIBERSORT), samples ordered by condition with
    the condition strip below; colours from the project's 'cell_type' palette lock."""
    df = load_plot_data(project, data)
    df = df[df["method"] == method]
    M = df.pivot_table(index="sample", columns="cell_type", values="score", aggfunc="first").fillna(0.0)
    cols = sorted(M.columns, key=lambda c: (other_last and str(c).lower().startswith("other"), -M[c].mean()))
    M = M[cols]
    meta = df.drop_duplicates("sample").set_index("sample")
    order = sorted(M.index, key=lambda x: (str(meta.loc[x, "condition"]) if "condition" in meta else "",
                                           list(M.index).index(x)))
    M = M.loc[order]
    fig, ax, own = _start(ax, "single", 55)
    pal = palette_lock(project, "cell_type", [c for c in cols])
    bottom = np.zeros(len(M))
    for c in cols:
        col = lock()["palettes"].get("na", "#BBBBBB") if str(c).lower().startswith("other") else pal[c]
        ax.bar(range(len(M)), M[c].to_numpy(dtype=float), bottom=bottom, width=0.85, color=col,
               label=str(c).replace(".", " "),
               linewidth=0)
        bottom += M[c].to_numpy(dtype=float)
    if "condition" in meta:
        cats = list(dict.fromkeys(meta.loc[order, "condition"].astype(str)))
        cp = palette_lock(project, "condition", cats)
        for i, smp in enumerate(order):
            ax.add_patch(plt.Rectangle((i - 0.425, -0.06), 0.85, 0.035, color=cp[str(meta.loc[smp, "condition"])],
                                       clip_on=False, linewidth=0))
    ax.set_xticks([])
    ax.set_xlim(-0.6, len(M) - 0.4)
    ax.set_ylim(0, max(1.0, float(bottom.max())))
    ax.set_ylabel("Fraction")
    ax.spines["bottom"].set_visible(False)
    ax.legend(loc="upper left", bbox_to_anchor=(1.01, 1.0), frameon=False, handlelength=0.8, handletextpad=0.3,
              labelspacing=0.2, borderaxespad=0, fontsize=lock()["fonts"]["size_pt"]["annotation"])
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or f"{method}_fractions")


_TERM_ACRONYMS = {"TNFA", "NFKB", "KRAS", "WNT", "TGF", "DNA", "RNA", "UV", "MYC", "JAK", "AKT", "MTOR", "IFN",
                  "ROS", "UPR", "EMT", "NK", "T", "B", "MHC", "ECM", "ATP", "TCA", "NAD", "GPCR", "ER", "HIF"}


def _pretty_term(t) -> str:
    """HALLMARK_G2M_CHECKPOINT -> 'G2M checkpoint', TNFA_SIGNALING_VIA_NFKB -> 'TNFA signaling via NFKB':
    first word capitalised, gene and complex names (words with a digit, known acronyms) kept upper case,
    version suffixes (V1) as 'v1'."""
    words = str(t).removeprefix("HALLMARK_").split("_")
    out = []
    for i, w in enumerate(words):
        u = w.upper()
        if re.fullmatch(r"V\d+", u):
            out.append(u.lower())
        elif u in _TERM_ACRONYMS or (any(c.isdigit() for c in u) and any(c.isalpha() for c in u)):
            out.append(u)
        else:
            out.append(w.lower().capitalize() if i == 0 else w.lower())
    return " ".join(out)


def _split_bounds(label: str) -> tuple[str, str]:
    s = str(label).strip()
    for sep in (" vs ", "_vs_", " vs. "):
        if sep in s:
            left, right = s.split(sep, 1)
            return left.strip(), right.strip()
    return "Up", "Down"


def _fmt_fdr(v: float) -> str:
    if pd.isna(v):
        return "NA"
    if v < 0.01:
        return f"{v:.1e}"
    return f"{v:.2f}"


def _clean_rank_ticks(n_genes: int) -> tuple[list[int], list[str]]:
    if n_genes <= 0:
        return [0], ["0"]
    step = 5000 if n_genes >= 8000 else 2000 if n_genes >= 3000 else 500 if n_genes >= 1000 else max(100, (n_genes // 3 // 50) * 50 or 50)
    ticks = list(range(0, n_genes + 1, step))
    if not ticks:
        ticks = [0, n_genes]
    labels = ["0" if t == 0 else (f"{t // 1000}k" if t % 1000 == 0 and t >= 1000 else (f"{t / 1000:.1f}k" if t >= 1000 else str(t)))
              for t in ticks]
    return ticks, labels


def gsea_running_curves(project, prefix: str = "gsea", comparisons: list[str] | None = None,
                        pathways: list[str] | None = None, bounds: dict[str, tuple[str, str]] | None = None,
                        name: str | None = None, palette_key: str = "pathway",
                        width: str = "double", height_mm: float | None = None,
                        show_legend: bool = True, title_map: dict[str, str] | None = None,
                        stat_clamp: float = 4.0) -> list[Path]:
    """Multi-comparison stacked GSEA running enrichment curves, hit barcodes, and diverging rank bar."""
    import matplotlib as mpl
    from matplotlib.gridspec import GridSpec, GridSpecFromSubplotSpec

    stats_df = load_plot_data(project, f"{prefix}_stats")
    curves_df = load_plot_data(project, f"{prefix}_curves")
    ticks_df = load_plot_data(project, f"{prefix}_ticks")
    ranks_df = load_plot_data(project, f"{prefix}_ranks")

    apply_style()
    L = lock()
    fs = L["fonts"]["size_pt"]
    ln = L["lines"]

    cmps = list(comparisons) if comparisons is not None else list(dict.fromkeys(stats_df["comparison"].astype(str)))
    pws = list(pathways) if pathways is not None else list(dict.fromkeys(stats_df["pathway"].astype(str)))
    if not cmps or not pws:
        raise ValueError("gsea_running_curves requires at least one comparison and one pathway")

    stats_sub = stats_df[stats_df["comparison"].astype(str).isin(cmps) & stats_df["pathway"].astype(str).isin(pws)]
    curves_sub = curves_df[curves_df["comparison"].astype(str).isin(cmps) & curves_df["pathway"].astype(str).isin(pws)]
    ticks_sub = ticks_df[ticks_df["comparison"].astype(str).isin(cmps) & ticks_df["pathway"].astype(str).isin(pws)]
    ranks_sub = ranks_df[ranks_df["comparison"].astype(str).isin(cmps)]

    pal = palette_lock(project, palette_key, pws)
    div_cmap = cmap("diverging")

    n_cols = len(cmps)
    n_pw = len(pws)

    line_mm = max(2.65, float(fs["annotation"]) * 0.42)
    header_pad_bot_mm = 1.6
    header_pad_top_mm = 0.6
    header_mm = n_pw * line_mm + header_pad_bot_mm + header_pad_top_mm
    tick_row_mm = 2.3
    ticks_ax_mm = tick_row_mm * n_pw
    bar_ax_mm = 3.1
    gap_mm = 1.5
    top_mm = 6.2
    bottom_mm = 9.8
    default_curve_body_mm = 30.0
    bot_pad_mm = 1.1

    default_h_mm = (
        top_mm + bottom_mm + 2.0 * gap_mm
        + (default_curve_body_mm + bot_pad_mm + header_mm)
        + ticks_ax_mm + bar_ax_mm
    )
    h_mm = float(height_mm) if height_mm is not None else default_h_mm
    inner_mm = max(28.0, h_mm - top_mm - bottom_mm - 2.0 * gap_mm)
    curve_body_mm = max(18.0, inner_mm - ticks_ax_mm - bar_ax_mm - header_mm - bot_pad_mm)
    curve_ax_mm = curve_body_mm + bot_pad_mm + header_mm
    mean_ax_mm = (curve_ax_mm + ticks_ax_mm + bar_ax_mm) / 3.0
    inner_hspace = gap_mm / mean_ax_mm

    fig = plt.figure(figsize=fig_size(width, h_mm))

    max_lbl_len = max((len(str(pw)) for pw in pws), default=12)
    leg_ratio = min(0.95, max(0.45, 0.026 * max_lbl_len + 0.14)) if show_legend else 0.0
    width_ratios = [1.0] * n_cols + ([leg_ratio] if show_legend else [])
    left_margin = 0.07 if n_cols >= 2 else 0.12
    outer = GridSpec(1, len(width_ratios), figure=fig, width_ratios=width_ratios,
                     wspace=0.14, left=left_margin, right=0.985,
                     top=1.0 - top_mm / h_mm, bottom=bottom_mm / h_mm)

    raw_min = min(0.0, float(curves_sub["es"].min()) if len(curves_sub) else 0.0)
    raw_max = max(0.0, float(curves_sub["es"].max()) if len(curves_sub) else 0.0)
    step = 0.3 if (raw_max - raw_min) > 1.25 else 0.2
    data_ymin = float(np.floor((raw_min - 0.02) / step) * step)
    data_ymax = float(np.ceil((raw_max + 0.02) / step) * step)
    if data_ymax < step and data_ymin > -step:
        data_ymax = step
    yticks = np.round(np.arange(data_ymin, data_ymax + step * 0.25, step), 2)

    span = max(data_ymax - data_ymin, 0.4)
    mm_to_data = span / curve_body_mm
    ylo = data_ymin - bot_pad_mm * mm_to_data
    yhi = data_ymax + header_mm * mm_to_data
    spine_mid_frac = ((data_ymin + data_ymax) * 0.5 - ylo) / (yhi - ylo)

    curve_lw = float(ln["data_line_pt"])
    tick_lw = max(float(ln["min_width_pt"]) * 1.4, 0.35)

    for col_i, cmp_name in enumerate(cmps):
        inner = GridSpecFromSubplotSpec(3, 1, subplot_spec=outer[0, col_i],
                                         height_ratios=[curve_ax_mm, ticks_ax_mm, bar_ax_mm],
                                         hspace=inner_hspace)
        ax_curve = fig.add_subplot(inner[0, 0])
        ax_ticks = fig.add_subplot(inner[1, 0])
        ax_bar = fig.add_subplot(inner[2, 0])

        rk = ranks_sub[ranks_sub["comparison"].astype(str) == cmp_name].sort_values("rank")
        n_genes = int(rk["n_genes"].iloc[0]) if len(rk) else int(curves_sub["rank"].max() or 1000)

        ax_curve.axhline(0.0, color=ln["reference_line_color"], lw=ln["reference_line_pt"], zorder=1)
        st_cmp = stats_sub[stats_sub["comparison"].astype(str) == cmp_name].set_index("pathway")
        cv_cmp = curves_sub[curves_sub["comparison"].astype(str) == cmp_name]

        for j, pw in enumerate(pws):
            c_pw = cv_cmp[cv_cmp["pathway"].astype(str) == pw].sort_values("rank")
            if len(c_pw):
                ax_curve.plot(c_pw["rank"], c_pw["es"], color=pal[pw], lw=curve_lw, zorder=3)
            if pw in st_cmp.index:
                r_pw = st_cmp.loc[pw]
                if isinstance(r_pw, pd.DataFrame):
                    r_pw = r_pw.iloc[0]
                label_txt = f"NES = {float(r_pw['nes']):.2f}, FDR = {_fmt_fdr(float(r_pw['padj']))}"
                y_txt = data_ymax + (header_pad_bot_mm + (n_pw - 0.5 - j) * line_mm) * mm_to_data
                ax_curve.text(0.5 * n_genes, y_txt, label_txt, color=pal[pw],
                              fontsize=fs["annotation"], fontweight="normal", ha="center", va="center", zorder=4)

        ax_curve.set_xlim(0, n_genes)
        ax_curve.set_ylim(ylo, yhi)
        ax_curve.set_title((title_map or {}).get(cmp_name, cmp_name), fontsize=fs["title"], fontweight="normal", pad=3)
        ax_curve.set_xticks([])
        ax_curve.spines["top"].set_visible(False)
        ax_curve.spines["right"].set_visible(False)
        ax_curve.spines["bottom"].set_visible(False)
        if col_i == 0:
            ax_curve.set_yticks(yticks)
            ax_curve.spines["left"].set_bounds(data_ymin, data_ymax)
            ax_curve.spines["left"].set_linewidth(ln["axis_width_pt"])
            ax_curve.set_ylabel("Enrichment score", fontsize=fs["label"], y=spine_mid_frac)
        else:
            ax_curve.set_yticks([])
            ax_curve.spines["left"].set_visible(False)

        ax_ticks.set_xlim(0, n_genes)
        ax_ticks.set_ylim(0, n_pw)
        tk_cmp = ticks_sub[ticks_sub["comparison"].astype(str) == cmp_name]
        for j, pw in enumerate(pws):
            hits = tk_cmp.loc[tk_cmp["pathway"].astype(str) == pw, "rank"].to_numpy()
            if len(hits):
                y0 = n_pw - 1 - j + 0.14
                y1 = n_pw - j - 0.14
                ax_ticks.vlines(hits, y0, y1, colors=pal[pw], linewidths=tick_lw, zorder=2)
        ax_ticks.set_xticks([])
        ax_ticks.set_yticks([])
        for sp in ax_ticks.spines.values():
            sp.set_visible(False)

        ax_bar._bioflow_continuous = True
        if len(rk):
            vals = np.clip(rk["stat"].to_numpy(dtype=float), -float(stat_clamp), float(stat_clamp))
            ax_bar.imshow(vals[None, :], aspect="auto", cmap=div_cmap, vmin=-float(stat_clamp),
                          vmax=float(stat_clamp), extent=[0, n_genes, 0, 1], interpolation="bilinear", zorder=1)
        left_lbl, right_lbl = bounds[cmp_name] if bounds and cmp_name in bounds else _split_bounds(cmp_name)
        ax_bar.text(0.03 * n_genes, 0.5, left_lbl, color="white", fontsize=fs["annotation"],
                    fontweight="normal", ha="left", va="center", zorder=3)
        ax_bar.text(0.97 * n_genes, 0.5, right_lbl, color="white", fontsize=fs["annotation"],
                    fontweight="normal", ha="right", va="center", zorder=3)
        ax_bar.set_xlim(0, n_genes)
        ax_bar.set_ylim(0, 1)
        xt_pos, xt_lbl = _clean_rank_ticks(n_genes)
        ax_bar.set_xticks(xt_pos, xt_lbl)
        ax_bar.set_yticks([])
        ax_bar.spines["top"].set_visible(False)
        ax_bar.spines["right"].set_visible(False)
        ax_bar.spines["left"].set_visible(False)
        ax_bar.spines["bottom"].set_linewidth(ln["axis_width_pt"])
        ax_bar.set_xlabel("Gene rank", fontsize=fs["label"])

    if show_legend:
        ax_leg = fig.add_subplot(outer[0, -1])
        ax_leg.axis("off")
        handles = [mpl.lines.Line2D([0], [0], color=pal[pw], lw=1.4, label=pw) for pw in pws]
        ax_leg.legend(handles=handles, loc="center left", bbox_to_anchor=(0.0, 0.54),
                      frameon=False, fontsize=fs["legend"], handlelength=1.4, handletextpad=0.5, labelspacing=0.45)

    out_name = name or f"{prefix}_running_curves".replace("/", "_")
    out = save_figure(fig, Path(project) / "results" / "figures" / out_name, check=True)
    plt.close(fig)
    return out


def _fmt_boxplot_p(p: float) -> str:
    """Compact publication p-value formatting for faceted group boxplots."""
    if p < 2.2e-16:
        return "p < 2.2e-16"
    if p < 0.001:
        base, exp = f"{p:.1e}".split("e")
        return f"p = {base}e{int(exp)}"
    if p < 0.05:
        return f"p = {p:.3f}"
    return "ns"


def _wrap_header(text: str, width: int = 14) -> str:
    """Wrap long feature labels onto at most two clean lines when no explicit newline exists."""
    s = str(text).strip()
    if "\n" in s or len(s) <= width:
        return s
    words = s.split()
    if len(words) < 2:
        return s
    best_i, best_diff = 1, len(s)
    for i in range(1, len(words)):
        left = " ".join(words[:i])
        right = " ".join(words[i:])
        diff = max(len(left), len(right))
        if diff < best_diff:
            best_diff = diff
            best_i = i
    return " ".join(words[:best_i]) + "\n" + " ".join(words[best_i:])


def faceted_boxplot(adata, project=None, **params):
    """Group statistics + plot data + figure for signature scores in adata.obs (see bioflow.plots_faceted).

    Needs group_key and score_cols (or method_scores); row_key stacks one row per section or cohort."""
    from . import plots_faceted
    return plots_faceted.run(adata, project=project, **params)


def faceted_group_boxplot(
    project=None,
    scores_data: pd.DataFrame | str = "faceted_boxplot_scores",
    stats_data: pd.DataFrame | str | None = None,
    *,
    group_key: str,
    method_specs: list[dict] | None = None,
    features: list[str] | None = None,
    feature_labels: dict[str, str] | None = None,
    row_key: str | None = None,
    row_order: list[str] | None = None,
    group_order: list[str] | None = None,
    group_labels: dict[str, str] | None = None,
    reference: str | None = None,
    palette_key: str | None = None,
    ylabel: str | None = None,
    title: str | None = None,
    box_width: float = 0.34,
    figsize: tuple[float, float] | None = None,
    ref_line: float | None = None,
    show_auroc: bool = False,
    name: str | None = None,
    check: bool = True,
) -> plt.Figure:
    """Faceted solid-fill group boxplot across features and optional row strata (Liu et al. 2024 Fig. 1e style).

    Supports both single-method panels (`features` or 1-item `method_specs`) and stacked
    multi-method comparisons (`method_specs` with multiple methods). Reads plot_data CSVs via
    `load_plot_data` when passed as string names with `project`, uses BioFlow Mineral solid
    colors (`alpha=1.0`), 8 pt Arial Regular typography, and saves PDF+PNG via `save_figure`
    when both `project` and `name` are given.
    """
    import matplotlib as mpl
    import matplotlib.gridspec as gridspec
    import matplotlib.patches as mpatches
    from scipy.stats import mannwhitneyu

    if isinstance(scores_data, (str, Path)):
        if project is None:
            raise ValueError("project is required when scores_data is a plot_data name")
        scores_df = load_plot_data(project, str(scores_data))
    else:
        scores_df = scores_data.copy()

    if isinstance(stats_data, (str, Path)):
        if project is None:
            raise ValueError("project is required when stats_data is a plot_data name")
        stats_df = load_plot_data(project, str(stats_data))
    elif stats_data is not None:
        stats_df = stats_data.copy()
    else:
        stats_df = None

    if group_key not in scores_df.columns:
        raise ValueError(f"group_key {group_key!r} not found in scores_data columns")
    if row_key is not None and row_key not in scores_df.columns:
        raise ValueError(f"row_key {row_key!r} not found in scores_data columns")

    if method_specs is None:
        if not features:
            raise ValueError("Pass either method_specs or features")
        for f in features:
            if f not in scores_df.columns:
                raise ValueError(f"feature column {f!r} not found in scores_data")
        m_label = title or "Score"
        y_default = ylabel or (f"{title} score" if title else "Score")
        method_specs = [{"method": m_label, "cols": {f: f for f in features}, "ylabel": y_default}]
        feature_list = list(features)
    else:
        if not method_specs:
            raise ValueError("method_specs cannot be empty")
        feature_list = list(features) if features else list(method_specs[0]["cols"].keys())
        for spec in method_specs:
            for feat in feature_list:
                col = spec["cols"].get(feat)
                if not col or col not in scores_df.columns:
                    raise ValueError(f"Missing column for feature {feat!r} in method {spec.get('method')!r}")

    raw_groups = [str(g) for g in scores_df[group_key].dropna().unique()]
    if group_order is not None:
        groups = [str(g) for g in group_order if str(g) in raw_groups]
    else:
        groups = list(dict.fromkeys(scores_df[group_key].dropna().astype(str)))
        if reference is not None and str(reference) in groups:
            groups = [str(reference)] + [g for g in groups if g != str(reference)]
    if len(groups) < 2:
        raise ValueError(f"faceted_group_boxplot needs >= 2 groups in {group_key!r}, got {groups}")
    ref_group = str(reference) if (reference is not None and str(reference) in groups) else groups[0]
    other_groups = [g for g in groups if g != ref_group]

    if row_key is not None:
        raw_rows = list(dict.fromkeys(scores_df[row_key].dropna().astype(str)))
        rows = [str(r) for r in row_order if str(r) in raw_rows] if row_order else raw_rows
        if not rows:
            raise ValueError(f"No non-null values in row_key {row_key!r}")
    else:
        rows = ["_all"]

    font = apply_style()
    L = lock()
    P = L["palettes"]

    # Strict solid opaque BioFlow Mineral colors
    if len(groups) == 2 and palette_key is None:
        g_fills = {groups[0]: P["condition"]["Control"], groups[1]: P["condition"]["IR"]}
    elif project is not None and palette_key is not None:
        g_fills = palette_lock(project, palette_key, groups)
    else:
        g_fills = palette("categorical", groups)

    strip_pool = [
        P["sequential"][1],
        P["sequential_warm"][1],
        P["na"],
        P["sequential"][2],
    ]
    n_feat = len(feature_list)
    n_rows = len(rows)
    n_meth = len(method_specs)
    has_strip = row_key is not None

    if figsize is None:
        w_in = min(max(4.0, 0.96 * n_feat + (0.95 if has_strip else 0.70)), 9.2)
        if n_meth == 1:
            h_in = max(2.8, 1.35 * n_rows + 1.45)
        else:
            h_in = min(max(5.0, n_meth * (0.92 * n_rows + 0.36) + 1.05), 12.2)
        figsize = (w_in, h_in)

    # Index precomputed stats when supplied
    stats_lookup: dict[tuple[str, str, str, str], tuple[float, float]] = {}
    if stats_df is not None and len(stats_df):
        for _, sr in stats_df.iterrows():
            m_k = str(sr["method"]) if "method" in stats_df.columns else str(method_specs[0]["method"])
            r_k = str(sr["row"]) if "row" in stats_df.columns else "_all"
            if row_key is not None and r_k == "_all" and "slice" in stats_df.columns:
                r_k = str(sr["slice"])
            f_k = str(sr["feature"]) if "feature" in stats_df.columns else str(sr.get("gene_set", ""))
            g_k = str(sr["treated"]) if "treated" in stats_df.columns else str(other_groups[0])
            pval = float(sr["pvalue"])
            auc_v = float(sr["auroc"]) if "auroc" in stats_df.columns and pd.notna(sr["auroc"]) else np.nan
            stats_lookup[(m_k, r_k, f_k, g_k)] = (pval, auc_v)

    rc_8pt_arial = {
        "font.family": "sans-serif",
        "font.sans-serif": [font],  # the style lock's font (Arial, else Liberation Sans), never hard-coded
        "font.weight": "normal",
        "font.style": "normal",
        "axes.titleweight": "normal",
        "axes.labelweight": "normal",
        "font.size": 8,
        "axes.titlesize": 8,
        "axes.labelsize": 8,
        "xtick.labelsize": 8,
        "ytick.labelsize": 8,
        "legend.fontsize": 8,
        "legend.title_fontsize": 8,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    }

    with mpl.rc_context(rc_8pt_arial):
        fig = plt.figure(figsize=figsize)
        top_frac = 0.80 if n_meth == 1 else max(0.86, 1.0 - 1.28 / figsize[1])
        bot_frac = 0.10 if n_meth == 1 else max(0.032, 0.38 / figsize[1])
        outer = gridspec.GridSpec(
            n_meth, 1,
            figure=fig,
            left=0.05 if has_strip else 0.035,
            right=0.915,
            top=top_frac,
            bottom=bot_frac,
            hspace=0.22 if n_meth > 1 else 0.0,
        )

        # Horizontal geometry inside each facet
        k_grp = len(groups)
        if k_grp == 2:
            positions = [0.18, 0.82]
            eff_w = min(float(box_width), 0.34)
            xlim = (-0.38, 1.38)
        else:
            positions = list(range(k_grp))
            eff_w = min(float(box_width), 1.3 / max(k_grp, 1))
            xlim = (-0.55, k_grp - 0.45)

        short_ticks = [
            (group_labels[g] if group_labels and g in group_labels else g)
            for g in groups
        ]
        # Compact tick names when long labels would collide inside narrow facets (only if prefix stays unique)
        if max(len(t) for t in short_ticks) > 8 and k_grp >= 2:
            cand = [t[:4] for t in short_ticks]
            if len(set(cand)) == len(cand):
                tick_names = cand
                legend_labels = [f"{sh}: {full}" for sh, full in zip(tick_names, short_ticks)]
            else:
                tick_names = short_ticks
                legend_labels = short_ticks
        else:
            tick_names = short_ticks
            legend_labels = short_ticks

        for m_idx, spec in enumerate(method_specs):
            m_name = str(spec.get("method", ""))
            m_cols = spec["cols"]
            m_ylabel = ylabel if (n_meth > 1 and ylabel) else (spec.get("ylabel") or ylabel or (f"{m_name} score" if n_meth == 1 and m_name else "Score"))

            col_ratios = ([0.28] if has_strip else []) + [1.0] * n_feat
            sub_gs = outer[m_idx, 0].subgridspec(
                n_rows, len(col_ratios),
                width_ratios=col_ratios,
                height_ratios=[1.0] * n_rows,
                wspace=0.0,
                hspace=0.06 if n_rows > 1 else 0.0,
            )

            col_names = [m_cols[f] for f in feature_list]
            vals_all = scores_df[col_names].to_numpy(dtype=np.float64)
            finite = vals_all[np.isfinite(vals_all)]
            vmin = float(np.min(finite))
            vmax = float(np.max(finite))
            span = max(vmax - vmin, 1e-6)

            n_pairs = len(other_groups)
            step_h = (0.16 if (show_auroc and n_meth == 1) else 0.115) * span
            y_bot = vmin - 0.055 * span
            y_brk0 = vmax + 0.03 * span
            brk_drop = 0.022 * span
            y_top = y_brk0 + n_pairs * step_h + 0.02 * span

            first_strip_ax = None
            for r_idx, r_val in enumerate(rows):
                r_df = scores_df if not has_strip else scores_df[scores_df[row_key].astype(str) == r_val]
                g_col_vals = r_df[group_key].astype(str).to_numpy()

                if has_strip:
                    ax_strip = fig.add_subplot(sub_gs[r_idx, 0])
                    if r_idx == 0:
                        first_strip_ax = ax_strip
                    ax_strip.set_facecolor(strip_pool[r_idx % len(strip_pool)])
                    ax_strip.set_xlim(0, 1)
                    ax_strip.set_ylim(0, 1)
                    ax_strip.set_xticks([])
                    ax_strip.set_yticks([])
                    for side in ("top", "bottom", "left", "right"):
                        ax_strip.spines[side].set_linewidth(0.6)
                        ax_strip.spines[side].set_color("#000000")
                    ax_strip.text(
                        0.5, 0.5, r_val,
                        rotation=90, ha="center", va="center",
                        fontsize=8, fontweight="normal", color="#000000",
                    )

                for c_idx, feat in enumerate(feature_list):
                    ax = fig.add_subplot(sub_gs[r_idx, c_idx + (1 if has_strip else 0)])
                    if r_idx == 0 and c_idx == 0 and not has_strip:
                        first_strip_ax = ax
                    ax.set_facecolor("#FFFFFF")
                    for side in ("top", "bottom", "left", "right"):
                        ax.spines[side].set_linewidth(0.6)
                        ax.spines[side].set_color("#000000")

                    if ref_line is not None and (y_bot + 0.03 * span < float(ref_line) < y_brk0 - 0.04 * span):
                        ax.axhline(float(ref_line), color=P["condition"]["Control"],
                                   linestyle="--", linewidth=0.5, zorder=1)

                    arr_col = r_df[m_cols[feat]].to_numpy(dtype=np.float64)
                    data_groups = []
                    for g in groups:
                        vals_g = arr_col[g_col_vals == g]
                        vals_g = vals_g[np.isfinite(vals_g)]
                        data_groups.append(vals_g if vals_g.size else np.array([np.nan]))

                    bp = ax.boxplot(
                        data_groups,
                        positions=positions,
                        widths=eff_w,
                        patch_artist=True,
                        showfliers=True,
                        whis=1.5,
                        zorder=3,
                    )

                    for b_idx, (box, g) in enumerate(zip(bp["boxes"], groups)):
                        fill = g_fills[g]
                        box.set_facecolor(fill)
                        box.set_alpha(1.0)
                        box.set_edgecolor("#000000")
                        box.set_linewidth(0.55)
                        med_col = "#FFFFFF" if _luminance(fill) < 0.38 else "#000000"
                        bp["medians"][b_idx].set_color(med_col)
                        bp["medians"][b_idx].set_linewidth(0.95)
                        bp["medians"][b_idx].set_solid_capstyle("butt")
                        bp["fliers"][b_idx].set(
                            marker="o",
                            markersize=1.5,
                            markerfacecolor=fill,
                            markeredgecolor="none",
                            alpha=1.0,
                            rasterized=True,
                        )
                    for w in bp["whiskers"]:
                        w.set_color("#000000")
                        w.set_linewidth(0.55)
                    for cap in bp["caps"]:
                        cap.set_color("#000000")
                        cap.set_linewidth(0.55)

                    # Pairwise brackets vs reference group
                    ref_idx = groups.index(ref_group)
                    ref_vals = data_groups[ref_idx]
                    ref_vals = ref_vals[np.isfinite(ref_vals)]
                    for p_i, trt in enumerate(other_groups):
                        trt_idx = groups.index(trt)
                        trt_vals = data_groups[trt_idx]
                        trt_vals = trt_vals[np.isfinite(trt_vals)]
                        key = (m_name, r_val, feat, trt)
                        if key in stats_lookup:
                            pval, auc_v = stats_lookup[key]
                        elif ref_vals.size > 0 and trt_vals.size > 0:
                            res = mannwhitneyu(trt_vals, ref_vals, alternative="two-sided")
                            pval = float(res.pvalue)
                            auc_v = float(res.statistic / (len(trt_vals) * len(ref_vals)))
                        else:
                            pval, auc_v = 1.0, np.nan

                        p_str = _fmt_boxplot_p(pval)
                        txt = f"{p_str}\nAUC {auc_v:.2f}" if (show_auroc and n_meth == 1 and np.isfinite(auc_v)) else p_str
                        y_b = y_brk0 + p_i * step_h
                        x0, x1 = positions[ref_idx], positions[trt_idx]
                        ax.plot([x0, x0, x1, x1], [y_b - brk_drop, y_b, y_b, y_b - brk_drop],
                                color="#000000", linewidth=0.55, zorder=4)
                        ax.text(0.5 * (x0 + x1), y_b + 0.012 * span, txt,
                                ha="center", va="bottom", fontsize=8, fontweight="normal",
                                color="#000000", linespacing=1.06, zorder=5)

                    ax.set_xlim(*xlim)
                    ax.set_ylim(y_bot, y_top)

                    if m_idx == 0 and r_idx == 0:
                        raw_hdr = (feature_labels or {}).get(feat, feat)
                        hdr = _wrap_header(raw_hdr)
                        hdr_pad = 7.0 if n_meth == 1 else 22.0
                        ax.set_title(hdr, pad=hdr_pad, fontsize=8, fontweight="normal", linespacing=1.08)

                    if m_idx == n_meth - 1 and r_idx == n_rows - 1:
                        ax.set_xticks(positions)
                        ax.set_xticklabels(tick_names, fontsize=8, fontweight="normal")
                        ax.tick_params(axis="x", length=2.5, width=0.6, pad=2.5, top=False, bottom=True)
                    else:
                        ax.set_xticks([])
                        ax.tick_params(axis="x", length=0)

                    if c_idx == n_feat - 1:
                        ax.yaxis.tick_right()
                        ax.yaxis.set_label_position("right")
                        ax.tick_params(
                            axis="y", left=False, labelleft=False,
                            right=True, labelright=True, length=2.5, width=0.6, pad=2.5,
                        )
                        ax.locator_params(axis="y", nbins=4)
                        ax.set_ylabel(m_ylabel, fontsize=8, fontweight="normal", labelpad=4.0)
                    else:
                        ax.tick_params(axis="y", left=False, labelleft=False, right=False, labelright=False)

            if n_meth > 1 and first_strip_ax is not None:
                letter = chr(ord("a") + m_idx)
                first_strip_ax.text(
                    0.0, 1.06, f"{letter}  {m_name}",
                    transform=first_strip_ax.transAxes,
                    ha="left", va="bottom",
                    fontsize=8, fontweight="normal", color="#000000",
                )

        if n_meth == 1 and title:
            fig.text(
                0.05 if has_strip else 0.035, 0.948, str(title),
                ha="left", va="top", fontsize=8, fontweight="normal", color="#000000",
            )

        handles = [
            mpatches.Patch(facecolor=g_fills[g], edgecolor="#000000", linewidth=0.65, label=lbl)
            for g, lbl in zip(groups, legend_labels)
        ]
        leg_y = 0.960 if n_meth == 1 else 0.985
        fig.legend(
            handles=handles,
            loc="upper right",
            bbox_to_anchor=(0.915, leg_y),
            ncol=min(len(handles), 4),
            frameon=False,
            handlelength=1.4,
            handleheight=0.9,
            columnspacing=1.2,
            fontsize=8,
        )

        if project is not None and name:
            saved = save_figure(fig, Path(project) / "results" / "figures" / name, check=check)
            fig._bioflow_saved_paths = saved

    return fig


def dotplot_split(project, data, split_by="condition", group="cell_type", gene="gene",
                  mean="mean_expr", frac="frac_expr", max_size=50, grid=True, ax=None, name=None):
    """Group-split dotplot with shared color/dot-size scales, smooth white-to-red gradient, and no 0% dots."""
    df = load_plot_data(project, data)
    valid_frac = df[frac].dropna()
    if not valid_frac.between(0, 1).all():
        raise ValueError("expression fractions must be between zero and one")
    splits = list(dict.fromkeys(df[split_by].dropna().astype(str)))
    groups = list(dict.fromkeys(df[group].dropna().astype(str)))
    genes = list(dict.fromkeys(df[gene].dropna().astype(str)))
    rows = [(g, s) for g in groups for s in splits]
    h_mm = max(55, 20 + 5.2 * len(rows))
    fig, ax, own = _start(ax, "double", h_mm)
    df = df.assign(_g=df[group].astype(str), _s=df[split_by].astype(str), _x=df[gene].astype(str))
    row_idx = {r: i for i, r in enumerate(rows)}
    gene_idx = {g: i for i, g in enumerate(genes)}
    shown = df[(df[frac].fillna(0) > 0) & df[mean].notna()]
    finite_mean = df[mean].dropna().to_numpy(dtype=float)
    finite_mean = finite_mean[np.isfinite(finite_mean)]
    if finite_mean.size:
        vmin, vmax = float(np.min(finite_mean)), float(np.max(finite_mean))
        if vmax <= vmin:
            vmax = vmin + 1.0
    else:
        vmin, vmax = 0.0, 1.0
    ax._bioflow_continuous = True
    dots = ax.scatter(
        shown["_x"].map(gene_idx),
        [row_idx[(g, s)] for g, s in zip(shown["_g"], shown["_s"])],
        s=max_size * shown[frac].clip(0, 1),
        c=shown[mean],
        cmap=cmap("dotplot"),
        edgecolors="none",
        linewidths=0,
        vmin=vmin,
        vmax=vmax,
    )
    if grid:
        for pos in range(len(splits), len(rows), len(splits)):
            _ref_line(ax, "h", pos - 0.5)
        if "marker_of" in df:
            owner = df.drop_duplicates("_x").set_index("_x")["marker_of"].astype(str)
        elif len(shown):
            owner = shown.loc[shown.groupby("_x")[mean].idxmax()].set_index("_x")["_g"]
        else:
            owner = pd.Series(dtype=str)
        blocks = [owner.get(g) for g in genes]
        for i in range(1, len(genes)):
            if blocks[i] != blocks[i - 1]:
                _ref_line(ax, "v", i - 0.5)
    ax.set_xticks(range(len(genes)), [gene_label(g) for g in genes], rotation=90)
    ax.set_yticks(range(len(rows)), [f"{g} · {s}" for g, s in rows])
    ax.set_xlim(-0.6, max(len(genes) - 0.4, 0.4))
    ax.set_ylim(len(rows) - 0.5, -0.5)
    ax.spines[["left", "bottom"]].set_visible(False)
    ax.tick_params(length=0)
    cb = ax.figure.colorbar(dots, ax=ax, shrink=0.5, aspect=8, pad=0.02, anchor=(0, 1.0))
    cb.set_label("Mean\nexpression", labelpad=2)
    cb.outline.set_linewidth(0.4)
    for fraction in (0.25, 0.5, 1.0):
        ax.scatter([], [], s=max_size * fraction, edgecolors="none", linewidths=0,
                   color=lock()["lines"]["reference_line_color"], label=f"{fraction:.0%}", gid="neutral")
    ax.legend(title="Expressing", loc="lower left", bbox_to_anchor=(1.02, 0.0), labelspacing=0.5,
              alignment="left")
    return _finish(fig, ax, own, project, name or data)


def heatmap_square(project, data, center=0.0, label="Value", ax=None, name=None):
    """Strict 1:1 square-tile heatmap with style.json diverging palette, white tile borders, #EFEFEF NaN mask, and no cell text."""
    df = _matrix_df(load_plot_data(project, data))
    fig, ax, own = _start(ax, "single", max(52, 16 + 5.5 * len(df)))
    values = df.apply(pd.to_numeric, errors="coerce").to_numpy(dtype=float)
    cm = plt.get_cmap(cmap("diverging")).with_extremes(bad=lock()["palettes"].get("empty_group", "#EFEFEF"))
    if center is not None:
        lim = max(float(np.nanmax(np.abs(values - center))), 1e-12) if np.isfinite(values).any() else 1.0
        vmin, vmax = center - lim, center + lim
    elif np.isfinite(values).any():
        vmin, vmax = float(np.nanmin(values)), float(np.nanmax(values))
        if vmax <= vmin:
            vmin, vmax = vmin - 0.5, vmax + 0.5
    else:
        vmin, vmax = 0.0, 1.0
    ax._bioflow_continuous = True
    mesh = ax.pcolormesh(
        np.ma.masked_invalid(values),
        cmap=cm,
        vmin=vmin,
        vmax=vmax,
        edgecolors=lock()["palettes"].get("grid_border", "#FFFFFF"),
        linewidth=0.5,
    )
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.set_xticks(np.arange(df.shape[1]) + 0.5, [str(c) for c in df.columns], rotation=90)
    ax.set_yticks(np.arange(len(df)) + 0.5, [str(i) for i in df.index])
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = ax.figure.colorbar(mesh, ax=ax, shrink=0.6, aspect=10, pad=0.03)
    cb.set_label(label, labelpad=2)
    cb.outline.set_linewidth(0.4)
    return _finish(fig, ax, own, project, name or data)


_QC_METRIC_ALIASES = {
    "n_genes": "n_genes_by_counts",
    "n_genes_by_counts": "n_genes",
    "pct_mt": "pct_counts_mt",
    "pct_counts_mt": "pct_mt",
}

_QC_METRIC_LABELS = {
    "total_counts": "Total counts",
    "n_genes": "Detected genes",
    "n_genes_by_counts": "Detected genes",
    "pct_mt": "Mitochondrial %",
    "pct_counts_mt": "Mitochondrial %",
}


def qc_violin(project, data, metrics=None, sample="sample", thresholds=None, ax=None, name=None):
    """Per-metric faceted QC violins (independent Y-axes per metric) across samples."""
    df = load_plot_data(project, data)
    raw_metrics = list(metrics) if metrics is not None else ["total_counts", "n_genes_by_counts", "pct_counts_mt"]
    resolved = []
    for m in raw_metrics:
        if m in df.columns:
            resolved.append((m, m))
        elif _QC_METRIC_ALIASES.get(m) in df.columns:
            resolved.append((m, _QC_METRIC_ALIASES[m]))
    if not resolved:
        raise ValueError(f"none of requested QC metrics {raw_metrics} found in {list(df.columns)}")
    samples = list(dict.fromkeys(df[sample].dropna().astype(str)))
    if len(samples) <= len(lock()["palettes"]["categorical"]):
        colors = palette_lock(project, sample, samples)
    else:
        colors = palette("categorical", samples)
    fig, axes, own = _split_panel(ax, 1, len(resolved), width="double", height_mm=65)
    thr_map = dict(thresholds or {})
    for sub_ax, (req_m, col_m) in zip(axes, resolved):
        if len(samples) > 8:
            sub_ax._bioflow_direct_labels = True
        for k, s_lbl in enumerate(samples):
            v = pd.to_numeric(df.loc[df[sample].astype(str) == s_lbl, col_m], errors="coerce").dropna()
            if len(v) >= 2 and float(v.std()) > 0:
                vp = sub_ax.violinplot(v.to_numpy(), positions=[k], widths=0.75,
                                       showmedians=True, showextrema=False)
                vp["bodies"][0].set_facecolor(colors[s_lbl])
                vp["bodies"][0].set_edgecolor("black")
                vp["bodies"][0].set_linewidth(0.45)
                vp["bodies"][0].set_alpha(0.85)
                vp["cmedians"].set_color("black")
                vp["cmedians"].set_linewidth(0.7)
            elif len(v) >= 1:
                sub_ax.scatter([k], [float(v.iloc[0])], s=16, color=colors[s_lbl], linewidths=0, zorder=3)
        thr_val = thr_map.get(req_m, thr_map.get(col_m))
        if thr_val is not None:
            _ref_line(sub_ax, "h", float(thr_val))
        sub_ax.set_xticks(range(len(samples)), samples, rotation=90 if len(samples) > 2 else 0)
        sub_ax.set_ylabel(_QC_METRIC_LABELS.get(col_m, col_m))
        sub_ax.set_xlim(-0.6, max(len(samples) - 0.4, 0.4))
    return _finish(fig, axes[0], own, project, name or data)


def forest(project, data, effect="log2FoldChange", ci_low="ci_low", ci_high="ci_high",
           label="label", ax=None, name=None, null=0.0, log=False, xlabel=None):
    """Effect-size and confidence-interval forest plot kept strictly inside axes bounds.

    null is the no-effect value (0 for log fold changes, 1 for hazard or odds ratios, with log=True so that
    HR 0.5 and 2 sit at the same distance from 1); colour follows the side of null, not the sign."""
    df = load_plot_data(project, data).dropna(subset=[effect, ci_low, ci_high])
    h_mm = max(50, 20 + 6.5 * len(df))
    fig, ax, own = _start(ax, "double", h_mm)
    pal = palette_lock(project, "regulation", ["Up", "Down", "NS"])
    null = float(null)
    tr = (lambda v: np.log2(np.asarray(v, dtype=float))) if log else (lambda v: np.asarray(v, dtype=float))
    e, lo_v, hi_v, z = tr(df[effect]), tr(df[ci_low]), tr(df[ci_high]), float(tr([null])[0])
    y = np.arange(len(df))
    row_cols = []
    for i, (_, r) in enumerate(df.iterrows()):
        sig = (float(r["padj"]) < 0.05) if "padj" in df and pd.notna(r["padj"]) else (lo_v[i] > z or hi_v[i] < z)
        row_cols.append(pal["Up"] if sig and e[i] > z else pal["Down"] if sig and e[i] < z else pal["NS"])
    for idx in range(len(df)):
        ax.hlines(idx, lo_v[idx], hi_v[idx], color=row_cols[idx], lw=lock()["lines"]["data_line_pt"])
    ax.scatter(e, y, color=row_cols, s=22, linewidths=0, zorder=3)
    ax.set_yticks(y, df[label].astype(str))
    ax.invert_yaxis()
    ax.set_xlabel(xlabel or (f"{effect} (log$_2$ scale)" if log else effect))
    _ref_line(ax, "v", z)
    lo = min(float(lo_v.min()), z) if len(df) else z - 1.0
    hi = max(float(hi_v.max()), z) if len(df) else z + 1.0
    span = max(hi - lo, 0.5)
    if "padj" in df and len(df):
        x_right = hi + 0.34 * span
        ax.set_xlim(lo - 0.08 * span, x_right + 0.04 * span)
        for row, fdr in enumerate(df["padj"]):
            ax.text(x_right, row, f"FDR {_fmt_fdr(float(fdr))}", ha="right", va="center",
                    fontsize=lock()["fonts"]["size_pt"]["annotation"])
    else:
        ax.set_xlim(lo - 0.08 * span, hi + 0.08 * span)
    if log:  # label the ticks in ratio units
        ticks = [t for t in ax.get_xticks() if lo - 0.08 * span <= t <= hi + 0.04 * span and float(t).is_integer()]
        ax.set_xticks(ticks, [f"{2.0 ** t:g}" for t in ticks])
    return _finish(fig, ax, own, project, name or data)


def ccc_bubble(project, data, magnitude="magnitude_rank", ax=None, name=None):
    """Cell-cell communication ligand-receptor dot plot (higher intensity = stronger interaction)."""
    df = load_plot_data(project, data).dropna(
        subset=["source", "target", "ligand_complex", "receptor_complex", "padj", magnitude]
    )
    if not df["padj"].between(0, 1).all():
        raise ValueError("padj must be between zero and one")
    pairs_x = list(dict.fromkeys((df["source"].astype(str) + " → " + df["target"].astype(str))))
    pairs_y = list(dict.fromkeys((df["ligand_complex"].astype(str) + " → " + df["receptor_complex"].astype(str))))
    h_mm = max(58, 22 + 5.2 * len(pairs_y))
    fig, ax, own = _start(ax, "double", h_mm)
    xi = {p: i for i, p in enumerate(pairs_x)}
    yi = {p: i for i, p in enumerate(pairs_y)}
    nlp = (-np.log10(df["padj"].clip(lower=1e-6))).clip(lower=0.15, upper=6.0)
    if magnitude == "magnitude_rank" and df[magnitude].between(0, 1).all():
        color_vals = 1.0 - df[magnitude].to_numpy(dtype=float)
        cbar_lbl = "Strength\n(1 - rank)"
    else:
        color_vals = df[magnitude].to_numpy(dtype=float)
        cbar_lbl = magnitude
    ax._bioflow_continuous = True
    marks = ax.scatter(
        (df["source"].astype(str) + " → " + df["target"].astype(str)).map(xi),
        (df["ligand_complex"].astype(str) + " → " + df["receptor_complex"].astype(str)).map(yi),
        c=color_vals,
        s=14.0 * nlp,
        cmap=cmap("dotplot"),
        edgecolors="none",
        linewidths=0,
    )
    ax.set_xticks(range(len(pairs_x)), pairs_x, rotation=90)
    ax.set_yticks(range(len(pairs_y)), pairs_y)
    ax.set_xlim(-0.6, max(len(pairs_x) - 0.4, 0.4))
    ax.set_ylim(len(pairs_y) - 0.5, -0.5)
    ax.spines[["left", "bottom"]].set_visible(False)
    ax.tick_params(length=0)
    cb = ax.figure.colorbar(marks, ax=ax, shrink=0.5, aspect=8, pad=0.02, anchor=(0, 1.0))
    cb.set_label(cbar_lbl, labelpad=2)
    cb.outline.set_linewidth(0.4)
    for value in (1, 2, 4):
        ax.scatter([], [], s=value * 14.0, edgecolors="none", linewidths=0,
                   color=lock()["lines"]["reference_line_color"], label=str(value), gid="neutral")
    ax.legend(title="-log10(FDR)", loc="lower left", bbox_to_anchor=(1.02, 0.0), labelspacing=0.5,
              alignment="left")
    return _finish(fig, ax, own, project, name or data)


def trajectory(project, data, x="UMAP1", y="UMAP2", time="dpt_pseudotime", genes=(), ax=None, name=None):
    """Pseudotime embedding with optional side-by-side binned gene expression trends."""
    df = load_plot_data(project, data).dropna(subset=[x, y, time])
    gene_list = [g for g in genes if g in df.columns]
    if gene_list:
        fig, (ax_emb, ax_tr), own = _split_panel(ax, 1, 2, width="double", height_mm=62, width_ratios=[1.05, 1.0])
    else:
        fig, ax_emb, own = _start(ax, "single", 62)
        ax_tr = None
    ax_emb._bioflow_continuous = True
    mark = ax_emb.scatter(
        df[x], df[y], c=df[time], s=point_size(len(df), ax_emb),
        alpha=point_alpha(len(df)), cmap=cmap("dotplot"), edgecolors="none", linewidths=0,
    )
    ax_emb.set_xticks([])
    ax_emb.set_yticks([])
    ax_emb.set(xlabel=x, ylabel=y)
    ax_emb.set_aspect("equal", adjustable="datalim")
    cb = ax_emb.figure.colorbar(mark, ax=ax_emb, shrink=0.6, aspect=10, pad=0.02)
    cb.set_label("Pseudotime", labelpad=2)
    cb.outline.set_linewidth(0.4)
    if ax_tr is not None:
        n_bins = min(12, max(2, int(df[time].nunique())))
        bins = pd.cut(df[time], n_bins) if df[time].nunique() > 1 else df[time]
        means = (
            df.groupby(bins, observed=True, as_index=False)[[time, *gene_list]]
            .mean()
            .sort_values(time)
        )
        gpal = palette_lock(project, "trajectory_genes", gene_list)
        for g in gene_list:
            ax_tr.plot(means[time], means[g], color=gpal[g], lw=lock()["lines"]["data_line_pt"], label=gene_label(g))
        ax_tr.set(xlabel="Pseudotime", ylabel="Mean expression")
        _legend_right(ax_tr, markerscale=1)
    return _finish(fig, ax_emb, own, project, name or data)


def upset(project, data, feature="gene", group="dataset", max_intersections=12, ax=None, name=None):
    """Minimalist UpSet intersection bar + membership dot-matrix plot inside constrained layout."""
    df = load_plot_data(project, data).dropna(subset=[feature, group])
    sets = df.groupby(feature)[group].agg(lambda values: tuple(sorted(set(map(str, values)))))
    counts = sets.value_counts().head(max_intersections)
    labels = sorted(df[group].astype(str).unique())
    fig, (ax_bar, ax_mat), own = _split_panel(
        ax, 2, 1, width="double", height_mm=max(72, 48 + 6 * len(labels)),
        height_ratios=[1.45, max(0.75, 0.28 * len(labels))],
    )
    positions = np.arange(len(counts))
    bar_col = lock()["palettes"]["categorical"][0]
    na_col = lock()["palettes"]["na"]
    ax_bar.bar(positions, counts.to_numpy(), color=bar_col, width=0.65, linewidth=0)
    ax_bar.set_ylabel("Intersection size")
    ax_bar.set_xticks([])
    ax_bar.spines["bottom"].set_visible(False)
    xlim = (-0.6, max(len(counts) - 0.4, 0.4))
    ax_bar.set_xlim(*xlim)
    for pos in positions:
        ax_mat.scatter([pos] * len(labels), range(len(labels)), s=24, color=na_col,
                       edgecolors="none", linewidths=0, zorder=1, gid="neutral")
    for pos, membership in enumerate(counts.index):
        rows = [labels.index(lbl) for lbl in membership if lbl in labels]
        if len(rows) >= 2:
            ax_mat.vlines(pos, min(rows), max(rows), color=bar_col, lw=lock()["lines"]["data_line_pt"], zorder=2)
        if rows:
            ax_mat.scatter([pos] * len(rows), rows, s=28, color=bar_col, edgecolors="none", linewidths=0, zorder=3)
    ax_mat.set_xlim(*xlim)
    ax_mat.set_ylim(len(labels) - 0.5, -0.5)
    ax_mat.set_yticks(range(len(labels)), labels)
    ax_mat.set_xticks([])
    ax_mat.tick_params(length=0)
    for sp in ax_mat.spines.values():
        sp.set_visible(False)
    return _finish(fig, ax_bar, own, project, name or data)


def quadrant(project, data, x="lfc_x", y="lfc_y", gene="gene", label_top=4, ax=None, name=None):
    """Four-quadrant effect concordance scatter plot."""
    df = load_plot_data(project, data).dropna(subset=[x, y])
    fig, ax, own = _start(ax, "double", 65)
    groups = np.where(df[x] * df[y] > 0, "Concordant", "Discordant")
    colors = palette_lock(project, "concordance", ["Concordant", "Discordant"])
    items = []
    per_group_n = max(1, label_top // 2)
    for grp in ("Discordant", "Concordant"):
        mask = groups == grp
        sub = df.loc[mask]
        if not len(sub):
            continue
        ax.scatter(sub[x], sub[y], s=point_size(len(df), ax) * 1.5, color=colors[grp],
                   alpha=point_alpha(len(df)), edgecolors="none", linewidths=0, label=f"{grp} ({len(sub)})")
        if gene in sub.columns:
            top = sub.loc[(sub[x].abs() + sub[y].abs()).nlargest(per_group_n).index]
            items.extend(
                (float(r[x]), float(r[y]), gene_label(str(r[gene])))
                for _, r in top.iterrows()
            )
    _ref_line(ax, "h", 0)
    _ref_line(ax, "v", 0)
    if items:
        _place_labels(ax, items, lock()["fonts"]["size_pt"]["annotation"])
    ax.set(xlabel=x, ylabel=y)
    r_val = float(df[x].corr(df[y])) if len(df) >= 2 and float(df[x].std()) > 0 and float(df[y].std()) > 0 else np.nan
    r_title = f"Pearson r = {r_val:.2f}" if np.isfinite(r_val) else "Concordance"
    _legend_right(ax, title=r_title, markerscale=1.5)
    return _finish(fig, ax, own, project, name or data)


def ma_plot(project, data, mean="baseMean", effect="log2FoldChange", padj="padj",
            alpha=0.05, lfc=0.0, ax=None, name=None, legend="right"):
    """MA plot (log abundance vs log2FC) coloring Up, Down, and NS distinctly.

    legend="right" puts a legend outside the axes; legend="corner" writes "N up" / "N down" inside the
    top and bottom right corners in the regulation colours (the volcano's style), so the panel needs no
    room beside it in a composite figure."""
    df = load_plot_data(project, data).dropna(subset=[mean, effect])
    df = df[df[mean] > 0]
    fig, ax, own = _start(ax, "single", 60)
    pal = palette_lock(project, "regulation", ["Up", "Down", "NS"])
    sig = df[padj].lt(alpha) if padj in df.columns else pd.Series(False, index=df.index)
    up = sig & (df[effect] > lfc)
    down = sig & (df[effect] < -lfc)
    s = min(max(point_size(len(df), ax) * 2.5, 2.0), 8.0)
    for mask, key, lbl in ((~(up | down), "NS", "NS"), (down, "Down", "Down"), (up, "Up", "Up")):
        sub = df.loc[mask]
        if len(sub):
            ax.scatter(sub[mean], sub[effect], s=s, edgecolors="none", linewidths=0,
                       alpha=0.6 if key == "NS" else 0.9, color=pal[key], label=f"{lbl} ({len(sub)})")
    ax.set(xscale="log", xlabel="Mean abundance", ylabel=effect)
    _ref_line(ax, "h", 0)
    if legend == "corner":
        fs = lock()["fonts"]["size_pt"]["annotation"]
        lo, hi = ax.get_ylim()
        m = max(abs(lo), abs(hi)) * 1.18
        ax.set_ylim(-m, m)
        ax.text(0.97, 0.97, f"{int(up.sum())} up", transform=ax.transAxes, ha="right", va="top",
                color=pal["Up"], fontsize=fs)
        ax.text(0.97, 0.03, f"{int(down.sum())} down", transform=ax.transAxes, ha="right", va="bottom",
                color=pal["Down"], fontsize=fs)
    else:
        _legend_right(ax, markerscale=1.4)
    return _finish(fig, ax, own, project, name or data)


def kaplan_meier(project, data, time="time", event="event", group="condition", ax=None, name=None):
    """Minimalist Kaplan-Meier survival step curves with censor ticks and log-rank P-value."""
    from scipy.stats import CensoredData, ecdf, logrank

    df = load_plot_data(project, data)
    if df[[time, event, group]].isna().any().any():
        raise ValueError("missing values in survival columns are not allowed")
    if (df[time] < 0).any() or not np.isfinite(df[time]).all() or not df[event].isin([0, 1]).all():
        raise ValueError("finite nonnegative times and binary event indicators required")
    groups = list(dict.fromkeys(df[group].astype(str)))
    if len(groups) != 2:
        raise ValueError("two groups required for log-rank comparison")
    fig, ax, own = _start(ax, "single", 62)
    colors = palette_lock(project, group, groups)
    samples = []
    for label in groups:
        sub = df.loc[df[group].astype(str) == label]
        sample = CensoredData.right_censored(sub[time].to_numpy(float), (sub[event] == 0).to_numpy())
        samples.append(sample)
        sf = ecdf(sample).sf
        xs = np.r_[0.0, sf.quantiles]
        ys = np.r_[1.0, sf.probabilities]
        ax.step(xs, ys, where="post", color=colors[label], lw=lock()["lines"]["data_line_pt"],
                label=f"{label} (n = {len(sub)})")
        cens = sub.loc[sub[event] == 0, time].to_numpy(float)
        if cens.size:
            c_idx = np.searchsorted(xs, cens, side="right") - 1
            c_prob = ys[np.clip(c_idx, 0, len(ys) - 1)]
            ax.scatter(cens, c_prob, marker="|", s=20, color=colors[label], linewidths=0.7, zorder=3)
    pval = float(logrank(*samples).pvalue) if int(df[event].sum()) > 0 else np.nan
    p_txt = f"Log-rank P = {pval:.3g}" if np.isfinite(pval) else "Log-rank P = NA"
    ax.legend(title=p_txt, loc="lower left")
    ax.set(xlabel="Time", ylabel="Survival probability", ylim=(0, 1.05))
    return _finish(fig, ax, own, project, name or data)



def _sample_order(df, sample="sample", by="condition"):
    if by in df:
        return list(df.sort_values(by, kind="stable")[sample].astype(str))
    return list(df[sample].astype(str))


def sample_bars(project, data, value, sample="sample", color="condition", ax=None, name=None, ylabel=None,
                scale=1.0, median_line=True):
    """One bar per sample (ordered by condition, coloured from the palette lock), e.g. library size or
    detected genes. A dashed line marks the median; nothing is flagged."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 50)
    order = _sample_order(df, sample, color)
    d = df.set_index(df[sample].astype(str)).loc[order]
    v = pd.to_numeric(d[value], errors="coerce") * scale
    cats = list(dict.fromkeys(d[color].astype(str))) if color in d else []
    pal = palette_lock(project, color, cats) if cats else {}
    cols = [pal[str(c)] for c in d[color].astype(str)] if cats else None
    ax.bar(range(len(d)), v.to_numpy(), color=cols, width=0.72, linewidth=0)
    if median_line:
        _ref_line(ax, "h", float(np.nanmedian(v)))
    ax.set_xticks(range(len(d)), order, rotation=90)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, len(d) - 0.4)
    ax.set_ylabel(ylabel or value)
    return _finish(fig, ax, own, project, name or f"{data}_{value}".replace("/", "_"))


def sample_boxes(project, data, sample="sample", color="condition", ax=None, name=None, ylabel="Value",
                 q=("q05", "q25", "q50", "q75", "q95"), density=None):
    """Distribution of values per sample from stored quantiles (5-25-50-75-95 %): box = IQR, line = median,
    whiskers = 5 and 95 %. Equal boxes mean the samples are comparable after normalisation."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 50)
    order = _sample_order(df, sample, color)
    d = df.set_index(df[sample].astype(str)).loc[order]
    cats = list(dict.fromkeys(d[color].astype(str))) if color in d else []
    pal = palette_lock(project, color, cats) if cats else {}
    lw = lock()["lines"]["data_line_pt"]
    dens = load_plot_data(project, density) if density else None
    ink = plt.rcParams["axes.edgecolor"]
    for i, (_, r) in enumerate(d.iterrows()):
        c = pal.get(str(r.get(color)), lock()["palettes"]["na"])
        lo, q1, med, q3, hi = (float(r[k]) for k in q)
        if dens is not None:  # violin from the stored density, a narrow box on top
            dd = dens[dens[sample].astype(str) == str(r[sample])]
            w = dd["y"].to_numpy(dtype=float)
            w = 0.42 * w / w.max()
            ax.fill_betweenx(dd["x"].to_numpy(dtype=float), i - w, i + w, color=c, alpha=0.4, lw=0)
            bw, bc = 0.09, ink
            ax.vlines(i, lo, q1, color=bc, lw=lw)
            ax.vlines(i, q3, hi, color=bc, lw=lw)
            ax.add_patch(plt.Rectangle((i - bw, q1), 2 * bw, q3 - q1, facecolor=plt.rcParams["axes.facecolor"],
                                       edgecolor=bc, lw=lw, zorder=3))
            ax.hlines(med, i - bw, i + bw, color=bc, lw=lw * 1.4, zorder=4)
            continue
        ax.vlines(i, lo, q1, color=c, lw=lw)
        ax.vlines(i, q3, hi, color=c, lw=lw)
        ax.add_patch(plt.Rectangle((i - 0.3, q1), 0.6, q3 - q1, facecolor=c, edgecolor=c, alpha=0.35, lw=lw))
        ax.hlines(med, i - 0.3, i + 0.3, color=c, lw=lw * 1.6)
    ax.set_xticks(range(len(d)), order, rotation=90)
    ax.tick_params(axis="x", length=0)
    ax.set_xlim(-0.6, len(d) - 0.4)
    ax.set_ylabel(ylabel)
    return _finish(fig, ax, own, project, name or data)


def outlier_map(project, data, sample="sample", color="condition", ax=None, name=None, title=None):
    """Robust PCA outlier map (Hubert, Rousseeuw & Vanden Branden 2005; rrcov plot type 'diagnostic'):
    score distance against orthogonal distance, dashed lines at the cut-offs; samples past either line
    are flagged and labelled."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 55)
    cats = list(dict.fromkeys(df[color].astype(str))) if color in df else ["all"]
    pal = palette_lock(project, color, cats) if color in df else {"all": lock()["palettes"]["na"]}
    ms = lock()["markers"]["strip_size"] * 2.2
    for c in cats:
        dd = df[df[color].astype(str) == c] if color in df else df
        ax.scatter(dd["sd"], dd["od"], s=ms, color=pal[c], linewidths=0.4, edgecolors="white", label=c, zorder=3)
    _ref_line(ax, "v", float(df["cutoff_sd"].iloc[0]))
    _ref_line(ax, "h", float(df["cutoff_od"].iloc[0]))
    out = df[df["outlier"].astype(str).str.lower().isin(["true", "1", "1.0"])]
    if len(out):
        _place_labels(ax, [(r["sd"], r["od"], str(r[sample])) for _, r in out.iterrows()],
                      lock()["fonts"]["size_pt"]["annotation"])
    ax.set_xlabel("Score distance")
    ax.set_ylabel("Orthogonal distance")
    ax.set_xlim(0, max(df["sd"].max(), df["cutoff_sd"].iloc[0]) * 1.15)
    ax.set_ylim(0, max(df["od"].max(), df["cutoff_od"].iloc[0]) * 1.15)
    _legend_right(ax, markerscale=1)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data)


def sample_metric_strips(project, data, metrics, sample="sample", color="condition", ax=None, name=None):
    """Per-sample QC numbers as stacked bar strips sharing one sample axis (labels drawn once), e.g.
    metrics=[("lib_size", "Reads (M)", 1e-6), ("n_detected", "Genes", 1), ("mito_percent", "Mito (%)", 1)].
    A dashed line marks each metric's median; nothing is flagged."""
    df = load_plot_data(project, data)
    metrics = [m for m in metrics if m[0] in df]
    fig, axes, own = _split_panel(ax, len(metrics), 1, width="single", height_mm=25 * len(metrics))
    order = _sample_order(df, sample, color)
    d = df.set_index(df[sample].astype(str)).loc[order]
    cats = list(dict.fromkeys(d[color].astype(str))) if color in d else []
    pal = palette_lock(project, color, cats) if cats else {}
    cols = [pal[str(c)] for c in d[color].astype(str)] if cats else None
    for i, (sub, (col, lab, scale)) in enumerate(zip(axes, metrics)):
        v = pd.to_numeric(d[col], errors="coerce").to_numpy(dtype=float) * scale
        sub.bar(range(len(d)), v, color=cols, width=0.72, linewidth=0)
        _ref_line(sub, "h", float(np.nanmedian(v)))
        sub.set_ylabel(lab)
        sub.set_xlim(-0.6, len(d) - 0.4)
        sub.yaxis.set_major_locator(plt.MaxNLocator(3))
        sub.tick_params(axis="x", length=0)
        if i < len(metrics) - 1:
            sub.set_xticks([])
            sub.spines["bottom"].set_visible(False)
        else:
            sub.set_xticks(range(len(d)), order, rotation=90)
    sub.figure.align_ylabels(axes)  # one column of y labels
    return _finish(fig, axes[0], own, project, name or data)


def dendrogram(project, data, labels, sample="sample", color="condition", ax=None, name=None,
               ylabel="Euclidean distance"):
    """Sample tree from an R hclust (merge/height as stored by the card), drawn top-down with
    leaf dots coloured by condition. Branch heights are the clustering distances."""
    tree = load_plot_data(project, data)
    lab = load_plot_data(project, labels)
    fig, ax, own = _start(ax, "single", 50)
    n = len(lab)
    merge = tree[["m1", "m2"]].to_numpy(dtype=int)
    h = tree["height"].to_numpy(dtype=float)
    # leaf order of R's hclust: walk the last merge depth-first, left then right
    def leaves(k):
        out = []
        for m in merge[k]:
            out += [-m - 1] if m < 0 else leaves(m - 1)
        return out
    order = leaves(len(merge) - 1)
    pos = {leaf: i for i, leaf in enumerate(order)}
    lw = lock()["lines"]["data_line_pt"]
    ink = plt.rcParams["axes.edgecolor"]
    xy = {}
    def node(m):
        return (pos[-m - 1], 0.0) if m < 0 else xy[m - 1]
    for k, (a, b) in enumerate(merge):
        (xa, ya), (xb, yb) = node(a), node(b)
        ax.plot([xa, xa, xb, xb], [ya, h[k], h[k], yb], color=ink, lw=lw, solid_capstyle="butt")
        xy[k] = ((xa + xb) / 2, h[k])
    names = lab[sample].astype(str).to_numpy()
    cats = list(dict.fromkeys(lab[color].astype(str))) if color in lab else []
    pal = palette_lock(project, color, cats) if cats else {}
    ms = lock()["markers"]["strip_size"] * 2.2
    for leaf, i in pos.items():
        c = pal.get(str(lab[color].iloc[leaf]), lock()["palettes"]["na"]) if cats else lock()["palettes"]["na"]
        ax.scatter([i], [0], s=ms, color=c, zorder=3, linewidths=0.4, edgecolors="white", clip_on=False)
    ax.set_xticks(range(n), [names[l] for l in order], rotation=90)
    ax.tick_params(axis="x", length=0)
    ax.spines["bottom"].set_visible(False)
    ax.set_xlim(-0.6, n - 0.4)
    ax.set_ylim(0, h.max() * 1.05)
    ax.set_ylabel(ylabel)
    return _finish(fig, ax, own, project, name or data)


def sample_density(project, data, sample="sample", color="condition", ax=None, name=None, xlabel="Value",
                   legend=True):
    """One density curve per sample (precomputed, e.g. stats::density), coloured by condition: curves that
    lie on top of each other mean comparable distributions."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 50)
    cats = list(dict.fromkeys(df[color].astype(str))) if color in df else []
    pal = palette_lock(project, color, cats) if cats else {}
    lw = lock()["lines"]["data_line_pt"]
    seen = set()
    for s_, dd in df.groupby(sample, sort=False):
        c = str(dd[color].iloc[0]) if cats else ""
        ax.plot(dd["x"], dd["y"], color=pal.get(c, lock()["palettes"]["na"]), lw=lw, alpha=0.9,
                label=c if c not in seen else None)
        seen.add(c)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("Density")
    ax.set_ylim(bottom=0)
    if cats and legend:
        ax.legend(frameon=False, loc="upper right", handlelength=1.2)
    return _finish(fig, ax, own, project, name or data)


def pvalue_hist(project, data, pvalue="pvalue", mean="baseMean", min_mean=1.0, bins=20, ax=None, name=None):
    """Histogram of raw P values (DESeq2 vignette: genes with baseMean > 1, breaks 0:20/20). A flat floor with a
    peak at 0 is healthy; a hump in the middle or a rise towards 1 points to a mis-specified model or batch."""
    df = load_plot_data(project, data).dropna(subset=[pvalue])
    if mean in df and min_mean is not None:
        df = df[df[mean] > min_mean]
    fig, ax, own = _start(ax, "single", 50)
    ax.hist(df[pvalue], bins=np.linspace(0, 1, bins + 1), color=lock()["palettes"]["categorical"][0],
            edgecolor=lock()["palettes"].get("grid_border", "#FFFFFF"), linewidth=0.3)
    ax.set_xlim(0, 1)
    ax.set_xlabel(r"$P$ value")
    ax.set_ylabel("Genes")
    return _finish(fig, ax, own, project, name or data)


def dispersion(project, data, ax=None, name=None):
    """DESeq2 plotDispEsts: gene-wise estimates, the fitted trend and the final (shrunken) dispersions
    against the mean of normalized counts, both log scaled."""
    df = load_plot_data(project, data)
    df = df[(df["baseMean"] > 0) & (df["gene_est"] > 0)]
    fig, ax, own = _start(ax, "single", 55)
    cat = lock()["palettes"]["categorical"]
    s = min(max(point_size(len(df), ax) * 2, 0.8), 4.0)
    ax.scatter(df["baseMean"], df["gene_est"], s=s, color=plt.rcParams["axes.edgecolor"], linewidths=0,
               alpha=0.5, label="Gene-wise", rasterized=len(df) > 5000)
    ax.scatter(df["baseMean"], df["final"], s=s, color=cat[6 % len(cat)], linewidths=0, alpha=0.6,
               label="Final", rasterized=len(df) > 5000)
    o = df.sort_values("baseMean")
    ax.plot(o["baseMean"], o["fitted"], color=cat[1], lw=lock()["lines"]["data_line_pt"] * 1.4, label="Fitted")
    ax.set(xscale="log", yscale="log", xlabel="Mean of normalized counts", ylabel="Dispersion")
    ax.legend(loc="lower right", bbox_to_anchor=(1.0, 0.1), markerscale=max(1.5, (9 / s) ** 0.5), handletextpad=0.1, frameon=False)
    return _finish(fig, ax, own, project, name or data)


# ---------------------------------------------------------------- WGCNA (bulk_wgcna)
def _module_colors(project, labels) -> dict:
    """Module colours from the palette lock (key 'wgcna_module'); M0 (grey, no module) in the style's na colour."""
    mods = [m for m in dict.fromkeys(str(x) for x in labels) if not m.startswith("M0")]
    mods.sort(key=lambda m: int(m[1:]) if m[1:].isdigit() else 999)
    cat = lock()["palettes"]["categorical"]
    pal = palette_lock(project, "wgcna_module", mods[:len(cat)])
    for i, m in enumerate(mods[len(cat):]):   # more modules than palette colours: reuse them in order
        pal[m] = cat[i % len(cat)]
    for m in dict.fromkeys(str(x) for x in labels):
        if m.startswith("M0"):
            pal[m] = lock()["palettes"].get("na", "#BDBDBD")
    return pal


def soft_threshold(project, data, power=None, r2_cut=0.85, ax=None, name=None):
    """pickSoftThreshold fit: signed scale-free R^2 and mean connectivity against the power, chosen power marked."""
    df = load_plot_data(project, data)
    fig, axes, own = _split_panel(ax, 1, 2, height_mm=45)
    ln = lock()["lines"]
    col = palette()[0]
    x = df["Power"].to_numpy(dtype=float)
    r2 = (-np.sign(df["slope"]) * df["SFT.R.sq"]).to_numpy(dtype=float)
    k = df["mean.k."].to_numpy(dtype=float)
    for a, y, lab in ((axes[0], r2, "Scale-free fit (signed R²)"), (axes[1], k, "Mean connectivity")):
        a.plot(x, y, color=col, lw=ln["data_line_pt"], marker="o", ms=2.5)
        if power is not None:
            a.axvline(power, lw=ln["reference_line_pt"], ls=(0, (3, 2)), color=ln["reference_line_color"])
        a.set_xlabel("Soft-threshold power")
        a.set_ylabel(lab)
    _ref_line(axes[0], "h", r2_cut)
    if own:
        return _finish(fig, axes[0], own, project, name or data)
    return axes[0]


def gene_dendrogram(project, tree, modules, ax=None, name=None, title=None):
    """Gene clustering tree (WGCNA's TOM dendrogram, R hclust merge/height) with the module colour bar below."""
    from scipy.cluster.hierarchy import dendrogram as _dend
    t = load_plot_data(project, tree)
    g = load_plot_data(project, modules)
    n = len(t) + 1
    a_, b_ = t["a"].to_numpy(dtype=int), t["b"].to_numpy(dtype=int)
    idx = lambda v: (-v - 1) if v < 0 else (n + v - 1)  # noqa: E731  R merge -> scipy linkage ids
    size = np.ones(2 * n - 1)
    Z = np.zeros((n - 1, 4))
    for i in range(n - 1):
        p, q = idx(a_[i]), idx(b_[i])
        size[n + i] = size[p] + size[q]
        Z[i] = (p, q, t["height"].iloc[i], size[n + i])
    fig, axes, own = _split_panel(ax, 2, 1, height_mm=50, height_ratios=[5, 1])
    ln = lock()["lines"]
    import sys
    if sys.getrecursionlimit() < 4 * n + 1000:   # scipy walks the tree recursively; gene trees are deep
        sys.setrecursionlimit(4 * n + 1000)
    with plt.rc_context({"lines.linewidth": ln["min_width_pt"]}):
        d = _dend(Z, ax=axes[0], no_labels=True, color_threshold=0, above_threshold_color="#5A5A5A")
    axes[0].set_ylabel("Height (1 - TOM)")
    axes[0].set_xticks([])
    for sp in ("top", "right", "bottom"):
        axes[0].spines[sp].set_visible(False)
    pal = _module_colors(project, g["label"])
    labs = g["label"].astype(str).to_numpy()[d["leaves"]]
    axes[1].imshow(np.array([[mpl_colors_to_rgba(pal[x]) for x in labs]]), aspect="auto", interpolation="nearest")
    axes[1].set_yticks([0], ["Module"])
    axes[1].set_xticks([])
    for sp in axes[1].spines.values():
        sp.set_visible(False)
    if title:
        axes[0].set_title(title)
    if own:
        return _finish(fig, axes[0], own, project, name or tree)
    return axes[0]


def module_trait(project, data, traits=None, ax=None, name=None, title=None, max_traits=12):
    """Module-trait heatmap as in the WGCNA tutorial: eigengene-trait correlation coloured on the diverging palette,
    each cell written 'r (BH padj)'; module colours on the left."""
    df = load_plot_data(project, data)
    if traits is not None:
        df = df[df["trait"].isin(traits)]
    trs = list(dict.fromkeys(df["trait"].astype(str)))[:max_traits]
    df = df[df["trait"].astype(str).isin(trs)]
    mods = [m for m in dict.fromkeys(df["label"].astype(str))]
    mods.sort(key=lambda m: (m.startswith("M0"), int(m[1:].split()[0]) if m[1:].split()[0].isdigit() else 999))
    M = df.pivot_table(index="label", columns="trait", values="cor").reindex(index=mods, columns=trs)
    Q = df.pivot_table(index="label", columns="trait", values="padj").reindex(index=mods, columns=trs)
    fig, ax, own = _start(ax, "single", 60)
    cm = plt.get_cmap(cmap("diverging"))
    mesh = ax.pcolormesh(M.to_numpy(dtype=float), cmap=cm, vmin=-1, vmax=1,
                         edgecolors=lock()["palettes"].get("grid_border", "#FFFFFF"), linewidth=0.5)
    ax.invert_yaxis()
    fs = lock()["fonts"]["size_pt"]["annotation"]   # one line per cell
    for i in range(M.shape[0]):
        for j in range(M.shape[1]):
            r, q = M.iat[i, j], Q.iat[i, j]
            if np.isfinite(r):
                ax.text(j + 0.5, i + 0.5, f"{r:.2f} ({_fmt_q(q)})", ha="center",
                        va="center", fontsize=fs, color="white" if abs(r) > 0.6 else "black")
    pal = _module_colors(project, mods)
    for i, m in enumerate(mods):
        ax.add_patch(plt.Rectangle((-0.45, i + 0.08), 0.35, 0.84, color=pal[m], clip_on=False, linewidth=0))
    ax.set_xlim(-0.5, len(trs))
    ax.set_yticks(np.arange(len(mods)) + 0.5, mods)
    ax.tick_params(axis="y", pad=12, length=0)
    ax.set_xticks(np.arange(len(trs)) + 0.5, trs, rotation=45 if len(trs) > 2 else 0,
                  ha="right" if len(trs) > 2 else "center", rotation_mode="anchor")
    ax.tick_params(axis="x", length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    cb = ax.figure.colorbar(mesh, ax=ax, shrink=0.6, aspect=10, pad=0.03)
    cb.set_label("Correlation (r)", labelpad=2)
    cb.outline.set_linewidth(0.4)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data)


def _fmt_q(q: float) -> str:
    if not np.isfinite(q):
        return "NA"
    return f"{q:.0e}".replace("e-0", "e-") if q < 0.001 else f"{q:.3f}" if q < 0.01 else f"{q:.2f}"


def mm_gs(project, data, module, ax=None, name=None, title=None, mm_cut=0.8, gs_cut=0.2, label_top=5):
    """Module membership against gene significance for one module (WGCNA tutorial 03), hub area dashed, top hubs
    named."""
    df = load_plot_data(project, data)
    df = df[df["label"].astype(str) == str(module)]
    fig, ax, own = _start(ax, "single", 55)
    pal = _module_colors(project, [module])
    x, y = df["MM"].abs().to_numpy(dtype=float), df["GS"].abs().to_numpy(dtype=float)
    ax.scatter(x, y, s=point_size(len(df), ax), color=pal[module], alpha=point_alpha(len(df)), edgecolors="none")
    _ref_line(ax, "v", mm_cut)
    _ref_line(ax, "h", gs_cut)
    hub = df[(df["MM"].abs() >= mm_cut) & (df["GS"].abs() >= gs_cut)]
    top = hub.assign(s=hub["MM"].abs() * hub["GS"].abs()).nlargest(label_top, "s")
    _place_labels(ax, [(a, b, gene_label(g)) for a, b, g in
                       zip(top["MM"].abs(), top["GS"].abs(), top["gene"].astype(str))],
                  lock()["fonts"]["size_pt"]["annotation"])
    r = np.corrcoef(x, y)[0, 1] if len(df) > 2 else np.nan
    ax.text(0.02, 0.98, f"r = {r:.2f}, {len(hub)} hubs", transform=ax.transAxes, ha="left", va="top",
            fontsize=lock()["fonts"]["size_pt"]["annotation"])
    tr = str(df["trait"].iloc[0]) if "trait" in df and len(df) else "trait"
    ax.set_xlabel(f"Module membership |MM| ({module})")
    ax.set_ylabel(f"Gene significance |GS| ({tr})")
    ax.set_xlim(0, 1.02)
    ax.set_ylim(0, max(1e-3, float(np.nanmax(y)) if len(y) else 1) * 1.15)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or f"{data}_{module}".replace("/", "_"))


# ---------------------------------------------------------------- bulk_ml_biomarkers (2026-12-11)
def lasso_cv(project, data, ax=None, name=None, title=None, ylabel="CV error"):
    """cv.glmnet curve as glmnet's plot.cv.glmnet draws it: mean CV error with its band against log(lambda),
    lambda.min and lambda.1se dashed, non-zero coefficients along the top."""
    df = load_plot_data(project, data).sort_values("lambda")
    fig, ax, own = _start(ax, "single", 50)
    ln = lock()["lines"]
    col = palette()[0]
    x = np.log(df["lambda"].to_numpy(dtype=float))
    ax.errorbar(x, df["cvm"], yerr=[df["cvm"] - df["cvlo"], df["cvup"] - df["cvm"]], fmt="o", ms=2.2, color=col,
                ecolor=mpl_colors_to_rgba(col, 0.45), elinewidth=ln["min_width_pt"], capsize=0)
    for k in ("lambda_min", "lambda_1se"):
        if k in df and pd.notna(df[k].iloc[0]):
            ax.axvline(np.log(float(df[k].iloc[0])), lw=ln["reference_line_pt"], ls=(0, (3, 2)),
                       color=ln["reference_line_color"])
    top = ax.secondary_xaxis("top")
    idx = np.linspace(0, len(df) - 1, min(6, len(df))).astype(int)
    top.set_xticks(x[idx], [str(int(v)) for v in df["nzero"].to_numpy()[idx]])
    top.tick_params(length=2)
    ax.set_xlabel("log(λ)")
    ax.set_ylabel(ylabel)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data.replace("/", "_"))


def lasso_path(project, data, selected=(), lam=None, ax=None, name=None, title=None, label_top=6):
    """LASSO coefficient paths against log(lambda) (glmnet plot(fit, xvar = "lambda")); selected genes coloured and
    the largest named at the chosen lambda, the rest grey."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 50)
    ln = lock()["lines"]
    sel = [str(g) for g in selected]
    cat = lock()["palettes"]["categorical"]
    pal = palette_lock(project, "ml_gene", sel[:len(cat)])
    for i, g in enumerate(sel[len(cat):]):   # long signatures: reuse the colours in order
        pal[g] = cat[i % len(cat)]
    na = lock()["palettes"]["na"]
    ends = []
    for g, d in df.groupby("gene", sort=False):
        d = d.sort_values("lambda")
        lams = d["lambda"].to_numpy(dtype=float)
        x = np.log(lams)
        coefs = d["coef"].to_numpy(dtype=float)
        on = str(g) in pal
        ax.plot(x, coefs, lw=ln["data_line_pt"] if on else ln["min_width_pt"], color=pal.get(str(g), na),
                zorder=3 if on else 1)
        if on and len(x):
            at = int(np.argmin(np.abs(lams - lam))) if lam is not None and lam > 0 else 0
            ends.append((x[0], float(coefs[0]), str(g), abs(float(coefs[at]))))
    if lam is not None:
        ax.axvline(np.log(lam), lw=ln["reference_line_pt"], ls=(0, (3, 2)), color=ln["reference_line_color"])
    ax.axhline(0, lw=ln["min_width_pt"], color=ln["reference_line_color"])
    ends = sorted(ends, key=lambda e: -e[3])[:label_top]
    _place_labels(ax, [(a, b, gene_label(g)) for a, b, g, _ in ends], lock()["fonts"]["size_pt"]["annotation"])
    ax.set_xlabel("log(λ)")
    ax.set_ylabel("Coefficient")
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data.replace("/", "_"))


def importance_bars(project, data, by="MeanDecreaseGini", selected=(), top=15, ax=None, name=None, title=None):
    """Random-forest importance, top genes as lollipops; the genes that enter the consensus coloured."""
    df = load_plot_data(project, data).sort_values(by, ascending=False).head(top).iloc[::-1]
    fig, ax, own = _start(ax, "single", 55)
    sel = set(map(str, selected))
    col, na = palette()[0], lock()["palettes"]["na"]
    cols = [col if str(g) in sel else na for g in df["gene"]]
    y = np.arange(len(df))
    ax.hlines(y, 0, df[by], color=cols, lw=lock()["lines"]["data_line_pt"])
    ax.scatter(df[by], y, color=cols, s=18, zorder=3, edgecolors="none")
    ax.set_yticks(y, [gene_label(g) for g in df["gene"].astype(str)])
    ax.set_ylim(-0.7, len(df) - 0.3)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    ax.set_xlabel(by.replace("MeanDecrease", "Mean decrease "))
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data.replace("/", "_"))


def roc_curves(project, curves, aucs, ax=None, name=None, title=None, max_genes=6):
    """pROC ROC curves, one per gene (highest AUC first), legend 'gene AUC (95% CI)'; chance diagonal dashed."""
    c = load_plot_data(project, curves)
    t = load_plot_data(project, aucs).sort_values("auc", ascending=False).head(max_genes)
    fig, ax, own = _start(ax, "single", 55)
    ln = lock()["lines"]
    pal = palette_lock(project, "ml_gene", list(t["gene"].astype(str)))
    for _, r in t.iterrows():
        d = c[c["gene"].astype(str) == str(r["gene"])].sort_values(["specificity", "sensitivity"],
                                                                     ascending=[False, True])
        ax.plot(1 - d["specificity"], d["sensitivity"], lw=ln["data_line_pt"], color=pal[str(r["gene"])],
                label=f"{gene_label(str(r['gene']))} {r['auc']:.2f} ({r['ci_low']:.2f}-{r['ci_high']:.2f})")
    ax.plot([0, 1], [0, 1], lw=ln["reference_line_pt"], ls=(0, (3, 2)), color=ln["reference_line_color"])
    ax.set_xlim(-0.01, 1.01)
    ax.set_ylim(-0.01, 1.01)
    ax.set_aspect("equal")
    ax.set_xlabel("1 - Specificity")
    ax.set_ylabel("Sensitivity")
    ax.legend(loc="lower right", frameon=False, handlelength=1.2, borderaxespad=0.2,
              fontsize=lock()["fonts"]["size_pt"]["annotation"], title="AUC (95% CI)",
              title_fontsize=lock()["fonts"]["size_pt"]["annotation"])
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or curves.replace("/", "_"))


# ---------------------------------------------------------------- bulk_prognostic_model (2026-12-11)
def km_curves(project, data, pvalue=None, hr=None, ax=None, name=None, title=None, group_order=None):
    """Kaplan-Meier curves as R survfit gave them (plot data: group, time, survival, n_events), censoring ticks,
    log-rank P and the hazard ratio written from the card's R results (nothing recomputed here)."""
    df = load_plot_data(project, data)
    groups = group_order or list(dict.fromkeys(df["group"].astype(str)))
    pal = palette_lock(project, "risk_group", groups)
    fig, ax, own = _start(ax, "single", 55)
    ln = lock()["lines"]
    for g in groups:
        d = df[df["group"].astype(str) == g].sort_values("time")
        n0 = int(d["n_at_risk"].iloc[0]) if len(d) else 0
        ax.step(d["time"], d["survival"], where="post", color=pal[g], lw=ln["data_line_pt"], label=f"{g} (n = {n0})")
        c = d[(d["n_events"] == 0) & (d["time"] > 0)]
        ax.scatter(c["time"], c["survival"], marker="|", s=14, color=pal[g], linewidths=0.6, zorder=3)
    txt = []
    if hr is not None:
        txt.append(f"HR = {hr[0]:.2f} ({hr[1]:.2f}-{hr[2]:.2f})")
    if pvalue is not None and np.isfinite(pvalue):
        txt.append(f"Log-rank P = {pvalue:.2g}")
    ax.legend(loc="upper right", frameon=False, title="\n".join(txt) or None, handlelength=1.2,
              title_fontsize=lock()["fonts"]["size_pt"]["annotation"])
    ax.set(xlabel="Time", ylabel="Survival probability", ylim=(0, 1.03))
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data.replace("/", "_"))


def risk_plot(project, data, cutoff=None, ax=None, name=None, title=None):
    """Patients ordered by risk score: the score (coloured by risk group, cut-off dashed) above, follow-up time with
    events and censoring below."""
    df = load_plot_data(project, data).sort_values("risk_score").reset_index(drop=True)
    fig, axes, own = _split_panel(ax, 2, 1, height_mm=55, height_ratios=[1, 1.2])
    groups = ["Low risk", "High risk"]
    pal = palette_lock(project, "risk_group", groups)
    x = np.arange(len(df))
    s = point_size(len(df), axes[0])
    axes[0].scatter(x, df["risk_score"], s=s, color=[pal[g] for g in df["risk_group"]], edgecolors="none")
    if cutoff is not None:
        _ref_line(axes[0], "h", cutoff)
    n_low = int((df["risk_group"] == "Low risk").sum())
    for a in axes:
        a.axvline(n_low - 0.5, lw=lock()["lines"]["reference_line_pt"], ls=(0, (3, 2)),
                  color=lock()["lines"]["reference_line_color"])
    axes[0].set_ylabel("Risk score")
    axes[0].set_xticks([])
    status = {"Event": palette_lock(project, "event_status", ["Event"])["Event"],
              "Censored": lock()["palettes"]["na"]}
    for lab, m in (("Censored", df["event"] == 0), ("Event", df["event"] == 1)):
        axes[1].scatter(x[m], df.loc[m, "time"], s=s, color=status[lab], edgecolors="none", label=lab)
    axes[1].set_ylabel("Follow-up time")
    axes[1].set_xlabel("Patients (by risk score)")
    axes[1].legend(loc="upper right", frameon=False, handletextpad=0.1, markerscale=1.5)
    if title:
        axes[0].set_title(title)
    if own:
        return _finish(fig, axes[0], own, project, name or data.replace("/", "_"))
    return axes[0]


def timeroc_curves(project, curves, aucs, ax=None, name=None, title=None, unit=""):
    """timeROC curves, one per evaluation time, legend 'time: AUC (95% CI)'."""
    c = load_plot_data(project, curves)
    t = load_plot_data(project, aucs).dropna(subset=["auc"])
    labels = [f"t = {v:g}{unit}" for v in t["time"]]
    pal = palette_lock(project, "eval_time", labels)
    fig, ax, own = _start(ax, "single", 55)
    ln = lock()["lines"]
    for lab, (_, r) in zip(labels, t.iterrows()):
        d = c[np.isclose(c["time"], r["time"])].sort_values(["fpr", "tpr"])
        ax.plot(d["fpr"], d["tpr"], lw=ln["data_line_pt"], color=pal[lab],
                label=f"{lab}: {r['auc']:.2f} ({r['ci_low']:.2f}-{r['ci_high']:.2f})", drawstyle="steps-post")
    ax.plot([0, 1], [0, 1], lw=ln["reference_line_pt"], ls=(0, (3, 2)), color=ln["reference_line_color"])
    ax.set(xlim=(-0.01, 1.01), ylim=(-0.01, 1.01), xlabel="1 - Specificity", ylabel="Sensitivity")
    ax.set_aspect("equal")
    ax.legend(loc="lower right", frameon=False, handlelength=1.2, title="AUC (95% CI)",
              fontsize=lock()["fonts"]["size_pt"]["annotation"], title_fontsize=lock()["fonts"]["size_pt"]["annotation"])
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or curves.replace("/", "_"))


def nomogram(project, points, total, ax=None, name=None, title=None):
    """rms nomogram redrawn from its own axis tables: a Points scale, one scale per variable (tick = value at its
    points), Total points and one survival-probability scale per time."""
    P = load_plot_data(project, points)
    T = load_plot_data(project, total)
    fig, ax, own = _start(ax, "double", 60)
    fs = lock()["fonts"]["size_pt"]["annotation"]
    lw = lock()["lines"]["min_width_pt"]
    col = lock()["lines"]["reference_line_color"]
    edge = plt.rcParams["axes.edgecolor"]
    rows = [("Points", np.linspace(0, 100, 11), [f"{v:g}" for v in np.linspace(0, 100, 11)], 100.0)]
    for v, d in P.groupby("variable", sort=False):
        rows.append((str(v), d["points"].to_numpy(dtype=float), [str(x) for x in d["value"]], 100.0))
    tp = T[T["axis"] == "Total points"]
    tmax = float(tp["points"].max()) if len(tp) else 100.0
    rows.append(("Total points", tp["points"].to_numpy(dtype=float), [f"{x:g}" for x in tp["value"]], tmax))
    for k, d in T[T["axis"] != "Total points"].groupby("axis", sort=False):
        rows.append((str(k), d["points"].to_numpy(dtype=float), [f"{x:g}" for x in d["value"]], tmax))
    for i, (lab, pos, ticks, scale) in enumerate(rows):
        y = -i
        xs = pos / scale * 100.0
        if len(xs):
            ax.hlines(y, xs.min(), xs.max(), color=edge, lw=lw)
            ax.vlines(xs, y, y + 0.15, color=edge, lw=lw)
            last = None
            for x_, t_ in sorted(zip(xs, ticks)):   # skip a label that would touch the previous one
                if last is None or x_ - last >= 1.2 * max(len(t_), 2):
                    ax.text(x_, y + 0.22, t_, ha="center", va="bottom", fontsize=fs)
                    last = x_
        ax.text(-3, y, lab, ha="right", va="center")
        if lab == "Total points":
            ax.axhline(y + 0.55, color=col, lw=lw, ls=(0, (3, 2)))
    ax.set_xlim(-22 if own else -2, 104)
    ax.set_ylim(-len(rows) + 0.5, 0.8)
    ax.axis("off")
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or points.replace("/", "_"))


def calibration_plot(project, data, ax=None, name=None, title=None, unit=""):
    """rms calibrate as plot.calibrate draws it: observed KM survival (95% bars) against the predicted per group,
    bootstrap-corrected values as crosses, one colour per time; the diagonal dashed."""
    df = load_plot_data(project, data)
    times = list(dict.fromkeys(df["time"]))
    labels = [f"t = {v:g}{unit}" for v in times]
    pal = palette_lock(project, "eval_time", labels)
    fig, ax, own = _start(ax, "single", 55)
    ln = lock()["lines"]
    for t_, lab in zip(times, labels):
        d = df[df["time"] == t_].sort_values("predicted")
        ax.errorbar(d["predicted"], d["observed"], yerr=1.96 * d["se"], color=pal[lab], lw=ln["data_line_pt"],
                    marker="o", ms=2.5, elinewidth=ln["min_width_pt"], capsize=0, label=lab)
        ax.scatter(d["predicted"], d["observed_corrected"], marker="x", s=10, color=pal[lab],
                   linewidths=ln["min_width_pt"], zorder=3)
    ax.plot([0, 1], [0, 1], lw=ln["reference_line_pt"], ls=(0, (3, 2)), color=ln["reference_line_color"])
    ax.set(xlim=(0, 1.02), ylim=(0, 1.02), xlabel="Predicted survival", ylabel="Observed survival (KM)")
    ax.set_aspect("equal")
    ax.legend(loc="upper left", frameon=False, handlelength=1.2)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data.replace("/", "_"))


def _spread_vertical_positions(ys: list[float], min_sep: float, lo: float, hi: float) -> list[float]:
    """Deterministic 1D repulsion so right-side heatmap gene callouts never overlap."""
    if len(ys) <= 1:
        return list(ys)
    pos = [min(max(float(y), lo), hi) for y in ys]
    for _ in range(4):
        for i in range(1, len(pos)):
            if pos[i] - pos[i - 1] < min_sep:
                pos[i] = pos[i - 1] + min_sep
        if pos[-1] > hi:
            shift = pos[-1] - hi
            pos = [p - shift for p in pos]
        for i in range(len(pos) - 2, -1, -1):
            if pos[i + 1] - pos[i] < min_sep:
                pos[i] = pos[i + 1] - min_sep
        if pos[0] < lo:
            shift = lo - pos[0]
            pos = [p + shift for p in pos]
    return pos


def branched_fate_heatmap(
    project,
    data="branched_fate_heatmap",
    left_label="Fate 1",
    pre_label="Pre-branch",
    right_label="Fate 2",
    cluster_col="cluster",
    mark_genes=(),
    z_lim=2.5,
    ax=None,
    name=None,
):
    """Canonical Monocle-style branched fate heatmap (Pre-branch center -> left/right fates).

    Expects `plot_data/<data>.csv` with genes as index (or first text column), an optional
    `cluster_col` grouping rows into fate modules, and numeric pseudotime Z-score columns ordered
    from `left_label` through center `pre_label` to `right_label`.
    """
    df = _matrix_df(load_plot_data(project, data))
    if cluster_col in df.columns:
        clusters = df[cluster_col].astype(str)
        num_cols = [c for c in df.columns if c != cluster_col and pd.api.types.is_numeric_dtype(df[c])]
    else:
        clusters = pd.Series(pre_label, index=df.index)
        num_cols = [c for c in df.columns if pd.api.types.is_numeric_dtype(df[c])]
    if not num_cols:
        raise ValueError(f"branched_fate_heatmap: no numeric pseudotime columns in {data!r}")

    mat_df = df[num_cols].apply(pd.to_numeric, errors="coerce")
    cluster_order = list(dict.fromkeys(clusters))
    n_col = mat_df.shape[1]
    gap_rows = max(1, int(round(len(mat_df) * 0.04)))

    blocks: list[np.ndarray] = []
    block_spans: list[tuple[float, float, str]] = []
    gene_y: dict[str, float] = {}
    cursor = 0
    for idx_b, cname in enumerate(cluster_order):
        if idx_b > 0:
            blocks.append(np.full((gap_rows, n_col), np.nan, dtype=float))
            cursor += gap_rows
        sub = mat_df[clusters == cname]
        y0 = float(cursor)
        for offset, gname in enumerate(sub.index.astype(str)):
            gene_y[gname] = float(cursor + offset) + 0.5
        blocks.append(sub.to_numpy(dtype=float))
        cursor += len(sub)
        block_spans.append((y0, float(cursor), cname))

    stacked = np.vstack(blocks)
    total_rows = float(stacked.shape[0])
    fig, ax, own = _start(ax, "double", 72)
    ax._bioflow_continuous = True

    L = lock()
    fs = float(L["fonts"]["size_pt"]["base"])
    border = L["palettes"].get("grid_border", "#FFFFFF")
    ref_col = L["lines"]["reference_line_color"]
    cm = plt.get_cmap(cmap("diverging")).with_extremes(bad=border)
    pal = palette_lock(
        project,
        "branched_fate",
        list(dict.fromkeys([pre_label, left_label, right_label, *cluster_order])),
    )

    lim = max(float(z_lim), 1e-12)
    im = ax.imshow(
        np.ma.masked_invalid(stacked),
        cmap=cm,
        vmin=-lim,
        vmax=lim,
        aspect="auto",
        interpolation="nearest",
        extent=(0.0, float(n_col), total_rows, 0.0),
        rasterized=True,
    )

    mid = float(n_col) / 2.0
    for y0, y1, cname in block_spans:
        ax.plot(
            [mid, mid],
            [y0, y1],
            ls=(0, (3, 2)),
            lw=L["lines"]["reference_line_pt"],
            color=border,
            zorder=3,
        )
        ax.add_patch(
            plt.Rectangle(
                (-n_col * 0.030, y0),
                n_col * 0.018,
                y1 - y0,
                facecolor=pal[cname],
                edgecolor="none",
                linewidth=0,
            )
        )

    bar_gap = max(0.45, total_rows * 0.025)
    bar_h = max(0.85, total_rows * 0.048)
    y_bar_top = -(bar_gap + bar_h)
    half_span = max(1.0, float(n_col) * 0.05)
    for x0, x1, key in (
        (0.0, max(0.0, mid - half_span), left_label),
        (max(0.0, mid - half_span), min(float(n_col), mid + half_span), pre_label),
        (min(float(n_col), mid + half_span), float(n_col), right_label),
    ):
        if x1 > x0:
            ax.add_patch(
                plt.Rectangle(
                    (x0, y_bar_top),
                    x1 - x0,
                    bar_h,
                    facecolor=pal[key],
                    edgecolor="none",
                    linewidth=0,
                )
            )

    y_hdr = y_bar_top - max(0.45, total_rows * 0.025)
    ax.text(0.0, y_hdr, f"\u2190 {left_label}", ha="left", va="bottom", fontsize=fs)
    ax.text(mid, y_hdr, pre_label, ha="center", va="bottom", fontsize=fs)
    ax.text(float(n_col), y_hdr, f"{right_label} \u2192", ha="right", va="bottom", fontsize=fs)

    present_marks = [str(g) for g in mark_genes if str(g) in gene_y]
    present_marks = sorted(dict.fromkeys(present_marks), key=lambda g: gene_y[g])
    if present_marks:
        raw_ys = [gene_y[g] for g in present_marks]
        min_sep = max(1.0, total_rows * (fs * 1.45 / 145.0))
        adj_ys = _spread_vertical_positions(raw_ys, min_sep=min_sep, lo=0.5, hi=max(0.5, total_rows - 0.5))
        x_start = float(n_col) + n_col * 0.008
        x_end = float(n_col) + n_col * 0.045
        x_txt = float(n_col) + n_col * 0.056
        for gname, y_raw, y_adj in zip(present_marks, raw_ys, adj_ys):
            ax.plot([x_start, x_end], [y_raw, y_adj], color=ref_col, lw=L["lines"]["min_width_pt"])
            ax.text(x_txt, y_adj, gene_label(gname), ha="left", va="center", fontsize=fs)
        ax.set_xlim(-n_col * 0.036, float(n_col) * 1.24)
    else:
        ax.set_xlim(-n_col * 0.036, float(n_col))

    ax.set_ylim(total_rows, y_hdr - max(2.2, total_rows * 0.14))
    ax.set_xticks([])
    ax.set_yticks([(y0 + y1) / 2.0 for y0, y1, _ in block_spans], [c for _, _, c in block_spans])
    ax.tick_params(length=0, pad=3)
    for sp in ax.spines.values():
        sp.set_visible(False)

    cb = ax.figure.colorbar(im, ax=ax, shrink=0.55, aspect=10, pad=0.02)
    cb.set_label("Row Z-score", labelpad=2)
    cb.outline.set_linewidth(0.4)
    return _finish(fig, ax, own, project, name or data.replace("/", "_"))
