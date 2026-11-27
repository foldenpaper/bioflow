"""Standard figures drawn ONLY from plot_data CSVs (never from AnnData).

Every function takes `ax=None`:
- ax=None: draw a stand-alone figure, save PDF+PNG with the automatic check, return paths.
- ax given: draw into that panel of a layout() figure and return the Axes.

Colors for categories come from the project's palette_lock.json, so a cell type or
condition has the same color in every figure. Restyle by editing style.json and re-running.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from .figures import (apply_style, cmap, fig_size, gene_label, load_plot_data, lock, palette_lock,
                      point_size, save_figure)


def _start(ax, width="single", height_mm=60):
    apply_style()
    if ax is not None:
        return ax.figure, ax, False
    fig, ax = plt.subplots(figsize=fig_size(width, height_mm), layout="constrained")
    return fig, ax, True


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


def embedding(project, data="umap", color="cell_type", x="UMAP1", y="UMAP2", ax=None,
              name=None, legend="right", title=None):
    """UMAP/tSNE colored by a category. legend: 'right', 'on_data' (labels at centroids) or None."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 65)
    cats = sorted(df[color].astype(str).unique())
    pal = palette_lock(project, color, cats)
    s = point_size(len(df))
    order = np.random.default_rng(0).permutation(len(df))  # no category drawn entirely on top
    d = df.iloc[order]
    ax.scatter(d[x], d[y], s=s, c=[pal[str(v)] for v in d[color]], linewidths=0, rasterized=len(df) > 5000)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.set_aspect("equal", adjustable="datalim")
    if legend == "on_data":
        for c in cats:
            cx, cy = df.loc[df[color].astype(str) == c, [x, y]].median()
            ax.text(cx, cy, c, ha="center", va="center", fontsize=lock()["fonts"]["size_pt"]["annotation"],
                    path_effects=[pe.withStroke(linewidth=1.6, foreground="white")])
    elif legend == "right":
        for c in cats:
            ax.scatter([], [], s=12, color=pal[c], label=c, linewidths=0)
        _legend_right(ax, markerscale=1)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or f"{data}_{color}")


def dotplot(project, data="marker_dotplot", ax=None, name=None, group="cell_type", gene="gene",
            mean="mean_expr", frac="frac_expr", max_size=40):
    """Marker dot plot: color = scaled mean expression, size = fraction of cells expressing."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 55)
    groups = list(dict.fromkeys(df[group].astype(str)))
    genes = list(dict.fromkeys(df[gene].astype(str)))
    df = df.assign(_g=df[group].astype(str), _x=df[gene].astype(str))
    df["_scaled"] = df.groupby("_x")[mean].transform(lambda v: (v - v.min()) / (v.max() - v.min() + 1e-9))
    xi = {g: i for i, g in enumerate(genes)}
    yi = {g: i for i, g in enumerate(groups)}
    sc_ = ax.scatter(df["_x"].map(xi), df["_g"].map(yi), s=df[frac].clip(0, 1) * max_size,
                     c=df["_scaled"], cmap=cmap("sequential"), vmin=0, vmax=1, linewidths=0)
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
        ax.scatter([], [], s=f * max_size, color="#6E6E6E", label=f"{int(f * 100)}%", gid="neutral")
    ax.legend(title="Expressing", loc="lower left", bbox_to_anchor=(1.02, 0.0), labelspacing=0.5,
              alignment="left")
    return _finish(fig, ax, own, project, name or data)


def composition(project, data="umap", group="sample", color="cell_type", by="condition", ax=None,
                name=None):
    """Stacked bars of category proportions per sample, samples ordered by condition."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 55)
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
    ax.set_ylabel("Fraction of cells")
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


def volcano(project, data, lfc=1.0, padj=0.05, label_top=6, ax=None, name=None, title=None):
    df = load_plot_data(project, data).dropna(subset=["log2FoldChange", "padj"])
    fig, ax, own = _start(ax, "single", 60)
    df["nlp"] = -np.log10(df["padj"].clip(lower=1e-300))
    up = (df.log2FoldChange >= lfc) & (df.padj < padj)
    down = (df.log2FoldChange <= -lfc) & (df.padj < padj)
    pal = palette_lock(project, "regulation", ["Up", "Down", "NS"])
    s = lock()["markers"]["strip_size"] * 0.6
    for mask, lab in ((~(up | down), "NS"), (down, "Down"), (up, "Up")):
        ax.scatter(df.loc[mask, "log2FoldChange"], df.loc[mask, "nlp"], s=s, linewidths=0,
                   color=pal[lab], label=f"{lab} ({int(mask.sum())})")
    lim = max(abs(df.log2FoldChange).max(), lfc) * 1.15
    for _, r in df[up | down].nlargest(label_top, "nlp").iterrows():
        right = r["log2FoldChange"] > 0.5 * lim  # labels point inward so they stay inside the panel
        ax.annotate(gene_label(r["gene"]), (r["log2FoldChange"], r["nlp"]),
                    fontsize=lock()["fonts"]["size_pt"]["annotation"], xytext=(-3 if right else 3, 0),
                    textcoords="offset points", va="center", ha="right" if right else "left")
    _ref_line(ax, "v", lfc)
    _ref_line(ax, "v", -lfc)
    _ref_line(ax, "h", -np.log10(padj))
    ax.set_xlim(-lim, lim)
    ax.set_ylim(bottom=0)
    ax.set_xlabel(r"log$_2$ fold change")
    ax.set_ylabel(r"$-$log$_{10}$ adjusted $P$")
    ax.legend(loc="upper left", markerscale=1.5, handletextpad=0.1)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data)


def sample_expression(project, data, genes=None, condition="condition", ax=None, name=None,
                      value="log_cpm", ylabel=r"log$_2$ CPM (pseudobulk)"):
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
    ax.set_xticks(range(len(genes)), [gene_label(g) for g in genes])
    ax.set_xlim(-0.6, len(genes) - 0.4)
    ax.set_ylabel(ylabel)
    n = df.groupby(condition)["sample"].nunique() if "sample" in df else None
    labels = [f"{c} (n = {n[c]})" if n is not None else c for c in conds]
    handles = [plt.Line2D([], [], ls="", marker="o", ms=3.5, color=pal[c]) for c in conds]
    ax.legend(handles, labels, loc="lower left", bbox_to_anchor=(0, 1.0), ncol=len(conds),
              borderaxespad=0.2)
    return _finish(fig, ax, own, project, name or f"{data}_box")


def spatial(project, data="spatial_clusters", color="leiden", ax=None, name=None, title=None,
            spot="auto"):
    """Spatial map colored by a category.

    spot='auto': spot-based data (<= 20,000 spots, e.g. Visium) is drawn as hexagons sized in
    data units from the spot spacing, so spots tile correctly at any panel size; cell-level
    data is drawn as small points."""
    from matplotlib.collections import PatchCollection
    from matplotlib.patches import RegularPolygon
    from scipy.spatial import cKDTree

    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 65)
    cats = sorted(df[color].astype(str).unique())
    pal = palette_lock(project, color, cats)
    xy = df[["x", "y"]].to_numpy(float)
    colors = [pal[str(v)] for v in df[color]]
    if spot == "hex" or (spot == "auto" and len(df) <= 20000):
        d, _ = cKDTree(xy).query(xy, k=2)
        spacing = float(np.median(d[:, 1]))
        hexes = [RegularPolygon(p, 6, radius=spacing / np.sqrt(3) * 0.98) for p in xy]
        ax.add_collection(PatchCollection(hexes, facecolors=colors, linewidths=0))
        ax.set_xlim(xy[:, 0].min() - spacing, xy[:, 0].max() + spacing)
        ax.set_ylim(xy[:, 1].min() - spacing, xy[:, 1].max() + spacing)
        marker = "h"
    else:
        ax.scatter(xy[:, 0], xy[:, 1], s=point_size(len(df)), c=colors, linewidths=0)
        marker = "o"
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.axis("off")
    for c in cats:
        ax.scatter([], [], s=14, color=pal[c], label=c, marker=marker, linewidths=0)
    _legend_right(ax, markerscale=1)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or f"{data}_{color}")


def heatmap(project, data, ax=None, name=None, center=0.0, label="z-score", annotate=False):
    """Matrix heatmap (rows x columns from the CSV). Diverging colors when center is set."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 55)
    vals = df.values.astype(float)
    if center is not None:
        lim = np.nanmax(np.abs(vals - center))
        im = ax.imshow(vals, cmap=cmap("diverging"), vmin=center - lim, vmax=center + lim)
    else:
        im = ax.imshow(vals, cmap=cmap("sequential"))
    ax.set_xticks(range(df.shape[1]), df.columns.astype(str), rotation=90)
    ax.set_yticks(range(df.shape[0]), df.index.astype(str))
    ax.tick_params(length=0)
    for sp in ax.spines.values():
        sp.set_visible(False)
    if annotate:
        for (i, j), v in np.ndenumerate(vals):
            ax.text(j, i, f"{v:.1f}", ha="center", va="center",
                    fontsize=lock()["fonts"]["size_pt"]["annotation"])
    cb = ax.figure.colorbar(im, ax=ax, shrink=0.6, aspect=10, pad=0.03)
    cb.set_label(label, labelpad=2)
    cb.outline.set_linewidth(0.4)
    return _finish(fig, ax, own, project, name or data)
