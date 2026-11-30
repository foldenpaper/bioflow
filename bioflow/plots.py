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
                      point_alpha, root_figure,
                      point_size, save_figure)


def _start(ax, width="single", height_mm=60):
    apply_style()
    if ax is not None:
        return root_figure(ax), ax, False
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
    sc_ = ax.scatter(df["_x"].map(xi), df["_g"].map(yi), s=df[frac].clip(0, 1) * max_size,
                     c=df["_scaled"], cmap=cmap("sequential"), vmin=0, vmax=1, linewidths=0)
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
        ax.scatter([], [], s=f * max_size, color="#6E6E6E", label=f"{int(f * 100)}%", gid="neutral")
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
                   label=f"{lab} ({int(mask.sum())})", rasterized=len(df) > 5000)
    lim = max(abs(df.log2FoldChange).max(), lfc) * 1.15
    _ref_line(ax, "v", lfc)
    _ref_line(ax, "v", -lfc)
    _ref_line(ax, "h", -np.log10(padj))
    ax.set_xlim(-lim, lim)
    ax.set_ylim(0, df["nlp"].max() * 1.08 + 0.1)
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
    ax.legend(loc="upper left", markerscale=max(1.5, (9 / s) ** 0.5), handletextpad=0.1)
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


def pca(project, data="pca", color="condition", label="sample", ax=None, name=None, title=None):
    """Samples in PC1/PC2 (axis titles carry the % variance), one labelled dot per biological sample."""
    df = load_plot_data(project, data)
    fig, ax, own = _start(ax, "single", 60)
    x = next(c for c in df.columns if c.startswith("PC1"))
    y = next(c for c in df.columns if c.startswith("PC2"))
    cats = list(dict.fromkeys(df[color].astype(str)))
    pal = palette_lock(project, color, cats)
    ms = lock()["markers"]["strip_size"] * 2.2
    for c in cats:
        d = df[df[color].astype(str) == c]
        ax.scatter(d[x], d[y], s=ms, color=pal[c], linewidths=0.4, edgecolors="white", label=c, zorder=3)
    if label and label in df and len(df) <= 12:  # more labels than that only hide the points
        _place_labels(ax, [(r[x], r[y], str(r[label])) for _, r in df.iterrows()],
                      lock()["fonts"]["size_pt"]["annotation"])
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    pad = lambda v: (v.max() - v.min()) * 0.15 + 1e-9  # noqa: E731
    ax.set_xlim(df[x].min() - pad(df[x]), df[x].max() + pad(df[x]))
    ax.set_ylim(df[y].min() - pad(df[y]), df[y].max() + pad(df[y]))
    _legend_right(ax, markerscale=1)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or f"{data}_{color}".replace("/", "_"))


def enrichment(project, data, ax=None, name=None, title=None, term="term", score="score", padj="padj",
               top=10, alpha=0.05, xlabel="Score", pretty=False):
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
    names = [str(t).removeprefix("HALLMARK_").replace("_", " ").capitalize()
             if pretty or str(t).startswith("HALLMARK_") or ("_" in str(t) and str(t).isupper()) else str(t)
             for t in df[term]]
    ax.set_yticks(range(len(df)), names)
    ax.axvline(0, color=lock()["lines"]["reference_line_color"], lw=lock()["lines"]["reference_line_pt"])
    ax.set_xlabel(xlabel)
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    handles = [plt.Rectangle((0, 0), 1, 1, color=pal[k]) for k in ("Up", "Down", "NS")]
    ax.legend(handles, ["Up", "Down", f"padj ≥ {alpha}"], loc="lower right", handlelength=0.8)
    if title:
        ax.set_title(title)
    return _finish(fig, ax, own, project, name or data.replace("/", "_"))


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

    line_mm = 2.65
    header_pad_bot_mm = 1.6
    header_pad_top_mm = 0.6
    header_mm = n_pw * line_mm + header_pad_bot_mm + header_pad_top_mm
    tick_row_mm = 2.3
    ticks_ax_mm = tick_row_mm * n_pw
    bar_ax_mm = 3.1
    gap_mm = 1.5
    top_mm = 6.2
    bottom_mm = 9.8
    default_curve_body_mm = 38.0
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

    curve_lw = max(float(ln["data_line_pt"]), 1.05)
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
        ax_curve.set_title((title_map or {}).get(cmp_name, cmp_name), fontsize=fs["title"], fontweight="bold", pad=3)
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
                    fontweight="bold", ha="left", va="center", zorder=3)
        ax_bar.text(0.97 * n_genes, 0.5, right_lbl, color="white", fontsize=fs["annotation"],
                    fontweight="bold", ha="right", va="center", zorder=3)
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
