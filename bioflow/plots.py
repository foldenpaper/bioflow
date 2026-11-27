"""Standard figures drawn ONLY from plot_data CSVs (never from AnnData).

Each function: read plot data -> draw with the style lock and the project's palette lock
-> save PDF+PNG with the automatic figure check. Change style.json and re-run these to
restyle every figure without recomputing anything.
"""
from __future__ import annotations

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

from .figures import apply_style, fig_size, load_plot_data, palette_lock, save_figure


def _out(project, name):
    return Path(project) / "results" / "figures" / name


def embedding(project, data: str = "umap", color: str = "cell_type", x: str = "UMAP1",
              y: str = "UMAP2", name: str | None = None, point_size: float = 3):
    apply_style()
    df = load_plot_data(project, data)
    cats = sorted(df[color].astype(str).unique())
    pal = palette_lock(project, color, cats)
    fig, ax = plt.subplots(figsize=fig_size("single", 70))
    for c in cats:
        d = df[df[color].astype(str) == c]
        ax.scatter(d[x], d[y], s=point_size, color=pal[c], label=c, linewidths=0)
    ax.set_xlabel(x)
    ax.set_ylabel(y)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.legend(loc="center left", bbox_to_anchor=(1, 0.5), markerscale=2, handletextpad=0.2)
    out = save_figure(fig, _out(project, name or f"{data}_{color}"))
    plt.close(fig)
    return out


def volcano(project, data: str, lfc: float = 1.0, padj: float = 0.05, label_top: int = 6,
            name: str | None = None):
    apply_style()
    df = load_plot_data(project, data).dropna(subset=["log2FoldChange", "padj"])
    df["nlp"] = -np.log10(df["padj"].clip(lower=1e-300))
    up = (df.log2FoldChange >= lfc) & (df.padj < padj)
    down = (df.log2FoldChange <= -lfc) & (df.padj < padj)
    pal = palette_lock(project, "regulation", ["Up", "Down", "NS"])
    fig, ax = plt.subplots(figsize=fig_size("single", 65))
    for mask, lab in ((~(up | down), "NS"), (down, "Down"), (up, "Up")):
        ax.scatter(df.loc[mask, "log2FoldChange"], df.loc[mask, "nlp"], s=4, linewidths=0,
                   color=pal[lab], label=f"{lab} ({int(mask.sum())})")
    for _, r in df[up | down].nlargest(label_top, "nlp").iterrows():
        ax.annotate(r["gene"], (r["log2FoldChange"], r["nlp"]), fontsize=6,
                    xytext=(3, 2), textcoords="offset points")
    ax.axvline(lfc, lw=0.5, ls="--", color="#9E9E9E")
    ax.axvline(-lfc, lw=0.5, ls="--", color="#9E9E9E")
    ax.axhline(-np.log10(padj), lw=0.5, ls="--", color="#9E9E9E")
    ax.set_ylim(bottom=0)
    ax.set_xlabel("log2 fold change")
    ax.set_ylabel("-log10 adjusted P")
    ax.legend(loc="upper left", markerscale=2)
    out = save_figure(fig, _out(project, name or data))
    plt.close(fig)
    return out


def spatial(project, data: str = "spatial_clusters", color: str = "leiden",
            name: str | None = None, point_size: float = 12):
    apply_style()
    df = load_plot_data(project, data)
    cats = sorted(df[color].astype(str).unique())
    pal = palette_lock(project, color, cats)
    fig, ax = plt.subplots(figsize=fig_size("single", 70))
    for c in cats:
        d = df[df[color].astype(str) == c]
        ax.scatter(d["x"], d["y"], s=point_size, color=pal[c], label=c, linewidths=0, marker="h")
    ax.set_aspect("equal")
    ax.invert_yaxis()
    ax.axis("off")
    ax.legend(loc="center left", bbox_to_anchor=(1, 0.5), markerscale=1)
    out = save_figure(fig, _out(project, name or f"{data}_{color}"))
    plt.close(fig)
    return out
