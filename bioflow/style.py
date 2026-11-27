"""Single entry point for figure styling. All values come from style/style_lock.json."""
from __future__ import annotations

import json
from functools import lru_cache
from pathlib import Path

import matplotlib as mpl
from matplotlib import font_manager

LOCK = Path(__file__).resolve().parent.parent / "style" / "style_lock.json"
MM = 1 / 25.4


@lru_cache(maxsize=1)
def lock() -> dict:
    return json.loads(LOCK.read_text(encoding="utf-8"))


def _font() -> str:
    available = {f.name for f in font_manager.fontManager.ttflist}
    for name in lock()["fonts"]["family"]:
        if name in available:
            return name
    raise RuntimeError(
        "No allowed font installed. On Colab run: !apt-get -qq install fonts-liberation "
        "then restart the runtime.")


def apply_style() -> str:
    """Apply the style lock to matplotlib (and scanpy if present). Returns the font used."""
    L = lock()
    font = _font()
    s = L["fonts"]["size_pt"]
    ln = L["lines"]
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [font],
        "font.size": s["base"], "axes.titlesize": s["title"], "axes.labelsize": s["label"],
        "xtick.labelsize": s["tick"], "ytick.labelsize": s["tick"], "legend.fontsize": s["legend"],
        "axes.linewidth": ln["axis_width_pt"], "xtick.major.width": ln["tick_width_pt"],
        "ytick.major.width": ln["tick_width_pt"], "xtick.major.size": ln["tick_length_pt"],
        "ytick.major.size": ln["tick_length_pt"],
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
        "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none",
        "savefig.dpi": L["export"]["dpi"], "figure.dpi": 120,
        "axes.prop_cycle": mpl.cycler(color=L["palettes"]["categorical"]),
        "image.cmap": "bioflow_seq",
    })
    for name in ("sequential", "diverging"):
        cm = mpl.colors.LinearSegmentedColormap.from_list(f"bioflow_{name[:3]}", L["palettes"][name])
        if f"bioflow_{name[:3]}" not in mpl.colormaps:
            mpl.colormaps.register(cm)
    try:  # scanpy picks up rcParams; only set its own figure defaults
        import scanpy as sc
        sc.settings.set_figure_params(dpi=120, dpi_save=L["export"]["dpi"], frameon=False,
                                      vector_friendly=True, fontsize=s["base"])
        mpl.rcParams["font.sans-serif"] = [font]
    except ImportError:
        pass
    return font


def palette(kind: str = "categorical", categories=None) -> dict | list:
    """Colors for a palette. With categories, returns a stable {category: color} mapping."""
    P = lock()["palettes"]
    if kind == "condition" and categories is not None:
        cats = list(categories)
        fallback = iter(P["categorical"])
        return {c: P["condition"].get(c) or next(fallback) for c in cats}
    pal = P[kind]
    if categories is None:
        return pal
    cats = list(categories)
    return {c: pal[i % len(pal)] for i, c in enumerate(cats)}


def fig_size(width: str = "single", height_mm: float = 60) -> tuple[float, float]:
    return lock()["figure_width_mm"][width] * MM, height_mm * MM


def save_figure(fig, path_stem: str | Path) -> list[Path]:
    """Save in every format from the lock; rasterize dense scatter layers in vector files."""
    L = lock()["export"]
    for ax in fig.axes:
        for coll in ax.collections:
            try:
                if len(coll.get_offsets()) > L["rasterize_points_over"]:
                    coll.set_rasterized(True)
            except (AttributeError, TypeError):
                pass
    stem = Path(path_stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    out = []
    for fmt in L["formats"]:
        p = stem.with_suffix(f".{fmt}")
        fig.savefig(p, dpi=L["dpi"], bbox_inches="tight", transparent=L["transparent"])
        out.append(p)
    return out
