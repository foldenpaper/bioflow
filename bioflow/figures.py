"""Figures: apply the style lock, save, and check every figure before it is used.

All visual values come from style.json at the repository root.
"""
from __future__ import annotations

import itertools
import json
from functools import lru_cache
from pathlib import Path

import matplotlib as mpl
from matplotlib import font_manager

LOCK = Path(__file__).resolve().parent.parent / "style.json"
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
    try:  # scanpy first: its defaults (grid, sizes) are then overridden by the lock below
        import scanpy as sc
        sc.settings.set_figure_params(dpi=120, dpi_save=L["export"]["dpi"], frameon=False,
                                      vector_friendly=True, fontsize=s["base"])
    except ImportError:
        pass
    for name in ("sequential", "diverging"):
        cm = mpl.colors.LinearSegmentedColormap.from_list(f"bioflow_{name[:3]}", L["palettes"][name])
        if f"bioflow_{name[:3]}" not in mpl.colormaps:
            mpl.colormaps.register(cm)
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [font],
        "font.size": s["base"], "axes.titlesize": s["title"], "axes.labelsize": s["label"],
        "xtick.labelsize": s["tick"], "ytick.labelsize": s["tick"], "legend.fontsize": s["legend"],
        "axes.linewidth": ln["axis_width_pt"], "xtick.major.width": ln["tick_width_pt"],
        "ytick.major.width": ln["tick_width_pt"], "xtick.major.size": ln["tick_length_pt"],
        "ytick.major.size": ln["tick_length_pt"],
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
        "axes.edgecolor": "black", "xtick.color": "black", "ytick.color": "black",
        "legend.frameon": False, "pdf.fonttype": 42, "svg.fonttype": "none",
        "savefig.dpi": L["export"]["dpi"], "figure.dpi": 120,
        "axes.prop_cycle": mpl.cycler(color=L["palettes"]["categorical"]),
        "image.cmap": "bioflow_seq",
    })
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


def _luminance(hex_or_rgb) -> float:
    r, g, b = mpl.colors.to_rgb(hex_or_rgb)
    lin = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in (r, g, b)]
    return 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]


def _is_neutral(rgb) -> bool:
    r, g, b = rgb[:3]
    return max(r, g, b) - min(r, g, b) < 0.06  # black, white, greys


def _used_colors(fig) -> set[str]:
    used = set()
    for ax in fig.axes:
        artists = list(ax.patches) + list(ax.lines) + list(ax.collections)
        for a in artists:
            cols = []
            for getter in ("get_facecolor", "get_color", "get_edgecolor"):
                if hasattr(a, getter):
                    try:
                        c = getattr(a, getter)()
                    except Exception:
                        continue
                    arr = mpl.colors.to_rgba_array(c) if len(c) else []
                    cols.extend(arr[:50])
                    break
            for c in cols:
                if c[3] > 0 and not _is_neutral(c):
                    used.add(mpl.colors.to_hex(c))
    return used


def check_figure(fig) -> list[str]:
    """Return a list of problems: small or wrong fonts, overlapping text,
    colors outside the style lock, and categories that collapse in grayscale."""
    L = lock()
    issues: list[str] = []
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    allowed = set(L["fonts"]["family"])
    min_pt = min(L["fonts"]["size_pt"].values())
    texts = [t for t in fig.findobj(mpl.text.Text) if t.get_visible() and t.get_text().strip()]
    boxes = []
    for t in texts:
        if t.get_fontsize() < min_pt - 0.01:
            issues.append(f"font too small ({t.get_fontsize():.1f} pt < {min_pt} pt): {t.get_text()[:30]!r}")
        fam = t.get_fontname()
        if fam not in allowed:
            issues.append(f"font {fam!r} not allowed: {t.get_text()[:30]!r}")
        try:
            boxes.append((t, t.get_window_extent(renderer)))
        except Exception:
            pass
    for (t1, b1), (t2, b2) in itertools.combinations(boxes, 2):
        if b1.overlaps(b2):
            inter_w = min(b1.x1, b2.x1) - max(b1.x0, b2.x0)
            inter_h = min(b1.y1, b2.y1) - max(b1.y0, b2.y0)
            if inter_w > 1 and inter_h > 1:
                issues.append(f"text overlap: {t1.get_text()[:25]!r} / {t2.get_text()[:25]!r}")
    P = L["palettes"]
    allowed_cols = {P["na"].lower()}
    for v in P.values():
        if isinstance(v, list):
            allowed_cols |= {c.lower() for c in v}
        elif isinstance(v, dict):
            allowed_cols |= {c.lower() for c in v.values()}
    used = _used_colors(fig)
    off = sorted(c for c in used if c.lower() not in allowed_cols)
    # continuous colormaps produce many interpolated colors; only flag small discrete sets
    if off and len(used) <= 24:
        issues.append(f"colors not in style.json: {', '.join(off[:8])}")
    if len(used) > 8:
        issues_note = "more than 8 colors: grayscale separation not guaranteed; use labels or facets"
        if len(used) <= 24:
            issues.append(issues_note)
    elif len(used) > 1:
        lum = sorted((_luminance(c), c) for c in used)
        for (l1, c1), (l2, c2) in zip(lum, lum[1:]):
            if l2 - l1 < 0.03:
                issues.append(f"{c1} and {c2} look the same in grayscale; add marker/hatch or change color")
    return issues


def save_figure(fig, path_stem: str | Path, check: bool = True) -> list[Path]:
    """Save in every format from the lock; rasterize dense scatter layers in vector files.

    With check=True the figure is checked first and problems are written to
    <stem>.check.json and printed, so the agent fixes them before using the figure.
    """
    L = lock()["export"]
    stem = Path(path_stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    if check:
        issues = check_figure(fig)
        stem.with_suffix(".check.json").write_text(
            json.dumps({"figure": stem.name, "ok": not issues, "issues": issues}, indent=2),
            encoding="utf-8")
        for i in issues:
            print(f"[figure check] {stem.name}: {i}")
    for ax in fig.axes:
        for coll in ax.collections:
            try:
                if len(coll.get_offsets()) > L["rasterize_points_over"]:
                    coll.set_rasterized(True)
            except (AttributeError, TypeError):
                pass
    out = []
    for fmt in L["formats"]:
        p = stem.with_suffix(f".{fmt}")
        fig.savefig(p, dpi=L["dpi"], bbox_inches="tight", transparent=L["transparent"])
        out.append(p)
    return out


# ---------------- plot data and per-project palette lock ----------------

def save_plot_data(df, project, name: str) -> Path:
    """Write the exact table a figure is drawn from to results/figures/plot_data/<name>.csv.

    Plotting code reads only these files, so restyling never requires recomputing.
    """
    import pandas as pd
    p = Path(project) / "results" / "figures" / "plot_data" / f"{name}.csv"
    p.parent.mkdir(parents=True, exist_ok=True)
    keep_index = not isinstance(df.index, pd.RangeIndex)
    df.to_csv(p, index=keep_index)
    return p


def load_plot_data(project, name: str):
    import pandas as pd
    p = Path(project) / "results" / "figures" / "plot_data" / f"{name}.csv"
    df = pd.read_csv(p)
    first = df.columns[0]
    if first.startswith("Unnamed") or first == "":
        df = df.set_index(first).rename_axis(None)
    return df


def palette_lock(project, key: str, categories, refresh: bool = False) -> dict:
    """Stable colors for a categorical variable across every figure of a project.

    Stored in <project>/palette_lock.json. Existing categories keep their color; new ones
    get the next unused color from style.json (keys that match a named palette in
    style.json, e.g. 'condition' or 'regulation', use it first). refresh=True drops the
    stored colors for this key, e.g. after style.json changed.
    """
    path = Path(project) / "palette_lock.json"
    lockd = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    current = {} if refresh else lockd.get(key, {})
    P = lock()["palettes"]
    preferred = P[key] if isinstance(P.get(key), dict) else {}
    used = set(current.values())
    pool = [c for c in P["categorical"] if c not in used]
    for cat in [str(c) for c in categories]:
        if cat in current:
            continue
        color = preferred.get(cat)
        if color is None or color in used:
            if not pool:
                raise ValueError(f"more than {len(P['categorical'])} categories for {key!r}; "
                                 "extend palettes.categorical in style.json")
            color = pool.pop(0)
        current[cat] = color
        used.add(color)
        if color in pool:
            pool.remove(color)
    lockd[key] = current
    path.write_text(json.dumps(lockd, indent=2, ensure_ascii=False), encoding="utf-8")
    return current
