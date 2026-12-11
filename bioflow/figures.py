"""Figures: apply the style lock, save, and check every figure before it is used.

All visual values come from style.json at the repository root.
"""
from __future__ import annotations

from contextlib import contextmanager
from contextvars import ContextVar
import itertools
import json
import os
import re
from functools import lru_cache
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot  # noqa: F401  (mpl.pyplot used by layout)
from matplotlib import font_manager

LOCK = Path(__file__).resolve().parent.parent / "style.json"
STYLES_DIR = LOCK.parent / "styles"
MM = 1 / 25.4

_STYLE: ContextVar[str | Path | None] = ContextVar("bioflow_style", default=None)
_SAVE_META: ContextVar[dict | None] = ContextVar("bioflow_save_meta", default=None)


@lru_cache(maxsize=16)
def _read_style(path: Path, mtime: int) -> dict:
    return json.loads(path.read_text(encoding="utf-8"))


def available_styles() -> dict[str, Path]:
    """Return available compliant style presets mapped to their JSON paths."""
    out = {"default": LOCK}
    if STYLES_DIR.is_dir():
        for p in sorted(STYLES_DIR.glob("*.json")):
            if not p.is_symlink() and p.is_file():
                out[p.stem] = p
    return out


def resolve_style_path(name_or_path: str | Path | None) -> Path:
    if name_or_path is None or name_or_path == "" or name_or_path == "default":
        return LOCK
    if isinstance(name_or_path, Path):
        if not name_or_path.is_file():
            raise ValueError(f"style file not found: {name_or_path}")
        return name_or_path
    s = str(name_or_path).strip()
    if s in ("", "default"):
        return LOCK
    if re.fullmatch(r"[A-Za-z0-9_-]+", s):
        preset = STYLES_DIR / f"{s}.json"
        if preset.is_file() and not preset.is_symlink():
            return preset
        raise ValueError(f"unknown style preset: {s!r}")
    p = Path(s)
    if ".." in p.parts or p.suffix != ".json" or not p.is_file() or p.is_symlink():
        raise ValueError(f"unknown style preset: {s!r}")
    return p


def lock() -> dict:
    selected = _STYLE.get() or os.environ.get("BIOFLOW_STYLE")
    path = resolve_style_path(selected)
    return _read_style(path, path.stat().st_mtime_ns)


lock.cache_clear = _read_style.cache_clear  # type: ignore[attr-defined]


@contextmanager
def use_style(name_or_path: str | Path | None):
    resolve_style_path(name_or_path)
    token = _STYLE.set(name_or_path)
    try:
        apply_style()
        yield lock()
    finally:
        _STYLE.reset(token)
        apply_style()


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
        set_fp = getattr(sc, "set_figure_params", sc.settings.set_figure_params)
        set_fp(dpi=120, dpi_save=L["export"]["dpi"], frameon=False,
               vector_friendly=True, fontsize=s["base"])
    except ImportError:
        pass
    P = L["palettes"]
    dot_pal = P.get("dotplot_sequential", ["#FFFFFF", "#FCE4E1", "#F5A399", "#DE4B39", "#C80815"])
    cmap_defs = {
        "sequential": mpl.colors.LinearSegmentedColormap.from_list("bioflow_sequential", P["sequential"]),
        "sequential_warm": mpl.colors.LinearSegmentedColormap.from_list("bioflow_sequential_warm", P["sequential_warm"]),
        "dotplot": mpl.colors.LinearSegmentedColormap.from_list("bioflow_dotplot", dot_pal),
        "diverging": (
            mpl.colormaps[L["diverging_cmap"]].copy()
            if L.get("diverging_cmap")
            else mpl.colors.LinearSegmentedColormap.from_list("bioflow_diverging", P["diverging"])
        ),
    }
    for name, cm in cmap_defs.items():
        cname = f"bioflow_{name}"
        if cname in mpl.colormaps:
            mpl.colormaps.unregister(cname)
        mpl.colormaps.register(cm, name=cname)
    mpl.rcParams.update({
        "font.family": "sans-serif", "font.sans-serif": [font],
        "font.weight": "normal", "font.style": "normal",
        "font.size": s["base"], "axes.titlesize": s["title"], "axes.titleweight": L["fonts"]["title_weight"],
        "axes.labelsize": s["label"], "axes.labelweight": "normal",
        "xtick.labelsize": s["tick"], "ytick.labelsize": s["tick"],
        "legend.fontsize": s["legend"], "legend.title_fontsize": s["legend"],
        "mathtext.fontset": "custom", "mathtext.rm": font, "mathtext.sf": font,
        "mathtext.it": f"{font}:italic" if L["fonts"].get("italic_genes") else font,
        "mathtext.bf": font, "mathtext.default": "regular",
        "axes.linewidth": ln["axis_width_pt"], "xtick.major.width": ln["tick_width_pt"],
        "ytick.major.width": ln["tick_width_pt"], "xtick.major.size": ln["tick_length_pt"],
        "ytick.major.size": ln["tick_length_pt"], "xtick.minor.visible": False, "ytick.minor.visible": False,
        "lines.linewidth": ln["data_line_pt"], "patch.linewidth": ln["axis_width_pt"],
        "axes.spines.top": False, "axes.spines.right": False, "axes.grid": False,
        "axes.edgecolor": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black",
        "axes.titlepad": 3, "axes.labelpad": 2, "xtick.major.pad": 1.5, "ytick.major.pad": 1.5,
        "legend.frameon": False, "legend.borderaxespad": 0.2, "legend.handletextpad": 0.3,
        "legend.handlelength": 1.0, "legend.labelspacing": 0.25, "legend.columnspacing": 0.8,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "savefig.dpi": L["export"]["dpi"], "figure.dpi": 120,
        "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
        "axes.prop_cycle": mpl.cycler(color=L["palettes"]["categorical"]),
        "image.cmap": "bioflow_sequential",
    })
    return font


def palette(kind: str = "categorical", categories=None) -> dict | list:
    """Colors for a palette. With categories, returns a stable {category: color} mapping."""
    P = lock()["palettes"]
    if isinstance(P.get(kind), dict) and categories is not None:
        fallback = iter(P["categorical"])
        return {c: P[kind].get(c) or next(fallback) for c in categories}
    pal = P[kind]
    if categories is None:
        return pal
    return {c: pal[i % len(pal)] for i, c in enumerate(categories)}


def cmap(kind: str = "sequential") -> str:
    """Name of a registered colormap from the lock: sequential, sequential_warm, diverging."""
    apply_style() if f"bioflow_{kind}" not in mpl.colormaps else None
    return f"bioflow_{kind}"


def fig_size(width: str = "single", height_mm: float = 60) -> tuple[float, float]:
    return lock()["figure_width_mm"][width] * MM, height_mm * MM


def root_figure(ax):
    """The top-level Figure of an axes (axes in a layout() row live in a SubFigure)."""
    f = ax.figure
    while hasattr(f, "figure") and f.figure is not f and f.figure is not None:
        f = f.figure
    return f


def _by_n(table, n):
    for limit, v in table:
        if n <= limit:
            return v
    return table[-1][1]


def point_size(n: int, ax=None) -> float:
    """Scatter marker size (pt^2) for n points (markers.scatter_size_by_n).

    With ax, the size also scales with the panel's area relative to
    markers.reference_panel_mm, so a dense UMAP keeps its fine texture in a small panel."""
    m = lock()["markers"]
    size = _by_n(m["scatter_size_by_n"], n)
    if ax is not None and "reference_panel_mm" in m:
        root = root_figure(ax)
        bb = ax.get_window_extent()  # display pixels, valid inside subfigures too
        w = bb.width / root.dpi / MM
        h = bb.height / root.dpi / MM
        rw, rh = m["reference_panel_mm"]
        size *= min(max((w * h) / (rw * rh), 0.5), 2.0)
    return size


def point_alpha(n: int) -> float:
    """Marker opacity for n points (markers.scatter_alpha_by_n); dense layers get lighter."""
    t = lock()["markers"].get("scatter_alpha_by_n")
    return _by_n(t, n) if t else 1.0


def gene_label(gene: str) -> str:
    """Italic gene symbol (mathtext) when fonts.italic_genes is true."""
    if not lock()["fonts"]["italic_genes"]:
        return gene
    parts = [r"$\mathit{" + p.replace("_", r"\_") + "}$" for p in gene.split("-")]
    return "-".join(parts)


# ---------------- multi-panel layout ----------------

def layout(mosaic: str, width: str = "double", height_mm: float | None = 120,
           width_ratios=None, height_ratios=None, letters: bool = True, rows: str = "independent",
           aspects: dict | None = None, extra_mm: dict | None = None, max_row_mm: float = 75,
           same_scale: bool | str = False):
    """Create a journal-sized multi-panel figure.

    mosaic uses one character per panel and ';' between rows, e.g. "AAB;CDE".
    Panels are lettered a, b, c ... in reading order ('.' = empty space).
    rows="independent" (default) lays out each row on its own, so a wide panel with long
    labels in one row (a dot plot) does not push the margins of panels in other rows;
    width_ratios may then be a list per row. rows="shared" keeps one column grid for all
    rows (use when panels must line up vertically).

    aspects={"A": 1.0, "B": 1.6, ...} (data-area width / height) keeps every panel in its own
    proportions instead of stretching panels to fill a row: each row gets the height its panels
    need, a row that cannot fill the page width is left short (white space on the right), and
    each axes keeps the ratio through set_box_aspect. extra_mm gives a panel's room outside the
    data area for labels, legends and colorbars (default 16 mm across, 14 mm up and down).
    height_mm=None (or any value when aspects are given) is then computed from the rows.
    same_scale=True gives every multi-panel row the data-area height of the most crowded one, so a
    row with two panels does not blow them up next to a row of three (rows of one wide panel, such as
    a heatmap, keep their own height); the spare width stays white. same_scale="ABCD" limits this to
    the rows made only of those panels (other rows, e.g. bar charts with long labels, size themselves).
    Spacing is solved by matplotlib's constrained layout (legends and colorbars included);
    letters are placed at save time, left of each panel's outermost label.
    Returns (fig, axes_dict).
    """
    apply_style()
    L = lock()
    lay = L["layout"]
    row_specs = mosaic.split(";")
    page_mm = L["figure_width_mm"][width]
    if aspects:
        rows = "independent"
        extra = {k: (v if isinstance(v, (list, tuple)) else (v, 14)) for k, v in (extra_mm or {}).items()}
        heights, ratios, specs = [], [], []

        def _fit(r):
            chars = [c for c in r if c != "."]
            ex = [extra.get(c, (16, 14)) for c in chars]
            asp = [float(aspects.get(c, 1.3)) for c in chars]
            free = page_mm - sum(e[0] for e in ex) - lay["wspace_mm"] * max(len(chars) - 1, 0)
            return chars, ex, asp, min(max_row_mm, free / sum(asp))

        def _joins(r):
            chars = [c for c in r if c != "."]
            return len(chars) > 1 and (not isinstance(same_scale, str) or all(c in same_scale for c in chars))

        multi = [_fit(r)[3] for r in row_specs if _joins(r)]
        common = min(multi) if same_scale and multi else None
        for r in row_specs:
            chars, ex, asp, h = _fit(r)  # h: data-area height of this row
            if common is not None and _joins(r):
                h = min(h, common)
            ws = [a * h + e[0] for a, e in zip(asp, ex)]
            left = page_mm - sum(ws) - lay["wspace_mm"] * max(len(chars) - 1, 0)
            spec = list(chars)
            if left > 4:  # keep proportions: leave the rest of the row empty instead of stretching
                spec.append(".")
                ws.append(left)
            ratios.append(ws)
            specs.append("".join(spec))
            heights.append(h + max(e[1] for e in ex))
        row_specs = specs
        width_ratios, height_ratios = ratios, heights
        height_mm = sum(heights) + lay["hspace_mm"] * (len(heights) - 1)
    height_mm = height_mm or 120
    w_in, h_in = fig_size(width, height_mm)
    pad = dict(w_pad=lay["margin_mm"] * MM, h_pad=lay["margin_mm"] * MM,
               wspace=lay["wspace_mm"] / L["figure_width_mm"][width])
    if rows == "independent" and len(row_specs) > 1:
        fig = mpl.pyplot.figure(figsize=(w_in, h_in), layout="constrained")
        fig.get_layout_engine().set(**pad, hspace=0)
        subs = fig.subfigures(len(row_specs), 1, height_ratios=height_ratios,
                              hspace=lay["hspace_mm"] / height_mm)
        axd = {}
        for i, (sf, r) in enumerate(zip(subs, row_specs)):
            wr = width_ratios
            if wr is not None and len(wr) and isinstance(wr[0], (list, tuple)):
                wr = wr[i]
            if wr is not None and len(wr) != len(r):
                wr = None
            axd.update(sf.subplot_mosaic([list(r)], empty_sentinel=".", width_ratios=wr))
    else:
        if width_ratios is not None and len(width_ratios) and isinstance(width_ratios[0], (list, tuple)):
            width_ratios = width_ratios[0]
        fig, axd = mpl.pyplot.subplot_mosaic(
            [list(r) for r in row_specs], figsize=(w_in, h_in), empty_sentinel=".",
            width_ratios=width_ratios, height_ratios=height_ratios, layout="constrained")
        fig.get_layout_engine().set(**pad, hspace=lay["hspace_mm"] / height_mm)
    if aspects:
        for k, a in aspects.items():
            if k in axd and a:
                axd[k].set_box_aspect(1 / float(a))
                axd[k]._bioflow_aspect = float(a)
    order = []
    for ch in "".join(row_specs):
        if ch not in order and ch != ".":
            order.append(ch)
    fig._bioflow_width = width
    fig._bioflow_panels = order
    fig._bioflow_letter_axes = [axd[k] for k in order] if letters else []
    return fig, axd


def _row_key(ax):
    """Panels in the same layout row share a letter baseline."""
    sp = ax.get_subplotspec()
    while hasattr(sp.get_gridspec(), "_subplot_spec") and sp.get_gridspec()._subplot_spec is not None:
        sp = sp.get_gridspec()._subplot_spec
    return (id(ax.figure), sp.rowspan.start)


def _place_panel_letters(fig) -> None:
    """Freeze the constrained layout, then put a, b, c ... at the top-left of each panel's
    full extent (including tick labels), so letters never collide with labels."""
    axes = getattr(fig, "_bioflow_letter_axes", [])
    if not axes or any(t.get_gid() == "panel_letter" for t in fig.texts):
        return
    L = lock()
    lay = L["layout"]
    fig.canvas.draw()
    fig.set_layout_engine("none")
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()  # display -> root figure fraction
    dx, dy = lay["panel_letter_offset_mm"]
    tops, spots = {}, []
    for ax in axes:
        bb = inv.transform_bbox(ax.get_tightbbox(r))
        box = inv.transform_bbox(ax.get_window_extent(r))
        row = _row_key(ax)
        tops[row] = max(tops.get(row, 0), box.y1, bb.y1)
        spots.append((ax, bb.x0, row))
    for i, (ax, x0, row) in enumerate(spots):  # same baseline for every panel in a row
        letter = chr(ord("a") + i)
        if lay["panel_letters"] == "upper":
            letter = letter.upper()
        x = max(x0 + (dx + 2) * MM / fig.get_figwidth(), 0.004)
        y = min(tops[row] + dy * MM / fig.get_figheight(), 0.998)
        fig.text(x, y, letter, fontsize=L["fonts"]["size_pt"]["panel_letter"],
                 fontweight=lay["panel_letter_weight"], ha="left", va="top", gid="panel_letter")


# ---------------- checks ----------------

def _luminance(hex_or_rgb) -> float:
    r, g, b = mpl.colors.to_rgb(hex_or_rgb)
    lin = [c / 12.92 if c <= 0.04045 else ((c + 0.055) / 1.055) ** 2.4 for c in (r, g, b)]
    return 0.2126 * lin[0] + 0.7152 * lin[1] + 0.0722 * lin[2]


def _is_neutral(rgb) -> bool:
    r, g, b = rgb[:3]
    return max(r, g, b) - min(r, g, b) < 0.06  # black, white, greys


def _discrete_colors(ax) -> set[str]:
    """Colors of discrete marks in one Axes (colormapped artists are skipped)."""
    used = set()
    for a in list(ax.patches) + list(ax.lines) + list(ax.collections):
        if getattr(a, "get_array", None) and a.get_array() is not None:
            continue  # colormapped (heatmap, continuous color): judged by its colormap
        if a.get_gid() == "neutral":
            continue
        for getter in ("get_facecolor", "get_color"):
            if hasattr(a, getter):
                try:
                    c = getattr(a, getter)()
                except Exception:
                    continue
                arr = mpl.colors.to_rgba_array(c) if len(c) else []
                for col in arr[:200]:
                    if col[3] > 0 and not _is_neutral(col):
                        used.add(mpl.colors.to_hex(col))
                break
    return used


def check_figure(fig) -> list[str]:
    """Return a list of problems:
    fonts (family, minimum size), overlapping text, line widths below the minimum,
    colors outside style.json, discrete colors that collapse in grayscale (per panel),
    and, for multi-panel layouts, journal width and panel letters."""
    L = lock()
    issues: list[str] = []
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    allowed = set(L["fonts"]["family"])
    min_pt = L["fonts"]["min_pt"]
    hidden = {id(t) for a in fig.axes if not a.axison for t in a.get_xticklabels() + a.get_yticklabels()}
    for a in fig.axes:  # tick labels of ticks outside the view limits are kept but never drawn
        for axis in (a.xaxis, a.yaxis):
            try:
                drawn = {id(t) for tk in axis._update_ticks() for t in (tk.label1, tk.label2)}
            except Exception:  # private API; skip the filter if it changes
                continue
            for tk in axis.get_major_ticks() + axis.get_minor_ticks():
                for t in (tk.label1, tk.label2):
                    if id(t) not in drawn:
                        hidden.add(id(t))
    texts = [t for t in fig.findobj(mpl.text.Text)
             if t.get_visible() and t.get_text().strip() and id(t) not in hidden]
    boxes = []
    for t in texts:
        if t.get_fontsize() < min_pt - 0.01:
            issues.append(f"font too small ({t.get_fontsize():.1f} pt < {min_pt} pt): {t.get_text()[:30]!r}")
        elif L["fonts"].get("forbid_bold") and abs(t.get_fontsize() - L["fonts"]["size_pt"]["base"]) > 0.05:
            issues.append(
                f"non-uniform font size ({t.get_fontsize():.1f} pt != {L['fonts']['size_pt']['base']} pt): "
                f"{t.get_text()[:30]!r}"
            )
        if L["fonts"].get("forbid_bold"):
            weight = t.get_fontweight()
            if mpl.font_manager.weight_dict.get(str(weight), weight) not in (400, "400", "normal", "regular"):
                issues.append(f"non-regular weight ({weight}): {t.get_text()[:30]!r}")
        if not L["fonts"].get("italic_genes") and t.get_fontstyle() not in ("normal", None):
            issues.append(f"non-regular style ({t.get_fontstyle()}): {t.get_text()[:30]!r}")
        fam = t.get_fontname()
        if fam not in allowed and not (L["fonts"].get("italic_genes") and t.get_text().startswith("$")):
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
                where = (t1.axes or t2.axes)
                panel = f"panel {fig.axes.index(where) + 1}: " if where in fig.axes else ""
                issues.append(f"{panel}text overlap: {t1.get_text()[:25]!r} / {t2.get_text()[:25]!r}")
    if getattr(fig, "_bioflow_width", None) is not None:
        fbb = fig.bbox
        pad_px = 3.0
        for t1, b1 in boxes:
            if b1.width <= 1 or b1.height <= 1:
                continue
            if (
                b1.x0 < fbb.x0 - pad_px
                or b1.y0 < fbb.y0 - pad_px
                or b1.x1 > fbb.x1 + pad_px
                or b1.y1 > fbb.y1 + pad_px
            ):
                issues.append(f"text clipped at figure edge: {t1.get_text()[:25]!r}")
    legends = list(fig.legends) + [a.get_legend() for a in fig.axes if a.get_legend() is not None]
    for leg in legends:
        if not leg.get_visible():
            continue
        try:
            lbb = leg.get_window_extent(renderer)
        except Exception:
            continue
        own_texts = {id(lt) for lt in leg.findobj(mpl.text.Text)}
        for t1, b1 in boxes:
            if id(t1) in own_texts or not b1.overlaps(lbb):
                continue
            inter_w = min(b1.x1, lbb.x1) - max(b1.x0, lbb.x0)
            inter_h = min(b1.y1, lbb.y1) - max(b1.y0, lbb.y0)
            if inter_w > 2 and inter_h > 2:
                issues.append(f"text overlaps legend: {t1.get_text()[:25]!r}")
    min_lw = L["lines"]["min_width_pt"]
    for line in fig.findobj(mpl.lines.Line2D):
        if line.get_visible() and line.get_linestyle() not in ("None", "") and 0 < line.get_linewidth() < min_lw:
            issues.append(f"line thinner than {min_lw} pt")
            break
    P = L["palettes"]
    allowed_cols = {P["na"].lower()}
    for v in P.values():
        if isinstance(v, str):
            allowed_cols.add(v.lower())
        elif isinstance(v, list):
            allowed_cols |= {c.lower() for c in v}
        elif isinstance(v, dict):
            allowed_cols |= {c.lower() for c in v.values()}
    all_used = set()
    for i, ax in enumerate(fig.axes):
        if getattr(ax, "_bioflow_continuous", False):  # colormap fill, checked via style cmap
            continue
        used = _discrete_colors(ax)
        all_used |= used
        if 1 < len(used) <= 8:
            lum = sorted((_luminance(c), c) for c in used)
            for (l1, c1), (l2, c2) in zip(lum, lum[1:]):
                if l2 - l1 < 0.03:
                    issues.append(f"panel {i + 1}: {c1} and {c2} look the same in grayscale; "
                                  "add marker/hatch or change color")
        elif len(used) > 8 and not getattr(ax, "_bioflow_direct_labels", False):
            issues.append(f"note: panel {i + 1}: {len(used)} colors; grayscale separation not "
                          "guaranteed, label groups directly or facet")
    off = sorted(c for c in all_used if c.lower() not in allowed_cols)
    if off:
        issues.append(f"colors not in style.json: {', '.join(off[:8])}")
    width = getattr(fig, "_bioflow_width", None)
    if width:
        target = L["figure_width_mm"][width]
        actual = fig.get_figwidth() / MM
        if abs(actual - target) > 1:
            issues.append(f"figure width {actual:.0f} mm, expected {target} mm ({width})")
        if fig.get_figheight() / MM > L["max_height_mm"] + 1:
            issues.append(f"figure taller than {L['max_height_mm']} mm")
        letters = [t for t in fig.texts if t.get_gid() == "panel_letter"]
        if len(letters) != len(getattr(fig, "_bioflow_panels", [])):
            issues.append("panel letters missing or duplicated")
    return issues


def _project_for_figures_stem(stem: Path) -> Path | None:
    """Return the project root only when ``stem`` sits directly inside ``<project>/results/figures``."""
    fig_dir = stem.parent
    if fig_dir.name != "figures" or fig_dir.parent.name != "results":
        return None
    return fig_dir.parent.parent


def save_figure(
    fig,
    path_stem: str | Path,
    check: bool = True,
    *,
    version_note: str = "",
    version_by: str = "bioflow",
    snapshot: bool = True,
) -> list[Path]:
    """Save in every format from the lock; rasterize dense scatter layers in vector files.

    Multi-panel figures from layout() keep their exact journal size; single plots are
    cropped to content. With check=True problems go to <stem>.check.json and are printed,
    so the agent fixes them before using the figure. When saving directly into
    ``<project>/results/figures/``, snapshots the figure in ``results/figures/review/``.
    """
    ctx_meta = _SAVE_META.get()
    if ctx_meta:
        if version_by == "bioflow" and ctx_meta.get("by"):
            version_by = str(ctx_meta["by"])
        if not version_note and ctx_meta.get("note"):
            version_note = str(ctx_meta["note"])
    L = lock()["export"]
    stem = Path(path_stem)
    stem.parent.mkdir(parents=True, exist_ok=True)
    proj_for_review = _project_for_figures_stem(stem) if snapshot else None
    if proj_for_review is not None and stem.with_suffix(".png").exists():
        try:
            from . import figure_review
            figure_review.ensure_baseline(proj_for_review, stem.name, by=version_by)
        except Exception as e:  # noqa: BLE001  versioning must never break figure saving
            print(f"[bioflow.figure_review] baseline skipped: {e}")
    _place_panel_letters(fig)
    jobs = getattr(fig, "_bioflow_deferred", [])
    if jobs:  # e.g. data labels from bioflow.plots: place them once the layout is final
        fig.canvas.draw()
        if fig.get_layout_engine() is not None:
            fig.set_layout_engine("none")
        while jobs:
            jobs.pop(0)()
    if check:
        issues = check_figure(fig)
        used, wanted = _font(), lock()["fonts"]["family"][0]
        if used != wanted:  # metric-compatible fallback: same layout, different letter shapes
            print(f"[figure check] {stem.name}: font fallback - {wanted} is not installed here, the figure "
                  f"uses {used}; re-render where {wanted} is installed before judging the look")
        stem.with_suffix(".check.json").write_text(
            json.dumps({
                "figure": stem.name,
                "font": used,
                "panels": [t.get_text() for t in fig.texts if t.get_gid() == "panel_letter"],
                "style_version": lock()["version"],
                "ok": not [x for x in issues if not x.startswith("note:")],
                "issues": issues,
            }, indent=2), encoding="utf-8")
        for i in issues:
            print(f"[figure check] {stem.name}: {i}")
    for ax in fig.axes:
        for coll in ax.collections:
            try:
                if len(coll.get_offsets()) > L["rasterize_points_over"]:
                    coll.set_rasterized(True)
            except (AttributeError, TypeError):
                pass
    exact = getattr(fig, "_bioflow_width", None) is not None
    out = []
    for fmt in L["formats"]:
        p = stem.with_suffix(f".{fmt}")
        fig.savefig(p, dpi=L["dpi"], bbox_inches=None if exact else "tight",
                    transparent=L["transparent"])
        out.append(p)
    from . import provenance
    provenance.record_figure(out)  # checksum + the plot data read for it (bioflow.provenance)
    if proj_for_review is not None and stem.with_suffix(".png").exists():
        try:
            from . import figure_review
            figure_review.snapshot(
                proj_for_review,
                stem.name,
                by=version_by,
                note=version_note,
                clear_request=False,
            )
        except Exception as e:  # noqa: BLE001  versioning must never break figure saving
            print(f"[bioflow.figure_review] snapshot skipped: {e}")
    return out


# ---------------- plot data and per-project palette lock ----------------

def save_plot_data(df, project, name: str) -> Path:
    """Write the exact table a figure is drawn from to results/figures/plot_data/[<dataset>/]<name>.csv.

    Plotting code reads only these files, so restyling never requires recomputing.
    Inside project.output_group(dataset) the file goes to that dataset's subfolder;
    load it back with load_plot_data(project, "<dataset>/<name>").
    """
    import pandas as pd
    from .project import grouped
    p = Path(project) / "results" / "figures" / "plot_data" / f"{grouped(name)}.csv"
    p.parent.mkdir(parents=True, exist_ok=True)
    keep_index = not isinstance(df.index, pd.RangeIndex)
    df.to_csv(p, index=keep_index)
    from . import provenance
    provenance.record_output(project, p, kind="plot_data")
    return p


def load_plot_data(project, name: str):
    import pandas as pd
    p = Path(project) / "results" / "figures" / "plot_data" / f"{name}.csv"
    df = pd.read_csv(p)
    from . import provenance
    provenance.note_read(project, p)  # the next saved figure lists this file and its checksum
    first = df.columns[0]
    if first.startswith("Unnamed") or first == "":
        df = df.set_index(first).rename_axis(None)
    return df


def palette_lock(project, key: str, categories, refresh: bool = False) -> dict:
    """Stable colors for a categorical variable across every figure of a project.

    Stored in <project>/palette_lock.json, always in terms of the default style.json: existing
    categories keep their color; new ones get the next unused color from style.json (keys that match
    a named palette in style.json, e.g. 'condition' or 'regulation', use it first). refresh=True drops
    the stored colors for this key, e.g. after style.json changed. Under another style preset
    (use_style, `bioflow report fig style`) each stored colour moves to the same slot of that preset, so a
    category keeps one colour within a preset and switching presets needs no recompute; colours the
    user picked by hand (not a slot of style.json) stay as they are.
    """
    path = Path(project) / "palette_lock.json"
    lockd = json.loads(path.read_text(encoding="utf-8")) if path.exists() else {}
    current = {} if refresh else lockd.get(key, {})
    P = _read_style(LOCK, LOCK.stat().st_mtime_ns)["palettes"]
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
    return _translate_palette(key, current, P, lock()["palettes"])


def _translate_palette(key: str, colors: dict, base: dict, active: dict) -> dict:
    """Map colours locked under the default style to the same slots of the active preset."""
    if active is base or active == base:
        return dict(colors)
    named0 = base.get(key) if isinstance(base.get(key), dict) else {}
    named1 = active.get(key) if isinstance(active.get(key), dict) else {}
    cat0 = [c.upper() for c in base["categorical"]]
    out = {}
    for cat, col in colors.items():
        if named0.get(cat, "").upper() == str(col).upper() and cat in named1:
            out[cat] = named1[cat]
        elif str(col).upper() in cat0 and cat0.index(str(col).upper()) < len(active["categorical"]):
            out[cat] = active["categorical"][cat0.index(str(col).upper())]
        else:
            out[cat] = col
    return out


STYLE_CHOICE = "figure_style.txt"


def project_style(project) -> str | None:
    """The colour preset chosen for a project (`bioflow report fig style`), or None for style.json."""
    f = Path(project) / STYLE_CHOICE
    if not f.is_file():
        return None
    name = f.read_text(encoding="utf-8").strip()
    return None if name in ("", "default") else name


def set_project_style(project, name: str | None) -> str:
    """Choose the colour preset for every later figure of a project; None or 'default' resets."""
    name = (name or "default").strip()
    resolve_style_path(name)  # unknown presets raise
    f = Path(project) / STYLE_CHOICE
    if name == "default":
        f.unlink(missing_ok=True)
    else:
        f.write_text(name + "\n", encoding="utf-8")
    return name


def redraw_project(
    project,
    style: str | Path | None = None,
    dataset: str | None = None,
    *,
    version_by: str = "agent",
    version_note: str = "",
) -> dict:
    """Redraw recipe figures from saved plot_data CSVs without recomputing upstream steps."""
    from . import decisions, gate, plan, quality, recipes, recipes_bulk, recipes_omics

    project = Path(project)
    plan_doc = plan.load(project)
    if not plan_doc:
        raise ValueError("plan.yaml not found; draft and run a plan before redrawing figures")
    draw = {
        "sc_condition": recipes.sc_figure,
        "spatial_condition": recipes.spatial_figure,
        "bulk_condition": recipes_bulk.bulk_figure,
        "omics_condition": recipes_omics.omics_figure,
    }
    raw_blocks = (
        plan.contrast_blocks(plan_doc)
        if hasattr(plan, "contrast_blocks")
        else plan_doc.get("datasets", [])
    )
    blocks = {d["id"]: d for d in raw_blocks}
    if dataset is not None and dataset not in blocks:
        raise ValueError(f"unknown dataset {dataset!r}")
    blocked_gate = {
        g["dataset"]
        for g in gate.load_all(project)
        if any(i.get("level") == "block" and not i.get("accepted") for i in g.get("issues", []))
    } | {
        d.get("dataset") or str(d.get("key", "")).split(":", 1)[0]
        for d in decisions.pending(project)
        if ":gate:" in str(d.get("key", ""))
    }
    report = {}
    style = style or project_style(project)
    note = version_note or f"redraw ({style or 'default'})"
    meta_tok = _SAVE_META.set({"by": version_by, "note": note})
    try:
        with use_style(style):
            for sf in sorted((project / "results" / "summary").glob("*.json")):
                ds = sf.stem
                if ds not in blocks or (dataset and ds != dataset):
                    continue
                summary = json.loads(sf.read_text(encoding="utf-8"))
                if (
                    summary.get("dropped")
                    or summary.get("gate", {}).get("status") == "block"
                    or ds in blocked_gate
                ):
                    report[ds] = {"ok": False, "skipped": "excluded or blocked by gate"}
                    continue
                eff = quality.effective_dataset(project, blocks[ds], summary)
                cap = project / "results" / "figures" / f"Figure_{ds}.caption.md"
                caption = cap.read_bytes() if cap.exists() else None
                try:
                    stem = draw[eff["recipe"]](project, eff, summary)
                    chk_file = stem.with_suffix(".check.json")
                    report[ds] = (
                        json.loads(chk_file.read_text(encoding="utf-8"))
                        if chk_file.exists()
                        else {"ok": True, "issues": []}
                    )
                finally:
                    if caption is not None:
                        cap.write_bytes(caption)
    finally:
        _SAVE_META.reset(meta_tok)
    return report
