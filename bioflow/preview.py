"""Card previews for people: run a card's toy benchmark case, draw its declared figures, save preview.png.

A card declares what it looks like in card.yaml:

    preview:
      case: <toy benchmark case>          # reused from `benchmark`; its params are reused too
      figures:
      - fn: volcano                       # a function in bioflow.plots
        data: volcano                     # the plot_data name the card writes
        args: {label_top: 6}              # optional keyword arguments for that function

`bioflow methods --preview <card|all>` writes methods/<id>/preview.png (figures side by side, drawn with the
active style.json, never with colours or fonts of its own). The image and methods/<id>/card.zh.yaml are for the
user; agents read card.yaml and never need either.
"""
from __future__ import annotations

import tempfile
import warnings
from pathlib import Path

from . import methods as M


def spec(card: dict) -> dict | None:
    return card.get("preview") or None


def _case_params(card: dict, case: str) -> dict:
    for b in card.get("benchmark") or []:
        if b.get("case") == case:
            return dict(b.get("params") or {})
    return {}


def render(card_id: str, out: Path | None = None, workdir: Path | None = None) -> Path:
    """Run the preview case and draw the figures; returns the preview.png path."""
    import matplotlib
    matplotlib.use("Agg")
    from PIL import Image

    from . import bench_cases, plots

    card = M.get(card_id)
    sp = spec(card)
    if not sp:
        raise ValueError(f"{card_id}: card.yaml has no preview block")
    case = sp["case"]
    if case not in bench_cases.REGISTRY:
        raise ValueError(f"{card_id}: preview case {case!r} is not a benchmark case")
    work = Path(workdir or tempfile.mkdtemp(prefix=f"preview_{card_id}_"))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        bench_cases.REGISTRY[case]["fn"](_case_params(card, case), work, {})
    project = work / "bench"
    pngs = []
    for i, f in enumerate(sp.get("figures") or []):
        fn = getattr(plots, f["fn"])
        kw = dict(f.get("args") or {})
        if "data" in f:
            kw["data"] = f["data"]
        res = fn(project, name=f"preview_{i}", **kw)
        png = Path(str(res[0] if isinstance(res, (list, tuple)) else res)).with_suffix(".png")
        if not png.exists():
            png = project / "results" / "figures" / f"preview_{i}.png"
        pngs.append(png)
    if not pngs:
        raise ValueError(f"{card_id}: preview block lists no figures")
    ims = [Image.open(p).convert("RGB") for p in pngs]
    h = max(im.height for im in ims)
    ims = [im if im.height == h else im.resize((round(im.width * h / im.height), h)) for im in ims]
    gap = round(h * 0.04)
    sheet = Image.new("RGB", (sum(im.width for im in ims) + gap * (len(ims) - 1), h), "white")
    x = 0
    for im in ims:
        sheet.paste(im, (x, 0))
        x += im.width + gap
    out = Path(out or card["_dir"] / "preview.png")
    if sheet.width > 2400:  # keep the repository light: previews are for looking, not for print
        sheet = sheet.resize((2400, round(sheet.height * 2400 / sheet.width)))
    sheet.save(out, optimize=True)
    return out


def gallery_markdown() -> str:
    """methods/GALLERY.zh.md: per slot, each card's Chinese name, summary and preview (cards with card.zh.yaml)."""
    from . import i18n
    rows = ["# 方法卡图库（给人看的中文版）", "",
            "每张卡的中文说明在 `methods/<id>/card.zh.yaml`，预览图用该卡基准里的玩具数据画出，样式来自 style.json。",
            "agent 只读英文的 card.yaml；这里由 `python -m bioflow methods --gallery` 生成，不要手改。", ""]
    by_slot: dict[str, list[tuple[dict, dict]]] = {}
    for c in M.load_cards():
        zh = i18n.load_zh(c)
        if zh:
            by_slot.setdefault(c.get("slot", "?"), []).append((c, zh))
    for slot in sorted(by_slot):
        rows += [f"## {slot} · {i18n.slot_zh(slot)}", ""]
        for c, zh in sorted(by_slot[slot], key=lambda pair: (not pair[0].get("default"), pair[0]["id"])):
            title = str(zh.get("title") or c.get("title") or c["id"]).strip()
            line = str(zh.get("summary") or zh.get("when_to_use") or c.get("when_to_use") or "").strip()
            status = c.get("status", "")
            rows += [f"### [{title}]({c['id']}/card.zh.yaml) · `{c['id']}` · {status}", "", line, ""]
            if (c["_dir"] / "preview.png").exists():
                rows += [f"![{c['id']}]({c['id']}/preview.png)", ""]
                cap = str(zh.get("preview_caption") or "").strip()
                if cap:
                    rows += [cap, ""]
    return "\n".join(rows).rstrip() + "\n"
