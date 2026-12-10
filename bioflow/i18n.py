"""Chinese display sidecar layer for the BioFlow project notebook and gallery.

English files (methods/*/card.yaml, LESSONS.md, methods/INDEX.md) remain the single
source of truth read by agents. Sidecar files (methods/*/card.zh.yaml, LESSONS.zh.yaml,
bioflow/zh_glossary.yaml) are read only for human-facing notebook views, GALLERY.zh.md,
and `bioflow zh` CLI maintenance commands.
"""
from __future__ import annotations

import functools
import hashlib
import json
import re
from pathlib import Path

import yaml

from . import methods as M
from .project import ROOT

ZH_FILE = "card.zh.yaml"
GLOSSARY = ROOT / "bioflow" / "zh_glossary.yaml"
LESSONS_ZH = ROOT / "LESSONS.zh.yaml"

_LESSON_PREFIX_RE = re.compile(r"^(?:-\s*)?\[\d{4}-\d{2}-\d{2}\s*·\s*[^\]]+\]\s*")

DEFAULT_LESSONS_HEADER = """\
# 经验教训

agent 开工前读 `LESSONS.md`（英文真源）。本页仅用于项目笔记本中文显示。
"""


def _is_translated(val) -> str | None:
    if not isinstance(val, str):
        return None
    s = val.strip()
    if not s or s.startswith("TODO:"):
        return None
    return s


def en_fields(card: dict) -> dict:
    """English fields of a card tracked for Chinese translation freshness."""
    bm: dict[str, str] = {}
    for b in card.get("benchmark") or []:
        if not isinstance(b, dict):
            continue
        cid = str(b.get("case") or "").strip()
        why = str(b.get("why") or "").strip()
        if cid and why:
            bm[cid] = why
    out = {
        "title": str(card.get("title") or "").strip(),
        "when_to_use": str(card.get("when_to_use") or "").strip(),
        "when_not_to_use": str(card.get("when_not_to_use") or "").strip(),
        "pitfalls": [str(x).strip() for x in (card.get("pitfalls") or [])],
        "benchmark": bm,
    }
    if card.get("parts"):  # only cards with small cards, so other cards keep their fingerprint
        out["parts"] = {str(x.get("id")): str(x.get("title") or "").strip() for x in card["parts"]}
    return out


def source_hash(card: dict) -> str:
    """Short SHA-1 fingerprint over a card's tracked English text fields."""
    payload = json.dumps(en_fields(card), sort_keys=True, ensure_ascii=False)
    return hashlib.sha1(payload.encode("utf-8")).hexdigest()[:12]


def load_zh(card: dict) -> dict | None:
    """Read methods/<id>/card.zh.yaml if present and valid, else None."""
    d = card.get("_dir")
    if d is None:
        return None
    fp = Path(d) / ZH_FILE
    if not fp.is_file():
        return None
    try:
        data = yaml.safe_load(fp.read_text(encoding="utf-8"))
    except (OSError, yaml.YAMLError):
        return None
    return data if isinstance(data, dict) else None


def zh_state(card: dict) -> str:
    """Return 'missing', 'stale', or 'ok' for a card's Chinese sidecar."""
    zh = load_zh(card)
    if zh is None:
        return "missing"
    if str(zh.get("source_hash") or "").strip() != source_hash(card):
        return "stale"
    if len(zh.get("pitfalls") or []) != len(card.get("pitfalls") or []):
        return "stale"
    return "ok"


def localize_card(d: dict, card: dict) -> dict:
    """Return a copy of notebook card dict `d` localized from `card.zh.yaml`, keeping `en`."""
    out = dict(d)
    en_pits = [str(x) for x in (card.get("pitfalls") or [])]
    out["en"] = {
        "title": card.get("title"),
        "when_to_use": card.get("when_to_use"),
        "when_not_to_use": card.get("when_not_to_use"),
        "pitfalls": en_pits,
    }
    zh = load_zh(card)
    state = zh_state(card)
    if zh:
        for k in ("title", "when_to_use", "when_not_to_use"):
            val = _is_translated(zh.get(k))
            if k in out and val:
                out[k] = val
        if "pitfalls" in out:
            zh_pits = list(zh.get("pitfalls") or [])
            if len(zh_pits) == len(en_pits):
                out["pitfalls"] = [(_is_translated(z) or e) for z, e in zip(zh_pits, en_pits)]
            else:
                state = "stale"
                out["pitfalls"] = [
                    ((_is_translated(zh_pits[i]) if i < len(zh_pits) else None) or e)
                    for i, e in enumerate(en_pits)
                ]
        out["summary_zh"] = _is_translated(zh.get("summary")) or ""
        out["preview_caption"] = _is_translated(zh.get("preview_caption")) or ""
        zp = zh.get("parts") if isinstance(zh.get("parts"), dict) else {}
        out["parts_zh"] = {str(k): str(v) for k, v in zp.items() if _is_translated(str(v))}
        params = zh.get("params")
        out["params_zh"] = (
            {str(k): str(v).strip() for k, v in params.items() if _is_translated(str(v))}
            if isinstance(params, dict) else {}
        )
    else:
        out.setdefault("summary_zh", "")
        out.setdefault("preview_caption", "")
        out.setdefault("params_zh", {})
        out.setdefault("parts_zh", {})
    out["zh_state"] = state
    return out


@functools.lru_cache(maxsize=1)
def glossary() -> dict:
    """Load and cache bioflow/zh_glossary.yaml."""
    if not GLOSSARY.is_file():
        return {"tiers": {}, "grades": {}, "statuses": {}, "slots": {}, "metrics": {}}
    raw = yaml.safe_load(GLOSSARY.read_text(encoding="utf-8")) or {}
    if not isinstance(raw, dict):
        raw = {}
    for k in ("tiers", "grades", "statuses", "slots", "metrics"):
        if not isinstance(raw.get(k), dict):
            raw[k] = {}
    return raw


def slot_zh(slot_id: str | None) -> str:
    """Chinese label for a slot id, falling back to methods.SLOTS or slot_id."""
    if not slot_id:
        return ""
    g = glossary()
    return str(g.get("slots", {}).get(slot_id) or M.SLOTS.get(slot_id, slot_id))


def localize_bench(detail: dict, card: dict) -> dict:
    """Localize benchmark case descriptions, metric labels, and tier/grade labels."""
    g = glossary()
    tiers_g = g.get("tiers") or {}
    grades_g = g.get("grades") or {}
    metrics_g = g.get("metrics") or {}

    zh = load_zh(card) or {}
    zh_bm = zh.get("benchmark") if isinstance(zh.get("benchmark"), dict) else {}

    out = dict(detail)
    grade = str(out.get("grade") or "")
    out["grade_zh"] = str(grades_g.get(grade) or grade)

    new_cases = []
    for case in out.get("cases") or []:
        c = dict(case)
        cid = str(c.get("case") or "")
        why_en = str(c.get("why") or "")
        c["why_en"] = why_en
        zh_why = _is_translated(zh_bm.get(cid))
        if zh_why:
            c["why"] = zh_why
        tier = str(c.get("tier") or "")
        c["tier_zh"] = str(tiers_g.get(tier) or tier)
        c["metrics"] = {
            k: {**(v if isinstance(v, dict) else {}), "label_zh": str(metrics_g.get(k) or "")}
            for k, v in (c.get("metrics") or {}).items()
        }
        c["pass_labels"] = {
            k: str(metrics_g.get(k) or "")
            for k in (c.get("pass") or {})
        }
        new_cases.append(c)
    out["cases"] = new_cases
    return out


def lesson_hash(text: str) -> str:
    """Short SHA-1 fingerprint of a LESSONS.md bullet line."""
    return hashlib.sha1(str(text).strip().encode("utf-8")).hexdigest()[:12]


def load_lessons_zh(root: Path = ROOT) -> dict:
    """Load LESSONS.zh.yaml relative to `root` (defaults to repo ROOT)."""
    fp = LESSONS_ZH if Path(root) == ROOT else Path(root) / "LESSONS.zh.yaml"
    if not fp.is_file():
        return {"header": "", "items": [], "by_hash": {}, "raw_by_hash": {}}
    try:
        raw = yaml.safe_load(fp.read_text(encoding="utf-8")) or {}
    except (OSError, yaml.YAMLError):
        return {"header": "", "items": [], "by_hash": {}, "raw_by_hash": {}}
    if not isinstance(raw, dict):
        return {"header": "", "items": [], "by_hash": {}, "raw_by_hash": {}}
    header = str(raw.get("header") or "")
    items = [x for x in (raw.get("items") or []) if isinstance(x, dict)]
    by_hash: dict[str, str] = {}
    raw_by_hash: dict[str, str] = {}
    for item in items:
        h = str(item.get("hash") or "").strip()
        zh = str(item.get("zh") or "").strip()
        if not h:
            continue
        raw_by_hash[h] = zh
        t = _is_translated(zh)
        if t:
            by_hash[h] = t
    return {"header": header, "items": items, "by_hash": by_hash, "raw_by_hash": raw_by_hash}


def lesson_text_zh(raw_line: str, root: Path = ROOT) -> str:
    """Return clean Chinese lesson text (without leading '- [date · origin]') for table view."""
    zh = load_lessons_zh(root)["by_hash"].get(lesson_hash(raw_line), "")
    if not zh:
        return ""
    return _LESSON_PREFIX_RE.sub("", zh.lstrip("- ").strip()).strip()


def localize_lessons_md(md: str, root: Path = ROOT) -> str:
    """Localize LESSONS.md text for notebook display using LESSONS.zh.yaml."""
    if not md:
        return ""
    data = load_lessons_zh(root)
    by_hash = data["by_hash"]
    header = data["header"]
    lines = md.splitlines()
    first_bullet = next((i for i, ln in enumerate(lines) if ln.lstrip().startswith("- [")), None)

    out_lines: list[str] = []
    if header.strip() and first_bullet is not None:
        out_lines.extend(header.rstrip("\n").splitlines())
        out_lines.append("")
        rest = lines[first_bullet:]
    elif header.strip() and first_bullet is None:
        out_lines.extend(header.rstrip("\n").splitlines())
        rest = []
    else:
        rest = lines

    for ln in rest:
        if ln.lstrip().startswith("- ["):
            zh = by_hash.get(lesson_hash(ln))
            if zh:
                out_lines.append(zh if zh.startswith("- ") else f"- {zh}")
            else:
                out_lines.append(f"{ln.rstrip()}（未翻译）")
        else:
            out_lines.append(ln)

    res = "\n".join(out_lines)
    if md.endswith("\n") and not res.endswith("\n"):
        res += "\n"
    return res


def stub(card_or_id) -> Path:
    """Generate or update methods/<id>/card.zh.yaml preserving existing Chinese fields."""
    card = card_or_id if isinstance(card_or_id, dict) else M.get(str(card_or_id))
    d = Path(card["_dir"])
    existing = load_zh(card) or {}
    en = en_fields(card)
    sh = source_hash(card)

    out: dict = {"source_hash": sh}
    out["title"] = _is_translated(existing.get("title")) or f"TODO: {en['title']}"
    summary = _is_translated(existing.get("summary"))
    if summary:
        out["summary"] = summary
    out["when_to_use"] = (
        _is_translated(existing.get("when_to_use"))
        or (f"TODO: {en['when_to_use']}" if en["when_to_use"] else "")
    )
    out["when_not_to_use"] = (
        _is_translated(existing.get("when_not_to_use"))
        or (f"TODO: {en['when_not_to_use']}" if en["when_not_to_use"] else "")
    )

    ex_pits = list(existing.get("pitfalls") or [])
    out_pits: list[str] = []
    for i, ep in enumerate(en["pitfalls"]):
        kept = _is_translated(ex_pits[i]) if i < len(ex_pits) else None
        out_pits.append(kept or f"TODO: {ep}")
    out["pitfalls"] = out_pits

    ex_bm = existing.get("benchmark") if isinstance(existing.get("benchmark"), dict) else {}
    out_bm: dict[str, str] = {}
    for b in card.get("benchmark") or []:
        if not isinstance(b, dict):
            continue
        cid = str(b.get("case") or "").strip()
        if not cid:
            continue
        kept = _is_translated(ex_bm.get(cid))
        if kept:
            out_bm[cid] = kept
        elif cid in en["benchmark"]:
            out_bm[cid] = f"TODO: {en['benchmark'][cid]}"
    if out_bm:
        out["benchmark"] = out_bm

    cap = _is_translated(existing.get("preview_caption"))
    if cap:
        out["preview_caption"] = cap
    if isinstance(existing.get("params"), dict) and existing["params"]:
        out["params"] = existing["params"]
    if en.get("parts"):
        ex_parts = existing.get("parts") if isinstance(existing.get("parts"), dict) else {}
        out["parts"] = {k: (_is_translated(ex_parts.get(k)) or f"TODO: {v}") for k, v in en["parts"].items()}

    fp = d / ZH_FILE
    fp.write_text(yaml.safe_dump(out, allow_unicode=True, sort_keys=False, width=120), encoding="utf-8")
    return fp


def lessons_stub(root: Path = ROOT) -> tuple[Path, int]:
    """Generate or update LESSONS.zh.yaml with TODO entries for untranslated LESSONS.md bullets."""
    root = Path(root)
    lessons_md = root / "LESSONS.md"
    lines = lessons_md.read_text(encoding="utf-8").splitlines() if lessons_md.is_file() else []
    bullets = [ln.strip() for ln in lines if ln.lstrip().startswith("- [")]

    existing = load_lessons_zh(root)
    header = existing["header"] if existing["header"].strip() else DEFAULT_LESSONS_HEADER
    by_hash = existing["by_hash"]

    items: list[dict] = []
    added = 0
    for b in bullets:
        h = lesson_hash(b)
        zh = by_hash.get(h)
        if zh:
            items.append({"hash": h, "zh": zh})
        else:
            body = b[2:].strip() if b.startswith("- ") else b
            items.append({"hash": h, "zh": f"TODO: {body}"})
            added += 1

    fp = LESSONS_ZH if root == ROOT else root / "LESSONS.zh.yaml"
    payload = {"header": header, "items": items}
    fp.write_text(yaml.safe_dump(payload, allow_unicode=True, sort_keys=False, width=120), encoding="utf-8")
    return fp, added


def _count_todos(zh: dict | None) -> int:
    if not isinstance(zh, dict):
        return 0
    n = 0
    for k in ("title", "summary", "when_to_use", "when_not_to_use", "preview_caption"):
        v = zh.get(k)
        if isinstance(v, str) and v.strip().startswith("TODO:"):
            n += 1
    for p in zh.get("pitfalls") or []:
        if isinstance(p, str) and p.strip().startswith("TODO:"):
            n += 1
    for dkey in ("benchmark", "params"):
        sub = zh.get(dkey)
        if isinstance(sub, dict):
            for v in sub.values():
                if isinstance(v, str) and v.strip().startswith("TODO:"):
                    n += 1
    return n


def status(root: Path = ROOT) -> dict:
    """Report translation state across all method cards and LESSONS.md."""
    root = Path(root)
    cards_out = []
    for c in M.load_cards():
        zh = load_zh(c)
        cards_out.append({
            "id": c["id"],
            "state": zh_state(c),
            "todos": _count_todos(zh),
        })

    lessons_md = root / "LESSONS.md"
    bullets = (
        [ln.strip() for ln in lessons_md.read_text(encoding="utf-8").splitlines() if ln.lstrip().startswith("- [")]
        if lessons_md.is_file() else []
    )
    bullet_hashes = {lesson_hash(b) for b in bullets}
    lzh = load_lessons_zh(root)
    ok_n = sum(1 for h in bullet_hashes if h in lzh["by_hash"])
    missing_n = len(bullets) - ok_n
    stale_n = sum(1 for h in lzh["raw_by_hash"] if h not in bullet_hashes)

    return {
        "cards": cards_out,
        "lessons": {
            "total": len(bullets),
            "ok": ok_n,
            "missing": missing_n,
            "stale": stale_n,
        },
    }
