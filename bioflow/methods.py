"""Method card catalog: one YAML file per method under methods/cards/<slot>/."""
from __future__ import annotations

from pathlib import Path

import yaml

ROOT = Path(__file__).resolve().parent.parent
CARDS = ROOT / "methods" / "cards"
CATALOG = ROOT / "methods" / "catalog.yaml"

SLOTS = {
    "01_qc_preprocessing": "QC, ambient RNA, doublets, normalization",
    "02_integration": "Batch correction and data integration",
    "03_annotation": "Clustering and cell type annotation",
    "04_differential": "Condition-level differential expression and composition",
    "05_cell_communication": "Ligand-receptor and cell-cell communication",
    "06_spatial_domain": "Spatial domains, niches, spatially variable genes",
    "07_spatial_deconvolution": "Mapping cell types onto spots",
    "08_trajectory": "Trajectory, pseudotime, RNA velocity",
}

REQUIRED = ["id", "title", "slot", "modalities", "tier", "when_to_use", "when_not_to_use",
            "requires", "inputs", "outputs", "recipe", "source"]
TIERS = {"T0": "concept only", "T1": "verified code and docs, not run here",
         "T2": "run end to end in this repo"}


def load_cards() -> list[dict]:
    cards = []
    for p in sorted(CARDS.glob("*/*.yaml")):
        c = yaml.safe_load(p.read_text(encoding="utf-8"))
        c["_path"] = str(p.relative_to(ROOT))
        cards.append(c)
    return cards


def validate(card: dict) -> list[str]:
    errs = [f"missing field: {k}" for k in REQUIRED if k not in card]
    if card.get("slot") not in SLOTS:
        errs.append(f"unknown slot: {card.get('slot')}")
    if card.get("tier") not in TIERS:
        errs.append(f"unknown tier: {card.get('tier')}")
    src = card.get("source", {})
    if not (src.get("doi") or src.get("pmid") or src.get("repo")):
        errs.append("source needs a doi, pmid or repo")
    if card.get("_path") and card.get("slot") and card["slot"] not in card["_path"]:
        errs.append("card file is not in its slot folder")
    return errs


def build_catalog() -> dict:
    cards = load_cards()
    problems = {c.get("id", c["_path"]): validate(c) for c in cards}
    problems = {k: v for k, v in problems.items() if v}
    if problems:
        raise ValueError(f"invalid cards: {problems}")
    index = {
        "slots": SLOTS,
        "card_count": len(cards),
        "cards": [{k: c[k] for k in ("id", "title", "slot", "modalities", "tier", "when_to_use",
                                     "when_not_to_use")} | {"path": c["_path"]} for c in cards],
    }
    CATALOG.write_text(yaml.safe_dump(index, allow_unicode=True, sort_keys=False), encoding="utf-8")
    return index


def search(modality: str | None = None, slot: str | None = None, keyword: str | None = None) -> list[dict]:
    out = []
    for c in load_cards():
        if modality and modality not in c["modalities"]:
            continue
        if slot and c["slot"] != slot:
            continue
        if keyword and keyword.lower() not in yaml.safe_dump(c).lower():
            continue
        out.append(c)
    return out
