"""Offline gene-identifier harmonization: Ensembl version stripping, HGNC alias resolution,
and human <-> mouse <-> rat 1:1 ortholog mapping (with optional `_library/_orthologs/` tables).
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path
import re

import pandas as pd

_ENSEMBL_VER = re.compile(r"^(ENS[A-Z]{0,4}[GT]\d{11})\.\d+$", re.I)

# Retired HGNC symbols, Excel date-mangled symbols (Bora et al., PLOS Comput Biol 2026),
# and ubiquitous clinical/pathway aliases -> current official HGNC uppercase symbol.
HGNC_ALIASES: dict[str, str] = {
    # Excel date-mangled renames (HGNC)
    **{f"MARCH{i}": f"MARCHF{i}" for i in range(1, 12)},
    **{f"SEPT{i}": f"SEPTIN{i}" for i in range(1, 15)},
    "MARC1": "MTARC1",
    "MARC2": "MTARC2",
    "DEC1": "BHLHE40",
    # Histones & chromatin
    "H3F3A": "H3-3A",
    "H3F3B": "H3-3B",
    "H2AFX": "H2AX",
    "H2AFZ": "H2AZ1",
    "H1F0": "H1-0",
    # CCN / Hippo / growth factors
    "CTGF": "CCN2",
    "CYR61": "CCN1",
    "NOV": "CCN3",
    "WISP1": "CCN4",
    "WISP2": "CCN5",
    "WISP3": "CCN6",
    # Cytokines, chemokines & immune checkpoints
    "IL8": "CXCL8",
    "IL-8": "CXCL8",
    "MCP1": "CCL2",
    "MCP-1": "CCL2",
    "MIP1A": "CCL3",
    "MIP-1A": "CCL3",
    "MIP1B": "CCL4",
    "RANTES": "CCL5",
    "IP10": "CXCL10",
    "IP-10": "CXCL10",
    "SDF1": "CXCL12",
    "PDL1": "CD274",
    "PD-L1": "CD274",
    "B7-H1": "CD274",
    "B7H1": "CD274",
    "PD1": "PDCD1",
    "PD-1": "PDCD1",
    "CTLA-4": "CTLA4",
    "TIM3": "HAVCR2",
    "TIM-3": "HAVCR2",
    "LAG-3": "LAG3",
    "OX40": "TNFRSF4",
    "CD137": "TNFRSF9",
    "4-1BB": "TNFRSF9",
    "GITR": "TNFRSF18",
    "VISTA": "VSIR",
    # Surface lineage & oncology markers
    "EMR1": "ADGRE1",
    "F4/80": "ADGRE1",
    "CD11B": "ITGAM",
    "CD11C": "ITGAX",
    "CD45": "PTPRC",
    "CD31": "PECAM1",
    "HER2": "ERBB2",
    "NEU": "ERBB2",
    "HER3": "ERBB3",
    "VEGFR1": "FLT1",
    "VEGFR2": "KDR",
    "P53": "TP53",
    "P21": "CDKN1A",
    "WAF1": "CDKN1A",
    "CIP1": "CDKN1A",
    "P16": "CDKN2A",
}

# Non-homonymous 1:1 human <-> mouse ortholog pairs where case-folding fails
# (e.g. TP53/TP63/TP73 <-> Trp53/Trp63/Trp73, MHC class I/II, Fc receptors).
# Genes absent in mouse (such as human CXCL8) are intentionally omitted so they are never
# falsely matched onto unrelated paralogs.
HUMAN_TO_MOUSE_NONHOMONYMOUS: dict[str, str] = {
    "TP53": "Trp53",
    "TP63": "Trp63",
    "TP73": "Trp73",
    "TP53BP1": "Trp53bp1",
    "TP53BP2": "Trp53bp2",
    "TP53I11": "Trp53i11",
    "TP53I13": "Trp53i13",
    "TP53INP1": "Trp53inp1",
    "TP53INP2": "Trp53inp2",
    "TP53RK": "Trp53rk",
    "HLA-DRA": "H2-Ea",
    "HLA-DRB1": "H2-Eb1",
    "HLA-DQB1": "H2-Ab1",
    "HLA-DQA1": "H2-Aa",
    "HLA-A": "H2-K1",
    "HLA-B": "H2-D1",
    "FCGR3A": "Fcgr4",
    "ADGRE1": "Adgre1",
}

HUMAN_SPECIES_WITHOUT_MOUSE_1TO1: frozenset[str] = frozenset({"CXCL8"})


def strip_ensembl_version(gene: str) -> str:
    """Strip trailing `.version` from Ensembl gene/transcript identifiers (`ENSG00000141510.18`)."""
    s = str(gene).strip()
    m = _ENSEMBL_VER.match(s)
    return m.group(1).upper() if m else s


def canonical_upper(gene: str) -> str:
    """Return canonical uppercase symbol after Ensembl version stripping and HGNC alias lookup."""
    s = strip_ensembl_version(gene)
    u = s.upper()
    return HGNC_ALIASES.get(u, u)


def _format_rodent(symbol_upper: str) -> str:
    if not symbol_upper:
        return symbol_upper
    return symbol_upper[0].upper() + symbol_upper[1:].lower()


@lru_cache(maxsize=8)
def _load_library_orthologs(path_str: str, mtime_ns: int) -> dict[str, str]:
    p = Path(path_str)
    df = pd.read_csv(p, sep="\t" if p.name.endswith((".tsv", ".tsv.gz")) else ",")
    cols = {c.lower(): c for c in df.columns}
    if not {"mouse", "human"} <= set(cols):
        return {}
    sub = df[[cols["mouse"], cols["human"]]].dropna()
    sub = sub[~sub[cols["mouse"]].duplicated(keep=False) & ~sub[cols["human"]].duplicated(keep=False)]
    return dict(zip(sub[cols["mouse"]].astype(str).str.strip(), sub[cols["human"]].astype(str).str.strip()))


def mouse_to_human_map(genes=None, *, base=None) -> dict[str, str]:
    """Return 1:1 mouse -> human symbol map combining `_library/_orthologs/` (if present) and built-in rules."""
    from . import library, provenance

    out: dict[str, str] = {v: k for k, v in HUMAN_TO_MOUSE_NONHOMONYMOUS.items()}
    try:
        odir = library.library_dir(base) / "_orthologs"
        for name in ("orthologs_mouse_human.tsv.gz", "orthologs_mouse_human.tsv", "mouse_human_1to1.csv"):
            cand = odir / name
            if cand.is_file() and not cand.is_symlink():
                provenance.note_input(cand, resource_id=f"orthologs:{cand.name}")
                out.update(_load_library_orthologs(str(cand), cand.stat().st_mtime_ns))
                break
    except Exception:
        pass
    if genes is not None:
        rev_aliases = {k: v for k, v in HGNC_ALIASES.items()}
        for g in genes:
            gs = strip_ensembl_version(str(g))
            if not gs or gs in out:
                continue
            gu = gs.upper()
            if gu in {v.upper(): k for k, v in HUMAN_TO_MOUSE_NONHOMONYMOUS.items()}:
                out[gs] = {v.upper(): k for k, v in HUMAN_TO_MOUSE_NONHOMONYMOUS.items()}[gu]
                continue
            canon_h = rev_aliases.get(gu, gu)
            if canon_h not in HUMAN_SPECIES_WITHOUT_MOUSE_1TO1 and re.fullmatch(r"[A-Z0-9-]+", canon_h):
                out[gs] = canon_h
    return out


def build_data_lookup(data_genes) -> dict[str, str]:
    """Build lookup from canonical/alias/ortholog keys -> exact gene symbol present in `data_genes`."""
    exact_by_upper: dict[str, str] = {}
    exact_by_canon: dict[str, str] = {}
    for raw in data_genes:
        g = str(raw)
        stripped = strip_ensembl_version(g)
        exact_by_upper.setdefault(g.upper(), g)
        exact_by_upper.setdefault(stripped.upper(), g)
        canon = canonical_upper(stripped)
        exact_by_canon.setdefault(canon, g)
    # Also register non-homonymous human <-> mouse counterparts pointing to the data's symbol
    for h_sym, m_sym in HUMAN_TO_MOUSE_NONHOMONYMOUS.items():
        if m_sym.upper() in exact_by_upper:
            exact_by_canon.setdefault(h_sym.upper(), exact_by_upper[m_sym.upper()])
        if h_sym.upper() in exact_by_upper:
            exact_by_canon.setdefault(m_sym.upper(), exact_by_upper[h_sym.upper()])
    return {**exact_by_canon, **exact_by_upper}


def resolve_symbol(query: str, lookup: dict[str, str]) -> str | None:
    """Resolve `query` (official symbol, retired HGNC alias, Ensembl ID, or human/mouse ortholog) into `lookup`."""
    q = str(query).strip()
    if not q:
        return None
    qu = q.upper()
    if qu in lookup:
        return lookup[qu]
    stripped = strip_ensembl_version(q).upper()
    if stripped in lookup:
        return lookup[stripped]
    canon = canonical_upper(q)
    if canon in HUMAN_SPECIES_WITHOUT_MOUSE_1TO1:
        # Only match CXCL8/IL8 if actually present in data (human); never map onto mouse paralogs
        return lookup.get("CXCL8") or lookup.get("IL8")
    if canon in lookup:
        return lookup[canon]
    m_orth = HUMAN_TO_MOUSE_NONHOMONYMOUS.get(canon)
    if m_orth and m_orth.upper() in lookup:
        return lookup[m_orth.upper()]
    return None
