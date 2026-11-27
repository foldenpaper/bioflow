"""Public dataset discovery (GEO) for a research topic.

GEO covers bulk, single-cell and most spatial transcriptomics submissions.
Proteomics (PRIDE) and metabolomics (MetaboLights) are added in later modules.
"""
from __future__ import annotations

import re
from dataclasses import dataclass, asdict

from ._http import eutils

# Keyword patterns used to guess the modality of a GEO series from its text.
MODALITY_PATTERNS = {
    "spatial": r"spatial|visium|stereo-seq|slide-seq|merfish|xenium|cosmx|geomx",
    "snRNA-seq": r"single[- ]nucle|snrna|sn-rna",
    "scRNA-seq": r"single[- ]cell|scrna|10x genomics|drop-seq|smart-seq",
}

MODALITY_QUERY = {
    "scRNA-seq": '("single cell"[All Fields] OR scRNA-seq[All Fields] OR "single-cell"[All Fields])',
    "snRNA-seq": '("single nucleus"[All Fields] OR snRNA-seq[All Fields] OR "single-nucleus"[All Fields])',
    "spatial": '("spatial transcriptomics"[All Fields] OR Visium[All Fields] OR "Stereo-seq"[All Fields] OR "spatial transcriptome"[All Fields])',
    "bulk": '"expression profiling by high throughput sequencing"[DataSet Type]',
}


@dataclass
class GeoSeries:
    accession: str
    title: str
    organism: str
    n_samples: int
    platform_type: str
    modality: str
    pubmed_ids: list
    date: str
    summary: str

    @property
    def url(self) -> str:
        return f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={self.accession}"

    def to_dict(self) -> dict:
        d = asdict(self)
        d["url"] = self.url
        d["summary"] = self.summary[:400]
        return d


def guess_modality(text: str) -> str:
    t = text.lower()
    for name, pat in MODALITY_PATTERNS.items():
        if re.search(pat, t):
            return name
    return "bulk/other"


def search_geo(topic_query: str, modality: str | None = None, organism: str | None = None,
               max_results: int = 50) -> list[GeoSeries]:
    """Search GEO series (GSE) for a topic, optionally restricted by modality/organism."""
    term = f"({topic_query}) AND gse[Entry Type]"
    if modality:
        term += f" AND {MODALITY_QUERY[modality]}"
    if organism:
        term += f' AND "{organism}"[Organism]'
    ids = eutils("esearch", db="gds", term=term, retmax=max_results)["esearchresult"].get("idlist", [])
    out: list[GeoSeries] = []
    for i in range(0, len(ids), 100):
        chunk = ids[i:i + 100]
        res = eutils("esummary", db="gds", id=",".join(chunk))["result"]
        for uid in chunk:
            s = res.get(uid, {})
            acc = s.get("accession", "")
            if not acc.startswith("GSE"):
                continue
            text = f"{s.get('title', '')} {s.get('summary', '')} {s.get('gdstype', '')}"
            out.append(GeoSeries(
                accession=acc,
                title=s.get("title", ""),
                organism=s.get("taxon", ""),
                n_samples=int(s.get("n_samples", 0) or 0),
                platform_type=s.get("gdstype", ""),
                modality=modality if modality and modality != "bulk" else guess_modality(text),
                pubmed_ids=[str(p) for p in s.get("pubmedids", [])],
                date=s.get("pdat", ""),
                summary=s.get("summary", ""),
            ))
    return out


def discover(topic_query: str, modalities=("scRNA-seq", "snRNA-seq", "spatial"),
             organisms=("Homo sapiens", "Mus musculus"), max_per_query: int = 30) -> list[GeoSeries]:
    """Run one GEO search per modality x organism and de-duplicate by accession."""
    seen: dict[str, GeoSeries] = {}
    for m in modalities:
        for org in organisms:
            for g in search_geo(topic_query, m, org, max_per_query):
                seen.setdefault(g.accession, g)
    return sorted(seen.values(), key=lambda g: (g.modality, g.organism, -g.n_samples))
