"""PubMed search used for topic background and literature tracking."""
from __future__ import annotations

from dataclasses import dataclass, asdict

from ._http import eutils


@dataclass
class Paper:
    pmid: str
    title: str
    journal: str
    year: str
    authors: str
    doi: str

    @property
    def url(self) -> str:
        return f"https://pubmed.ncbi.nlm.nih.gov/{self.pmid}/"

    def to_dict(self) -> dict:
        d = asdict(self)
        d["url"] = self.url
        return d


def search_pubmed(query: str, max_results: int = 20, years: int | None = 5,
                  reviews_only: bool = False, sort: str = "relevance") -> list[Paper]:
    """Search PubMed and return paper metadata (verified PMIDs only)."""
    term = query
    if reviews_only:
        term += " AND review[pt]"
    params = dict(db="pubmed", term=term, retmax=max_results, sort=sort)
    if years:
        params.update(datetype="pdat", reldate=365 * years)
    ids = eutils("esearch", **params)["esearchresult"].get("idlist", [])
    if not ids:
        return []
    summ = eutils("esummary", db="pubmed", id=",".join(ids))["result"]
    papers = []
    for pmid in ids:
        s = summ.get(pmid, {})
        doi = next((a["value"] for a in s.get("articleids", []) if a.get("idtype") == "doi"), "")
        authors = ", ".join(a["name"] for a in s.get("authors", [])[:3])
        if len(s.get("authors", [])) > 3:
            authors += " et al."
        papers.append(Paper(pmid, s.get("title", "").rstrip("."), s.get("fulljournalname", ""),
                            s.get("pubdate", "")[:4], authors, doi))
    return papers
