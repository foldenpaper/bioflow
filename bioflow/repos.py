"""Profile proteomics (PRIDE) and metabolomics (Metabolomics Workbench) studies like GEO series.

Both return a bioflow.geo.Profile whose group ('proteomics' or 'metabolomics') has the same fields
as a GEO group (condition and batch factors, replicates, readiness, score, `_df` sample sheet), so
plan.draft writes their dataset blocks the same way. The block's `table` says where the values are.

- Metabolomics Workbench (ST000123): REST factors per sample + the study's data matrix per analysis
  (`table: {source: mwb, study, analysis}`); pooled QC samples are recognised from their factors.
- PRIDE (PXD012345): file list; a processed protein table (MaxQuant proteinGroups.txt, DIA-NN
  *pg_matrix.tsv) is the input; the design comes from the SDRF file when there is one, else from the
  table's sample columns (read from the first bytes of the file only).
"""
from __future__ import annotations

import re

import pandas as pd
import requests

from . import geo

MWB = "https://www.metabolomicsworkbench.org/rest/study"
PRIDE = "https://www.ebi.ac.uk/pride/ws/archive/v2"
QC_PAT = r"\b(qc|pool(ed)?|blank|reference sample)\b"


def _get(url: str, timeout: int = 60):
    r = requests.get(url, timeout=timeout)
    r.raise_for_status()
    return r.json() if r.text.strip() else {}


def _rows(js) -> list[dict]:
    """MWB answers one record as a dict and several as {'1': {...}, '2': {...}}."""
    if not js:
        return []
    if all(isinstance(v, dict) for v in js.values()):
        return list(js.values())
    return [js]


def _group(gid: str, title: str, organism: str, modality: str, df: pd.DataFrame, extra: dict,
           target_org: str | None) -> geo.Profile:
    g = geo.summarize_group(df, target_org)
    g.update(extra)
    return geo.Profile(gse=gid, title=title, summary="", design="", organism=organism, pubmed_ids=[],
                       series_files=[], samples=df, groups={modality: g})


# ---------------------------------------------------------------- Metabolomics Workbench

def mwb_factors_table(rows: list[dict]) -> pd.DataFrame:
    out = []
    for r in rows:
        ch = {}
        for part in str(r.get("factors", "")).split("|"):
            if ":" in part:
                k, v = part.split(":", 1)
                ch[k.strip().lower()] = v.strip()
        sid = r.get("local_sample_id") or r.get("mb_sample_id")
        is_qc = bool(re.search(QC_PAT, " ".join([sid, *ch.values()]), re.I))
        out.append({"gsm": sid, "title": sid, "sample": geo._clean_sample_name(sid), "characteristics": ch,
                    "source": r.get("sample_source", ""), "sample_type": "QC" if is_qc else "Sample"})
    return pd.DataFrame(out)


def mwb_profile(study: str, organism: str | None = None, rows: list[dict] | None = None,
                analyses: list[dict] | None = None, summary: dict | None = None, species: str = "") -> geo.Profile:
    """Pass rows / analyses / summary to skip the network (tests)."""
    summary = summary if summary is not None else _get(f"{MWB}/study_id/{study}/summary")
    analyses = analyses if analyses is not None else _rows(_get(f"{MWB}/study_id/{study}/analysis"))
    rows = rows if rows is not None else _rows(_get(f"{MWB}/study_id/{study}/factors"))
    if not species:
        try:
            species = _get(f"{MWB}/study_id/{study}/species").get("Latin name", "")
        except Exception:  # noqa: BLE001
            species = summary.get("species", "")
    df = mwb_factors_table(rows)
    qc = df[df["sample_type"] == "QC"]
    df = df[df["sample_type"] != "QC"].reset_index(drop=True)
    df["organism"] = species
    df["modality"] = "metabolomics"
    df["files"] = [[] for _ in range(len(df))]
    df["formats"] = [[] for _ in range(len(df))]
    df["reader"] = "mwb_rest" if analyses else ""
    df["sra"] = False
    extra = {"table": {"source": "mwb", "study": study,
                       "analysis": analyses[0]["analysis_id"] if analyses else None,
                       "analyses": [f"{a['analysis_id']}: {a.get('analysis_summary', '')} "
                                    f"({a.get('units', '')})" for a in analyses]},
             "qc_samples": list(qc["gsm"])}
    return _group(study, summary.get("study_title", study), species, "metabolomics", df, extra, organism)


# ---------------------------------------------------------------- PRIDE

TABLE_PAT = [("maxquant", r"proteingroups\.txt$"), ("diann", r"pg_matrix\.tsv$|\.pg_matrix"),
             ("fragpipe", r"combined_protein\.tsv$"), ("spectronaut", r"(report|pivot).*protein.*\.(tsv|csv|xls)$")]


def _https(loc: str) -> str:
    loc = re.sub(r"^prd_ascp@fasp\.ebi\.ac\.uk:", "https://ftp.pride.ebi.ac.uk/", loc)
    return loc.replace("ftp://", "https://", 1)


def pride_files(pxd: str) -> list[dict]:
    out = []
    for f in _get(f"{PRIDE}/projects/{pxd}/files?pageSize=1000"):
        locs = [_https(x["value"]) for x in f.get("publicFileLocations", [])]
        out.append({"name": f["fileName"], "category": f["fileCategory"]["value"],
                    "size": f.get("fileSizeBytes"), "url": next((u for u in locs if u.startswith("https")), "")})
    return out


def head_columns(url: str, nbytes: int = 65536) -> list[str]:
    """Header of a remote table without downloading it (HTTP range request)."""
    r = requests.get(url, headers={"Range": f"bytes=0-{nbytes}"}, timeout=60)
    first = r.content.split(b"\n", 1)[0].decode("utf-8", "replace")
    return first.rstrip("\r").split("\t")


def sample_columns(columns: list[str], kind: str) -> list[str]:
    if kind == "maxquant":
        lfq = [c[len("LFQ intensity "):] for c in columns if c.startswith("LFQ intensity ")]
        return lfq or [c[len("Intensity "):] for c in columns if c.startswith("Intensity ")]
    if kind == "diann":
        return [c for c in columns if c not in ("Protein.Group", "Protein.Ids", "Protein.Names", "Genes",
                                                "First.Protein.Description", "N.Sequences", "N.Proteotypic.Sequences")]
    return [c for c in columns[1:] if not re.search(r"gene|protein|description|name|id$", c, re.I)]


def sdrf_table(text: str) -> pd.DataFrame:
    from io import StringIO
    sd = pd.read_csv(StringIO(text), sep="\t", dtype=str)
    rows = []
    for _, r in sd.iterrows():
        ch = {}
        for c in sd.columns:
            m = re.match(r"(characteristics|factor value)\[(.+?)\]", c, re.I)
            if m and str(r[c]).lower() not in ("nan", "not available", "not applicable"):
                ch[m.group(2).lower()] = r[c]
        name = r.get("source name", "")
        raw = r.get("comment[data file]", "")
        rows.append({"gsm": name, "title": name, "sample": geo._clean_sample_name(name), "characteristics": ch,
                     "column": re.sub(r"\.(raw|mzml|d|wiff)$", "", str(raw), flags=re.I)})
    return pd.DataFrame(rows).drop_duplicates("gsm").reset_index(drop=True)


def pride_profile(pxd: str, organism: str | None = None, meta: dict | None = None, files: list | None = None,
                  sdrf_text: str | None = None, columns: list[str] | None = None) -> geo.Profile:
    """Pass meta / files / sdrf_text / columns to skip the network (tests)."""
    meta = meta if meta is not None else _get(f"{PRIDE}/projects/{pxd}")
    files = files if files is not None else pride_files(pxd)
    species = ";".join(o.get("name", "") for o in meta.get("organisms", []))
    table, kind = None, None
    for k, pat in TABLE_PAT:
        table = next((f for f in files if re.search(pat, f["name"], re.I)), None)
        if table:
            kind = k
            break
    sdrf = next((f for f in files if f["name"].lower().endswith(".sdrf.tsv")), None)
    if sdrf_text is None and sdrf and sdrf.get("url"):
        sdrf_text = requests.get(sdrf["url"], timeout=60).text
    if sdrf_text:
        df = sdrf_table(sdrf_text)
    else:
        cols = columns if columns is not None else (head_columns(table["url"]) if table else [])
        names = sample_columns(cols, kind) if cols else []
        df = pd.DataFrame({"gsm": names, "title": names, "sample": [geo._clean_sample_name(n) for n in names],
                           "characteristics": [{} for _ in names], "column": names})
    df["organism"] = species
    df["modality"] = "proteomics"
    df["files"] = [[] for _ in range(len(df))]
    df["formats"] = [[] for _ in range(len(df))]
    df["reader"] = kind or ""
    df["sra"] = False
    extra = {"table": {"source": "pride", "project": pxd, "kind": kind,
                       "url": table["url"] if table else None, "name": table["name"] if table else None},
             "design_from": "sdrf" if sdrf_text else "column names"}
    if table and table["name"].lower().endswith(".zip"):
        extra["table"]["note"] = "zipped table: unpacked on download"
    return _group(pxd, meta.get("title", pxd), species, "proteomics", df, extra, organism)


def profile(acc: str, organism: str | None = None) -> geo.Profile:
    if acc.upper().startswith("ST"):
        return mwb_profile(acc.upper(), organism)
    if acc.upper().startswith("PXD"):
        return pride_profile(acc.upper(), organism)
    return geo.profile(acc, organism=organism)
