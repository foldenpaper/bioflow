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
    if kind == "fragpipe":
        from .io import fragpipe_columns
        return fragpipe_columns(columns)[1]
    if kind == "spectronaut":
        return [re.sub(r"^\[\d+\]\s*", "", c.removesuffix(".PG.Quantity")) for c in columns if c.endswith(".PG.Quantity")]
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
    up = acc.upper()
    if up.startswith(("E-MTAB-", "S-BSST")):
        return biostudies_profile(up, organism)
    if up.startswith("TCGA-"):
        return gdc_tcga_profile(up)
    if up.startswith("ST"):
        return mwb_profile(up, organism)
    if up.startswith("PXD"):
        return pride_profile(up, organism)
    return geo.profile(acc, organism=organism)


def biostudies_profile(accession: str, organism: str | None = None, *, record=None, info=None, sdrf_text=None) -> geo.Profile:
    """Profile a PageTab study using its SDRF biological samples and deposited files."""
    from io import StringIO
    from urllib.parse import quote

    api = f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{quote(accession, safe='')}"
    record = _get(api) if record is None else record
    info = _get(api + "/info") if info is None else info
    section = record.get("section") or {}
    attrs = {str(a.get("name", "")).lower(): a.get("value", "") for a in (section.get("attributes") or []) if isinstance(a, dict)}

    def file_paths(node):
        if isinstance(node, list):
            for item in node:
                yield from file_paths(item)
        elif isinstance(node, dict):
            if node.get("path"):
                yield node["path"]
            for key in ("files", "subsections"):
                yield from file_paths(node.get(key) or [])

    base = str((info or {}).get("ftpLink", "")).replace("ftp://", "https://").rstrip("/")
    paths = {p: base + "/Files/" + quote(str(p)) for p in file_paths(section) if base}
    sheet = next((u for p, u in paths.items() if re.search(r"\.sdrf\.(txt|tsv)$", str(p), re.I)), None)
    if sdrf_text is None and sheet:
        response = requests.get(sheet, timeout=60)
        response.raise_for_status()
        sdrf_text = response.text
    prof = geo.Profile(
        accession,
        attrs.get("title", accession),
        attrs.get("description", ""),
        "",
        "",
        [],
        list(paths.values()),
        pd.DataFrame(),
    )
    if not sdrf_text:
        return prof
    sd = pd.read_csv(StringIO(sdrf_text), sep="\t", dtype=str).fillna("")
    sd.columns = sd.columns.str.strip().str.lower()
    src_col = next((c for c in sd.columns if c == "source name"), sd.columns[0])
    rows = []
    seen_samples: dict[str, int] = {}
    for sid, group in sd.groupby(src_col, sort=False):
        ch = {}
        for col in group:
            m = re.fullmatch(r"(?:characteristics|factor value)\[(.+)\]", col)
            if m and group[col].nunique() == 1 and group[col].iloc[0]:
                ch[m[1].strip()] = group[col].iloc[0]
        files = list(dict.fromkeys(paths[v] for col in group if "file" in col for v in group[col] if v in paths))
        formats = [geo.file_format(url) for url in files]
        mod = geo.guess_modality(" ".join([attrs.get("title", ""), attrs.get("description", ""), *group.iloc[0], *files]))
        base_clean = geo._clean_sample_name(str(sid))
        base_clean = re.sub(r"[^A-Za-z0-9_.+-]+", "_", base_clean).strip("._") or "sample"
        seen_samples[base_clean] = seen_samples.get(base_clean, 0) + 1
        clean_sample = base_clean if seen_samples[base_clean] == 1 else f"{base_clean}_{seen_samples[base_clean]}"
        rows.append(
            dict(
                gsm=str(sid),
                sample=clean_sample,
                title=str(sid),
                organism=ch.get("organism", ""),
                source=ch.get("organism part", ""),
                characteristics=ch,
                files=files,
                formats=formats,
                modality=mod,
                reader=geo.reader_for(formats, mod),
                sra=False,
            )
        )
    prof.samples = pd.DataFrame(rows)
    prof.organism = "; ".join(dict.fromkeys(row["organism"] for row in rows if row["organism"]))
    for mod, part in prof.samples.groupby("modality"):
        g = geo.summarize_group(part, organism)
        if mod == "bulk RNA-seq" and part["reader"].eq("counts_file").all():
            g["counts"] = {"source": "per_sample"}
        prof.groups[mod] = g
    return prof


def gdc_tcga_profile(project_id: str, *, hits=None) -> geo.Profile:
    """Return open STAR-count files, specimen identifiers, and patient-level survival metadata."""
    import json

    if not re.fullmatch(r"TCGA-[A-Z0-9]+", project_id):
        raise ValueError("expected a TCGA project identifier")
    if hits is None:
        filters = {
            "op": "and",
            "content": [
                {"op": "in", "content": {"field": f, "value": [v]}}
                for f, v in (
                    ("cases.project.project_id", project_id),
                    ("analysis.workflow_type", "STAR - Counts"),
                    ("access", "open"),
                    ("data_type", "Gene Expression Quantification"),
                )
            ],
        }
        fields = (
            "file_id,associated_entities.entity_submitter_id,cases.submitter_id,cases.samples.submitter_id,"
            "cases.samples.sample_type,cases.demographic.vital_status,cases.demographic.days_to_death,"
            "cases.diagnoses.days_to_last_follow_up,cases.follow_ups.days_to_follow_up"
        )
        hits = []
        while True:
            response = requests.get(
                "https://api.gdc.cancer.gov/files",
                params={"filters": json.dumps(filters), "fields": fields, "size": 500, "from": len(hits), "sort": "file_id:asc"},
                timeout=60,
            )
            response.raise_for_status()
            data = response.json()["data"]
            hits.extend(data["hits"])
            if len(hits) >= data["pagination"]["total"]:
                break
            if not data["hits"]:
                raise ValueError("incomplete GDC pagination")
    rows, clinical = [], {}
    for hit in hits:
        entities = [x.get("entity_submitter_id", "") for x in (hit.get("associated_entities") or []) if isinstance(x, dict)]
        for case in hit.get("cases") or []:
            patient = case["submitter_id"]
            demo = case.get("demographic") or {}
            status = str(demo.get("vital_status") or "").lower()
            follow = [
                r.get(k)
                for key, k in (("diagnoses", "days_to_last_follow_up"), ("follow_ups", "days_to_follow_up"))
                for r in (case.get(key) or [])
                if isinstance(r, dict) and r.get(k) is not None
            ]
            time = demo.get("days_to_death") if status == "dead" else max(follow, default=None)
            clinical[patient] = dict(patient=patient, days=time, event={"alive": 0, "dead": 1}.get(status))
            specimens = case.get("samples") or []
            for spec in specimens:
                raw_name = str(spec["submitter_id"])
                if not any(v == raw_name or str(v).startswith(raw_name + "-") for v in entities) and (
                    entities or len(specimens) != 1
                ):
                    continue
                clean_name = re.sub(r"[^A-Za-z0-9_.+-]+", "_", raw_name).strip("._") or "sample"
                rows.append(
                    dict(
                        gsm=raw_name,
                        sample=clean_name,
                        title=raw_name,
                        organism="Homo sapiens",
                        source=spec.get("sample_type", ""),
                        modality="bulk RNA-seq",
                        characteristics={"sample type": spec.get("sample_type", ""), "patient": patient},
                        files=["https://api.gdc.cancer.gov/data/" + str(hit["file_id"])],
                        formats=["counts_table"],
                        reader="counts_file",
                        sra=False,
                        _file_id=str(hit["file_id"]),
                    )
                )
    if not rows:
        return geo.Profile(project_id, project_id, "", "", "Homo sapiens", [], [], pd.DataFrame())
    df = pd.DataFrame(rows).sort_values(["sample", "_file_id"]).reset_index(drop=True)
    n_dups = int(df["sample"].duplicated().sum())
    if n_dups:
        df = df.drop_duplicates("sample", keep="first").reset_index(drop=True)
    df = df.drop(columns=["_file_id"])
    extra = {"counts": {"source": "gdc_star"}, "clinical": list(clinical.values())}
    if n_dups:
        extra["aliquot_duplicates_dropped"] = n_dups
    return _group(project_id, project_id, "Homo sapiens", "bulk RNA-seq", df, extra, None)
