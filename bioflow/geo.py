"""Profile a GEO series before choosing it: design, replicates, file formats, a score, a sample sheet.

Builds on the nextflow-development plugin's GEO/SRA workflow (E-utilities, grouping by library
type, replicate inference from names) and adds what single-cell / spatial reuse needs:

- profile(gse): parse the full SOFT record -> one row per GSM with characteristics, modality
  guess, supplementary files and the reader that can open them.
- the condition and batch factors (characteristics that vary across samples), replicates per
  condition, per modality.
- readiness: "ready" when every sample has files a bioflow.io reader opens, "series_only" when
  data sit only in a series-level archive (needs a manual mapping), "raw_only" when only
  SRA reads exist (nf-core / Cell Ranger first).
- score 0-100 with the reasons, so intake can rank candidates the same way every time.
- samplesheet(): the rows plan.yaml needs (gsm, sample, condition, batch, files, reader).

Network: one HTTPS download of GSExxx_family.soft.gz per series (cached).
"""
from __future__ import annotations

import gzip
import re
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

CONDITION_KEYS = ("treatment", "condition", "disease", "group", "genotype", "status", "agent",
                  "diet", "infection", "stimulation", "state", "phenotype", "time", "age")
NOT_CONDITION = ("batch", "replicate", "rep", "individual", "donor", "patient", "mouse id",
                 "animal", "subject", "sample", "library", "lane", "chip", "slide", "sex", "gender")
BATCH_KEYS = ("batch", "run", "chip", "slide", "lane", "sequencing")

FORMAT_PATTERNS = [  # (format, regex on file name), first match wins
    ("hd_positions", r"tissue_positions\.parquet$|square_\d+um.*tissue_positions"),
    ("xenium_matrix", r"cell_feature_matrix\.h5$"),
    ("xenium_cells", r"(?:^|[_/])cells\.(parquet|csv(?:\.gz)?)$"),
    ("coordinates", r"(?:coordinates|coords|cell_metadata|cell_metadata_file|metadata_file)\.(csv|tsv|parquet)(?:\.gz)?$"),
    ("visium_spatial", r"spatial\.tar(\.gz)?$|tissue_positions"),
    ("visium_extra", r"scalefactors_json|tissue_(hires|lowres)_image"),
    ("10x_h5", r"\.h5$"),
    ("10x_mtx_tar", r"(feature|filtered|raw)?_?bc_matri(x|ces).*\.tar(\.gz)?$|matrix\.tar(\.gz)?$"),
    ("10x_matrix", r"matrix\.mtx(\.gz)?$"),
    ("10x_barcodes", r"barcodes\.tsv(\.gz)?$"),
    ("10x_features", r"(features|genes)\.tsv(\.gz)?$"),
    ("h5ad", r"\.h5ad(\.gz)?$"),
    ("rds", r"\.(rds|rdata|rda|robj)(\.gz)?$"),
    ("loom", r"\.loom$"),
    ("counts_table", r"\.(csv|tsv|txt)(\.gz)?$"),
    ("archive", r"\.(tar|zip)(\.gz)?$"),
]
MODALITY_PATTERNS = [
    ("spatial", r"visium|spatial|stereo-?seq|slide-?seq|xenium|merfish|cosmx|geomx"),
    ("snRNA-seq", r"single[- ]nucle|snrna|nuclei|\bsnseq"),
    ("scRNA-seq", r"single[- ]cell|scrna|10x|chromium|drop-?seq|smart-?seq|cite-?seq"),
    ("ATAC", r"atac"),
    ("bulk RNA-seq", r"\brna-?seq\b|\bmrna-?seq\b|transcriptom|total rna"),
]
COUNT_TABLE = r"count|htseq|featurecounts|readspergene"
NOT_RAW = r"fpkm|rpkm|tpm|cpm|norm|vst|rlog|log2"


@dataclass
class Profile:
    gse: str
    title: str
    summary: str
    design: str
    organism: str
    pubmed_ids: list
    series_files: list
    samples: pd.DataFrame
    groups: dict = field(default_factory=dict)  # modality -> group summary

    def to_dict(self) -> dict:
        return {"gse": self.gse, "title": self.title, "organism": self.organism,
                "pubmed_ids": self.pubmed_ids, "series_files": self.series_files,
                "groups": self.groups}


def _soft_url(gse: str) -> str:
    stub = gse[:-3] + "nnn" if len(gse) > 6 else "GSEnnn"
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/soft/{gse}_family.soft.gz"


def fetch_soft(gse: str, cache: str | Path | None = None) -> str:
    from .io import download
    cache = Path(cache or Path.home() / ".cache" / "bioflow" / "geo")
    f = download(_soft_url(gse), cache)
    with gzip.open(f, "rt", encoding="utf-8", errors="replace") as h:
        return h.read()


def parse_soft(text: str) -> tuple[dict, list[dict]]:
    """SOFT text -> (series fields, list of sample dicts). Repeated keys become lists."""
    series: dict = {}
    samples: list[dict] = []
    cur = None
    for line in text.splitlines():
        if line.startswith("^SERIES"):
            cur = series
        elif line.startswith("^SAMPLE"):
            cur = {"gsm": line.split("=", 1)[1].strip()}
            samples.append(cur)
        elif line.startswith("^"):
            cur = None
        elif cur is not None and line.startswith("!") and " = " in line:
            k, v = line[1:].split(" = ", 1)
            cur.setdefault(k.strip(), []).append(v.strip())
    return series, samples


def _characteristics(vals: list[str]) -> dict:
    out = {}
    for v in vals:
        if ":" not in v:
            continue
        k, val = v.split(":", 1)
        k, val = k.strip().lower(), val.strip()
        if val.lower().startswith(k + ":"):  # "batch: batch: Batch1"
            val = val.split(":", 1)[1].strip()
        out[k] = val
    return out


def file_format(name: str) -> str:
    if "#member=" in name:
        from urllib.parse import unquote
        name = unquote(name.split("#member=", 1)[1])
    n = name.lower()
    for fmt, pat in FORMAT_PATTERNS:
        if re.search(pat, n):
            return fmt
    return "other"


def guess_modality(text: str) -> str:
    t = text.lower()
    for name, pat in MODALITY_PATTERNS:
        if re.search(pat, t):
            return name
    return "bulk/other"


def reader_for(formats: list[str], modality: str) -> str:
    """Which bioflow.io reader opens this sample's files ('' if none)."""
    f = set(formats)
    if modality == "bulk RNA-seq":
        return "counts_file" if "counts_table" in f else ""
    if {"xenium_matrix", "xenium_cells"} <= f:
        return "read_xenium"
    if {"10x_h5", "hd_positions"} <= f:
        return "read_visium_hd"
    if {"counts_table", "coordinates"} <= f:
        return "read_spatial_table"
    if "loom" in f:
        return "read_loom"
    if f == {"counts_table"} and modality in ("scRNA-seq", "snRNA-seq"):
        return "read_dense_sc_table"
    if modality == "spatial" and "10x_h5" in f and "visium_spatial" in f:
        return "read_visium"
    if "10x_mtx_tar" in f or {"10x_matrix", "10x_barcodes", "10x_features"} <= f:
        return "read_10x_mtx"
    if "10x_h5" in f and modality == "spatial":
        return ""  # Visium matrix without coordinates: not usable as spatial data
    if "10x_h5" in f:
        return "read_10x_h5"
    if "h5ad" in f:
        return "read_h5ad"
    return ""


def _clean_sample_name(title: str) -> str:
    t = re.sub(r"(single[- ]cell|single[- ]nucle\w*|spatial)?\s*(rna[- ]?seq)?\s*librar(y|ies)", "",
               title, flags=re.I)
    t = re.sub(r"[^\w.+-]+", "_", t).strip("_")
    return t or title


def sample_table(samples: list[dict]) -> pd.DataFrame:
    rows = []
    for s in samples:
        ch = _characteristics(s.get("Sample_characteristics_ch1", []))
        files = [v for k, vs in s.items() if k.startswith("Sample_supplementary_file")
                 for v in vs if v.upper() != "NONE"]
        files = [f.replace("ftp://", "https://", 1) for f in files]
        fmts = [file_format(f.rsplit("/", 1)[-1]) for f in files]
        text = " ".join([*s.get("Sample_title", []), *s.get("Sample_source_name_ch1", []),
                         *s.get("Sample_description", []), *s.get("Sample_library_strategy", []),
                         *s.get("Sample_extract_protocol_ch1", [])[:2], *ch.values(), *files])
        mod = guess_modality(text)
        if {"visium_spatial", "xenium_cells", "hd_positions", "coordinates"}.intersection(fmts):
            mod = "spatial"
        title = (s.get("Sample_title") or [s["gsm"]])[0]
        rows.append({"gsm": s["gsm"], "title": title, "sample": _clean_sample_name(title),
                     "organism": (s.get("Sample_organism_ch1") or [""])[0],
                     "source": (s.get("Sample_source_name_ch1") or [""])[0],
                     "modality": mod, "characteristics": ch, "files": files, "formats": fmts,
                     "reader": reader_for(fmts, mod),
                     "sra": any("SRA:" in r for r in s.get("Sample_relation", []))})
    return pd.DataFrame(rows)


def find_factors(df: pd.DataFrame) -> tuple[str | None, str | None, dict]:
    """(condition key, batch key, {key: levels}) among characteristics that vary across df."""
    keys = sorted({k for ch in df["characteristics"] for k in ch})
    varying = {}
    for k in keys:
        vals = [ch.get(k, "NA") for ch in df["characteristics"]]
        levels = sorted(set(vals))
        if 1 < len(levels) < len(vals) or (len(vals) == 2 and len(levels) == 2):
            varying[k] = levels
    batch = next((k for k in varying if any(b in k for b in BATCH_KEYS)), None)
    cands = [k for k in varying if k != batch and not any(n in k for n in NOT_CONDITION)]
    cond = next((k for c in CONDITION_KEYS for k in cands if c in k), None)
    if cond is None and cands:  # most balanced remaining factor
        def balance(k):
            c = Counter(ch.get(k, "NA") for ch in df["characteristics"])
            return min(c.values())
        cond = max(cands, key=balance)
    return cond, batch, varying


def _title_condition(df: pd.DataFrame) -> pd.Series:
    """Fallback when no characteristic varies: strip replicate numbers from sample names."""
    return df["sample"].str.replace(r"[_\-. ]*(rep|r|n|s)?\d+$", "", regex=True, flags=re.I)


def summarize_group(df: pd.DataFrame, organism: str | None = None) -> dict:
    cond_key, batch_key, varying = find_factors(df)
    if cond_key:
        cond = df["characteristics"].map(lambda ch: ch.get(cond_key, "NA"))
    else:
        cond = _title_condition(df)
    df = df.assign(condition=cond.values,
                   batch=df["characteristics"].map(lambda ch: ch.get(batch_key, "")) if batch_key else "")
    with_files = df[df["reader"] != ""]
    reps = with_files.groupby("condition").size().to_dict() if len(with_files) else {}
    if len(df) and (df["reader"] != "").all():
        readiness = "ready"
    elif len(with_files):
        readiness = "partial"
    elif df["sra"].any():
        readiness = "raw_only"
    else:
        readiness = "none"
    score, why = 0, []
    pts = {"ready": 40, "partial": 25, "series_only": 10, "raw_only": 5, "none": 0}[readiness]
    score += pts
    why.append(f"files {readiness} (+{pts})")
    n_groups = len(reps)
    min_rep = min(reps.values()) if reps else 0
    pts = 25 if min_rep >= 3 else 15 if min_rep == 2 else 0
    score += pts
    why.append(f"min replicates per group {min_rep} (+{pts})")
    pts = 15 if n_groups >= 2 else 0
    score += pts
    why.append(f"{n_groups} groups with data (+{pts})")
    if organism:
        ok = df["organism"].str.contains(organism, case=False).all()
        score += 10 if ok else 0
        why.append(f"organism {'matches' if ok else 'differs'} (+{10 if ok else 0})")
    pts = 10 if batch_key is None or with_files["batch"].nunique() <= 1 else 5
    score += pts
    why.append("single batch (+10)" if pts == 10 else f"batches in '{batch_key}' (+5, integrate)")
    return {"n_samples": int(len(df)), "condition_key": cond_key, "batch_key": batch_key,
            "factors": varying, "replicates": reps, "readiness": readiness,
            "readers": sorted(set(df["reader"]) - {""}), "score": int(score), "why": why,
            "_df": df}


_TIME_KEY_RE = re.compile(r"\b(time|hours?|days?|weeks?|months?|stage|timepoint|dpi|hpi|post)\b", re.I)
_TIME_TOK_RE = re.compile(r"\b(\d+\s*(?:h|hr|hrs|hour|hours|d|day|days|wk|wks|week|weeks|mo|month|months|dpi|hpi))\b"
                          r"|\b(?:day|hour|week)\s*\d+\b", re.I)
_TIME_PROSE_RE = re.compile(r"\b(time[- ]?course|longitudinal|time[- ]?points?|serial\s+sampling)\b", re.I)
_PERTURB_RE = re.compile(
    r"\b(knockout|knockdown|ko|cko|crispr|perturb\w*|sirna|shrna|inhibitor|antagonist|agonist|"
    r"rescue|overexpress\w*|blockade|depletion|ablation|transgenic|mutant)\b",
    re.I,
)
_SPATIAL_RE = re.compile(r"\b(visium|xenium|merfish|cosmx|spatial|zonation|cortical\s+layer|crypt[- ]villus)\b", re.I)
_CLINICAL_RE = re.compile(
    r"\b(non-?responders?|responders?|resistant|resistance|sensitive|metasta\w*|relapse|"
    r"recurrence|survival|severity|grade)\b",
    re.I,
)


def scientific_leverage(
    df: pd.DataFrame,
    *,
    title: str = "",
    summary: str = "",
    design: str = "",
    modality: str = "",
    all_modalities: list[str] | None = None,
    readiness_score: int = 0,
) -> dict:
    """Estimate scientific leverage tags/score (0-100) orthogonal to technical readiness."""
    _, _, varying = find_factors(df)
    chars_list = df["characteristics"].tolist() if "characteristics" in df.columns else []
    val_parts = [str(v) for ch in chars_list for v in ch.values()]
    if "condition" in df.columns:
        val_parts.extend(str(v) for v in df["condition"].dropna().tolist())
    title_parts = [str(v) for v in df["title"].dropna().tolist()] if "title" in df.columns else []
    study_text = " ".join(p for p in (title, summary, design) if p)
    sample_text = " ".join([*val_parts, *title_parts])
    factor_keys_text = " ".join(varying.keys())

    score, tags, why = 0, [], []
    time_factor = any(_TIME_KEY_RE.search(k) and len(levels) >= 3 for k, levels in varying.items())
    time_tokens = {re.sub(r"\s+", "", m.group(0).lower()) for m in _TIME_TOK_RE.finditer(study_text + " " + sample_text)}
    if time_factor or _TIME_PROSE_RE.search(study_text) or len(time_tokens) >= 3:
        score += 25
        tags.append("timecourse")
        why.append("longitudinal/timecourse structure (+25)")

    if _PERTURB_RE.search(sample_text) or _PERTURB_RE.search(study_text):
        score += 25
        tags.append("perturbation")
        why.append("explicit causal perturbation/genetic or pharmacologic intervention (+25)")

    distinct_mods = {str(m) for m in (all_modalities or ([modality] if modality else [])) if m}
    if len(distinct_mods) >= 2:
        score += 20
        tags.append("multimodal_paired")
        why.append(f"multi-modality pairing ({len(distinct_mods)} modalities, +20)")

    if modality == "spatial" or _SPATIAL_RE.search(study_text + " " + factor_keys_text + " " + sample_text):
        score += 15
        tags.append("spatial_structure")
        why.append("spatial/anatomical geometry cues (+15)")

    if _CLINICAL_RE.search(study_text + " " + factor_keys_text + " " + sample_text):
        score += 15
        tags.append("clinical_extreme")
        why.append("clinical outcome/response/extreme-phenotype stratification (+15)")

    score = min(100, score)
    high_ready = readiness_score >= 70
    high_lev = score >= 35
    if high_ready and high_lev:
        quadrant = "primary_high_leverage"
    elif high_lev:
        quadrant = "high_leverage_needs_prep"
    elif high_ready:
        quadrant = "validation_clean"
    else:
        quadrant = "low_priority"

    return {
        "leverage_score": int(score),
        "leverage_tags": tags,
        "leverage_why": why,
        "quadrant": quadrant,
    }


def bulk_counts(gse: str, sub: pd.DataFrame, series_files: list, ncbi="auto") -> tuple[dict, str]:
    """Where a bulk series keeps its raw counts -> ({source, url, annotation}, reader for every sample).

    Preference: GEO's NCBI-generated raw counts (one pipeline for every series, columns = GSM) >
    an author count table at series level > one counts file per sample. ncbi: 'auto' checks the
    NCBI FTP, True assumes it exists, False skips it (offline tests)."""
    from . import io

    org = sub["organism"].iloc[0] if len(sub) else ""
    if ncbi:
        u = io.ncbi_counts_urls(gse, org)
        if ncbi is True or io.url_exists(u["url"]):
            return {"source": "ncbi", **u}, "counts_column"
    tables = [f for f in series_files if file_format(f.rsplit("/", 1)[-1]) == "counts_table"
              and re.search(COUNT_TABLE, f.rsplit("/", 1)[-1], re.I)
              and not re.search(NOT_RAW, f.rsplit("/", 1)[-1], re.I)]
    if tables:
        return {"source": "series", "url": tables[0], "annotation": []}, "counts_column"
    if len(sub) and (sub["reader"] == "counts_file").all():
        return {"source": "per_sample"}, "counts_file"
    return {}, ""


def profile(gse: str, organism: str | None = None, cache=None, text: str | None = None,
            ncbi="auto") -> Profile:
    """Profile one series. Pass `text` (SOFT content) to skip the download, e.g. in tests;
    ncbi=False then skips the NCBI counts check too ('auto' checks only when downloading)."""
    series, samples = parse_soft(text if text is not None else fetch_soft(gse, cache))
    df = sample_table(samples)
    series_files = [f.replace("ftp://", "https://", 1) for f in series.get("Series_supplementary_file", [])]
    from urllib.parse import quote
    from . import io as readers
    for url in series_files:
        if not re.search(r"_RAW\.tar(?:\.gz)?$", url, re.I) or len(df) == 0 or df["reader"].ne("").all():
            continue
        direct_local = Path(url)
        local = direct_local
        if not local.is_file() and cache:
            local = Path(cache) / local.name
        if not local.is_file():
            continue
        ref_base = str(direct_local.resolve()) if direct_local.is_file() else url
        for gsm, members in readers.inspect_series_archive(local).items():
            for idx in df.index[df["gsm"].eq(gsm) & df["reader"].eq("")]:
                formats = [file_format(name) for name in members]
                reader = reader_for(formats, df.at[idx, "modality"])
                if reader:
                    df.at[idx, "reader"] = reader
                    df.at[idx, "formats"] = formats
                    df.at[idx, "files"] = [ref_base + "#member=" + quote(m) for m in members]
    groups = {}
    if ncbi == "auto" and text is not None:
        ncbi = False
    for mod, sub in df.groupby("modality", sort=False):
        counts = None
        if mod == "bulk RNA-seq":
            sub = sub.copy()
            counts, reader = bulk_counts(gse, sub, series_files, ncbi)
            sub["reader"] = reader
        g = summarize_group(sub.reset_index(drop=True), organism)
        if counts is not None:
            g["counts"] = counts
        if g["readiness"] in ("raw_only", "none", "partial") and series_files:
            g["series_files"] = [f for f in series_files if file_format(f) not in ("other",)]
            if g["readiness"] != "partial":
                g["readiness"] = "series_only"
        groups[mod] = g
    series_title = " ".join(series.get("Series_title", [""]))
    series_summary = " ".join(series.get("Series_summary", []))
    series_design = " ".join(series.get("Series_overall_design", []))
    all_mods = list(groups.keys())
    for mod, g in groups.items():
        g.update(scientific_leverage(
            g["_df"],
            title=series_title,
            summary=series_summary,
            design=series_design,
            modality=mod,
            all_modalities=all_mods,
            readiness_score=g["score"],
        ))
    return Profile(gse=gse, title=series_title,
                   summary=series_summary,
                   design=series_design,
                   organism=";".join(sorted(set(df["organism"]))) if len(df) else "",
                   pubmed_ids=series.get("Series_pubmed_id", []), series_files=series_files,
                   samples=df, groups=groups)


def samplesheet(prof: Profile, modality: str, only_ready: bool = True) -> pd.DataFrame:
    """Rows for plan.yaml: gsm, sample, condition, batch, reader, files (';'-joined URLs)."""
    df = prof.groups[modality]["_df"]
    if only_ready:
        df = df[df["reader"] != ""]
    out = df[["gsm", "sample", "condition", "batch", "reader"]].copy()
    out["files"] = df["files"].map(";".join)
    if "column" in df:  # proteomics: the table column of each sample
        out["column"] = df["column"].values
    return out.reset_index(drop=True)


def report(prof: Profile) -> str:
    """Markdown summary for plan.md / the user."""
    lines = [f"### {prof.gse}: {prof.title}", "", f"Organism: {prof.organism}. "
             f"PubMed: {', '.join(prof.pubmed_ids) or 'none'}.", ""]
    lines.append("| modality | samples | condition (key) | replicates with files | batch | files | score | leverage |")
    lines.append("|---|---|---|---|---|---|---|---|")
    for mod, g in prof.groups.items():
        reps = ", ".join(f"{k} {v}" for k, v in g["replicates"].items()) or "none"
        if "leverage_score" in g:
            ltags = ", ".join(g.get("leverage_tags") or []) or "-"
            lev = f"{g['leverage_score']} ({ltags}; {g.get('quadrant', '-')})"
        else:
            lev = "-"
        lines.append(f"| {mod} | {g['n_samples']} | {g['condition_key'] or 'from names'} | {reps} | "
                     f"{g['batch_key'] or '-'} | {g['readiness']} ({', '.join(g['readers']) or '-'}) | "
                     f"{g['score']} | {lev} |")
    for mod, g in prof.groups.items():
        lines.append(f"- {mod}: " + "; ".join(g["why"]))
        if g.get("leverage_why"):
            lines.append(f"  - leverage ({g.get('quadrant', '-')}): " + "; ".join(g["leverage_why"]))
    return "\n".join(lines) + "\n"


REFERENCE_PAT = (r"\b(sham|controls?|ctrl|wt|wild[- ]?type|healthy|normal|vehicle|untreated|naive|"
                 r"baseline|pbs|mock|saline|unstimulated|day ?0|0 ?h|steady[- ]state|before|pre-?treatment)\b")


def short_label(value: str, max_len: int = 12) -> str:
    """Figure-friendly condition name: 'sham operation' -> 'Sham',
    'ischemia-reperfusion injury (60min ...)' -> 'IRI', 'LPS' -> 'LPS'."""
    v = re.sub(r"\(.*?\)|\[.*?\]", "", str(value)).strip()
    m = re.search(REFERENCE_PAT, v, flags=re.I)
    if m:
        w = m.group(1)
        if re.fullmatch(r"wild[- ]?type|wt", w, flags=re.I):
            return "WT"
        return w if w.isupper() else w[:1].upper() + w[1:].lower()
    words = [w for w in re.split(r"[\s_/,;:-]+", v) if w]
    joined = "_".join(words)
    if len(joined) <= max_len:
        return joined or str(value)
    return "".join(w[0].upper() for w in words if w[0].isalnum())[:6]


def guess_reference(levels) -> str | None:
    """The control level of a condition factor, if one name says so."""
    hits = [lv for lv in levels if re.search(REFERENCE_PAT, str(lv), flags=re.I)]
    return hits[0] if len(hits) == 1 else None
