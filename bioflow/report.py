"""Report: create from template and check that every number in the text comes from results."""
from __future__ import annotations

import json
import re
from datetime import date
from pathlib import Path

import numpy as np
import pandas as pd

from . import __version__

TEMPLATE = Path(__file__).resolve().parent / "templates" / "report.md"
NUM = re.compile(r"(?<![\w.])[-−]?\d+(?:[.,]\d+)?(?:\s?[eE×x]\s?(?:10\^?)?[-−]?\d+)?%?")
SKIP_CONTEXT = re.compile(r"(PMID|doi|GSE|GSM|PRJ|SRR|CRA|HRA|Fig(?:ure)?\.?|Table|n\s?=|step|v\d)\s*[:#]?\s*$", re.I)


def new_report(project: str | Path, title: str) -> Path:
    project = Path(project)
    meta = json.loads((project / "project.json").read_text(encoding="utf-8"))
    out = project / "report" / "report.md"
    out.parent.mkdir(parents=True, exist_ok=True)
    if not out.exists():
        text = (TEMPLATE.read_text(encoding="utf-8").replace("{{TITLE}}", title)
                .replace("{{TOPIC}}", meta["topic"]).replace("{{DATE}}", date.today().isoformat())
                .replace("{{VERSION}}", __version__))
        out.write_text(text, encoding="utf-8")
    return out


def _to_float(tok: str) -> tuple[float, int] | None:
    t = tok.replace("−", "-").replace(" ", "").rstrip("%")
    if re.fullmatch(r"-?\d{1,3}(,\d{3})+(\.\d+)?", t):  # thousands separators (15,996)
        t = t.replace(",", "")
    t = t.replace(",", ".")
    m = re.match(r"^(-?\d+(?:\.\d+)?)(?:[eE×x](?:10\^?)?(-?\d+))?$", t)
    if not m:
        return None
    mant, exp = m.group(1), m.group(2)
    decimals = len(mant.split(".")[1]) if "." in mant else 0
    val = float(mant) * (10 ** int(exp) if exp else 1)
    return val, decimals


def _table_values(tables_dir: Path) -> list[float]:
    vals: list[float] = []
    if not tables_dir.exists():
        return vals
    for p in list(tables_dir.rglob("*.csv")) + list(tables_dir.rglob("*.tsv")):
        try:
            df = pd.read_csv(p, sep="\t" if p.suffix == ".tsv" else ",", encoding="utf-8-sig",
                             encoding_errors="replace")
        except Exception:  # noqa: BLE001
            continue
        vals.extend(pd.to_numeric(df.select_dtypes("number").to_numpy().ravel(), errors="coerce"))
        vals.append(len(df))  # row counts ("312 DE genes") are legitimate numbers
    return [v for v in vals if v == v]


def check_numbers(project: str | Path, report: str | Path | None = None) -> list[str]:
    """List numbers in the report body that match no value in results/tables (after rounding).

    Ignores the References section, years, accession/PMID contexts, figure/table numbers
    and small integers (<= 20) that are usually counts written in prose.
    """
    project = Path(project)
    text = Path(report or project / "report" / "report.md").read_text(encoding="utf-8")
    text = re.split(r"^##\s*References", text, flags=re.M | re.I)[0]
    text = re.sub(r"^##\s*\d*\.?\s*Methods.*?(?=^## )", "", text, flags=re.M | re.S)  # parameters, not results
    text = re.sub(r"`[^`]*`", "", text)  # code and file names
    text = re.sub(r"\]\([^)]*\)", "]", text)  # link targets
    text = re.sub(r"^#.*$", "", text, flags=re.M)  # headings
    text = re.sub(r"(doi:\s?|https?://)\S+", "", text, flags=re.I)  # DOIs and URLs
    text = re.sub(r"\b\d{4}-\d{2}-\d{2}\b", "", text)  # ISO dates
    text = re.sub(r"\b\d+\.\d+\.\d+\w*\b", "", text)  # software versions
    text = re.sub(r"\b\w*\d\w*[A-Za-z]\w*\b", "", text)  # gene-like tokens (9930111J21Rik)
    values = _table_values(project / "results" / "tables")
    unmatched = []
    for m in NUM.finditer(text):
        before = text[max(0, m.start() - 12):m.start()]
        if SKIP_CONTEXT.search(before):
            continue
        parsed = _to_float(m.group())
        if not parsed:
            continue
        val, dec = parsed
        pct = m.group().endswith("%")
        if dec == 0 and (abs(val) <= 20 or 1900 <= val <= 2100):
            continue
        tol = 0.5 * 10 ** (-dec) if "e" not in m.group().lower() and "×" not in m.group() else abs(val) * 0.05
        cands = [(val, tol)] + ([(val / 100, tol / 100)] if pct else [])
        if not any(abs(v - c) <= t for c, t in cands for v in values):
            line = text[:m.start()].count("\n") + 1
            unmatched.append(f"line {line}: {m.group()!r} not found in results/tables")
    return unmatched


# ---------------- direction and statistical-unit checks ----------------

UP_WORDS = r"(up-?regulat\w*|increas\w*|elevat\w*|higher|induc\w*|上调|升高|增加|增高)"
DOWN_WORDS = r"(down-?regulat\w*|decreas\w*|reduc\w*|lower|suppress\w*|下调|降低|减少|下降)"


def _sentences(line: str) -> list[str]:
    """Split on sentence ends without breaking decimals like 0.001."""
    return [x for x in re.split(r"(?<=[.;!?])\s+|(?<=[。；！？])", line) if x.strip()]


def _body(project, report) -> str:
    text = Path(report or Path(project) / "report" / "report.md").read_text(encoding="utf-8")
    return re.split(r"^##\s*References", text, flags=re.M | re.I)[0]


def _normalize_de_df(df: pd.DataFrame, gene_col: str | None = None, lfc_col: str | None = None,
                     padj_col: str | None = None) -> pd.DataFrame | None:
    cols = {c.lower(): c for c in df.columns}
    g = gene_col or next((cols[k] for k in ("gene", "gene_symbol", "symbol", "external_gene_name", "gene_name")
                          if k in cols), None)
    lfc = lfc_col or next((cols[k] for k in ("log2foldchange", "log2fc", "avg_log2fc", "logfc", "lfc")
                           if k in cols), None)
    if not g or not lfc or g not in df.columns or lfc not in df.columns:
        return None
    padj = padj_col or next((cols[k] for k in ("padj", "p_val_adj", "adj.p.val", "fdr", "qvalue") if k in cols), None)
    out = pd.DataFrame({
        "gene": df[g].astype(str),
        "log2FoldChange": pd.to_numeric(df[lfc], errors="coerce"),
    })
    if padj and padj in df.columns:
        out["padj"] = pd.to_numeric(df[padj], errors="coerce")
    return out.dropna(subset=["log2FoldChange"])


def _de_tables(project) -> dict[str, pd.DataFrame]:
    project = Path(project)
    out = {}
    tdir = project / "results" / "tables"
    if tdir.exists():
        for p in sorted(list(tdir.rglob("de_*.csv")) + list(tdir.rglob("de_*.tsv"))):
            try:
                df = pd.read_csv(p, sep="\t" if p.suffix == ".tsv" else ",", encoding="utf-8-sig",
                                 encoding_errors="replace")
            except Exception:  # noqa: BLE001
                continue
            norm = _normalize_de_df(df)
            if norm is not None and not norm.empty:
                out[p.stem.removeprefix("de_")] = norm
    man_f = project / "import_manifest.json"
    if man_f.exists():
        try:
            man = json.loads(man_f.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            man = {}
        for item in man.get("de_tables") or []:
            trel = item.get("target_rel")
            if not trel:
                continue
            fp = project / trel
            if not fp.is_file():
                continue
            try:
                df = pd.read_csv(fp, sep="\t" if fp.suffix == ".tsv" else ",", encoding="utf-8-sig",
                                 encoding_errors="replace")
            except Exception:  # noqa: BLE001
                continue
            norm = _normalize_de_df(df, item.get("gene_col"), item.get("lfc_col"), item.get("padj_col"))
            if norm is not None and not norm.empty:
                out[item.get("name") or fp.stem] = norm
    return out


def check_directions(project, report=None) -> list[str]:
    """Flag sentences whose up/down wording contradicts the sign of log2FoldChange.

    A sentence is checked when it names a gene present in a DE table and uses exactly one
    direction (up or down). If the sentence names a cell type with a table (de_<celltype>),
    only that table is used; otherwise the claim must agree with every table containing
    the gene at padj < 0.05.
    """
    tables = _de_tables(project)
    if not tables:
        return []
    genes = {g for df in tables.values() for g in df["gene"].astype(str)}
    issues = []
    for i, line in enumerate(_body(project, report).splitlines(), 1):
        for sent in _sentences(line):
            up = bool(re.search(UP_WORDS, sent, re.I))
            down = bool(re.search(DOWN_WORDS, sent, re.I))
            if up == down:
                continue
            claimed = 1 if up else -1
            named_ct = [ct for ct in tables if re.search(rf"\b{re.escape(ct.replace('_', ' '))}", sent, re.I)]
            use = {ct: tables[ct] for ct in named_ct} or tables
            for g in set(re.findall(r"\b[A-Za-z][A-Za-z0-9-]{1,14}\b", sent)) & genes:
                rows = pd.concat([df[df["gene"].astype(str) == g] for df in use.values()])
                if "padj" in rows and not named_ct:
                    rows = rows[rows["padj"] < 0.05]
                if rows.empty:
                    continue
                signs = set(np.sign(rows["log2FoldChange"].dropna()).astype(int))
                if signs and claimed not in signs:
                    word = "up" if up else "down"
                    issues.append(f"line {i}: {g} described as {word} but log2FoldChange is "
                                  f"{'negative' if claimed == 1 else 'positive'} in "
                                  f"{', '.join(use) if named_ct else 'all significant tables'}")
    return issues


def check_units(project, report=None) -> list[str]:
    """Flag pseudo-replication: statistical claims whose n counts cells or spots.

    Condition-level statistics must use biological replicates (n animals/donors/samples).
    A sentence is flagged when it reports a P value or significance and gives n as cells,
    nuclei or spots, or when n exceeds the number of samples in results/tables/qc_summary.csv.
    """
    issues = []
    n_samples = None
    qcs = list((Path(project) / "results" / "tables").rglob("qc_summary.csv"))
    if qcs:  # one per dataset; the largest sample count is the most permissive bound
        n_samples = max(len(pd.read_csv(q)) for q in qcs)
    stat = re.compile(r"(\bp\s*[<=>≤]|\bpadj\b|\bFDR\b|significan\w*|显著)", re.I)
    n_cells = re.compile(r"\bn\s*=\s*[\d,]+\s*(cells?|nuclei|spots?|细胞|个细胞)", re.I)
    n_any = re.compile(r"\bn\s*=\s*([\d,]+)(?!\s*(cells?|nuclei|spots?))", re.I)
    for i, line in enumerate(_body(project, report).splitlines(), 1):
        for sent in _sentences(line):
            if not stat.search(sent):
                continue
            if n_cells.search(sent):
                issues.append(f"line {i}: statistic reported with n = cells/spots; use biological "
                              "replicates (pseudobulk) or state it is descriptive")
                continue
            if n_samples:
                for m in n_any.finditer(sent):
                    n = int(m.group(1).replace(",", ""))
                    if n > n_samples:
                        issues.append(f"line {i}: n = {n} exceeds the {n_samples} samples in "
                                      "qc_summary; likely cells counted as replicates")
    return issues


def check_all(project, report=None) -> dict[str, list[str]]:
    return {"numbers": check_numbers(project, report),
            "directions": check_directions(project, report),
            "units": check_units(project, report),
            "result checks": _gate_blocks(project)}


def _gate_blocks(project) -> list[str]:
    """Open blocks from bioflow.gate: a report is not done while a result check fails."""
    from . import gate
    return gate.open_blocks(project)
