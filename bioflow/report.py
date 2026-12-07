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
CAUSAL_WORDS = re.compile(
    r"\b(drives?|induces?|causes?|triggers?|mediates?|promotes?|is\s+required\s+for|is\s+necessary\s+for)\b"
    r"|(驱动|导致|引起|诱发|必需)",
    re.I,
)
HEDGE_WORDS = re.compile(
    r"\b(may|might|could|suggests?|potential\w*|possibly|hypothes\w*|correlat\w*|associat\w*|candidate|putative)\b"
    r"|(可能|提示|推测|相关|关联|候选)",
    re.I,
)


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
        cands = sorted({
            *tdir.rglob("de.csv"),
            *tdir.rglob("de.tsv"),
            *tdir.rglob("de_*.csv"),
            *tdir.rglob("de_*.tsv"),
        })
        for p in cands:
            rel = p.relative_to(tdir).parts
            if any(part.startswith("_") for part in rel[:-1]) or p.stem in {"de_skipped", "de_design"}:
                continue
            try:
                df = pd.read_csv(p, sep="\t" if p.suffix == ".tsv" else ",", encoding="utf-8-sig",
                                 encoding_errors="replace")
            except Exception:  # noqa: BLE001
                continue
            norm = _normalize_de_df(df)
            if norm is not None and not norm.empty:
                ds_part = rel[0] if len(rel) > 1 else ""
                norm = norm.assign(_dataset=ds_part)
                key = (ds_part or "bulk") if p.stem == "de" else p.stem.removeprefix("de_")
                out[key] = pd.concat([out[key], norm], ignore_index=True) if key in out else norm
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
                if "_dataset" in rows.columns:
                    ds_hits = [ds for ds in rows["_dataset"].dropna().unique() if ds and _mentioned_ci(ds, sent)]
                    if ds_hits:
                        rows = rows[rows["_dataset"].isin(ds_hits)]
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


def check_causality_overclaim(project, report=None) -> list[str]:
    """Warn when T1/T2 observational conclusion features use unhedged causal phrasing."""
    project = Path(project)
    if not (project / "conclusions.yaml").is_file():
        return []
    rep_path = Path(report or project / "report" / "report.md")
    if not rep_path.is_file():
        return []
    from . import conclusions as cc
    res = cc.check(project, write=False)
    feat_tiers: dict[str, set[str]] = {}
    for c in res.get("cards") or []:
        tier = c.get("causal_tier")
        if not tier or c.get("level") not in ("strong", "moderate"):
            continue
        for g in c.get("genes") or []:
            feat_tiers.setdefault(str(g), set()).add(tier)
    capped = {g: max(ts) for g, ts in feat_tiers.items() if not ({"T3", "T4"} & ts)}
    if not capped:
        return []

    cleaned = _line_preserving_clean(_body(project, rep_path))
    warnings: list[str] = []
    for line_no, text in enumerate(cleaned.splitlines(), 1):
        if text.lstrip().startswith(("#", "!", "|")):
            continue
        for sent in _sentences(text):
            if not CAUSAL_WORDS.search(sent) or HEDGE_WORDS.search(sent):
                continue
            for feat, tier in capped.items():
                if re.search(rf"(?<!\w){re.escape(feat)}(?!\w)", sent, re.I):
                    warnings.append(
                        f"WARN overclaiming_causality (line {line_no}): {feat} has observational evidence "
                        f"({tier}) but uses unhedged causal wording"
                    )
                    break
    return warnings


def check_all(project, report=None) -> dict[str, list[str]]:
    cross = check_cross_references(project, report)
    return {"errors": [f"line {v['line']}: unsupported {v['metric']} = {v['value']}" for v in check_contextual_facts(project, report)]
            + [x for x in cross if not x.startswith("WARN")],
            "warnings": [x for x in cross if x.startswith("WARN")] + check_causality_overclaim(project, report),
            "numbers": check_numbers(project, report),
            "directions": check_directions(project, report),
            "units": check_units(project, report),
            "result checks": _gate_blocks(project)}


def _gate_blocks(project) -> list[str]:
    """Open blocks from bioflow.gate: a report is not done while a result check fails."""
    from . import gate
    return gate.open_blocks(project)


_METRICS = {
    "log2fc": ("log2foldchange", "log2fc", "logfc", "avg_log2fc"),
    "padj": ("padj", "fdr", "adj.p.val", "p_val_adj", "qvalue"),
    "nes": ("nes", "score"),
    "n": ("n", "n_samples", "sample_count", "n_samples_treated", "n_samples_reference", "n_cells_after"),
    "%": ("percent", "percentage", "fraction", "proportion"),
}
_GENE_COLS = {"gene", "gene_symbol", "symbol"}
_GROUP_COLS = {"cell_type", "celltype", "dataset", "dataset_id", "pathway", "term", "set"}
_IGNORE_LABELS = {"de", "all", "summary", "report_numbers", "qc_summary", "de_skipped", "de_design", "tables", "results"}
_NUMBER_PAT = r"[+-−]?(?:\d+(?:\.\d+)?|\.\d+)(?:[eE][+-−]?\d+)?"
_SKIP_PCT_RE = re.compile(r"\b(?:FDR|CI|confidence|cap|median\s+mt|variance|PC\d|threshold)\b|[<>≤≥]\s*\d", re.I)


def _line_preserving_clean(text: str) -> str:
    """Strip HTML comments, fenced code blocks, and Methods section while preserving line numbers."""
    keep_nl = lambda m: "\n" * m.group(0).count("\n")  # noqa: E731
    text = re.sub(r"<!--.*?-->", keep_nl, text, flags=re.S)
    text = re.sub(r"```.*?```", keep_nl, text, flags=re.S)
    text = re.sub(r"^##\s*\d*\.?\s*Methods.*?(?=^## )", keep_nl, text, flags=re.M | re.S)
    text = re.sub(r"`[^`\n]*`", " ", text)
    text = re.sub(r"\]\([^)\n]*\)", "]", text)
    return text


def _mentioned_ci(value: str, sentence: str) -> bool:
    s = str(value).strip()
    if len(s) < 2 or s.lower() in _IGNORE_LABELS:
        return False
    pat = r"(?<!\w)" + re.escape(s).replace(r"\_", "_").replace("_", r"[_ ]") + r"(?!\w)"
    return bool(re.search(pat, sentence, re.I))


def check_contextual_facts(project, report=None) -> list[dict]:
    """Match a stated statistic (`metric = value` or population `%`) to the named table, row and metric."""
    root = Path(project) / "results" / "tables"
    if not root.is_dir():
        return []
    tables = []
    for path in sorted(root.rglob("*")):
        if path.is_symlink() or not path.is_file() or path.suffix.lower() not in {".csv", ".tsv"}:
            continue
        if path.stem in {"report_numbers", "de_skipped", "de_design"}:
            continue
        try:
            frame = pd.read_csv(
                path,
                sep="\t" if path.suffix.lower() == ".tsv" else ",",
                encoding="utf-8-sig",
                encoding_errors="replace",
            )
        except Exception:  # noqa: BLE001
            continue
        frame.columns = frame.columns.str.lower()
        labels = [
            x
            for x in [path.stem.removeprefix("de_"), *path.relative_to(root).parts[:-1]]
            if x and x.lower() not in _IGNORE_LABELS
        ]
        gene_sets = {
            col: set(frame[col].dropna().astype(str))
            for col in frame.columns.intersection(_GENE_COLS)
        }
        group_vals = {
            col: [str(v) for v in frame[col].dropna().unique()]
            for col in frame.columns.intersection(_GROUP_COLS)
        }
        tables.append((path, labels, frame, gene_sets, group_vals))
    if not tables:
        return []

    cleaned = _line_preserving_clean(_body(project, report))
    issues = []
    for line_no, text in enumerate(cleaned.splitlines(), 1):
        if text.lstrip().startswith(("#", "!", "|")):
            continue
        for sent in _sentences(text):
            claims = re.findall(r"\b(log2FC|padj|FDR|NES|n)\s*=\s*(" + _NUMBER_PAT + ")", sent, re.I)
            if not _SKIP_PCT_RE.search(sent):
                claims.extend(("%", v) for v in re.findall("(" + _NUMBER_PAT + r")\s*%", sent))
            if not claims:
                continue
            words_cs = set(re.findall(r"\b[A-Za-z][A-Za-z0-9._-]{0,24}\b", sent))
            ranked = []
            for path, labels, frame, gene_sets, group_vals in tables:
                rank = sum(1 for lbl in labels if _mentioned_ci(lbl, sent))
                rows = frame
                for col, gset in gene_sets.items():
                    hits = words_cs & gset
                    if hits:
                        rows = rows[rows[col].astype(str).isin(hits)]
                        rank += 2
                for col, vals in group_vals.items():
                    hits = [v for v in vals if _mentioned_ci(v, sent)]
                    if hits:
                        rows = rows[rows[col].astype(str).isin(hits)]
                        rank += 1
                if rank > 0 and not rows.empty:
                    ranked.append((rank, path, rows))
            if not ranked:
                continue
            best_rank = max(x[0] for x in ranked)
            for metric, raw_val in claims:
                norm_str = raw_val.replace("−", "-")
                parsed = _to_float(norm_str)
                if not parsed:
                    continue
                fval, dec = parsed
                candidates = []
                for rank, _path, rows in ranked:
                    if rank != best_rank:
                        continue
                    aliases = _METRICS["padj" if metric.lower() == "fdr" else metric.lower()]
                    for col in rows.columns.intersection(aliases):
                        scale = 100.0 if col in {"fraction", "proportion"} else 1.0
                        ser = pd.to_numeric(rows[col], errors="coerce").dropna() * scale
                        candidates.extend(ser.tolist())
                        if metric == "%" and "condition" in rows.columns and len(ser):
                            grp_means = (
                                rows.assign(_num=pd.to_numeric(rows[col], errors="coerce") * scale)
                                .groupby("condition", observed=True)["_num"]
                                .mean()
                                .dropna()
                            )
                            candidates.extend(grp_means.tolist())
                if not candidates:
                    continue
                sci = "e" in norm_str.lower()
                tol = abs(fval) * 0.05 if sci else max(0.5 * (10 ** (-dec)), abs(fval) * 0.005, 1e-12)
                if not any(abs(float(v) - fval) <= tol for v in candidates):
                    issues.append(dict(line=line_no, metric=metric, value=raw_val, sentence=sent.strip()))
    return issues


def check_cross_references(project, report=None) -> list[str]:
    """Check numbered figure/panel/table citations and warn on uncited numbered figure files."""
    root = Path(project) / "results"
    raw_body = _body(project, report)
    body = _line_preserving_clean(raw_body)
    fig_dir = root / "figures"
    figures = []
    if fig_dir.is_dir():
        for p in sorted(fig_dir.rglob("*")):
            if p.is_symlink() or not p.is_file() or p.suffix.lower() not in {".png", ".pdf", ".svg"}:
                continue
            rel_parts = p.relative_to(fig_dir).parts
            if any(part in {"review", "plot_data", "scripts"} for part in rel_parts):
                continue
            figures.append(p)

    embedded_names = {Path(u.split("?")[0]).stem.lower() for u in re.findall(r"!\[[^\]]*\]\(([^)]+)\)", raw_body)}
    fig_re = re.compile(r"\bfig(?:ures?|s)?\.?[ _-]*(\d+)([a-z]?)(?![a-z0-9])", re.I)
    # file names: "14d__Figure01_volcano" has no word boundary before "Figure" (underscore is a word character)
    file_re = re.compile(r"(?<![a-z])fig(?:ures?|s)?\.?[ _-]*(\d+)([a-z]?)(?![a-z0-9])", re.I)
    mentions = {(str(int(n)), p.lower()) for n, p in fig_re.findall(body)}
    panels: set[tuple[str, str]] = set()
    has_panel_meta: set[str] = set()
    files: dict[tuple[str, str], list[Path]] = {}
    for p in figures:
        m = file_re.search(p.stem)
        if m:
            num, sub = str(int(m.group(1))), m.group(2).lower()  # Figure01 is Figure 1
            files.setdefault((num, sub), []).append(p)
            sidecar = p.with_suffix(".check.json")
            if sidecar.is_file():
                try:
                    c_doc = json.loads(sidecar.read_text(encoding="utf-8"))
                except Exception:  # noqa: BLE001
                    c_doc = {}
                if "panels" in c_doc and c_doc["panels"]:
                    has_panel_meta.add(num)
                    panels.update((num, str(lbl).lower()) for lbl in c_doc["panels"])

    issues = []
    for n, panel in sorted(mentions):
        has_fig_n = any(k[0] == n for k in files)
        if not has_fig_n:
            issues.append(f"Missing Figure {n}{panel}")
        elif panel and (n, panel) not in files and (n, panel) not in panels:
            # Flag unknown panel when figure n either explicitly recorded its panel letters or only sub-panel files exist
            if n in has_panel_meta or (n, "") not in files:
                issues.append(f"Missing Figure {n}{panel}")

    for key, paths in files.items():
        if any(p.stem.lower() in embedded_names for p in paths):
            continue
        if key not in mentions and (key[0], "") not in mentions and not any(x[0] == key[0] for x in (mentions & panels)):
            issues.append(f"WARN uncited figure: {paths[0].relative_to(root).as_posix()}")

    t_dir = root / "tables"
    table_files = [p for p in t_dir.rglob("*") if not p.is_symlink() and p.is_file()] if t_dir.is_dir() else []
    for number in re.findall(r"Supplementary\s+Table\s+S(\d+)\b", body, re.I):
        if not any(re.search(rf"(?<![a-z0-9])s{number}(?!\d)", p.stem, re.I) for p in table_files):
            issues.append(f"Missing Supplementary Table S{number}")
    return issues
