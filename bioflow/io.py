"""Read public data into AnnData with the obs columns BioFlow cards expect.

- download(url, dest): cached download (skips files already complete).
- read_10x_mtx(path, ...): a 10x matrix folder, or a .tar.gz holding one
  (barcodes/features/matrix[.gz]), e.g. GEO per-sample `*_feature_bc_matrix.tar.gz`.
- read_visium(h5, spatial, ...): Space Ranger `filtered_feature_bc_matrix.h5` plus the
  `spatial/` folder or its .tar.gz; fills obsm['spatial'] (full-resolution pixels) and
  uns['spatial'][library] (images + scalefactors) like scanpy.read_visium.
- read_10x_h5, read_h5ad; read_sample(reader, files, ...) dispatches on the name
  bioflow.geo gives each sample.
- concat(adatas): join samples, keep raw counts in .X and layers['counts'].

Every reader sets obs['sample'] and obs['condition'] (plus any extra obs given) and keeps
raw integer counts in .X, which is what qc_mad_filtering and pseudobulk_deseq2 require.
"""
from __future__ import annotations

import json
import re
import tarfile
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd


def download(url: str, dest: str | Path, retries: int = 3, timeout: int = 600) -> Path:
    """Download url into folder dest (kept if the size already matches). Every open run
    (bioflow.provenance) records the file with its sha256 as an input of the current dataset."""
    out = _download(url, dest, retries, timeout)
    from . import provenance
    provenance.note_input(out, url=str(url))
    return out


def _download(url: str, dest: str | Path, retries: int = 3, timeout: int = 600) -> Path:
    import requests

    import re

    if not re.match(r"^(https?|ftp)://", str(url)):  # a local file (tests, user-provided tables)
        return Path(url)
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    m = re.search(r"[?&]file=([^&]+)", url)  # .../download/?...&file=Name.tsv.gz
    out = dest / (m.group(1) if m else url.rstrip("/").split("/")[-1])
    url = url.replace("ftp://", "https://", 1)
    for attempt in range(retries):
        try:
            with requests.get(url, stream=True, timeout=timeout) as r:
                r.raise_for_status()
                size = int(r.headers.get("content-length", 0))
                if out.exists() and size and out.stat().st_size == size:
                    return out
                tmp = out.with_suffix(out.suffix + ".part")
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(1 << 20):
                        f.write(chunk)
                if size and tmp.stat().st_size != size:
                    raise OSError(f"incomplete download of {url}")
                tmp.replace(out)
                return out
        except Exception:
            if attempt == retries - 1:
                raise
    return out


def _extract(tar: Path, into: Path) -> Path:
    with tarfile.open(tar) as t:
        members = [m for m in t.getmembers() if m.isfile() or m.isdir()]
        for m in members:  # refuse absolute paths and ../ in archives
            if m.name.startswith("/") or ".." in Path(m.name).parts:
                raise ValueError(f"unsafe path in {tar.name}: {m.name}")
        t.extractall(into, members=members)
    return into


def _find(root: Path, stem: str) -> Path:
    hits = sorted(root.rglob(f"*{stem}*"))
    if not hits:
        raise FileNotFoundError(f"no {stem} file under {root}")
    return hits[0]


def _annotate(adata, sample, condition, obs):
    adata.var_names_make_unique()
    adata.obs["sample"] = pd.Categorical([sample] * adata.n_obs)
    adata.obs["condition"] = pd.Categorical([condition] * adata.n_obs)
    for k, v in (obs or {}).items():
        adata.obs[k] = pd.Categorical([v] * adata.n_obs)
    adata.obs_names = [f"{sample}_{b}" for b in adata.obs_names]
    return adata


def read_10x_mtx(path: str | Path, sample: str, condition: str, obs: dict | None = None):
    """10x MatrixMarket folder or .tar.gz -> AnnData (raw counts, gene symbols as var_names)."""
    import scanpy as sc

    path = Path(path)
    with tempfile.TemporaryDirectory() as tmp:
        root = _extract(path, Path(tmp)) if path.is_file() else path
        folder = _find(root, "matrix.mtx").parent
        prefix = _find(folder, "matrix.mtx").name.split("matrix.mtx")[0]
        a = sc.read_10x_mtx(folder, var_names="gene_symbols", prefix=prefix or None, cache=False)
    a.X = a.X.astype(np.float32)
    return _annotate(a, sample, condition, obs)


def read_visium(h5: str | Path, spatial: str | Path, sample: str, condition: str,
                obs: dict | None = None, load_images: bool = True):
    """Space Ranger filtered h5 + spatial folder (or .tar.gz) -> AnnData with coordinates."""
    import scanpy as sc

    a = sc.read_10x_h5(h5)
    a.X = a.X.astype(np.float32)
    spatial = Path(spatial)
    with tempfile.TemporaryDirectory() as tmp:
        root = _extract(spatial, Path(tmp)) if spatial.is_file() else spatial
        pos_file = next((p for n in ("tissue_positions.csv", "tissue_positions_list.csv")
                         for p in root.rglob(n)), None)
        if pos_file is None:
            raise FileNotFoundError("tissue_positions(.csv|_list.csv) not found")
        cols = ["barcode", "in_tissue", "array_row", "array_col", "pxl_row_in_fullres",
                "pxl_col_in_fullres"]
        has_header = pos_file.name == "tissue_positions.csv"
        pos = pd.read_csv(pos_file, header=0 if has_header else None)
        pos.columns = cols
        pos = pos.set_index("barcode")
        sf = json.loads(_find(root, "scalefactors_json.json").read_text(encoding="utf-8"))
        images = {}
        if load_images:
            from matplotlib.image import imread
            for res in ("hires", "lowres"):
                f = next(root.rglob(f"tissue_{res}_image.png"), None)
                if f is not None:
                    images[res] = imread(f)
    missing = a.obs_names.difference(pos.index)
    if len(missing):
        raise ValueError(f"{len(missing)} barcodes have no position")
    pos = pos.loc[a.obs_names]
    a.obs[["in_tissue", "array_row", "array_col"]] = pos[["in_tissue", "array_row", "array_col"]].values
    a.obsm["spatial"] = pos[["pxl_col_in_fullres", "pxl_row_in_fullres"]].to_numpy(dtype=float)
    a.uns["spatial"] = {sample: {"images": images, "scalefactors": sf,
                                 "metadata": {"source": Path(h5).name}}}
    a = _annotate(a, sample, condition, obs)
    a.obs["library_id"] = a.obs["sample"]
    return a


def read_10x_h5(h5: str | Path, sample: str, condition: str, obs: dict | None = None):
    """Cell Ranger filtered_feature_bc_matrix.h5 -> AnnData (gene expression only)."""
    import scanpy as sc

    a = sc.read_10x_h5(h5)
    a.X = a.X.astype(np.float32)
    return _annotate(a, sample, condition, obs)


def read_h5ad(path: str | Path, sample: str, condition: str, obs: dict | None = None):
    """A per-sample .h5ad with raw counts in .X or layers['counts']."""
    import anndata as ad

    a = ad.read_h5ad(path)
    if "counts" in a.layers:
        a.X = a.layers["counts"]
    a.X = a.X.astype(np.float32)
    return _annotate(a, sample, condition, obs)


def read_sample(reader: str, files: list[Path], sample: str, condition: str, obs: dict | None = None):
    """Dispatch on the reader name bioflow.geo assigns; files are local paths."""
    by = {Path(f).name.lower(): Path(f) for f in files}
    if reader == "read_visium":
        h5s = [p for n, p in by.items() if n.endswith(".h5")]
        h5 = next((p for p in h5s if "filtered" in p.name.lower()), h5s[0])
        sp = next((p for n, p in by.items() if "spatial" in n and ".tar" in n), None)
        if sp is not None:
            return read_visium(h5, sp, sample, condition, obs)
        import gzip
        import shutil
        with tempfile.TemporaryDirectory() as tmp:  # loose GEO files: GSMxxx_tissue_positions_list.csv.gz ...
            for stem in ("tissue_positions_list.csv", "tissue_positions.csv", "scalefactors_json.json",
                         "tissue_hires_image.png", "tissue_lowres_image.png"):
                src = next((p for n, p in by.items() if stem in n), None)
                if src is None:
                    continue
                with (gzip.open(src) if src.name.endswith(".gz") else open(src, "rb")) as fi, \
                        open(Path(tmp) / stem, "wb") as fo:
                    shutil.copyfileobj(fi, fo)
            return read_visium(h5, Path(tmp), sample, condition, obs)
    if reader == "read_10x_mtx":
        tar = next((p for n, p in by.items() if ".tar" in n), None)
        if tar is not None:
            return read_10x_mtx(tar, sample, condition, obs)
        with tempfile.TemporaryDirectory() as tmp:  # loose GEO triplet: GSMxxx_barcodes.tsv.gz ...
            for n, p in by.items():
                for stem in ("barcodes.tsv", "features.tsv", "genes.tsv", "matrix.mtx"):
                    if stem in n:
                        dst = stem.replace("genes", "features") + (".gz" if n.endswith(".gz") else "")
                        (Path(tmp) / dst).symlink_to(p.resolve())
            return read_10x_mtx(Path(tmp), sample, condition, obs)
    if reader == "read_10x_h5":
        return read_10x_h5(next(p for n, p in by.items() if n.endswith(".h5")), sample, condition, obs)
    if reader == "read_h5ad":
        return read_h5ad(next(p for n, p in by.items() if ".h5ad" in n), sample, condition, obs)
    raise ValueError(f"no reader '{reader}'")


def concat(adatas: list, join: str = "outer", project=None, dataset=None):
    """Concatenate samples; .X and layers['counts'] hold raw counts; uns['spatial'] merged."""
    import anndata as ad
    from scipy import sparse

    out = ad.concat(adatas, join=join, merge="same", uns_merge="unique", fill_value=0)
    if any(sparse.issparse(a.X) for a in adatas) and not sparse.issparse(out.X):
        if out.n_obs * out.n_vars > 50_000_000 and project is not None:
            from . import decisions
            ds_label = dataset or "dataset"
            decisions.auto(
                project,
                f"{ds_label}:concat:dense",
                "Restored CSR sparse matrix after concatenation",
                f"{out.n_obs:,} × {out.n_vars:,} matrix converted back to CSR",
                dataset=dataset,
                step="00",
            )
        out.X = sparse.csr_matrix(out.X)
    for c in out.obs.columns:
        if out.obs[c].dtype == object:
            out.obs[c] = out.obs[c].astype("category")
    out.layers["counts"] = out.X.copy()
    return out


# ---------------------------------------------------------------- bulk count tables
NCBI_COUNTS = "https://ftp.ncbi.nlm.nih.gov/geo/rnaseq_counts"
NCBI_BUILDS = {"Homo sapiens": ("GRCh38.p13", "Human"), "Mus musculus": ("GRCm39", "Mouse"),
               "Rattus norvegicus": ("mRatBN7.2", "Rat")}


def ncbi_counts_urls(gse: str, organism: str) -> dict:
    """GEO's NCBI-generated raw counts for a series (uniform HISAT2 + featureCounts on GRCh38/GRCm39).

    Columns are GSM ids, rows Entrez GeneIDs; the annotation maps GeneID to Symbol. Not every
    series has them (human and mouse RNA-seq processed by GEO since 2022)."""
    build, short = NCBI_BUILDS.get(organism, NCBI_BUILDS["Homo sapiens"])
    stub = gse[:-3] + "nnn" if len(gse) > 6 else "GSEnnn"
    return {"url": f"{NCBI_COUNTS}/{stub}/{gse}_raw_counts_{build}_NCBI.tsv.gz",
            "annotation": [f"{NCBI_COUNTS}/annot/{short}.{build}.annot.tsv.gz",
                           f"https://www.ncbi.nlm.nih.gov/geo/download/?format=file&type=rnaseq_counts"
                           f"&file={short}.{build}.annot.tsv.gz"]}


def url_exists(url: str, timeout: int = 20) -> bool:
    import requests
    try:
        r = requests.head(url, allow_redirects=True, timeout=timeout)
        return r.status_code == 200 and "html" not in r.headers.get("content-type", "")
    except Exception:  # noqa: BLE001
        return False


def _norm(s) -> str:
    import re
    return re.sub(r"[^a-z0-9]", "", str(s).lower())


def _read_table(path: Path) -> pd.DataFrame:
    sep = "," if ".csv" in Path(path).name.lower() else "\t"
    df = pd.read_csv(path, sep=sep, comment=None, low_memory=False)
    if df.shape[1] == 1:  # wrong guess
        df = pd.read_csv(path, sep=None, engine="python")
    return df


SYMBOL_COLS = ("symbol", "gene_name", "genename", "gene_symbol", "genesymbol", "name", "external_gene_name")


def read_counts_table(path, samples: list[dict], annotation=None, min_match: float = 1.0):
    """A genes x samples count table -> AnnData (samples x genes) with obs sample/condition/batch/gsm.

    Columns are matched to the sample sheet by GSM id, sample name or GEO title (case and
    punctuation ignored). Gene names: an annotation table (NCBI GeneID -> Symbol) or a symbol-like
    column in the table; duplicate symbols are summed, Ensembl versions stripped. Raises
    ValueError when fewer than `min_match` of the samples are found (the recipe asks the user)."""
    import anndata as ad

    df = _read_table(path)
    gene_col = df.columns[0]
    sym_col = next((c for c in df.columns[1:] if _norm(c) in {_norm(x) for x in SYMBOL_COLS}), None)
    keys = {}
    for s in samples:
        for k in ("column", "gsm", "sample", "title"):
            if s.get(k):
                keys.setdefault(_norm(s[k]), s)
    cols, rows = [], []
    for c in df.columns[1:]:
        s = keys.get(_norm(c))
        if s is None:  # e.g. "GSM123_IR_1" or "IR_1.bam"
            s = next((v for k, v in keys.items() if k and (_norm(c).startswith(k) or k in _norm(c))), None)
        if s is not None and s["sample"] not in [r["sample"] for r in rows]:
            cols.append(c)
            rows.append(s)
    if len(rows) < min_match * len(samples):
        missing = sorted({s["sample"] for s in samples} - {r["sample"] for r in rows})
        raise ValueError(f"{len(missing)} samples not found among the table columns: {missing[:6]}; "
                         f"columns: {list(df.columns[1:7])}")
    genes = df[gene_col].astype(str).str.replace(r"^(ENS[A-Z]*G\d+)\.\d+$", r"\1", regex=True)
    if annotation is not None:
        ann = _read_table(annotation)
        m = dict(zip(ann.iloc[:, 0].astype(str), ann["Symbol"].astype(str))) if "Symbol" in ann else {}
        genes = genes.map(lambda g: m.get(g, g))
    elif sym_col is not None:
        sym = df[sym_col].astype(str)
        genes = sym.where(~sym.isin(["", "nan", "NA"]), genes)
    X = df[cols].apply(pd.to_numeric, errors="coerce")
    values = X.to_numpy()
    if not np.isfinite(values).all() or (values < 0).any() or (values != np.floor(values)).any():
        raise ValueError("expected finite nonnegative integer counts (FPKM/TPM/log?); DESeq2 needs raw counts")
    X.index = genes.values
    X = X.groupby(level=0).sum()
    vals = X.values
    obs = pd.DataFrame([{"sample": r["sample"], "condition": r["condition"], "batch": r.get("batch") or "",
                         "gsm": r.get("gsm", ""), **(r.get("covariates") or {})} for r in rows])
    obs.index = obs["sample"].values
    a = ad.AnnData(X=vals.T.astype(np.float32), obs=obs, var=pd.DataFrame(index=X.index.astype(str)))
    for c in a.obs.columns.drop(["sample", "gsm"]):
        a.obs[c] = a.obs[c].astype(str).astype("category")
    return a


def read_bulk(d: dict, data_dir: Path):
    """The dataset block of a bulk plan: one series-level table, or one counts file per sample."""
    import anndata as ad

    c = d.get("counts") or {}
    folder = Path(data_dir) / d.get("gse", d["id"])
    if c.get("url"):
        table = download(c["url"], folder)
        ann = None
        for u in c.get("annotation") or []:
            try:
                ann = download(u, folder)
                pd.read_csv(ann, sep="\t", nrows=2)["Symbol"]
                break
            except Exception:  # noqa: BLE001  try the next mirror; fall back to GeneIDs
                ann = None
        return read_counts_table(table, d["samples"], ann)
    parts = []
    for s in d["samples"]:  # per-sample two-column files (htseq-count, featureCounts)
        f = download(s["files"][0], folder)
        t = _read_table(f)
        t = t[~t.iloc[:, 0].astype(str).str.startswith("__")]
        one = pd.DataFrame({t.columns[0]: t.iloc[:, 0], s["sample"]: t.iloc[:, -1]})
        tmp = folder / f"_{s['sample']}.tsv"
        one.to_csv(tmp, sep="\t", index=False)
        parts.append(read_counts_table(tmp, [s]))
    out = ad.concat(parts, join="outer", fill_value=0)
    for col in out.obs.columns.drop(["sample", "gsm"]):
        out.obs[col] = out.obs[col].astype(str).astype("category")
    return out


# ---------------------------------------------------------------- proteomics / metabolomics tables
PROTEIN_META = ("Protein.Group", "Protein.Ids", "Protein.Names", "Genes", "First.Protein.Description",
                "N.Sequences", "N.Proteotypic.Sequences")


def _match_columns(columns, samples):
    keys = {}
    for s in samples:
        for k in ("column", "gsm", "sample", "title"):
            if s.get(k):
                keys.setdefault(_norm(s[k]), s)
    out = {}
    for c in columns:
        n = _norm(re.sub(r"\.(raw|mzml|wiff|d)$", "", Path(str(c)).name, flags=re.I))
        n = re.sub(r"^(lfqintensity|intensity)", "", n)
        s = keys.get(n) or next((v for k, v in keys.items() if k and (n.endswith(k) or k.endswith(n))), None)
        if s is not None and s["sample"] not in {x["sample"] for x in out.values()}:
            out[c] = s
    return out


def _omics_anndata(M: pd.DataFrame, matched: dict, extra_obs=None):
    import anndata as ad
    rows = [{"sample": s["sample"], "condition": s["condition"], "batch": s.get("batch") or "",
             "gsm": s.get("gsm", ""), "sample_type": s.get("sample_type", "Sample"),
             **(s.get("covariates") or {})} for s in matched.values()]
    obs = pd.DataFrame(rows)
    obs.index = obs["sample"].values
    X = M[list(matched)].apply(pd.to_numeric, errors="coerce")
    X = X.groupby(level=0).max()  # duplicated feature names: keep the stronger signal
    a = ad.AnnData(X=X.values.T.astype(float), obs=obs, var=pd.DataFrame(index=X.index.astype(str)))
    for c in a.obs.columns.drop(["sample", "gsm"]):
        a.obs[c] = a.obs[c].astype(str).astype("category")
    return a


UNIPROT_ACC = re.compile(r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})(?:-\d+)?$")


def uniprot_genes(accessions, cache: Path | None = None, batch: int = 400) -> dict:
    """UniProt accession -> primary gene name via rest.uniprot.org (cached as json; {} when offline)."""
    import requests
    acc = sorted({a.split("-")[0] for a in accessions if UNIPROT_ACC.match(str(a))})
    known = json.loads(cache.read_text(encoding="utf-8")) if cache and cache.exists() else {}
    todo = [a for a in acc if a not in known]
    try:
        for i in range(0, len(todo), batch):
            r = requests.get("https://rest.uniprot.org/uniprotkb/accessions",
                             params={"accessions": ",".join(todo[i:i + batch]),
                                     "fields": "accession,gene_primary", "format": "tsv"}, timeout=120)
            r.raise_for_status()
            for line in r.text.splitlines()[1:]:
                a, _, g = line.partition("\t")
                known[a] = g.split(";")[0].strip()
    except Exception:
        pass
    if cache and known:
        cache.write_text(json.dumps(known), encoding="utf-8")
    return known


def read_protein_table(path, samples: list[dict], kind: str | None = None, min_match: float = 1.0,
                       map_ids: bool = True):
    """MaxQuant proteinGroups.txt (LFQ intensity columns; decoys, contaminants and site-only removed),
    DIA-NN pg_matrix.tsv, or a generic proteins x samples table -> samples x proteins (gene names)."""
    df = _read_table(path)
    cols = list(df.columns)
    if kind == "maxquant" or any(c.startswith("LFQ intensity ") for c in cols):
        for flag in ("Reverse", "Potential contaminant", "Only identified by site"):
            if flag in df:
                df = df[df[flag].astype(str) != "+"]
        quant = [c for c in cols if c.startswith("LFQ intensity ")] or \
                [c for c in cols if c.startswith("Intensity ")]
        names = df.get("Gene names", pd.Series(dtype=str)).astype(str).str.split(";").str[0]
        ids = df.get("Majority protein IDs", df[cols[0]]).astype(str).str.split(";").str[0]
    elif kind == "diann" or "Protein.Group" in cols:
        quant = [c for c in cols if c not in PROTEIN_META]
        names = df.get("Genes", pd.Series(dtype=str)).astype(str).str.split(";").str[0]
        ids = df["Protein.Group"].astype(str).str.split(";").str[0]
    else:
        quant = [c for c in cols[1:] if pd.api.types.is_numeric_dtype(df[c])]
        sym = next((c for c in cols if _norm(c) in {_norm(x) for x in SYMBOL_COLS}), None)
        names = df[sym].astype(str) if sym else df[cols[0]].astype(str)
        ids = df[cols[0]].astype(str)
    names = names.where(~names.isin(["", "nan", "None"]), ids) if len(names) else ids
    if map_ids and names.astype(str).str.match(UNIPROT_ACC).mean() > 0.5:  # accession-only table
        genes = uniprot_genes(names, cache=Path(path).with_suffix(".uniprot_genes.json"))
        mapped = names.map(lambda a: genes.get(str(a).split("-")[0]) or None)
        names = mapped.where(mapped.notna() & (mapped != ""), names)
    M = df[quant].copy()
    M.index = names.values
    matched = _match_columns(quant, samples)
    if len(matched) < min_match * len(samples):
        missing = sorted({s["sample"] for s in samples} - {s["sample"] for s in matched.values()})
        raise ValueError(f"{len(missing)} samples not found among the table columns: {missing[:6]}; "
                         f"columns: {quant[:6]}")
    return _omics_anndata(M, matched)


def read_mwb(study: str, analysis: str | None, samples: list[dict], qc_samples=()):
    """Metabolomics Workbench REST data matrix of one analysis -> samples x metabolites (RefMet names)."""
    import requests
    js = requests.get(f"https://www.metabolomicsworkbench.org/rest/study/study_id/{study}/data", timeout=300).json()
    recs = [r for r in (js.values() if isinstance(js, dict) else js)
            if isinstance(r, dict) and (analysis is None or r.get("analysis_id") == analysis)]
    return mwb_records_to_anndata(recs, samples, qc_samples)


def mwb_records_to_anndata(recs: list[dict], samples: list[dict], qc_samples=()):
    data = {}
    for r in recs:
        name = r.get("refmet_name") or r.get("metabolite_name")
        if not name or name == "-":
            name = r.get("metabolite_name")
        data[name] = {k: v for k, v in (r.get("DATA") or {}).items()}
    M = pd.DataFrame(data).T  # metabolites x sample ids
    samples = list(samples) + [{"sample": q, "gsm": q, "condition": "QC", "sample_type": "QC"} for q in qc_samples]
    matched = _match_columns(M.columns, samples)
    return _omics_anndata(M, matched)


def read_omics(d: dict, data_dir: Path):
    t = d.get("table") or {}
    if t.get("source") == "mwb":
        return read_mwb(t["study"], t.get("analysis"), d["samples"], d.get("qc_samples") or ())
    url = t.get("url")
    if not url:
        raise ValueError("no table url in the plan (table.url)")
    f = download(url, Path(data_dir) / d.get("gse", d["id"]))
    if f.suffix == ".zip":
        import zipfile
        with zipfile.ZipFile(f) as z:
            inner = next(n for n in z.namelist() if re.search(r"proteinGroups\.txt$|pg_matrix\.tsv$", n))
            z.extract(inner, f.parent)
            f = f.parent / inner
    return read_protein_table(f, d["samples"], t.get("kind"))
