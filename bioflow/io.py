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
import tarfile
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd


def download(url: str, dest: str | Path, retries: int = 3, timeout: int = 600) -> Path:
    """Download url into folder dest (kept if the size already matches)."""
    import requests

    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    out = dest / url.rstrip("/").split("/")[-1]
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
        sf = json.loads(_find(root, "scalefactors_json.json").read_text())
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


def concat(adatas: list, join: str = "outer"):
    """Concatenate samples; .X and layers['counts'] hold raw counts; uns['spatial'] merged."""
    import anndata as ad

    out = ad.concat(adatas, join=join, merge="same", uns_merge="unique", fill_value=0)
    for c in out.obs.columns:
        if out.obs[c].dtype == object:
            out.obs[c] = out.obs[c].astype("category")
    out.layers["counts"] = out.X.copy()
    return out
