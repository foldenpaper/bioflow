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
    import hashlib
    import os
    import shutil
    from urllib.parse import unquote

    archive_url, sep, name = str(url).partition("#member=")
    out = _download(archive_url, dest, retries, timeout)
    if sep:
        name = unquote(name)
        if Path(name).is_absolute() or ".." in Path(name).parts or "\\" in name or not Path(name).name:
            raise ValueError("invalid archived sample member")
        with tarfile.open(out) as archive:
            member = archive.getmember(name)
            if not member.isfile():
                raise ValueError("invalid archived sample member")
            folder = (Path(dest) / "members" / hashlib.sha256(str(url).encode()).hexdigest()[:20]).resolve()
            folder.mkdir(parents=True, exist_ok=True)
            target = (folder / Path(name).name).resolve()
            if os.path.commonpath([str(folder), str(target)]) != str(folder):
                raise ValueError("invalid archived sample member")
            with tempfile.NamedTemporaryFile(dir=folder, delete=False) as tmp:
                tmp_path = Path(tmp.name)
                try:
                    stream = archive.extractfile(member)
                    if stream is None:
                        raise ValueError("invalid archived sample member")
                    with stream:
                        shutil.copyfileobj(stream, tmp)
                    tmp.close()
                    tmp_path.replace(target)
                    out = target
                finally:
                    tmp_path.unlink(missing_ok=True)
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


def _note_local_inputs(*paths) -> None:
    from . import provenance

    for p in paths:
        if p is None:
            continue
        fp = Path(p)
        if fp.is_file():
            provenance.note_input(fp)
        elif fp.is_dir():
            for sub in sorted(fp.iterdir()):
                if sub.is_file():
                    provenance.note_input(sub)


def _spatial_frame(path) -> pd.DataFrame:
    path = Path(path)
    return pd.read_parquet(path) if path.suffix.lower() == ".parquet" else _read_table(path)


def _positions(a, frame: pd.DataFrame, id_key: str, xy, sample: str, condition: str, obs):
    pos = frame.copy()
    pos[id_key] = pos[id_key].astype(str)
    pos = pos.set_index(id_key, verify_integrity=True)
    missing = a.obs_names.difference(pos.index)
    if len(missing):
        raise ValueError(f"{len(missing)} cells have no matching coordinates")
    pos = pos.loc[a.obs_names]
    coords = pos[list(xy)].to_numpy(dtype=float)
    if not np.isfinite(coords).all():
        raise ValueError("coordinates must be finite")
    a.obsm["spatial"] = coords
    for name in pos.columns.difference(xy):
        a.obs[name] = pos[name].values
    a.uns["spatial"] = {sample: {"metadata": {}, "scalefactors": {}, "images": {}}}
    a = _annotate(a, sample, condition, obs)
    a.obs["library_id"] = a.obs["sample"]
    return a


def _hd_pair(matrix, positions, sample: str, condition: str, obs):
    import scanpy as sc

    _note_local_inputs(matrix, positions)
    a = sc.read_10x_h5(matrix)
    a.X = a.X.astype(np.float32)
    return _positions(
        a,
        _spatial_frame(positions),
        "barcode",
        ("pxl_col_in_fullres", "pxl_row_in_fullres"),
        sample,
        condition,
        obs,
    )


def read_visium_hd(path, sample: str, condition: str, bin_size: str = "008um", obs=None):
    base = Path(path)
    if bin_size == "auto":
        for cand in ("008um", "016um", "002um"):
            if (base / "binned_outputs" / f"square_{cand}").is_dir():
                bin_size = cand
                break
        else:
            raise FileNotFoundError(f"no Visium HD binned_outputs under {base}")
    if not re.fullmatch(r"[0-9]+um", str(bin_size)):
        raise ValueError("invalid bin size")
    root = base / "binned_outputs" / f"square_{bin_size}"
    pos_dir = root / "spatial"
    pos_file = next(
        (pos_dir / n for n in ("tissue_positions.parquet", "tissue_positions.csv", "tissue_positions.csv.gz") if (pos_dir / n).is_file()),
        None,
    ) or _find(pos_dir, "tissue_positions")
    return _hd_pair(root / "filtered_feature_bc_matrix.h5", pos_file, sample, condition, obs)


def _xenium_pair(matrix, positions, sample: str, condition: str, obs):
    import scanpy as sc

    matrix = Path(matrix)
    _note_local_inputs(matrix, positions)
    a = (
        sc.read_10x_mtx(matrix, gex_only=False)
        if matrix.is_dir()
        else sc.read_10x_h5(matrix, gex_only=False)
    )
    types = a.var["feature_types"].astype(str)
    keep = types.eq("Gene Expression")
    controls = a.var_names[~keep].tolist()
    if not keep.any():
        raise ValueError("no gene-expression features")
    a = a[:, keep].copy()
    a.X = a.X.astype(np.float32)
    a.uns["control_probes"] = controls
    return _positions(
        a,
        _spatial_frame(positions),
        "cell_id",
        ("x_centroid", "y_centroid"),
        sample,
        condition,
        obs,
    )


def read_xenium(path, sample: str, condition: str, obs=None):
    root = Path(path)
    matrix = root / "cell_feature_matrix.h5"
    coords = next(
        (root / n for n in ("cells.parquet", "cells.csv.gz", "cells.csv") if (root / n).is_file()),
        None,
    )
    if coords is None:
        raise FileNotFoundError("missing Xenium cell metadata")
    return _xenium_pair(
        matrix if matrix.is_file() else root / "cell_feature_matrix",
        coords,
        sample,
        condition,
        obs,
    )


def _count_object(matrix, cells, genes, normalized: bool = False):
    import anndata as ad
    from scipy import sparse

    csr = matrix.tocsr() if sparse.issparse(matrix) else sparse.csr_matrix(matrix)
    v = csr.data
    if (
        not np.isfinite(v).all()
        or np.any(v < 0)
        or (not normalized and np.any(v != np.floor(v)))
    ):
        raise ValueError("expected finite nonnegative integer counts")
    cell_idx = pd.Index(cells).astype(str)
    if not cell_idx.is_unique:
        raise ValueError("duplicate cell identifiers")
    a = ad.AnnData(
        csr.astype(np.float32),
        obs=pd.DataFrame(index=cell_idx),
        var=pd.DataFrame(index=pd.Index(genes).astype(str)),
    )
    a.uns["expression_scale"] = "normalized" if normalized else "counts"
    return a


def _dense_frame(path, orientation=None, cell_ids=None, normalized: bool = False, fov_join: bool = False):
    _note_local_inputs(path)
    df = _spatial_frame(path)
    cols_lower = {str(c).lower(): c for c in df.columns}
    if fov_join and "fov" in cols_lower and any(k in cols_lower for k in ("cell_id", "cellid")):
        fcol = cols_lower["fov"]
        ccol = cols_lower.get("cell_id") or cols_lower["cellid"]
        composite = df[fcol].astype(str) + "_" + df[ccol].astype(str)
        df = df.drop(columns=[fcol, ccol]).copy()
        df.index = composite
        if not df.index.is_unique:
            raise ValueError("duplicate cell identifiers")
        orientation = "cells_by_genes"
    else:
        header = str(df.columns[0]).strip().lower()
        df = df.set_index(df.columns[0], verify_integrity=True)
        if orientation is None:
            if cell_ids is not None:
                rows = set(df.index.astype(str)).issubset(cell_ids)
                cols = set(df.columns.astype(str)).issubset(cell_ids)
                if rows != cols:
                    orientation = "cells_by_genes" if rows else "genes_by_cells"
            if orientation is None:
                if header in ("gene", "genes", "gene_id", "symbol", "feature", "gene_symbol"):
                    orientation = "genes_by_cells"
                elif header in ("cell", "cell_id", "barcode", "spot", "cellid"):
                    orientation = "cells_by_genes"
                else:
                    barcode = re.compile(r"^[ACGT]{12,}(?:-\d+)?$", re.I)
                    rows, cols = (
                        all(barcode.fullmatch(str(x)) for x in axis)
                        for axis in (df.index, df.columns)
                    )
                    if rows != cols:
                        orientation = "cells_by_genes" if rows else "genes_by_cells"
        if orientation == "genes_by_cells":
            df = df.T
        elif orientation != "cells_by_genes":
            raise ValueError("ambiguous matrix orientation: specify genes_by_cells or cells_by_genes")
    num = df.apply(pd.to_numeric, errors="coerce")
    return _count_object(num.to_numpy(dtype=float), num.index, num.columns, normalized)


def read_dense_sc_table(path, sample: str, condition: str, obs=None, *, orientation=None, normalized: bool = False):
    return _annotate(_dense_frame(path, orientation, normalized=normalized), sample, condition, obs)


def read_spatial_table(counts_path, coords_path, sample: str, condition: str, obs=None):
    _note_local_inputs(coords_path)
    coords = _spatial_frame(coords_path)
    id_key = next(
        (k for k in ("cell_id", "cell", "barcode", "spot", "cell_ID", "cellID") if k in coords),
        None,
    )
    xy = next(
        (
            pair
            for pair in (
                ("x", "y"),
                ("x_centroid", "y_centroid"),
                ("CenterX_global_px", "CenterY_global_px"),
                ("center_x", "center_y"),
            )
            if set(pair) <= set(coords)
        ),
        None,
    )
    if not id_key or not xy:
        raise ValueError("expected cell identifiers and coordinate columns")
    fov_col = next((c for c in coords.columns if str(c).lower() == "fov"), None)
    use_fov = bool(fov_col and (coords[id_key].astype(str).duplicated().any() or id_key in ("cell_ID", "cellID")))
    if use_fov:
        coords = coords.copy()
        coords[id_key] = coords[fov_col].astype(str) + "_" + coords[id_key].astype(str)
    a = _dense_frame(counts_path, cell_ids=set(coords[id_key].astype(str)), fov_join=use_fov)
    return _positions(a, coords, id_key, xy, sample, condition, obs)


def read_loom(path, sample: str, condition: str, obs=None):
    import h5py
    from scipy import sparse

    _note_local_inputs(path)
    with h5py.File(path) as f:

        def names(group, candidates):
            for attr in candidates:
                if attr in f[group]:
                    return f[group][attr].asstr()[:]
            raise ValueError(f"missing identifiers in {group}")

        genes = names("row_attrs", ("Gene", "GeneName", "Accession"))
        cells = names("col_attrs", ("CellID", "Barcode"))
        matrix = f["matrix"]
        chunks = [
            sparse.csr_matrix(matrix[:, start : start + 512].T)
            for start in range(0, len(cells), 512)
        ]
        a = _count_object(sparse.vstack(chunks), cells, genes)
    return _annotate(a, sample, condition, obs)


def inspect_series_archive(path):
    """Index regular members without extracting any data."""
    from pathlib import PurePosixPath

    groups = {}
    with tarfile.open(path) as archive:
        for member in archive:
            name = PurePosixPath(member.name)
            if name.is_absolute() or ".." in name.parts or "\\" in member.name:
                raise ValueError(f"unsafe archive member: {member.name}")
            if member.isfile():
                match = re.search(r"(?:^|/)(GSM\d+)(?:[_.-]|/)", member.name, re.I)
                if match:
                    groups.setdefault(match[1].upper(), []).append(member.name)
    return groups


def tmt_irs_normalize(intensities: pd.DataFrame, plexes, reference_channels: dict) -> pd.DataFrame:
    """Scale each feature in each plex to the geometric mean of its measured pooled references."""
    plex = pd.Series(plexes).reindex(intensities.columns)
    if plex.isna().any() or set(plex) != set(reference_channels):
        raise ValueError("each channel needs a plex and each plex a pooled reference")
    for group, column in reference_channels.items():
        if plex.get(column) != group:
            raise ValueError(f"reference {column} does not belong to {group}")
    refs = intensities[list(reference_channels.values())]
    if not np.isfinite(refs.to_numpy(dtype=float)).all() or (refs <= 0).any().any():
        raise ValueError("IRS requires positive finite reference intensities")
    target = np.exp(np.log(refs.astype(float)).mean(axis=1))
    return pd.DataFrame(
        {col: intensities[col] * target / intensities[reference_channels[plex[col]]] for col in intensities},
        index=intensities.index,
    )


def fragpipe_columns(columns: list[str]) -> tuple[str, list[str]]:
    """Return (suffix, sample_names) for FragPipe combined_protein.tsv without matching Unique/Razor/Total."""
    if any(c.endswith(" MaxLFQ Intensity") for c in columns):
        suffix = " MaxLFQ Intensity"
        return suffix, [c[: -len(suffix)] for c in columns if c.endswith(suffix)]
    suffix = " Intensity"
    excluded = (" Unique Intensity", " Razor Intensity", " Total Intensity", " MaxLFQ Intensity")
    return suffix, [
        c[: -len(suffix)]
        for c in columns
        if c.endswith(suffix) and not c.endswith(excluded) and c != "Intensity"
    ]


def _stage_input(source: Path, destination: Path) -> None:
    """Expose a read-only input under its expected name, even on Windows without symlink rights."""
    try:
        destination.symlink_to(source.resolve())
        return
    except OSError as exc:
        if getattr(exc, "winerror", None) != 1314:
            raise
    try:
        destination.hardlink_to(source)
    except FileExistsError:
        raise
    except OSError:
        # A temporary directory on a different drive cannot share a hard link.
        import shutil
        with source.open("rb") as src, destination.open("xb") as dst:
            shutil.copyfileobj(src, dst)


def read_sample(reader: str, files: list[Path], sample: str, condition: str, obs: dict | None = None):
    """Dispatch on the reader name bioflow.geo assigns; files are local paths."""
    by = {Path(f).name.lower(): Path(f) for f in files}
    if reader in ("read_dense_sc_table", "read_loom"):
        fn = read_loom if reader == "read_loom" else read_dense_sc_table
        candidates = [Path(p) for p in files if Path(p).name.lower().endswith(".loom") == (fn is read_loom)]
        if len(candidates) != 1:
            raise ValueError("expected one count matrix")
        return fn(candidates[0], sample, condition, obs)
    if reader in ("read_visium_hd", "read_xenium", "read_spatial_table"):
        if len(files) == 1 and Path(files[0]).is_dir() and reader != "read_spatial_table":
            fn = read_visium_hd if reader == "read_visium_hd" else read_xenium
            return fn(files[0], sample, condition, obs=obs)
        from .geo import file_format

        all_paths = [Path(f) for f in files]
        if reader == "read_xenium":
            coords = [p for p in all_paths if file_format(str(p)) == "xenium_cells"]
            if len(coords) > 1:
                coords.sort(key=lambda p: (0 if p.suffix.lower() == ".parquet" else 1, p.name))
                coords = coords[:1]
            matrices = [p for p in all_paths if file_format(str(p)) in ("xenium_matrix", "10x_h5")]
        elif reader == "read_visium_hd":
            coords = [p for p in all_paths if file_format(str(p)) in ("hd_positions", "visium_spatial")]
            matrices = [p for p in all_paths if file_format(str(p)) == "10x_h5"]
            if len(matrices) > 1:
                filt = [p for p in matrices if "filtered" in p.name.lower()]
                if filt:
                    matrices = filt
                pref = [p for p in matrices if "008um" in str(p).lower()]
                if pref:
                    matrices = pref[:1]
            if len(coords) > 1:
                pref_c = [p for p in coords if "008um" in str(p).lower()]
                if pref_c:
                    coords = pref_c
                coords.sort(key=lambda p: (0 if p.suffix.lower() == ".parquet" else 1, p.name))
                coords = coords[:1]
        else:
            coords = [p for p in all_paths if file_format(str(p)) == "coordinates"]
            matrices = [p for p in all_paths if file_format(str(p)) == "counts_table" and p not in coords]
        if len(coords) != 1 or len(matrices) != 1:
            raise ValueError(f"{reader} needs a single matrix and its matching coordinates")
        fn = {"read_visium_hd": _hd_pair, "read_xenium": _xenium_pair, "read_spatial_table": read_spatial_table}[reader]
        return fn(matrices[0], coords[0], sample, condition, obs)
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
                        _stage_input(p, Path(tmp) / dst)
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

    if any(a.uns.get("expression_scale") == "normalized" for a in adatas):
        raise ValueError("raw counts required for sample concatenation")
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
    folder.mkdir(parents=True, exist_ok=True)
    for s in d["samples"]:  # per-sample two-column files (htseq-count, featureCounts, GDC STAR)
        f = download(s["files"][0], folder)
        if c.get("source") == "gdc_star":
            t = pd.read_csv(f, sep="\t", comment="#")
            t = t.loc[~t["gene_id"].astype(str).str.startswith("N_"), ["gene_name", "unstranded"]]
        else:
            t = _read_table(f)
        t = t[~t.iloc[:, 0].astype(str).str.startswith("__")]
        one = pd.DataFrame({t.columns[0]: t.iloc[:, 0], s["sample"]: t.iloc[:, -1]})
        safe_sample = re.sub(r"[^A-Za-z0-9_.+-]+", "_", str(s["sample"])).strip("._") or "sample"
        tmp = folder / f"_{safe_sample}.tsv"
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
    if kind == "fragpipe" or ("Protein ID" in cols and any("Intensity" in c for c in cols)):
        ids = df["Protein ID"].astype(str)
        keep = ~ids.str.match(r"^(?:rev_|DECOY_|contam_|CON__)", case=False)
        if "Protein" in df:
            keep &= ~df["Protein"].astype(str).str.match(r"^(?:rev_|DECOY_|contam_|CON__)", case=False)
        df = df.loc[keep].copy()
        ids = df["Protein ID"].astype(str)
        names = df.get("Gene", ids).astype(str).str.split(";").str[0]
        suffix, quant = fragpipe_columns(cols)
        df = df.rename(columns={q + suffix: q for q in quant})
    elif kind == "spectronaut" or "PG.ProteinGroups" in cols:
        ids = df["PG.ProteinGroups"].astype(str).str.split(";").str[0]
        names = df.get("PG.Genes", ids).astype(str).str.split(";").str[0]
        mapping = {c: re.sub(r"^(?:\[\d+\]\s*)?|\.PG\.Quantity$", "", c) for c in cols if c.endswith(".PG.Quantity")}
        quant = list(mapping.values())
        df = df.rename(columns=mapping)
    elif kind == "maxquant" or any(c.startswith("LFQ intensity ") for c in cols):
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
