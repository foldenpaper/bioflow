"""bioflow.io readers and per-dataset output groups, on tiny files written here."""
import gzip
import tarfile

import numpy as np
import pytest

sc = pytest.importorskip("scanpy")
from scipy import io as sio, sparse  # noqa: E402

from bioflow import io as bio  # noqa: E402
from bioflow.project import output_group, table_path  # noqa: E402


def _write_10x(folder, n_cells=5, genes=("Alb", "mt-Co1", "Cd74")):
    folder.mkdir(parents=True)
    m = sparse.random(len(genes), n_cells, density=0.6, format="coo", random_state=0)
    m.data = np.ceil(m.data * 10)
    with gzip.open(folder / "matrix.mtx.gz", "wb") as f:
        sio.mmwrite(f, m.astype(int))
    with gzip.open(folder / "features.tsv.gz", "wt", encoding="utf-8") as f:
        f.writelines(f"ENSG{i}\t{g}\tGene Expression\n" for i, g in enumerate(genes))
    with gzip.open(folder / "barcodes.tsv.gz", "wt", encoding="utf-8") as f:
        f.writelines(f"BC{i}-1\n" for i in range(n_cells))
    return m


def test_read_10x_tar(tmp_path):
    m = _write_10x(tmp_path / "s1_feature_bc_matrix")
    tar = tmp_path / "s1.tar.gz"
    with tarfile.open(tar, "w:gz") as t:
        t.add(tmp_path / "s1_feature_bc_matrix", arcname="s1_feature_bc_matrix")
    a = bio.read_10x_mtx(tar, "S1", "IR", obs={"batch": "B1"})
    assert a.shape == (5, 3)
    assert list(a.var_names) == ["Alb", "mt-Co1", "Cd74"]
    assert set(a.obs["condition"]) == {"IR"} and set(a.obs["batch"]) == {"B1"}
    assert np.allclose(a.X.toarray(), m.toarray().T)
    b = bio.read_10x_mtx(tar, "S2", "Sham")
    both = bio.concat([a, b])
    assert both.n_obs == 10 and "counts" in both.layers
    assert set(both.obs["sample"]) == {"S1", "S2"}


def test_unsafe_tar_rejected(tmp_path):
    evil = tmp_path / "x.txt"
    evil.write_text("x", encoding="utf-8")
    tar = tmp_path / "bad.tar.gz"
    with tarfile.open(tar, "w:gz") as t:
        t.add(evil, arcname="../escape.txt")
    with pytest.raises(ValueError):
        bio.read_10x_mtx(tar, "S", "C")


def test_output_group(tmp_path):
    assert table_path(tmp_path, "x") == tmp_path / "results" / "tables" / "x.csv"
    with output_group("GSE1"):
        assert table_path(tmp_path, "x") == tmp_path / "results" / "tables" / "GSE1" / "x.csv"
    assert table_path(tmp_path, "x").parent.name == "tables"


def test_staging_without_symlink_rights_across_drives(tmp_path, monkeypatch):
    from pathlib import Path
    from unittest.mock import Mock

    denied = OSError("no symlink privilege")
    denied.winerror = 1314
    monkeypatch.setattr(Path, "symlink_to", Mock(side_effect=denied))
    monkeypatch.setattr(Path, "hardlink_to", Mock(side_effect=OSError("different drive")))
    source = tmp_path / "input"
    source.write_bytes(b"original")
    staged = tmp_path / "staged"
    bio._stage_input(source, staged)
    assert staged.read_bytes() == b"original"
    with pytest.raises(FileExistsError):
        bio._stage_input(source, staged)
    assert source.read_bytes() == b"original"


def test_loose_triplet_and_truncated_file(tmp_path):
    _write_10x(tmp_path / "matrix")
    files = [p.rename(tmp_path / ("GSM001_" + p.name)) for p in (tmp_path / "matrix").iterdir()]
    assert bio.read_sample("read_10x_mtx", files, "S1", "Ctrl").shape == (5, 3)
    next(p for p in files if "matrix.mtx" in p.name).write_bytes(b"")
    with pytest.raises((EOFError, ValueError, OSError, IndexError)):
        bio.read_sample("read_10x_mtx", files, "S1", "Ctrl")


@pytest.mark.parametrize("invalid", ["0.5", "NA", "-1", "inf"])
def test_validate_raw_counts_before_collapsing_symbols(tmp_path, invalid):
    counts = tmp_path / "counts.tsv"
    counts.write_text(f"gene\tS1\nA\t{invalid}\nA\t{invalid}\n")
    with pytest.raises(ValueError, match="counts"):
        bio.read_counts_table(counts, [{"sample": "S1", "condition": "A"}])
