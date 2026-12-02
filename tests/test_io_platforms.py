from __future__ import annotations

import io as streams
import tarfile

import numpy as np
import pandas as pd
import pytest

from bioflow import geo, io


def test_irs_and_proteomics_readers_exclude_fragpipe_subcolumns(tmp_path):
    pytest.importorskip("anndata")
    # FragPipe without MaxLFQ: must pick 'S Intensity' and ignore Unique/Razor/Total Intensity
    p = tmp_path / "combined_protein.tsv"
    p.write_text(
        "Protein ID\tGene\tS Intensity\tS Unique Intensity\tS Razor Intensity\tCombined Total Intensity\n"
        "P1\tA\t12\t8\t10\t12\nrev_P2\tB\t7\t5\t6\t7\n",
        encoding="utf-8",
    )
    sample = [{"sample": "S", "condition": "A"}]
    assert io.fragpipe_columns(list(pd.read_csv(p, sep="\t").columns)) == (" Intensity", ["S"])
    assert io.read_protein_table(p, sample).to_df().iloc[0].to_dict() == {"A": 12.0}

    # FragPipe with MaxLFQ: prefers MaxLFQ Intensity
    p.write_text(
        "Protein ID\tGene\tS Intensity\tS MaxLFQ Intensity\nP1\tA\t9\t3\nrev_P2\tB\t7\t6\n",
        encoding="utf-8",
    )
    assert io.read_protein_table(p, sample).to_df().iloc[0].to_dict() == {"A": 3.0}

    # Spectronaut
    p.write_text("PG.ProteinGroups\tPG.Genes\t[1] S.PG.Quantity\nP1\tA\t7\n", encoding="utf-8")
    assert io.read_protein_table(p, sample).X.item() == 7

    # TMT IRS normalization
    data = pd.DataFrame({"RA": [2.0, 8.0], "A": [1.0, 4.0], "RB": [8.0, 2.0], "B": [4.0, 1.0]})
    result = io.tmt_irs_normalize(data, dict(RA=1, A=1, RB=2, B=2), {1: "RA", 2: "RB"})
    assert np.allclose(result.A, result.B) and np.allclose(result.RA, 4)


def test_spatial_dense_cosmx_fov_and_loom(tmp_path):
    pytest.importorskip("anndata")
    h5py = pytest.importorskip("h5py")
    p = tmp_path / "counts.tsv.gz"
    pd.DataFrame({"gene": ["G1", "G2"], "cell1": [0, 2], "cell2": [3, 1]}).to_csv(p, sep="\t", index=False)
    c = tmp_path / "coords.csv"
    c.write_text("cell_id,x,y\ncell2,4,3\ncell1,2,1\n", encoding="utf-8")
    a = io.read_sample("read_spatial_table", [p, c], "S", "Ctrl")
    assert a.obsm["spatial"].tolist() == [[2, 1], [4, 3]]
    assert a.X.toarray().tolist() == [[0, 2], [3, 1]]

    # CosMx multi-FOV: cell_ID=1 repeated in fov 1 and fov 2; 'fov' must not become a gene column
    cos_counts = tmp_path / "exprMat_file.csv"
    pd.DataFrame({"fov": [1, 2], "cell_ID": [1, 1], "EPCAM": [5, 0], "VIM": [1, 8]}).to_csv(
        cos_counts, index=False
    )
    cos_meta = tmp_path / "metadata_file.csv"
    pd.DataFrame(
        {"fov": [2, 1], "cell_ID": [1, 1], "CenterX_global_px": [20.0, 10.0], "CenterY_global_px": [40.0, 30.0]}
    ).to_csv(cos_meta, index=False)
    cos = io.read_spatial_table(cos_counts, cos_meta, "Cos1", "Treated")
    assert list(cos.var_names) == ["EPCAM", "VIM"]
    assert cos.obsm["spatial"].tolist() == [[10.0, 30.0], [20.0, 40.0]]

    bad = tmp_path / "bad.tsv"
    bad.write_text("cell_id\tG\na\t0.2\n", encoding="utf-8")
    with pytest.raises(ValueError, match="integer"):
        io.read_dense_sc_table(bad, "S", "C")

    loom = tmp_path / "in.loom"
    with h5py.File(loom, "w") as f:
        f["row_attrs/Gene"] = [b"G"]
        f["col_attrs/CellID"] = [b"C"]
        f["matrix"] = [[4]]
    assert io.read_sample("read_loom", [loom], "S", "A").X.toarray().item() == 4


def test_series_members_and_bulk_traversal_guard(tmp_path):
    pytest.importorskip("anndata")
    p = tmp_path / "GSE1_RAW.tar"
    with tarfile.open(p, "w") as f:
        item = tarfile.TarInfo("GSM10_counts.csv")
        item.size = 1
        f.addfile(item, streams.BytesIO(b"a"))
    assert io.inspect_series_archive(p) == {"GSM10": ["GSM10_counts.csv"]}
    assert io.download(str(p) + "#member=GSM10_counts.csv", tmp_path).read_bytes() == b"a"
    with pytest.raises(ValueError, match="invalid archived sample member"):
        io.download(str(p) + "#member=../evil.csv", tmp_path)

    # GDC STAR per-sample read_bulk with traversal characters in sample ID stays inside data_dir
    star = tmp_path / "sample.rna_seq.augmented_star_gene_counts.tsv"
    star.write_text(
        "# gene-model: GENCODE v36\ngene_id\tgene_name\tunstranded\nN_unmapped\t\t99\nENSG0001.2\tTP53\t42\n",
        encoding="utf-8",
    )
    out = io.read_bulk(
        {
            "id": "tcga",
            "gse": "TCGA-TEST",
            "counts": {"source": "gdc_star"},
            "samples": [{"sample": "../../escape", "condition": "Tumor", "files": [str(star)]}],
        },
        tmp_path / "dl",
    )
    assert out.shape == (1, 1) and list(out.var_names) == ["TP53"] and out.X.item() == 42.0
    assert not (tmp_path / "_escape.tsv").exists()


def test_xenium_and_hd(tmp_path):
    pytest.importorskip("scanpy")
    h5py = pytest.importorskip("h5py")
    from scipy import sparse

    def matrix(path):
        mat = sparse.csc_matrix([[1, 2], [3, 5]])
        with h5py.File(path, "w") as f:
            g = f.create_group("matrix")
            for k in ("indptr", "indices", "data", "shape"):
                g[k] = getattr(mat, k)
            g["barcodes"] = [b"A", b"B"]
            for k, v in {
                "name": [b"G", b"Neg"],
                "id": [b"ID", b"NEG"],
                "genome": [b"x", b"x"],
                "feature_type": [b"Gene Expression", b"Negative Control Probe"],
            }.items():
                g["features/" + k] = v

    matrix(tmp_path / "cell_feature_matrix.h5")
    (tmp_path / "metrics_summary.csv").write_text("num_cells\n2\n", encoding="utf-8")
    (tmp_path / "gene_panel.csv").write_text("gene\nG\n", encoding="utf-8")
    pd.DataFrame({"cell_id": ["B", "A"], "x_centroid": [8, 3], "y_centroid": [1, 2]}).to_csv(
        tmp_path / "cells.csv.gz", index=False
    )
    assert geo.file_format("metrics_summary.csv") == "counts_table"
    assert geo.file_format("cells.csv.gz") == "xenium_cells"
    x = io.read_xenium(tmp_path, "x", "C")
    assert x.shape == (2, 1) and x.uns["control_probes"] == ["Neg"] and x.obsm["spatial"][0].tolist() == [3, 2]

    folder = tmp_path / "binned_outputs/square_008um"
    (folder / "spatial").mkdir(parents=True)
    matrix(folder / "filtered_feature_bc_matrix.h5")
    coord = pd.DataFrame(
        {"barcode": ["A", "B"], "pxl_col_in_fullres": [1, 3], "pxl_row_in_fullres": [2, 4]}
    )
    coord.to_csv(folder / "spatial/tissue_positions.csv", index=False)
    assert io.read_visium_hd(tmp_path, "S", "T").obsm["spatial"].tolist() == [[1, 2], [3, 4]]
    assert io.read_visium_hd(tmp_path, "S", "T", bin_size="auto").shape == (2, 1)
    pytest.importorskip("pyarrow")
    coord.to_parquet(folder / "spatial/tissue_positions.parquet")
    (folder / "spatial/tissue_positions.csv").unlink()
    assert io.read_visium_hd(tmp_path, "S", "T").shape == (2, 1)
    assert geo.reader_for(["10x_h5", "hd_positions"], "spatial") == "read_visium_hd"
