from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from bioflow import enrich, methods


def test_metabolite_aliases_stereochemistry_and_dedup_ora():
    pytest.importorskip("anndata")
    import anndata as ad

    m = pd.DataFrame({"alias": ["HMDB1"], "canonical": ["Pyruvate"]})
    assert enrich.normalize_metabolite_names(
        ["L-Lactic acid [M-H]-", "HMDB1", "D-Pyruvic acid sodium salt", "(+)-Citric acid [2M+H]+"], m
    ) == ["lactate", "pyruvate", "pyruvate", "citrate"]

    # Multi-adduct metabolomics ORA deduplicates canonical metabolites keeping the strongest hit
    a = ad.AnnData(np.empty((0, 0)))
    a.uns["de"] = pd.DataFrame(
        {
            "gene": [
                "L-Lactic acid [M-H]-",
                "Lactic acid [M+Na]+",
                "Pyruvic acid",
                "Citric acid",
                "Succinic acid",
                "M1",
                "M2",
                "M3",
                "M4",
                "M5",
            ],
            "log2FoldChange": [2.1, 0.2, 1.8, 1.5, 0.1, -0.1, 0.2, -0.2, 0.05, -0.05],
            "padj": [0.001, 0.80, 0.002, 0.004, 0.60, 0.9, 0.9, 0.9, 0.9, 0.9],
            "pvalue": [0.0001, 0.50, 0.0002, 0.0005, 0.40, 0.8, 0.8, 0.8, 0.8, 0.8],
        }
    )
    methods.run(
        "ora_hypergeom",
        a,
        modality="metabolomics",
        sets={"TCA_Glycolysis": ["Lactate", "Pyruvate", "Citrate", "Succinate"]},
        min_size=3,
    )
    ora = a.uns["ora"]
    # no significant down hit, so enricher returns only the up row
    assert len(ora) == 1 and ora.iloc[0]["direction"] == "up"
    assert ora.iloc[0]["overlap"] == 3 and ora.iloc[0]["set_size"] == 4


def test_resource_pins_bioflow_cache_and_explodes_complexes(tmp_path, monkeypatch):
    dc = pytest.importorskip("decoupler")
    monkeypatch.setenv("BIOFLOW_CACHE", str(tmp_path))
    monkeypatch.setattr(
        dc.op,
        "resource",
        lambda name, organism: pd.DataFrame(
            {"geneset": ["GOBP_X", "GOBP_X", "GOMF_Y", None], "genesymbol": ["A", "COMPLEX:B_C", "D", "E"]}
        ),
    )
    frame = enrich.to_net("go_bp")
    monkeypatch.setattr(dc.op, "resource", lambda *a, **k: pytest.fail("unexpected network"))
    assert frame.to_dict("records") == [
        {"source": "GOBP_X", "target": "A"},
        {"source": "GOBP_X", "target": "B"},
        {"source": "GOBP_X", "target": "C"},
    ]
    pd.testing.assert_frame_equal(frame, enrich.to_net("go_bp"))


def test_msigdb_library_cache_offline_load_search_and_to_net(tmp_path, monkeypatch):
    monkeypatch.setenv("BIOFLOW_CACHE", str(tmp_path / "bioflow_cache"))
    cache_dir = tmp_path / "_library" / "_msigdb_cache"
    cache_dir.mkdir(parents=True)

    pd.DataFrame([
        {"collection": "H", "subcollection": "", "geneset": "HALLMARK_HYPOXIA", "genesymbol": "VEGFA"},
        {"collection": "H", "subcollection": "", "geneset": "HALLMARK_HYPOXIA", "genesymbol": "HIF1A"},
        {"collection": "C6", "subcollection": "", "geneset": "CORDENONSI_YAP_CONSERVED_SIGNATURE", "genesymbol": "YAP1"},
        {"collection": "C6", "subcollection": "", "geneset": "CORDENONSI_YAP_CONSERVED_SIGNATURE", "genesymbol": "CCN2"},
    ]).to_csv(cache_dir / "msigdb_human.tsv.gz", sep="\t", index=False, compression="gzip")

    pd.DataFrame([
        {"collection": "M5", "subcollection": "GO:BP", "geneset": "GOBP_HIPPO_SIGNALING", "genesymbol": "Yap1"},
        {"collection": "M5", "subcollection": "GO:BP", "geneset": "GOBP_HIPPO_SIGNALING", "genesymbol": "Lats1"},
    ]).to_csv(cache_dir / "msigdb_mouse.tsv.gz", sep="\t", index=False, compression="gzip")

    hs = enrich.load_msigdb("human", collection="C6", base=tmp_path)
    assert set(hs["genesymbol"]) == {"YAP1", "CCN2"}

    hits = enrich.search_msigdb("YAP|HIPPO", "human", base=tmp_path)
    assert hits["geneset"].tolist() == ["CORDENONSI_YAP_CONSERVED_SIGNATURE"]
    assert int(hits.iloc[0]["n_genes"]) == 2

    net_h = enrich.to_net("hallmark", organism="human", base=tmp_path)
    assert set(net_h["source"]) == {"HALLMARK_HYPOXIA"} and set(net_h["target"]) == {"VEGFA", "HIF1A"}

    net_m = enrich.to_net("go_bp", organism="mouse", base=tmp_path)
    assert set(net_m["source"]) == {"GOBP_HIPPO_SIGNALING"} and set(net_m["target"]) == {"Yap1", "Lats1"}
