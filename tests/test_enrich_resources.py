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
    assert len(ora) == 2 and ora.iloc[0]["direction"] == "up"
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
