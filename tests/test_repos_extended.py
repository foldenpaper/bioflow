from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from bioflow import bench_cases, methods, repos


def test_biostudies_and_gdc_nulls_and_aliquots():
    record = {
        "section": {
            "attributes": [{"name": "Title", "value": "bulk RNA-seq"}],
            "files": [{"path": "a_counts.tsv"}],
        }
    }
    sheet = (
        "Source Name\tCharacteristics[organism]\tFactor Value[treatment]\tDerived Array Data File\n"
        "../../S1\thuman\tControl\ta_counts.tsv\n"
    )
    p = repos.biostudies_profile(
        "E-MTAB-1",
        record=record,
        info={"ftpLink": "ftp://example.org/archive"},
        sdrf_text=sheet,
    )
    assert p.groups["bulk RNA-seq"]["readiness"] == "ready"
    sample_id = p.samples.iloc[0]["sample"]
    assert ".." not in sample_id and "/" not in sample_id

    # GDC with null demographic/follow_ups and two aliquots for P-A (deduplicated deterministically)
    hits = [
        {
            "file_id": "f2",
            "associated_entities": [{"entity_submitter_id": "P-A-02"}],
            "cases": [
                {
                    "submitter_id": "P",
                    "samples": [
                        {"submitter_id": "P-A", "sample_type": "Tumor"},
                        {"submitter_id": "P-B", "sample_type": "Normal"},
                    ],
                    "demographic": None,
                    "diagnoses": [{"days_to_last_follow_up": 70}],
                    "follow_ups": None,
                }
            ],
        },
        {
            "file_id": "f1",
            "associated_entities": [{"entity_submitter_id": "P-A-01"}],
            "cases": [
                {
                    "submitter_id": "P",
                    "samples": [{"submitter_id": "P-A", "sample_type": "Tumor"}],
                    "demographic": {"vital_status": "Alive"},
                    "diagnoses": [{"days_to_last_follow_up": 70}],
                }
            ],
        },
    ]
    group = repos.gdc_tcga_profile("TCGA-X", hits=hits).groups["bulk RNA-seq"]
    assert group["_df"]["sample"].tolist() == ["P-A"]
    assert group["_df"]["files"].iloc[0] == ["https://api.gdc.cancer.gov/data/f1"]
    assert group["aliquot_duplicates_dropped"] == 1


def test_ksea_official(tmp_path):
    pytest.importorskip("anndata")
    pytest.importorskip("scipy")
    import anndata as ad
    from scipy import stats

    from bioflow import rcall

    if rcall.missing(["KSEAapp"]):
        pytest.skip("R package KSEAapp not installed")

    res = bench_cases.phospho_ksea_planted({}, tmp_path, {})
    assert res == {"hit": 1.0, "exact_formula": 1.0}
    assert bench_cases.phospho_ksea_reversed({}, tmp_path, {}) == {"reversed": 1.0}
    assert bench_cases.phospho_ksea_mismatch({}, tmp_path, {}) == {"refused": 1.0}

    # Verify fallback to 'gene' column (from limma_moderated_t) + the Wiredja formula as KSEAapp computes it
    vals = np.array([2.5, 2.1, 1.9, -0.2, 0.1, -0.1, 0.05, -0.15])
    sites = ["AKT1_S473-p", "GSK3B:Ser9", "FOXO1-T24", "MAPK1_T185", "MAPK1_Y187", "RPS6_S235", "MTOR_S2448", "BAD_S136"]
    a = ad.AnnData(np.empty((0, 0)))
    a.uns["de"] = pd.DataFrame({"gene": sites, "log2FoldChange": vals, "n_samples_treated": 3, "n_samples_reference": 3})
    methods.run("phospho_ksea", a, network={"AKT1": ["akt1_s473", "GSK3B_S9", "FOXO1_Thr24"]})
    row = a.uns["ksea"].iloc[0]
    exp_z = (vals[:3].mean() - vals.mean()) * np.sqrt(3) / vals.std(ddof=1)
    exp_p = stats.norm.sf(abs(exp_z))  # KSEAapp: pnorm(-|z|)
    assert np.isclose(row["score"], exp_z, rtol=1e-12)
    assert np.isclose(row["pvalue"], exp_p, rtol=1e-12)
    assert row["n_substrates"] == 3
