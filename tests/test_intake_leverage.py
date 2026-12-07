"""Tests for P0-1: 5+20 template placeholders, 2D GEO scientific leverage, and plan advisories."""
from __future__ import annotations

from pathlib import Path

import pandas as pd

from bioflow import geo, plan


OBSERVATIONAL_BULK_SOFT = """^SERIES = GSE101
!Series_title = Liver transcriptome in ischemic vs sham mice
!Series_summary = Bulk RNA-seq comparison of sham and model mouse liver.
!Series_overall_design = Three sham and three model mice at one endpoint.
^SAMPLE = GSM1
!Sample_title = Sham_1 RNA-seq
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = condition: sham
!Sample_supplementary_file_1 = ftp://x/GSM1_counts.tsv.gz
^SAMPLE = GSM2
!Sample_title = Sham_2 RNA-seq
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = condition: sham
!Sample_supplementary_file_1 = ftp://x/GSM2_counts.tsv.gz
^SAMPLE = GSM3
!Sample_title = Sham_3 RNA-seq
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = condition: sham
!Sample_supplementary_file_1 = ftp://x/GSM3_counts.tsv.gz
^SAMPLE = GSM4
!Sample_title = Model_1 RNA-seq
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = condition: model
!Sample_supplementary_file_1 = ftp://x/GSM4_counts.tsv.gz
^SAMPLE = GSM5
!Sample_title = Model_2 RNA-seq
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = condition: model
!Sample_supplementary_file_1 = ftp://x/GSM5_counts.tsv.gz
^SAMPLE = GSM6
!Sample_title = Model_3 RNA-seq
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = condition: model
!Sample_supplementary_file_1 = ftp://x/GSM6_counts.tsv.gz
"""

HIGH_LEVERAGE_SOFT = """^SERIES = GSE202
!Series_title = Longitudinal knockout single-cell and Visium spatial atlas of liver repair
!Series_summary = Timecourse profiling across 0h, 6h, 24h and 7d in WT vs Nlrp3 knockout mice.
!Series_overall_design = Multi-batch longitudinal scRNA-seq and Visium spatial zonation profiling.
^SAMPLE = GSM11
!Sample_title = WT_0h_1 single-cell RNA-seq library
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = genotype: WT
!Sample_characteristics_ch1 = time: 0h
!Sample_characteristics_ch1 = batch: B1
!Sample_supplementary_file_1 = ftp://x/GSM11_filtered_feature_bc_matrix.h5
^SAMPLE = GSM12
!Sample_title = WT_6h_1 single-cell RNA-seq library
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = genotype: WT
!Sample_characteristics_ch1 = time: 6h
!Sample_characteristics_ch1 = batch: B2
!Sample_supplementary_file_1 = ftp://x/GSM12_filtered_feature_bc_matrix.h5
^SAMPLE = GSM13
!Sample_title = KO_24h_1 single-cell RNA-seq library
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = genotype: knockout
!Sample_characteristics_ch1 = time: 24h
!Sample_characteristics_ch1 = batch: B1
!Sample_supplementary_file_1 = ftp://x/GSM13_filtered_feature_bc_matrix.h5
^SAMPLE = GSM14
!Sample_title = KO_7d_1 single-cell RNA-seq library
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = genotype: knockout
!Sample_characteristics_ch1 = time: 7d
!Sample_characteristics_ch1 = batch: B2
!Sample_supplementary_file_1 = ftp://x/GSM14_filtered_feature_bc_matrix.h5
^SAMPLE = GSM15
!Sample_title = Visium_WT_24h
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = genotype: WT
!Sample_characteristics_ch1 = time: 24h
!Sample_supplementary_file_1 = ftp://x/GSM15_filtered_feature_bc_matrix.h5
"""


def test_plain_observational_bulk_is_validation_clean():
    p = geo.profile("GSE101", organism="Mus musculus", text=OBSERVATIONAL_BULK_SOFT, ncbi=False)
    g = p.groups["bulk RNA-seq"]
    assert g["score"] == 100
    assert g["leverage_score"] == 0
    assert g["leverage_tags"] == []
    assert g["quadrant"] == "validation_clean"


def test_longitudinal_ko_multimodal_high_leverage():
    p = geo.profile("GSE202", organism="Mus musculus", text=HIGH_LEVERAGE_SOFT, ncbi=False)
    sc_g = p.groups["scRNA-seq"]
    assert set(sc_g["leverage_tags"]) >= {"timecourse", "perturbation", "multimodal_paired", "spatial_structure"}
    assert sc_g["leverage_score"] >= 80
    assert sc_g["score"] >= 70
    assert sc_g["quadrant"] == "primary_high_leverage"
    sp_g = p.groups["spatial"]
    assert sp_g["score"] < 70 and sp_g["leverage_score"] >= 80
    assert sp_g["quadrant"] == "high_leverage_needs_prep"
    rep_md = geo.report(p)
    assert "| leverage |" in rep_md and "timecourse" in rep_md


def test_geo_report_compatible_without_leverage_keys():
    df = pd.DataFrame([{"gsm": "GSM1", "sample": "S1", "condition": "Ctrl", "batch": "", "reader": "table", "files": []}])
    prof = geo.Profile(
        gse="PXD0001",
        title="Legacy repo profile",
        summary="",
        design="",
        organism="Homo sapiens",
        pubmed_ids=[],
        series_files=[],
        samples=df,
        groups={
            "proteomics": {
                "n_samples": 4,
                "condition_key": "condition",
                "batch_key": None,
                "factors": {},
                "replicates": {"Ctrl": 2, "Trt": 2},
                "readiness": "ready",
                "readers": ["table"],
                "score": 90,
                "why": ["ready"],
                "_df": df,
            }
        },
    )
    txt = geo.report(prof)
    assert "| proteomics | 4 |" in txt and "| 90 | - |" in txt


def test_plan_advisories_and_legacy_safety():
    assert plan.advisories({"topic": "legacy", "datasets": []}) == []

    risky = {
        "topic": "IRI",
        "datasets": [{"id": "GSE101_bulk", "leverage_tags": []}],
        "design": {
            "objective_tier": "tier_a",
            "cognitive_dims": [],
            "genesis_papers": ["p1", "p2", "p3", "p4", "p5", "p6"],
        },
    }
    adv = plan.advisories(risky)
    assert any("mechanical_scan_risk" in a for a in adv)
    assert any("ideal_to_feasible" in a for a in adv)
    assert any("<= 5" in a for a in adv)

    bad_dim = {
        "design": {
            "objective_tier": "unknown_tier",
            "cognitive_dims": ["not_a_dim"],
        }
    }
    adv2 = plan.advisories(bad_dim)
    assert any("objective_tier" in a for a in adv2)
    assert any("not_a_dim" in a for a in adv2)

    good = {
        "datasets": [{"id": "GSE202_scRNA", "leverage_tags": ["timecourse"]}],
        "design": {
            "objective_tier": "tier_a",
            "cognitive_dims": ["lagrangian_time", "spatial_geometry"],
            "ideal_to_feasible": "Ideal paired spatial+KO -> public scRNA+Visium + KO bulk.",
            "genesis_papers": ["p1", "p2", "p3"],
        },
    }
    assert plan.advisories(good) == []


def test_plan_template_keeps_all_placeholders():
    tpl_path = Path(__file__).resolve().parent.parent / "bioflow" / "templates" / "plan.md"
    txt = tpl_path.read_text(encoding="utf-8")
    for ph in ("{{TOPIC}}", "{{DATE}}", "{{QUERY}}", "{{REVIEWS}}", "{{RECENT}}",
               "{{DATASETS}}", "{{N_DATASETS}}", "{{OFF_TOPIC}}"):
        assert ph in txt
    assert "Genesis (<=5)" in txt
    assert "Ideal-to-feasible downgrade" in txt
