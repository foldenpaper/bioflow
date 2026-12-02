"""GEO profiling, plan drafting and checks on a synthetic SOFT record (no network)."""
import yaml

from bioflow import geo, plan

SOFT = """^SERIES = GSE1
!Series_title = Toy liver injury study
!Series_pubmed_id = 123
!Series_supplementary_file = ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSEnnn/GSE1/suppl/GSE1_RAW.tar
^SAMPLE = GSM1
!Sample_title = Ctrl_1 single-cell RNA-seq library
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = treatment: vehicle
!Sample_characteristics_ch1 = batch: batch: B1
!Sample_supplementary_file_1 = ftp://x/GSM1_ctrl1_feature_bc_matrix.tar.gz
!Sample_relation = SRA: https://www.ncbi.nlm.nih.gov/sra?term=SRX1
^SAMPLE = GSM2
!Sample_title = Ctrl_2 single-cell RNA-seq library
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = treatment: vehicle
!Sample_characteristics_ch1 = batch: batch: B1
!Sample_supplementary_file_1 = ftp://x/GSM2_barcodes.tsv.gz
!Sample_supplementary_file_2 = ftp://x/GSM2_features.tsv.gz
!Sample_supplementary_file_3 = ftp://x/GSM2_matrix.mtx.gz
^SAMPLE = GSM3
!Sample_title = CCl4_1 single-cell RNA-seq library
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = treatment: carbon tetrachloride (4 weeks)
!Sample_characteristics_ch1 = batch: batch: B1
!Sample_supplementary_file_1 = ftp://x/GSM3_filtered_feature_bc_matrix.h5
^SAMPLE = GSM4
!Sample_title = CCl4_2 single-cell RNA-seq library
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = treatment: carbon tetrachloride (4 weeks)
!Sample_characteristics_ch1 = batch: batch: B2
!Sample_supplementary_file_1 = NONE
!Sample_relation = SRA: https://www.ncbi.nlm.nih.gov/sra?term=SRX4
^SAMPLE = GSM5
!Sample_title = Spatial_Ctrl_1
!Sample_organism_ch1 = Mus musculus
!Sample_characteristics_ch1 = treatment: vehicle
!Sample_supplementary_file_1 = ftp://x/GSM5_filtered_feature_bc_matrix.h5
!Sample_supplementary_file_2 = ftp://x/GSM5_spatial.tar.gz
"""


def test_profile_design_formats_and_score():
    p = geo.profile("GSE1", organism="Mus musculus", text=SOFT)
    assert set(p.groups) == {"scRNA-seq", "spatial"}
    g = p.groups["scRNA-seq"]
    assert g["condition_key"] == "treatment" and g["batch_key"] == "batch"
    df = g["_df"].set_index("gsm")
    assert df.loc["GSM1", "reader"] == "read_10x_mtx"
    assert df.loc["GSM2", "reader"] == "read_10x_mtx"  # loose triplet
    assert df.loc["GSM3", "reader"] == "read_10x_h5"
    assert df.loc["GSM4", "reader"] == ""
    assert g["readiness"] == "partial"
    assert g["replicates"] == {"vehicle": 2, "carbon tetrachloride (4 weeks)": 1}
    assert p.groups["spatial"]["readers"] == ["read_visium"]
    assert df.loc["GSM1", "files"][0].startswith("https://")
    assert p.samples.set_index("gsm").loc["GSM1", "characteristics"]["batch"] == "B1"


def test_short_labels_and_reference():
    assert geo.short_label("sham operation") == "Sham"
    assert geo.short_label("ischemia-reperfusion injury (60min)") == "IRI"
    assert geo.short_label("wild-type") == "WT"
    assert geo.short_label("LPS") == "LPS"
    assert geo.guess_reference(["vehicle", "carbon tetrachloride"]) == "vehicle"
    assert geo.guess_reference(["drug A", "drug B"]) is None


def test_plan_draft_and_check(tmp_path):
    prof = geo.profile("GSE1", organism="Mus musculus", text=SOFT)
    plan.draft(tmp_path, ["GSE1"], organism="Mus musculus", profiles={"GSE1": prof})
    from bioflow import decisions
    assert decisions.find(tmp_path, "GSE1_scRNA:method:de")["level"] == "auto"
    p = plan.load(tmp_path)
    ids = [d["id"] for d in p["datasets"]]
    assert ids == ["GSE1_scRNA", "GSE1_spatial"]
    sc_ = p["datasets"][0]
    assert sc_["contrast"] == {"key": "condition", "reference": "Vehicle", "treated": "CT"}
    assert [e["gsm"] for e in sc_["excluded"]] == ["GSM4"]
    steps = {st["step"]: st for st in sc_["steps"]}
    assert steps["integration"]["card"] is None  # all readable samples are batch B1
    assert steps["de"]["card"] is None and "descriptive" in steps["de"]["why"]  # 1 treated replicate
    assert p["datasets"][1]["params"]["signature_from"] == "GSE1_scRNA"
    bad = plan.check(p)
    assert any("not 'approved'" in b for b in bad)
    assert any("annotation.markers" in b for b in bad)
    assert not any("only 1 replicate" in b for b in bad)
    # filling markers and approving leaves only the real design problem (1 treated replicate)
    sc_["params"]["annotation"]["markers"] = {"CellA": ["Gene1", "Gene2"]}
    next(st for st in sc_["steps"] if st["step"] == "de")["card"] = "pseudobulk_deseq2"  # flagged
    p["datasets"][1]["params"]["domains"]["markers"] = {"A": ["X", "Y"]}
    p["status"] = "approved"
    (tmp_path / "plan.yaml").write_text(yaml.safe_dump(p), encoding="utf-8")
    left = plan.check(plan.load(tmp_path))
    assert any(b.startswith("GSE1_scRNA: only 1 replicate") for b in left)
    assert all("replicate" in b or b.startswith("GSE1_spatial: contrast") for b in left)
    # re-drafting keeps the edited block
    plan.draft(tmp_path, ["GSE1"], profiles={"GSE1": prof})
    assert plan.load(tmp_path)["datasets"][0]["params"]["annotation"]["markers"] == {"CellA": ["Gene1", "Gene2"]}


def test_mixed_series_repeated_characteristics_rat():
    soft = SOFT.replace("Mus musculus", "Rattus norvegicus").replace(
        "!Sample_characteristics_ch1 = batch: batch: B1",
        "!Sample_characteristics_ch1 = tissue: liver\n!Sample_characteristics_ch1 = batch: batch: B1",
    )
    p = geo.profile("GSE1", organism="Rattus norvegicus", text=soft)
    assert set(p.groups) == {"scRNA-seq", "spatial"}
    assert p.samples.iloc[0]["characteristics"]["tissue"] == "liver"


def test_draft_identifies_confounding_in_readable_samples(tmp_path):
    before, after = SOFT.split("^SAMPLE = GSM3")
    soft = before + "^SAMPLE = GSM3" + after.replace("batch: batch: B1", "batch: batch: B2")
    profile = geo.profile("GSE1", organism="Mus musculus", text=soft)
    plan.draft(tmp_path, ["GSE1"], profiles={"GSE1": profile})
    dataset = plan.load(tmp_path)["datasets"][0]
    assert dataset["features"]["batch_confounded"]
    integration = next(step for step in dataset["steps"] if step["step"] == "integration")
    assert integration["card"] is None


def test_composition_rules_use_replicate_count():
    from bioflow import rules

    for n in (1, 2, 3):
        rows = [{"sample": f"{group}{i}", "condition": group} for group in ("A", "B") for i in range(n)]
        steps = rules.choose(rules.features(rows, "scRNA-seq", organism="human"), "sc_condition")
        assert rules.card_for(steps, "composition") == ("composition_clr_limma" if n == 3 else None)
        assert bool(rules.card_for(steps, "activity")) == (n == 3)

