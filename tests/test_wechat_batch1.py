"""Unit and integration tests for Batch 1 WeChat method cards."""
from __future__ import annotations

import pytest

from bioflow import bench, methods


def test_batch1_cards_validate():
    errs = methods.check_all()
    assert errs == {}, f"Card validation errors: {errs}"


def _assert_card_toy_trap(card_id: str) -> None:
    pytest.importorskip("anndata")
    pytest.importorskip("scipy")
    results = bench.run([card_id], tiers=("toy", "trap"), write=False)
    assert len(results) >= 2
    for r in results:
        if str(r.get("skipped", "")).startswith("missing R packages"):
            pytest.skip(f"{card_id}: {r['skipped']}")  # official R package not installed here (CI)
        assert not r.get("skipped"), f"Skipped {card_id}: {r.get('skipped')}"
        assert not r.get("error"), f"Errored {card_id}: {r.get('error')}"
        assert r["ok"], f"Failed {card_id} ({r['case']}): {r['metrics']}"


def test_sc_geneset_scoring():
    _assert_card_toy_trap("sc_geneset_scoring")


def test_sample_gsva_ssgsea():
    _assert_card_toy_trap("sample_gsva_ssgsea")


def test_geneset_camera_fry():
    _assert_card_toy_trap("geneset_camera_fry")


def test_spatial_svg_sparkx():
    _assert_card_toy_trap("spatial_svg_sparkx")


def test_spatial_niche_exclusion():
    _assert_card_toy_trap("spatial_niche_exclusion")


def test_cluster_purity_rogue():
    _assert_card_toy_trap("cluster_purity_rogue")


def test_subtype_consensus_ntp():
    _assert_card_toy_trap("subtype_consensus_ntp")


def test_project_outputs_written(tmp_path):
    pytest.importorskip("anndata")
    pytest.importorskip("scipy")
    from bioflow import project, rcall, toydata

    need = ["UCell", "AUCell", "SPARK"]
    if rcall.missing(need):
        pytest.skip(f"official R packages not installed: {rcall.missing(need)}")
    proj = project.init_project("batch1_outputs", tmp_path)
    sc = toydata.make_sc(cells_per_sample=60, n_background=120, seed=1)
    out_sc = methods.run(
        "sc_geneset_scoring",
        sc,
        proj,
        gene_sets={"Hep": toydata.CELL_TYPES["Hepatocyte"], "Kup": toydata.CELL_TYPES["Kupffer"]},
        method="both",
        group_key="true_cell_type",
    )
    assert "Hep_ucell" in out_sc.obs and "Hep_aucell" in out_sc.obs
    assert (proj / "results" / "tables" / "sc_geneset_scores_summary.csv").exists()
    assert (proj / "results" / "figures" / "plot_data" / "sc_geneset_scores.csv").exists()

    sp = toydata.make_spatial(n_rows=14, n_cols=14, n_background=60, seed=2)
    out_sp = methods.run("spatial_svg_sparkx", sp, proj)
    assert "sparkx_padj" in out_sp.var
    assert (proj / "results" / "tables" / "sparkx_svg.csv").exists()
