"""Unit and integration tests for Batch 2 WeChat method cards."""
from __future__ import annotations

import pytest

from bioflow import bench, methods


def test_batch2_cards_validate():
    errs = methods.check_all()
    assert errs == {}, f"Card validation errors: {errs}"


def _assert_card_toy_trap(card_id: str, *extra_mods: str) -> None:
    pytest.importorskip("anndata")
    pytest.importorskip("scipy")
    for mod in extra_mods:
        pytest.importorskip(mod)
    results = bench.run([card_id], tiers=("toy", "trap"), write=False)
    assert len(results) >= 2
    for r in results:
        assert not r.get("skipped"), f"Skipped {card_id}: {r.get('skipped')}"
        assert not r.get("error"), f"Errored {card_id}: {r.get('error')}"
        assert r["ok"], f"Failed {card_id} ({r['case']}): {r['metrics']}"


def test_cytotrace2_potency():
    # the trap case runs the CytoTRACE 2 backend, which needs the optional cytotrace2_py package (and torch)
    _assert_card_toy_trap("cytotrace2_potency", "sklearn", "torch", "cytotrace2_py")


def test_trajectory_slingshot_tradeseq():
    _assert_card_toy_trap("trajectory_slingshot_tradeseq", "statsmodels", "sklearn", "patsy")


def test_scissor_phenotype_cells():
    _assert_card_toy_trap("scissor_phenotype_cells", "sklearn")


def test_bayesprism_deconv():
    _assert_card_toy_trap("bayesprism_deconv")


def test_cnv_malignancy_inference():
    _assert_card_toy_trap("cnv_malignancy_inference", "sklearn")


def test_spatial_ccc_commot():
    _assert_card_toy_trap("spatial_ccc_commot", "statsmodels")


def test_admet_pains_filter():
    pytest.importorskip("rdkit")
    _assert_card_toy_trap("admet_pains_filter")


def test_batch2_project_outputs_written(tmp_path):
    pytest.importorskip("anndata")
    pytest.importorskip("scipy")
    pytest.importorskip("rdkit")
    import numpy as np
    import pandas as pd
    from bioflow import project, toydata

    proj = project.init_project("batch2_outputs", tmp_path)
    sp = toydata.make_spatial(n_rows=10, n_cols=10, n_background=20, seed=1)
    out_sp = methods.run(
        "spatial_ccc_commot",
        sp,
        proj,
        lr_pairs=[("Alb", "Glul")],
        dis_thr=2.5,
        n_perm=10,
    )
    assert "commot_sender" in out_sp.obsm
    assert (proj / "results" / "tables" / "spatial_ccc_commot.csv").exists()
    assert (proj / "results" / "figures" / "plot_data" / "spatial_ccc_commot.csv").exists()

    import anndata as ad
    dummy = ad.AnnData(np.zeros((2, 2)), obs=pd.DataFrame({"smiles": ["CC(=O)Oc1ccccc1C(=O)O", "INVALID"]}, index=["m1", "m2"]))
    out_ad = methods.run("admet_pains_filter", dummy, proj)
    assert list(out_ad.obs["pass_filter"]) == [True, False]
    assert (proj / "results" / "tables" / "admet_pains_filter.csv").exists()
    assert (proj / "results" / "figures" / "plot_data" / "admet_pains_filter.csv").exists()
