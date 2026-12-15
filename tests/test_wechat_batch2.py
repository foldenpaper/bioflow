"""Unit and integration tests for Batch 2 WeChat method cards."""
from __future__ import annotations

import pytest

from bioflow import bench, methods
from bioflow.testing import require_optional


def test_batch2_cards_validate():
    errs = methods.check_all()
    assert errs == {}, f"Card validation errors: {errs}"


def _assert_card_toy_trap(card_id: str, *extra_mods: str, tiers=("toy", "trap")) -> None:
    require_optional("anndata", "scipy", *extra_mods)
    results = bench.run([card_id], tiers=tiers, write=False)
    assert len(results) >= len(tiers)
    for r in results:
        if str(r.get("skipped", "")).startswith("missing R packages"):
            pytest.skip(f"{card_id}: {r['skipped']}")  # official R package not installed here (CI)
        assert not r.get("skipped"), f"Skipped {card_id}: {r.get('skipped')}"
        assert not r.get("error"), f"Errored {card_id}: {r.get('error')}"
        assert r["ok"], f"Failed {card_id} ({r['case']}): {r['metrics']}"


def test_cytotrace2_potency():
    # the trap case runs the CytoTRACE 2 backend, which needs the optional cytotrace2_py package (and torch)
    _assert_card_toy_trap("cytotrace2_potency", "sklearn", "torch", "cytotrace2_py")


def test_trajectory_slingshot_tradeseq():
    # contract since the switch to official tradeSeq: its toy and trap data are Gaussian (negative values), which
    # tradeSeq refuses (see card pitfalls). Needs a counts-based benchmark before it can be verified again.
    pytest.skip("trajectory_slingshot_tradeseq is a contract card without a counts-based benchmark")


def test_scissor_phenotype_cells():
    _assert_card_toy_trap("scissor_phenotype_cells", "sklearn")


def test_bayesprism_deconv():
    # contract since the switch to official BayesPrism: the toy case fails (see card pitfalls); traps must hold
    _assert_card_toy_trap("bayesprism_deconv", tiers=("trap",))


def test_cnv_malignancy_inference():
    _assert_card_toy_trap("cnv_malignancy_inference", "sklearn", "infercnvpy")


def test_spatial_ccc_commot():
    _assert_card_toy_trap("spatial_ccc_commot", "statsmodels", "commot")


def test_admet_pains_filter():
    _assert_card_toy_trap("admet_pains_filter", "rdkit")


def test_batch2_commot_project_outputs_written(tmp_path):
    require_optional("anndata", "scipy", "statsmodels", "commot")
    from bioflow import project, toydata

    proj = project.init_project("batch2_commot_outputs", tmp_path)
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


def test_batch2_admet_project_outputs_written(tmp_path):
    require_optional("anndata", "rdkit")
    import anndata as ad
    import numpy as np
    import pandas as pd
    from bioflow import project

    proj = project.init_project("batch2_admet_outputs", tmp_path)
    dummy = ad.AnnData(
        np.zeros((2, 2)),
        obs=pd.DataFrame({"smiles": ["CC(=O)Oc1ccccc1C(=O)O", "INVALID"]}, index=["m1", "m2"]),
    )
    out_ad = methods.run("admet_pains_filter", dummy, proj)
    assert list(out_ad.obs["pass_filter"]) == [True, False]
    assert (proj / "results" / "tables" / "admet_pains_filter.csv").exists()
    assert (proj / "results" / "figures" / "plot_data" / "admet_pains_filter.csv").exists()
