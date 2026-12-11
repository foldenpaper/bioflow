"""bulk_wgcna: WGCNA's own simulation (planted modules, known trait links), refusal of too few samples, figure."""
import pytest

from bioflow import methods, rcall


def _need():
    if rcall.missing(["WGCNA"]):
        pytest.skip("R package WGCNA not installed")


def test_wgcna_recovers_planted_modules_and_trait_links():
    _need()
    import pandas as pd
    from bioflow import refdata
    a = refdata.wgcna_simulated()
    out = methods.run("bulk_wgcna", a, None, gs_trait="condition_high")
    g = out.uns["wgcna_genes"]
    tab = pd.crosstab(pd.Series(a.var["truth"].to_numpy()), g["color"].to_numpy()).drop(columns="grey", errors="ignore")
    planted = ["turquoise", "blue", "brown", "yellow", "green"]
    best = {m: tab.loc[m].idxmax() for m in planted}
    assert len(set(best.values())) == 5                       # five planted modules, five distinct found modules
    mt = out.uns["wgcna_module_trait"].set_index("module")["cor"].drop("MEgrey")
    assert mt.idxmax() == "ME" + best["green"] and mt.idxmin() == "ME" + best["brown"]
    assert out.uns["wgcna_membership"]["is_hub"].any()
    assert set(out.uns["wgcna"]["parts"]) == {"modules", "traits", "membership"}


def test_wgcna_refuses_fewer_than_15_samples():
    from bioflow import refdata
    a = refdata.wgcna_simulated()[:10].copy() if not rcall.missing(["WGCNA"]) else None
    if a is None:
        pytest.skip("R package WGCNA not installed")
    with pytest.raises(ValueError, match="samples"):
        methods.run("bulk_wgcna", a, None)


def test_wgcna_figure(tmp_path):
    _need()
    from bioflow import recipes_bulk, refdata
    from bioflow.project import init_project
    proj = init_project("wg", tmp_path)
    a = refdata.wgcna_simulated()
    methods.run("bulk_wgcna", a, proj, dataset="sim", gs_trait="condition_high")
    out = recipes_bulk.bulk_wgcna_figure(proj, "sim")
    assert out.with_suffix(".png").exists()
