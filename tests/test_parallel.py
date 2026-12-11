"""Multi-core: worker counts, and results that do not depend on them (R parts skipped without R)."""
import numpy as np
import pandas as pd
import pytest

from bioflow import methods


def test_default_n_cpus_rules(monkeypatch):
    monkeypatch.delenv("BIOFLOW_N_CPUS", raising=False)
    monkeypatch.setattr(methods, "available_cpus", lambda: 16)
    assert methods.default_n_cpus(3) == 3                      # explicit request wins
    assert methods.default_n_cpus(n_features=50) == 1          # tiny input stays serial
    assert methods.default_n_cpus(n_features=20000) == 15      # every core but one
    assert methods.default_n_cpus(n_features=20000, cap=8) == 8
    monkeypatch.setattr(methods, "available_cpus", lambda: 4)
    assert methods.default_n_cpus() == 4                       # small machines keep all cores
    monkeypatch.setenv("BIOFLOW_N_CPUS", "6")
    assert methods.default_n_cpus(n_features=50) == 6          # the environment overrides the heuristic


def test_available_cpus_positive():
    assert methods.available_cpus() >= 1


def _fgsea(n_cpus):
    import anndata as ad
    rng = np.random.default_rng(7)
    genes = [f"G{i}" for i in range(3000)]
    stat = rng.normal(size=3000)
    sets = {f"S{i}": genes[i * 20:i * 20 + 20] for i in range(120)}
    for i in range(6):
        stat[i * 20:i * 20 + 20] += 1.5
    a = ad.AnnData(X=np.zeros((2, len(genes))))
    a.uns["bulk_de"] = pd.DataFrame({"gene": genes, "stat": stat})
    a = methods.run("gsea_prerank", a, gene_sets=sets, tmin=5, seed=1, n_cpus=n_cpus, curves=False)
    return a.uns["gsea"].set_index("set").sort_index()


def test_fgsea_same_result_on_one_and_many_cores():
    from bioflow import rcall
    if rcall.missing(["fgsea", "BiocParallel"]):
        pytest.skip("R fgsea not installed")
    one, many = _fgsea(1), _fgsea(4)
    assert np.allclose(one["score"], many["score"])
    assert np.allclose(one["pvalue"], many["pvalue"], rtol=1e-6)
    assert (one.loc[[f"S{i}" for i in range(6)], "padj"] < 0.05).all()


def test_parts_enabled_rules():
    card = methods.get("bulk_qc_filter")
    ids = [x["id"] for x in methods.parts(card)]
    assert {"depth", "filter", "pca", "correlation", "rpca_outlier", "mito"} <= set(ids)
    default = methods.parts_enabled(card)
    assert "rpca_outlier" not in default and "pca" in default
    assert "rpca_outlier" in methods.parts_enabled(card, {"rpca_outlier": True})
    assert "pca" not in methods.parts_enabled(card, {"pca": False})
    assert set(methods.parts_enabled(card, ["mito"])) == {"depth", "filter", "mito"}  # required parts stay
    with pytest.raises(ValueError):
        methods.parts_enabled(card, {"no_such_part": True})


def test_bulk_qc_parts_call_official_packages():
    from bioflow import rcall, toydata
    if rcall.missing(["edgeR", "DESeq2", "rrcov", "scuttle"]):
        pytest.skip("R packages for bulk_qc_filter not installed")
    a = toydata.make_bulk(n_per_group=4, outlier=True, seed=2)
    a.var_names = ["MT-CO1"] + list(a.var_names[1:])
    r = methods.run("bulk_qc_filter", a, parts={"rpca_outlier": True})
    assert "robust PCA outlier" in r.obs.loc["Sham_1", "qc_flag"]
    assert (r.obs["mito_percent"] >= 0).all() and r.obs["mito_percent"].max() > 0
    assert set(r.uns["bulk_qc"]["versions"]) >= {"rrcov", "scuttle"}
    assert r.obs["heatmap_order"].sort_values().tolist() == list(range(r.n_obs))
    off = methods.run("bulk_qc_filter", a, parts={"mito": False, "rpca_outlier": False})
    assert "mito_percent" not in off.obs and "".join(off.obs["qc_flag"]) == ""


def test_bulk_qc_mito_from_chromosome():
    from bioflow import rcall, toydata
    if rcall.missing(["edgeR", "DESeq2", "rrcov", "scuttle"]):
        pytest.skip("R packages for bulk_qc_filter not installed")
    a = toydata.make_bulk(n_per_group=4, seed=2)
    a.var["chromosome"] = ["MT"] * 3 + ["1"] * (a.n_vars - 3)  # Ensembl-style ids carry no MT- prefix
    r = methods.run("bulk_qc_filter", a, parts={"rpca_outlier": False})
    X = np.asarray(a.X, dtype=float)
    mt = np.arange(a.n_vars) < 3
    mt |= a.var_names.str.upper().str.startswith("MT-")  # symbol rule still applies
    expect = 100 * X[:, mt].sum(1) / X.sum(1)
    assert np.allclose(r.obs["mito_percent"].to_numpy(), expect)
