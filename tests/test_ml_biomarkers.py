"""bulk_ml_biomarkers: planted markers (LASSO, random forest, ROC), refusal of too few samples, figure."""
import pytest

from bioflow import methods, rcall


def _need(pk=("glmnet", "randomForest", "pROC")):
    if rcall.missing(list(pk)):
        pytest.skip(f"R packages missing: {pk}")


def test_ml_finds_planted_markers():
    _need()
    from bioflow import refdata
    a = refdata.ml_toy()
    out = methods.run("bulk_ml_biomarkers", a, None, genes=a.uns["_ref_genes"])
    truth = set(a.var_names[a.var["truth"].to_numpy()])
    sel = out.uns["ml_selected"]
    assert truth <= set(sel.loc[sel["method"] == "lasso", "gene"])        # every planted marker kept by LASSO
    assert truth <= set(out.uns["ml_biomarkers"]["consensus"])             # and in the consensus
    roc = out.uns["ml_roc"].set_index("gene")
    assert (roc.loc[sorted(truth), "auc"] > 0.8).all()
    assert (roc["ci_low"] <= roc["auc"]).all() and (roc["auc"] <= roc["ci_high"]).all()
    assert set(out.uns["ml_biomarkers"]["parts"]) == {"lasso", "rf", "roc"}   # svm_rfe off by default


def test_ml_roc_only_takes_the_given_genes():
    _need(("pROC",))
    from bioflow import refdata
    a = refdata.ml_toy()
    out = methods.run("bulk_ml_biomarkers", a, None, genes=["G01", "G30"],
                      parts={"lasso": False, "rf": False, "roc": True})
    assert list(out.uns["ml_roc"]["gene"]) == ["G01", "G30"]
    assert out.uns["ml_selected"].empty


def test_ml_refuses_fewer_than_5_per_group():
    from bioflow import refdata
    a = refdata.ml_toy(n_per_group=4)
    with pytest.raises(ValueError, match="samples per group"):
        methods.run("bulk_ml_biomarkers", a, None, genes=a.uns["_ref_genes"])


def test_ml_figure(tmp_path):
    _need()
    from bioflow import recipes_bulk, refdata
    from bioflow.project import init_project
    proj = init_project("ml", tmp_path)
    a = refdata.ml_toy()
    methods.run("bulk_ml_biomarkers", a, proj, dataset="toy", genes=a.uns["_ref_genes"])
    out = recipes_bulk.bulk_ml_figure(proj, "toy")
    assert out.with_suffix(".png").exists()


def test_ml_svm_rfe_and_two_gene_edge_case():
    _need(("caret", "kernlab", "pROC"))
    from bioflow import refdata
    a = refdata.ml_toy()
    out = methods.run("bulk_ml_biomarkers", a, None, genes=["G01", "G02"],
                      parts={"lasso": False, "rf": False, "svm_rfe": True, "roc": True}, nfolds=5)
    assert set(out.uns["ml_selected"]["method"]) == {"svm_rfe"}
    assert len(out.uns["ml_biomarkers"]["consensus"]) >= 1


def test_ml_candidates_from_dict_de_table():
    _need(("glmnet",))
    import pandas as pd
    from bioflow import refdata
    a = refdata.ml_toy()
    a.uns["bulk_de"] = {
        "B_vs_A": pd.DataFrame({"gene": ["G01", "G02", "G03"], "padj": [1e-4, 1e-3, 1e-2],
                                "log2FoldChange": [2.0, 1.8, -1.5]})
    }
    out = methods.run("bulk_ml_biomarkers", a, None,
                      parts={"lasso": True, "rf": False, "roc": False})
    assert out.uns["ml_biomarkers"]["n_candidates"] == 3
