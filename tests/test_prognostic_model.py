"""bulk_prognostic_model: planted hazard genes (LASSO-Cox, risk groups, timeROC), nomogram, refusal, figure."""
import pytest

from bioflow import methods, rcall


def _need(pk=("glmnet", "survival", "timeROC")):
    if rcall.missing(list(pk)):
        pytest.skip(f"R packages missing: {pk}")


def test_prognostic_finds_planted_genes():
    _need()
    from bioflow import refdata
    a = refdata.pm_toy()
    out = methods.run("bulk_prognostic_model", a, None, genes=a.uns["_ref_genes"], parts={"nomogram": False})
    pm = out.uns["prognostic_model"]
    las = out.uns["pm_lasso"].set_index("gene")["coef"]
    assert las["G01"] > 0 and las["G02"] > 0 and las["G03"] < 0 and las["G04"] < 0   # planted directions
    assert pm["hr_high"] > 1 and pm["logrank_pvalue"] < 0.05
    roc = out.uns["pm_timeroc"]
    assert len(roc) == 3 and (roc["auc"] > 0.7).all()
    assert (roc["ci_low"] <= roc["auc"]).all() and (roc["auc"] <= roc["ci_high"]).all()
    assert set(out.uns["pm_risk"]["risk_group"]) == {"Low risk", "High risk"}


def test_prognostic_nomogram_with_covariate():
    _need(("glmnet", "survival", "rms"))
    from bioflow import refdata
    a = refdata.pm_toy()
    out = methods.run("bulk_prognostic_model", a, None, genes=a.uns["_ref_genes"], covariates=["age"],
                      parts={"timeroc": False}, times=[2, 5], cal_b=20)
    assert set(out.uns["pm_nomogram_points"]["variable"]) == {"risk_score", "age"}
    assert set(out.uns["pm_calibration"]["time"]) == {2.0, 5.0}
    assert 0.5 < out.uns["prognostic_model"]["c_index"] <= 1


def test_prognostic_refuses_few_events():
    from bioflow import refdata
    a = refdata.pm_toy(events=6)
    with pytest.raises(ValueError, match="events"):
        methods.run("bulk_prognostic_model", a, None, genes=a.uns["_ref_genes"])


def test_prognostic_figure(tmp_path):
    _need(("glmnet", "survival", "timeROC", "rms"))
    from bioflow import recipes_bulk, refdata
    from bioflow.project import init_project
    proj = init_project("pm", tmp_path)
    a = refdata.pm_toy()
    methods.run("bulk_prognostic_model", a, proj, dataset="toy", genes=a.uns["_ref_genes"], covariates=["age"],
                cal_b=20)
    out = recipes_bulk.bulk_prognostic_figure(proj, "toy")
    assert out.with_suffix(".png").exists()


def test_survival_figure(tmp_path):
    _need(("survival",))
    from bioflow import recipes_bulk, refdata
    from bioflow.project import init_project
    proj = init_project("sv", tmp_path)
    a = refdata.survival_lung_features()
    methods.run("survival_cox_km", a, proj, dataset="lung", time_col="time", event_col="event", group_col="sex",
                features=["age", "ph.karno"])
    assert recipes_bulk.bulk_survival_figure(proj, "lung").with_suffix(".png").exists()


def test_prognostic_constant_risk_and_out_of_range_time_and_hyphen_covariate():
    _need(("glmnet", "survival", "timeROC", "rms"))
    import numpy as np
    from bioflow import refdata
    a = refdata.pm_toy()
    a.obs["const_score"] = 0.0
    with pytest.raises(RuntimeError, match="constant"):
        methods.run("bulk_prognostic_model", a, None, score_col="const_score",
                    parts={"lasso_cox": False, "timeroc": False, "nomogram": True})
    a.obs["PD-L1"] = a.obs["age"].to_numpy()
    out = methods.run("bulk_prognostic_model", a, None, genes=a.uns["_ref_genes"][:6],
                      covariates=["PD-L1"], times=[1.0, 99999.0], cal_b=10,
                      parts={"lasso_cox": True, "timeroc": True, "nomogram": False})
    roc = out.uns["pm_timeroc"]
    assert len(roc) == 2 and np.isnan(roc["auc"].iloc[1])
    out2 = methods.run("bulk_prognostic_model", a, None, genes=a.uns["_ref_genes"][:6],
                       covariates=["PD-L1"], times=[2.0, 5.0], cal_b=10,
                       parts={"lasso_cox": True, "timeroc": False, "nomogram": True})
    assert "PD-L1" in set(out2.uns["pm_nomogram_points"]["variable"])
