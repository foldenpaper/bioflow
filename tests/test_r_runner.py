"""R cards (language: r): run.R gets the matrix, obs, var and params; its tables, obs columns and uns come back."""
import json

import numpy as np
import pandas as pd
import pytest

from bioflow import methods

RUN_R = r'''
run <- function(X, obs, var, params) {
  g <- obs[[params$group_key]]
  means <- sapply(split(seq_len(nrow(X)), g), function(i) Matrix::colMeans(X[i, , drop = FALSE]))
  tab <- data.frame(gene = colnames(X), means, check.names = FALSE)
  list(tables = list(group_means = tab),
       obs = data.frame(total = Matrix::rowSums(X), row.names = rownames(X)),
       uns = list(n_groups = length(unique(g)), shift = params$shift))
}
'''


@pytest.fixture
def card(tmp_path):
    if not methods.rscript_bin():
        pytest.skip("Rscript not installed")
    d = tmp_path / "r_group_means"
    d.mkdir()
    (d / "run.R").write_text(RUN_R)
    c = {"id": "r_group_means", "language": "r", "status": "contract", "_dir": d, "requires": {}}
    if methods.check_r(c):
        pytest.skip("R packages Matrix/jsonlite missing")
    return c


def test_r_card_round_trip(card, tmp_path):
    ad = pytest.importorskip("anndata")
    X = np.array([[1, 0, 3], [3, 2, 1], [10, 0, 0], [20, 4, 2]], dtype=float)
    a = ad.AnnData(X=X, obs=pd.DataFrame({"g": ["A", "A", "B", "B"]}, index=[f"c{i}" for i in range(4)]),
                   var=pd.DataFrame(index=["G1", "G2", "G3"]))
    proj = tmp_path / "proj"
    out = methods.run_r(card, a, project=proj, group_key="g", shift=2)
    tab = pd.read_csv(proj / "results/tables/group_means.csv")
    assert list(tab["gene"]) == ["G1", "G2", "G3"]
    assert tab["A"].tolist() == [2.0, 1.0, 2.0] and tab["B"].tolist() == [15.0, 2.0, 1.0]
    assert out.obs["total"].tolist() == [4.0, 6.0, 10.0, 26.0]
    u = out.uns["r_group_means"]
    assert u["n_groups"] == 2 and u["shift"] == 2 and u["r_version"].startswith("R ")


def test_r_error_is_reported(card, tmp_path):
    ad = pytest.importorskip("anndata")
    (card["_dir"] / "run.R").write_text("run <- function(X, obs, var, params) stop('planted failure')\n")
    a = ad.AnnData(X=np.ones((2, 2)))
    with pytest.raises(RuntimeError, match="planted failure"):
        methods.run_r(card, a)


def test_missing_rscript_is_a_clear_error(monkeypatch, tmp_path):
    monkeypatch.setenv("BIOFLOW_RSCRIPT", "")
    monkeypatch.setattr(methods, "rscript_bin", lambda: None)
    assert "Rscript not found" in methods.check_r({"id": "x", "_dir": tmp_path})[0]
