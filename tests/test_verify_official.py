"""bioflow verify-official: static call check, paradigm guard, runtime trace (reference gate: CI / on demand)."""
import os
import subprocess

import numpy as np
import pandas as pd
import pytest

from bioflow import methods, rcall, toydata
from bioflow import verify_official as vo


def test_declared_cards_pass_static_gate():
    """Every card with a verify.yaml calls what it declares and has no undeclared hand-rolled statistics."""
    cards = vo.declared_cards()
    assert {"bulk_deseq2", "bulk_edger_qlf", "limma_moderated_t", "gsea_prerank", "bulk_qc_filter"} <= set(cards)
    for r in vo.verify(cards, gates=("static",)):
        assert not r.errors, (r.card, [f.message for f in r.errors])


def test_unknown_paradigm_ids_are_not_declared():
    for cid in vo.declared_cards():
        assert set(vo.load_spec(cid).get("paradigm") or []) <= set(vo.paradigm_ids()), cid


def _fake_card(tmp_path, run_py, official_r=None, r_packages=("edgeR",)):
    d = tmp_path / "fake_card"
    d.mkdir()
    (d / "run.py").write_text(run_py, encoding="utf-8")
    if official_r:
        (d / "official.R").write_text(official_r, encoding="utf-8")
    return {"id": "fake_card", "_dir": d, "requires": {"r_packages": list(r_packages)}}


HANDROLLED = '''
import numpy as np
from scipy import stats
from bioflow import rcall

def my_bh(p):
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    return np.minimum.accumulate(q[::-1])[::-1]

def run(adata, project=None, **params):
    t, p = stats.ttest_ind(adata.X[:3], adata.X[3:])
    pv = 2 * stats.t.sf(np.abs(t), 4)
    rcall.call(None, {})
    return adata
'''


def test_static_gate_catches_handrolled_statistics(tmp_path):
    card = _fake_card(tmp_path, HANDROLLED,
                      "main <- function(inp, params) { library(edgeR); y <- DGEList(inp$c)\n"
                      "  p <- 2 * pt(-abs(inp$t), 3)  # by hand\n  list() }\n")
    spec = {"calls": {"r": ["edgeR::DGEList", "edgeR::glmQLFit"]}}
    fs = vo.static_check("fake_card", spec, card=card)
    errs = {f.message.split(":")[0] for f in fs if f.level == "error"}
    assert "scipy.stats.ttest_ind" in errs
    assert "scipy.stats.t.sf" in errs
    assert "numpy.minimum.accumulate" in errs
    assert "pt()" in errs
    assert any("my_bh" in f.message for f in fs if f.level == "error")
    assert any("edgeR::glmQLFit is declared but no R file calls it" in f.message for f in fs)
    assert any(f.message.startswith("edgeR::DGEList called") for f in fs)


def test_static_gate_allow_list_needs_a_reason(tmp_path):
    card = _fake_card(tmp_path, "from scipy import stats\n\ndef run(a, project=None):\n"
                                "    return stats.mannwhitneyu([1, 2], [3, 4])\n", r_packages=())
    spec = {"allow": [{"match": r"mannwhitneyu$", "reason": "the card's method is the Wilcoxon test itself"}]}
    fs = vo.static_check("fake_card", spec, card=card)
    assert not [f for f in fs if f.level == "error"]
    assert any(f.level == "allowed" and "Wilcoxon" in f.message for f in fs)


def test_r_call_parser_ignores_comments_and_strings():
    rc = vo.r_calls('library(edgeR)\n# glmQLFit(y)\nx <- "pt(1)"\nfit <- edgeR::glmQLFTest(f)\nk <- filterByExpr(y)\n')
    assert vo._r_has(rc, "edgeR::glmQLFTest") and vo._r_has(rc, "edgeR::filterByExpr")
    assert not vo._r_has(rc, "edgeR::glmQLFit") and "pt" not in rc["bare"]


def _bulk_with_counts(counts_fn):
    a = toydata.make_bulk(n_per_group=3, n_background=200)
    X = np.asarray(a.X, dtype=float)
    a.layers["counts"] = counts_fn(X)
    return a


def test_paradigm_refuses_normalized_values_for_deseq2():
    pytest.importorskip("pydeseq2")
    a = _bulk_with_counts(lambda X: X / X.sum(1, keepdims=True) * 1e6)  # CPM, not raw counts
    with pytest.raises(vo.ParadigmError, match="raw integer counts"):
        methods.run("bulk_deseq2", a, None, treated="IR", reference="Sham")


def test_paradigm_refuses_raw_counts_for_limma():
    a = toydata.make_bulk(n_per_group=3, n_background=200)
    a.X = np.asarray(a.X, dtype=float) * 0 + np.round(np.asarray(a.X, dtype=float)) + 2000
    with pytest.raises(vo.ParadigmError, match="log-scale"):
        methods.run("limma_moderated_t", a, None, treated="IR", reference="Sham")


def test_paradigm_warn_mode_does_not_stop(monkeypatch):
    monkeypatch.setenv("BIOFLOW_PARADIGM", "warn")
    a = _bulk_with_counts(lambda X: X / X.sum(1, keepdims=True) * 1e6)
    g = vo.guard(methods.get("bulk_deseq2"), a, {"treated": "IR", "reference": "Sham"})
    g.__enter__()
    g.__exit__(None, None, None)
    with pytest.warns(UserWarning, match="raw integer counts"):
        g._raise()


def test_padj_check_detects_non_bh():
    import anndata as ad
    p = np.array([0.001, 0.01, 0.02, 0.5, np.nan])
    from scipy.stats import false_discovery_control
    good = np.r_[false_discovery_control(p[:4]), np.nan]
    a = ad.AnnData(np.zeros((1, 1)))
    a.uns["bulk_de"] = pd.DataFrame({"gene": list("abcde"), "log2FoldChange": 1.0, "pvalue": p, "padj": good})
    assert vo._pc_padj_bh(None, a, {}, "bulk_de") == []
    assert vo._pc_de_table(None, a, {}, "bulk_de") == []
    a.uns["bulk_de"]["padj"] = np.r_[p[:4] * 2, np.nan]  # Bonferroni-ish, not BH
    assert vo._pc_padj_bh(None, a, {}, "bulk_de")[0][0] == "error"


def test_residual_df_warning():
    a = toydata.make_bulk(n_per_group=4, n_background=200)
    p = {"treated": "IR", "reference": "Sham", "covariates": (), "backend": "python"}
    assert vo._pc_residual_df(None, a, p) == []           # 8 samples, 2 coefficients
    a.obs["donor"] = [f"d{i % 4}" for i in range(a.n_obs)]
    assert vo._pc_residual_df(None, a, {**p, "covariates": ["donor"]})[0][0] == "warn"  # 8 - 5 = 3
    assert vo._pc_residual_df(None, a, {**p, "covariates": ["donor"], "backend": "r"}) == []


def test_python_trace_wraps_and_restores():
    import json as js
    orig = js.JSONEncoder.encode
    with vo.trace_calls({"calls": {"python": ["json.JSONEncoder.encode", "json.dumps"]}}) as rec:
        js.dumps({"a": 1})
        js.JSONEncoder().encode([1])
    assert {"json.dumps", "json.JSONEncoder.encode"} <= rec["called"]
    assert js.JSONEncoder.encode is orig


def test_r_trace_records_official_calls():
    if rcall.missing(["edgeR"]):
        pytest.skip("R edgeR not installed")
    fs, rec = vo.paradigm_check("bulk_edger_qlf")
    assert not [f for f in fs if f.level == "error"], fs
    assert {"edgeR::filterByExpr", "edgeR::glmQLFit", "edgeR::glmQLFTest"} <= set(rec["called"])
    assert rec["versions"].get("edgeR")


@pytest.mark.skipif(not os.environ.get("BIOFLOW_VERIFY_REFERENCE"), reason="downloads pasilla; CI reference job")
def test_reference_gate_edger_pasilla():
    if rcall.missing(["edgeR"]):
        pytest.skip("R edgeR not installed")
    fs = vo.reference_check("bulk_edger_qlf")
    assert not [f for f in fs if f.level == "error"], fs


def test_cli_coverage_and_hook(tmp_path, capsys):
    from bioflow.cli import main
    with pytest.raises(SystemExit) as e:
        main(["verify-official", "--coverage"])
    assert e.value.code == 0
    assert "bulk_deseq2" in capsys.readouterr().out
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    h = vo.install_hook(tmp_path)
    assert h.exists() and os.access(h, os.X_OK) and "verify-official --gate static" in h.read_text()
