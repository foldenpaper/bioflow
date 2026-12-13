"""Benchmarks for method cards (bioflow.bench): rules, coverage, scoring and the failure paths."""
import json
import shutil
import warnings

import pytest

from bioflow import bench, bench_cases, methods

warnings.filterwarnings("ignore")


def test_rules_parse_and_hold():
    assert bench.holds(0.96, ">= 0.95") and not bench.holds(0.94, ">= 0.95")
    assert bench.holds(0.0, "== 0") and bench.holds(0.004, "<= 0.01") and not bench.holds(None, ">= 0")
    with pytest.raises(ValueError):
        bench.parse_rule("about 0.9")


def test_every_verified_card_has_a_valid_benchmark():
    assert methods.check_all() == {}
    for c in methods.load_cards():
        assert bench.check_card(c) == [], c["id"]
        if c["status"] == "verified":
            assert bench.cases_of(c), f"{c['id']} is verified but has no benchmark case"
    used = {s["case"] for c in methods.load_cards() for s in bench.cases_of(c)}
    assert used <= set(bench_cases.REGISTRY)
    tiers = {s["tier"] for c in methods.load_cards() for s in bench.cases_of(c)}
    assert {"toy", "trap"} <= tiers


def test_fast_cards_pass_their_benchmark():
    pytest.importorskip("pydeseq2")
    pytest.importorskip("decoupler")
    res = bench.run(["bulk_qc_filter", "bulk_deseq2", "prot_qc_normalize", "limma_moderated_t"],
                    write=False, log=lambda *_: None)
    assert res and all(r["ok"] for r in res), [bench.line(r) for r in res if not r["ok"]]
    null = next(r for r in res if r["case"] == "bulk_null")
    assert null["tier"] == "trap" and null["metrics"]["false_positive_share"]["value"] <= 0.01


def test_trap_catches_a_fixed_mt_cap(tmp_path):
    """The mt-rich trap must tell the data-driven cap from a fixed 8 % cap (GSE347015 lesson)."""
    pytest.importorskip("scanpy")
    fixed = bench_cases.REGISTRY["sc_qc_mt_rich_tissue"]["fn"]({"max_pct_mt": 8.0}, tmp_path, {})
    auto = bench_cases.REGISTRY["sc_qc_mt_rich_tissue"]["fn"]({}, tmp_path, {})
    assert fixed["good_cells_kept"] < 0.2 and auto["good_cells_kept"] > 0.85


@pytest.fixture
def fake_card(tmp_path, monkeypatch):
    """A copy of a default card in a temp folder, with a case that fails and one that crashes."""
    src = methods.get("bulk_qc_filter")
    d = tmp_path / "bulk_qc_filter"
    shutil.copytree(src["_dir"], d)
    (d / "scores.json").unlink(missing_ok=True)

    def always_low(params, workdir, cache):
        return {"score": 0.5}

    def crashes(params, workdir, cache):
        raise RuntimeError("boom")

    monkeypatch.setitem(bench_cases.REGISTRY, "t_low", {"fn": always_low, "packages": (), "doc": ""})
    monkeypatch.setitem(bench_cases.REGISTRY, "t_crash", {"fn": crashes, "packages": ("no_such_pkg_x",), "doc": ""})
    card = {**src, "_dir": d, "benchmark": [
        {"case": "t_low", "tier": "toy", "pass": {"score": ">= 0.9"}},
        {"case": "t_crash", "tier": "trap", "pass": {"x": "== 1"}}]}
    return card


def test_failing_case_is_recorded_and_blocks_a_default_card(fake_card, tmp_path):
    card = fake_card
    assert bench.summary(card)["grade"] == "untested"
    r_low = bench.run_case(card, card["benchmark"][0], tmp_path, {})
    r_crash = bench.run_case(card, card["benchmark"][1], tmp_path, {})
    assert not r_low["ok"] and r_low["metrics"]["score"] == {"value": 0.5, "rule": ">= 0.9", "ok": False}
    assert r_crash["skipped"].startswith("missing packages")  # skipped, not failed
    bench.save(card, [r_low, r_crash], "2026-11-30T10:00:00+08:00")
    s = bench.summary(card)
    assert s["grade"] == "fail" and s["failed"] == ["t_low"] and s["date"] == "2026-11-30"
    data = json.loads((card["_dir"] / "scores.json").read_text(encoding="utf-8"))
    assert data["history"][0]["cases"] == {"t_low": "fail", "t_crash": "skipped"}
    errs = methods.validate(card)
    assert any("failed its latest benchmark" in e for e in errs)
    assert "FAILED t_low" in bench.short(card)


def test_crash_becomes_a_failed_result(fake_card, tmp_path, monkeypatch):
    monkeypatch.setitem(bench_cases.REGISTRY["t_crash"], "packages", ())
    r = bench.run_case(fake_card, fake_card["benchmark"][1], tmp_path, {})
    assert not r["ok"] and r["error"] == "RuntimeError: boom"


def test_unknown_case_and_bad_rule_are_reported():
    card = {**methods.get("bulk_qc_filter"), "benchmark": [
        {"case": "nope", "tier": "toy", "pass": {"a": ">= 1"}},
        {"case": "bulk_outlier_sample", "tier": "weekly", "pass": {"a": "high"}}]}
    errs = bench.check_card(card)
    assert any("unknown case" in e for e in errs) and any("tier must be" in e for e in errs)
    assert any("bad rule" in e for e in errs)


def test_plan_steps_and_knowledge_page_show_scores(tmp_path):
    from bioflow import knowledge, rules
    f = {"modality": "bulk RNA-seq", "n_samples": 8, "min_reps": 4, "n_batches": 1, "batch_confounded": False,
         "est_cells": 0, "gpu": False, "organism": "mus musculus"}
    steps = rules.choose(f, "bulk_condition")
    de = next(s for s in steps if s["card"] == "bulk_deseq2")
    assert de["benchmark"].startswith("benchmark ")
    idx = knowledge.index(tmp_path)
    b = next(c for c in idx["cards"] if c["id"] == "pseudobulk_deseq2")["bench"]
    assert b["total"] == 6
    d = knowledge.method(tmp_path, "pseudobulk_deseq2")["benchmark"]
    assert d["card"] == "pseudobulk_deseq2" and {c["tier"] for c in d["cases"]} == {"toy", "trap"}


def test_cli_list(capsys):
    from bioflow.cli import main
    main(["bench", "--list"])
    out = capsys.readouterr().out
    assert "pseudobulk_deseq2" in out and "toy+trap" in out


def test_public_cache_integrity(tmp_path, monkeypatch):
    import hashlib
    from pathlib import Path
    import requests
    import pytest
    from unittest.mock import MagicMock
    from bioflow.bench_cases import _fetch_public_bench

    monkeypatch.setenv("BIOFLOW_CACHE", str(tmp_path))
    response = MagicMock()
    response.__enter__.return_value = response
    response.iter_content.return_value = [b"public", b"-table"]
    get = MagicMock(return_value=response)
    monkeypatch.setattr(requests, "get", get)
    checksum = hashlib.sha256(b"public-table").hexdigest()
    path = _fetch_public_bench("table", "https://example.invalid/table", checksum)
    assert get.call_args.kwargs["headers"]["User-Agent"].startswith("BioFlow/")
    assert _fetch_public_bench("table", "https://example.invalid/table", checksum) == path
    assert get.call_count == 1
    path.write_bytes(b"corrupt")
    response.iter_content.return_value = [b"bad"]
    with pytest.raises(ValueError, match="SHA-256"):
        _fetch_public_bench("table", "https://example.invalid/table", checksum)
    assert path.read_bytes() == b"corrupt"  # rejected downloads never replace an existing file
    assert not [p for p in path.parent.iterdir() if p != path and p.suffix != ".lock"]


def test_only_explicit_public_tier_runs_public_fixture(fake_card, monkeypatch):
    fake_card["benchmark"][0]["tier"] = "public"
    monkeypatch.setattr(methods, "get", lambda name: fake_card)
    assert not bench.run([fake_card["id"]], tiers=["toy"], write=False)
    (result,) = bench.run([fake_card["id"]], tiers=["public"], write=False)
    assert result["tier"] == "public" and result["case"] == "t_low"
    assert not result["ok"] and not result["error"]


def test_new_default_card_benchmarks():
    """Harmony and PAGA/DPT pass their planted-truth cases; Scrublet and LIANA failed theirs and are not defaults."""
    sc = pytest.importorskip("scanpy")
    if not hasattr(sc.pp, "harmony_integrate"):
        pytest.importorskip("harmonypy")
    res = bench.run(["harmony_integration", "paga_dpt_trajectory"], write=False, log=lambda *_: None)
    assert len(res) == 5 and all(r["ok"] for r in res), [bench.line(r) for r in res if not r["ok"]]
    for card in ("doublet_scrublet", "liana_consensus_ccc", "cell2location_deconvolution"):
        assert not methods.get(card).get("default"), card
