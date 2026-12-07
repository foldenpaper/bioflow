"""Tests for NetBID2 sample-level hidden driver activity & differential activity card."""
from __future__ import annotations

import importlib.util
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest

from bioflow import bench, methods, rcall, rules
from bioflow.project import init_project

needs_netbid2 = pytest.mark.skipif(bool(rcall.missing(["NetBID2"])), reason="R package NetBID2 not installed")


def _load_netbid2_mod():
    p = Path(__file__).resolve().parent.parent / "methods" / "netbid2_driver_activity" / "run.py"
    spec = importlib.util.spec_from_file_location("test_netbid2_mod", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_netbid2_defaults_generic_and_rule_alternative():
    mod = _load_netbid2_mod()
    assert mod.DEFAULTS["treated"] is None
    assert mod.DEFAULTS["reference"] is None
    assert mod.DEFAULTS["network"] is None
    assert mod.DEFAULTS["tf_network"] is None
    assert mod.DEFAULTS["sig_network"] is None

    bulk_feats = {
        "modality": "bulk RNA-seq",
        "n_samples": 12,
        "min_reps": 6,
        "n_batches": 1,
        "batch_confounded": False,
        "organism": "Homo sapiens",
    }
    steps = {s["step"]: s for s in rules.choose(bulk_feats, "bulk_condition")}
    assert steps["activity"]["card"] == "tf_pathway_activity"
    alt_cards = [a["card"] for a in steps["activity"]["alternatives"]]
    assert "netbid2_driver_activity" in alt_cards

    # Single-cell condition should NOT offer bulk sample-level NetBID2 on cell-level objects
    sc_feats = {**bulk_feats, "modality": "scRNA-seq", "est_cells": 5000, "gpu": False}
    sc_steps = {s["step"]: s for s in rules.choose(sc_feats, "sc_condition")}
    sc_alts = [a["card"] for a in sc_steps["activity"]["alternatives"]]
    assert "netbid2_driver_activity" not in sc_alts


@needs_netbid2
def test_netbid2_planted_hidden_driver_and_exact_formula(tmp_path):
    """End-to-end test with SJARACNe TSV files, paired covariates, multi-omics Stouffer, and all es_methods."""
    mod = _load_netbid2_mod()
    proj = init_project("netbid2_e2e", tmp_path)

    rng = np.random.default_rng(42)
    n_pairs = 6
    samples = [f"P{i}_Ctrl" for i in range(n_pairs)] + [f"P{i}_Trt" for i in range(n_pairs)]
    patients = [f"P{i}" for i in range(n_pairs)] * 2
    conds = ["Control"] * n_pairs + ["Treated"] * n_pairs
    genes = ["MYC", "LCK", "BAD_CORR"] + [f"G{i}" for i in range(120)]

    # Include a strong patient baseline offset so paired covariate adjustment matters
    patient_offset = rng.normal(0.0, 2.5, size=(n_pairs, len(genes)))
    X = np.vstack([patient_offset, patient_offset]) + rng.normal(6.0, 0.25, size=(2 * n_pairs, len(genes)))
    trt = np.arange(n_pairs, 2 * n_pairs)

    # Hidden TF driver MYC: flat mRNA, +2.0 on 8 pos targets, -2.0 on 4 neg targets
    X[np.ix_(trt, np.arange(3, 11))] += 2.0
    X[np.ix_(trt, np.arange(11, 15))] -= 2.0
    # Canonical SIG driver LCK: mRNA +2.2 AND 8 pos targets +2.0
    X[trt, 1] += 2.2
    X[np.ix_(trt, np.arange(20, 28))] += 2.0
    # Discordant SIG driver BAD_CORR: mRNA -2.0 while positive targets shift +2.0
    X[trt, 2] -= 2.0
    X[np.ix_(trt, np.arange(30, 38))] += 2.0

    # Write authentic SJARACNe consensus_network_ncol_.txt files (testing source.symbol auto-detection too)
    tf_tsv = tmp_path / "tf_consensus_network_ncol_.txt"
    tf_rows = [
        {"source": "ENSG_MYC", "target": f"ENSG_G{i}", "source.symbol": "MYC", "target.symbol": f"G{i}",
         "MI": 0.65, "pearson": 0.80, "spearman": 0.82, "rho": 0.5, "p-value": 1e-6}
        for i in range(8)
    ] + [
        {"source": "ENSG_MYC", "target": f"ENSG_G{i}", "source.symbol": "MYC", "target.symbol": f"G{i}",
         "MI": 0.55, "pearson": -0.75, "spearman": -0.78, "rho": -0.4, "p-value": 1e-5}
        for i in range(8, 12)
    ] + [
        {"source": "ENSG_NULL", "target": f"ENSG_G{i}", "source.symbol": "NULL1", "target.symbol": f"G{i}",
         "MI": 0.40, "pearson": 0.5, "spearman": 0.5 if i % 2 == 0 else -0.5, "rho": 0.2, "p-value": 1e-3}
        for i in range(50, 60)
    ]
    pd.DataFrame(tf_rows).to_csv(tf_tsv, sep="\t", index=False)

    sig_tsv = tmp_path / "sig_consensus_network_ncol_.txt"
    sig_rows = [
        {"source": "LCK", "target": f"G{i}", "source.symbol": "LCK", "target.symbol": f"G{i}",
         "MI": 0.60, "spearman": 0.80, "p-value": 1e-6}
        for i in range(17, 25)
    ] + [
        {"source": "BAD_CORR", "target": f"G{i}", "source.symbol": "BAD_CORR", "target.symbol": f"G{i}",
         "MI": 0.58, "spearman": 0.77, "p-value": 1e-6}
        for i in range(27, 35)
    ] + [
        {"source": "NULL2", "target": f"G{i}", "source.symbol": "NULL2", "target.symbol": f"G{i}",
         "MI": 0.40, "spearman": 0.5 if i % 2 == 0 else -0.5, "p-value": 1e-3}
        for i in range(70, 80)
    ]
    pd.DataFrame(sig_rows).to_csv(sig_tsv, sep="\t", index=False)

    obs = pd.DataFrame({"sample": samples, "condition": conds, "pair_patient": patients}, index=samples)
    a = ad.AnnData(X=X, obs=obs, var=pd.DataFrame(index=genes))
    a.layers["log_cpm"] = X.copy()

    # Second omics layer DA table (e.g. proteomics) to test combineDE Stouffer integration
    prot_da = pd.DataFrame({
        "driver": ["MYC_TF", "LCK_SIG", "NULL1_TF", "NULL2_SIG"],
        "da_diff": [0.35, 0.40, 0.01, -0.02],
        "pvalue": [1e-5, 2e-4, 0.85, 0.72],
    })

    out = methods.run(
        "netbid2_driver_activity",
        a,
        proj,
        treated="Treated",
        reference="Control",
        covariates=["pair_patient"],
        tf_network=tf_tsv,
        sig_network=sig_tsv,
        extra_da={"proteomics": prot_da},
    )

    da = out.uns["netbid2_da"].set_index("driver")
    assert da.loc["MYC_TF", "driver_class"] == "hidden_driver"
    assert da.loc["MYC_TF", "padj"] < 1e-3 and da.loc["MYC_TF", "z_score"] > 3.0
    assert da.loc["LCK_SIG", "driver_class"] == "canonical_driver"
    assert da.loc["LCK_SIG", "padj"] < 1e-3
    assert da.loc["BAD_CORR_SIG", "driver_class"] == "discordant_driver"
    assert da.loc["NULL1_TF", "driver_class"] == "not_significant"
    assert da.loc["NULL2_SIG", "driver_class"] == "not_significant"
    assert "~pair_patient + condition" in da.loc["MYC_TF", "design"]

    # Network QC + files written + plot_data written
    qc = out.uns["netbid2_network_qc"]
    assert qc["n_tf"] == 2 and qc["n_sig"] == 3
    assert (proj / "results/tables/netbid2_da.csv").exists()
    assert (proj / "results/tables/netbid2_activity.csv").exists()
    assert (proj / "results/tables/netbid2_network_qc.csv").exists()
    assert (proj / "results/tables/netbid2_combined_da.csv").exists()
    assert (proj / "results/figures/plot_data/netbid2_da.csv").exists()
    assert (proj / "results/figures/plot_data/netbid2_hidden_drivers.csv").exists()

    # Combined Stouffer Z should strengthen concordant MYC_TF and stay null on NULL1_TF
    comb = out.uns["netbid2_combined_da"].set_index("driver")
    assert comb.loc["MYC_TF", "padj"] < 1e-6
    assert comb.loc["MYC_TF", "direction_concordance"] == 1.0
    assert comb.loc["NULL1_TF", "padj"] >= 0.05

    # All 4 es_methods (weightedmean, mean, absmean, maxmean) run through NetBID2::cal.Activity; missing values,
    # which NetBID2's do.std cannot take, are refused instead of silently misaligned
    net_all = mod.load_interactome(a.var_names, tf_network=tf_tsv, sig_network=sig_tsv)
    for es_m in ("weightedmean", "mean", "absmean", "maxmean"):
        act_df, _ = mod.calculate_activity(X, a.var_names, a.obs_names, net_all, es_method=es_m)
        assert act_df.shape == (len(samples), 5)
        assert np.isfinite(act_df.to_numpy()).all()
    X_nan = X.copy()
    X_nan[0, 3] = np.nan
    with pytest.raises(ValueError, match="missing values"):
        mod.calculate_activity(X_nan, a.var_names, a.obs_names, net_all)


@needs_netbid2
def test_netbid2_benchmarks_pass():
    cases = bench.run(["netbid2_driver_activity"], tiers=("toy", "trap"), write=False, log=lambda *_: None)
    assert len(cases) == 4
    for c in cases:
        assert c["ok"], c


def test_netbid2_registered_in_catalog_and_draft():
    from bioflow import draft

    card = methods.get("netbid2_driver_activity")
    assert card["slot"] == "11_enrichment"
    assert card["status"] == "verified"
    assert card["default"] is False
    assert "bulk" in card["modalities"] and "proteomics" in card["modalities"]
    assert "netbid2_driver_activity" in draft.METHOD_TEXT
    assert methods.check_all() == {}
