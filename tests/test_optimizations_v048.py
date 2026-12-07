"""Tests for v0.48.0 compute/TPU routing, contract checks, gene/ortholog harmonization,
ORA effect sizes, universe gates, synonym memory recall, figure geometric QA, and 4 new method cards.
"""
from __future__ import annotations

import importlib.util
from pathlib import Path
import subprocess
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import yaml

from bioflow import bench_cases, conclusions, enrich, figures, gate, genes, memory, methods, rules, synthesis
from bioflow.project import init_project


def _load_card_py(card_id: str):
    p = Path(__file__).resolve().parent.parent / "methods" / card_id / "run.py"
    spec = importlib.util.spec_from_file_location(f"v048_{card_id}", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_accelerator_routing_and_plan_scoped_uv_install(monkeypatch):
    monkeypatch.setenv("BIOFLOW_ACCELERATOR", "tpu")
    assert methods.detect_accelerator() == "tpu"

    sc_plan = {
        "datasets": [{
            "id": "D_sc",
            "recipe": "sc_condition",
            "modality": "scRNA-seq",
            "steps": [
                {"step": "qc", "card": "qc_mad_filtering"},
                {"step": "integration", "card": "scvi_integration"},
            ],
        }],
    }
    spec_tpu = methods.plan_install_spec(sc_plan, accel="tpu")
    assert "sc" in spec_tpu["extras"]
    assert "spatial" not in spec_tpu["extras"]
    assert "scvi-tools[tpu]" in spec_tpu["packages"]
    assert "cell2location" not in spec_tpu["packages"]

    bulk_plan = {
        "datasets": [{
            "id": "D_bulk",
            "recipe": "bulk_condition",
            "modality": "bulk RNA-seq",
            "steps": [{"step": "de", "card": "bulk_edger_qlf"}],
        }],
    }
    cmd = methods.colab_install_command("/content/bioflow_src", bulk_plan, accel="tpu")
    assert "uv pip install --system" in cmd
    assert "inmoose" in cmd
    assert "cell2location" not in cmd

    # Rules distinguish TPU (supported by scVI with torch_xla) vs CUDA requirement for cell2location
    f_tpu = rules.features(
        [{"condition": "A", "batch": "b1"}, {"condition": "B", "batch": "b1"},
         {"condition": "A", "batch": "b2"}, {"condition": "B", "batch": "b2"},
         {"condition": "A", "batch": "b3"}, {"condition": "B", "batch": "b3"}],
        "scRNA-seq",
        est_cells=60_000,
        accel="tpu",
    )
    steps_tpu = {s["step"]: s for s in rules.choose(f_tpu, "sc_condition")}
    assert steps_tpu["integration"]["card"] == "scvi_integration"
    assert "TPU" in steps_tpu["integration"]["why"]


def test_check_requires_enforces_normalized_gpu_and_packages(monkeypatch):
    ad = pytest.importorskip("anndata")
    raw_counts = ad.AnnData(
        X=np.array([[0.0, 45.0, 120.0], [15.0, 0.0, 88.0]], dtype=np.float32),
        obs=pd.DataFrame({"sample": ["S1", "S1"]}, index=["c1", "c2"]),
        var=pd.DataFrame(index=["G1", "G2", "G3"]),
    )
    ct_card = methods.get("celltypist_reference_annotation")
    errs = methods.check_requires(ct_card, raw_counts)
    assert any("log1p_1e4" in e for e in errs)

    monkeypatch.setenv("BIOFLOW_ACCELERATOR", "tpu")
    c2l_card = methods.get("cell2location_deconvolution")
    env_errs = methods.check_requires(c2l_card, raw_counts, check_env=True)
    assert any("CUDA GPU" in e for e in env_errs)


def test_gene_harmonization_orthologs_ora_effect_size_and_synthesis_auto(tmp_path):
    ad = pytest.importorskip("anndata")
    pytest.importorskip("statsmodels")

    # 1. Non-homonymous human <-> mouse orthologs & HGNC retired aliases
    net = pd.DataFrame({
        "source": ["P53_PATHWAY"] * 5,
        "target": ["TP53", "TP53BP1", "CTGF", "MARCH1", "CXCL8"],
    })
    mouse_genes = ["Trp53", "Trp53bp1", "Ccn2", "Marchf1", "Cxcl2"]
    mapped = enrich.match_case(net, mouse_genes)
    targets = set(mapped["target"])
    assert {"Trp53", "Trp53bp1", "Ccn2", "Marchf1"} <= targets
    # Human-only CXCL8 has no 1:1 mouse ortholog and must NOT map onto Cxcl2
    assert "Cxcl2" not in targets

    # Ensembl version stripping
    assert genes.strip_ensembl_version("ENSG00000141510.18") == "ENSG00000141510"

    # 2. ORA fold_enrichment, odds_ratio, n_background, and Jaccard deduplication
    de_df = pd.DataFrame({
        "gene": [f"Hit{i}" for i in range(6)] + [f"Bg{i}" for i in range(94)],
        "log2FoldChange": [2.0] * 6 + [0.1] * 94,
        "pvalue": [1e-5] * 6 + [0.8] * 94,
        "padj": [1e-4] * 6 + [0.9] * 94,
    })
    obj = ad.AnnData(np.empty((0, 0)))
    obj.uns["de"] = de_df
    sets = {
        "Pathway_Main": ["Hit0", "Hit1", "Hit2", "Hit3", "Bg0"],
        "Pathway_NearDup": ["Hit0", "Hit1", "Hit2", "Hit3", "Bg0"],
        "Pathway_Other": ["Bg10", "Bg11", "Bg12", "Bg13"],
    }
    methods.run("ora_hypergeom", obj, sets=sets, deduplicate_jaccard=0.8)
    ora = obj.uns["ora"]
    up_rows = ora[ora["direction"] == "up"]
    # Near-duplicate pathway collapsed into Pathway_Main
    assert len(up_rows) == 2
    top = up_rows.iloc[0]
    assert top["n_background"] == 100
    assert top["fold_enrichment"] > 10.0
    assert top["odds_ratio"] > 20.0
    assert "Pathway_NearDup" in str(top["collapsed_sets"])

    # 3. Conclusions resolve HGNC alias (PD-L1 -> CD274) and mouse ortholog (TP53 -> Trp53)
    proj_c = tmp_path / "conc_proj"
    for ds_name, g_sym in (("HumanCohort", "CD274"), ("MouseCohort", "Cd274")):
        td = proj_c / "results" / "tables" / ds_name
        td.mkdir(parents=True)
        pd.DataFrame([{"gene": g_sym, "log2FoldChange": 1.8, "padj": 1e-4}]).to_csv(td / "de.csv", index=False)
    conclusions.add(proj_c, "PD-L1 rises across cohorts", ["PD-L1"], "up")
    c_res = conclusions.check(proj_c)
    assert c_res["cards"][0]["level"] == "strong"

    # 4. Cross-species synthesis with orthologs='auto' (Trp53 -> TP53)
    proj_s = init_project("cross_syn", tmp_path)
    blocks = []
    for ds_id, org, g_list in (
        ("MouseCoh", "Mus musculus", ["Trp53", "Hmox1", "Cxcl2"]),
        ("HumanCoh", "Homo sapiens", ["TP53", "HMOX1", "CXCL2"]),
    ):
        td = proj_s / "results" / "tables" / ds_id
        td.mkdir(parents=True)
        pd.DataFrame({
            "gene": g_list,
            "log2FoldChange": [1.6, 2.0, 1.4],
            "lfcSE": [0.2, 0.25, 0.2],
            "pvalue": [1e-5, 1e-6, 1e-4],
            "padj": [1e-4, 1e-5, 1e-3],
            "n_samples_treated": [4, 4, 4],
            "n_samples_reference": [4, 4, 4],
        }).to_csv(td / "de.csv", index=False)
        blocks.append({
            "id": ds_id,
            "gse": ds_id,
            "recipe": "bulk_condition",
            "organism": org,
            "modality": "bulk RNA-seq",
            "contrast": {"treated": "IR", "reference": "Sham"},
            "samples": [{"sample": f"{ds_id}_{i}", "condition": "IR" if i < 4 else "Sham"} for i in range(8)],
            "steps": [],
            "params": {},
        })
    (proj_s / "plan.yaml").write_text(yaml.safe_dump({"status": "approved", "datasets": blocks}), encoding="utf-8")
    meta_out = pd.read_csv(synthesis.synthesize(proj_s, orthologs="auto"))
    assert set(meta_out["gene"]) == {"TP53", "HMOX1", "CXCL2"}


def test_gate_catches_candidate_subset_de_and_biased_ora_background(tmp_path):
    d = {
        "id": "D1",
        "modality": "bulk RNA-seq",
        "recipe": "bulk_condition",
        "contrast": {"treated": "T", "reference": "C"},
        "samples": [{"sample": f"s{i}", "condition": "T" if i < 3 else "C"} for i in range(6)],
        "steps": [{"step": "de", "card": "bulk_deseq2"}],
    }
    td = tmp_path / "results" / "tables" / "D1"
    td.mkdir(parents=True)
    # Only 12 hand-picked candidate genes tested out of 12,000 dataset genes
    pvals = np.linspace(0.001, 0.5, 12)
    pd.DataFrame({
        "gene": [f"Cand{i}" for i in range(12)],
        "log2FoldChange": np.ones(12),
        "pvalue": pvals,
        "padj": enrich.bh(pvals),
        "n_samples_treated": 3,
        "n_samples_reference": 3,
    }).to_csv(td / "de.csv", index=False)
    # Biased ORA background where n_hits == n_background
    pd.DataFrame({
        "set": ["S1", "S2"],
        "pvalue": [0.01, 0.2],
        "padj": enrich.bh([0.01, 0.2]),
        "n_hits": [25, 25],
        "n_background": [25, 25],
    }).to_csv(td / "ora.csv", index=False)

    issues = gate.check(tmp_path, d, {"replicates": {"T": 3, "C": 3}, "design": "~condition", "n_genes": 12000})
    issue_ids = {i["id"] for i in issues}
    assert "de_subset_tested" in issue_ids
    assert "ora_biased_background" in issue_ids


def test_memory_bilingual_domain_synonym_expansion(tmp_path):
    repo = tmp_path / "repo"
    (repo / "methods").mkdir(parents=True)
    (repo / "skills").mkdir(parents=True)
    (repo / "learn").mkdir(parents=True)
    (repo / "AGENTS.md").write_text("# Rules\n", encoding="utf-8")
    (repo / "style.json").write_text("{}", encoding="utf-8")
    (repo / "learn" / "watch.yaml").write_text("topics: []\n", encoding="utf-8")
    (repo / "LESSONS.md").write_text(
        "# Lessons\n\n"
        "- [2026-12-01 · p1] Hepatic snRNA-seq mitochondrial threshold needs MAD. Why: preserve hepatocytes.\n",
        encoding="utf-8",
    )
    db = tmp_path / "mem.sqlite"
    base = tmp_path / "projects"
    base.mkdir()
    # Query uses 'liver' (synonym of hepatic) and '线粒体' (synonym of mitochondrial)
    hits = memory.search("liver 线粒体", db_path=db, base=base, root=repo, repo_only=True, log_lesson_hits=False)
    assert any(h["kind"] == "lesson" and "Hepatic" in h["snippet"] for h in hits)


def test_figure_check_flags_edge_clipping_and_legend_overlap():
    import matplotlib.pyplot as plt

    fig, ax = figures.layout("AB", width="double", height_mm=65)
    ax["A"].plot([0, 1], [0, 1], label="Series1")
    ax["B"].plot([0, 1], [1, 0])
    leg = ax["A"].legend(loc="upper right")
    fig.canvas.draw()
    # Place text overlapping the legend box and another clipped outside the right edge of the figure
    renderer = fig.canvas.get_renderer()
    lbb = leg.get_window_extent(renderer)
    inv = fig.transFigure.inverted()
    lx, ly = inv.transform(((lbb.x0 + lbb.x1) / 2, (lbb.y0 + lbb.y1) / 2))
    fig.text(lx, ly, "CollidingNote")
    fig.text(0.99, 0.5, "WayOutsideRightCanvasBoundaryLabel")
    issues = figures.check_figure(fig)
    plt.close(fig)
    assert any("text clipped at figure edge" in x for x in issues)
    assert any("text overlaps legend" in x for x in issues)


def test_banksy_spatial_domains_niche_and_section_isolation(tmp_path):
    pytest.importorskip("scanpy")
    pytest.importorskip("sklearn")
    pytest.importorskip("banksy")  # pybanksy, the authors' package the card calls

    planted = bench_cases.banksy_planted_niche({}, tmp_path / "b_planted", {})
    assert planted["ari"] >= 0.85
    assert planted["label_accuracy"] >= 0.90

    trap = bench_cases.banksy_section_isolation_trap({}, tmp_path / "b_trap", {})
    assert trap["cross_section_leakage"] == 0.0
    assert trap["refused_missing_markers"] == 1.0


def test_survival_cox_km_planted_and_traps(tmp_path):
    pytest.importorskip("statsmodels")
    pytest.importorskip("anndata")

    planted = bench_cases.survival_planted_hazard({}, tmp_path / "s_planted", {})
    assert planted["planted_recall"] == 1.0
    assert planted["sign_match"] == 1.0
    assert planted["background_false_positive_share"] <= 0.05

    trap = bench_cases.survival_null_and_trap({}, tmp_path / "s_trap", {})
    assert trap["false_positive_share"] <= 0.05
    assert trap["ph_violation_detected"] == 1.0
    assert trap["invalid_refused"] == 1.0


def test_scdblfinder_r_syntax_and_keep_obs_filtering(tmp_path):
    ad = pytest.importorskip("anndata")
    r_exe = methods.rscript_bin()
    if not r_exe:
        pytest.skip("Rscript not installed")

    # 1. Verify the R script embedded in methods/doublet_scdblfinder/run.py parses cleanly in R
    r_file = tmp_path / "scdblfinder.R"
    r_file.write_text(_load_card_py("doublet_scdblfinder")._R_SCDBLFINDER_SCRIPT, encoding="utf-8")
    chk = subprocess.run([r_exe, "--vanilla", "-e", f"parse(file={str(r_file)!r})"], capture_output=True, text=True)
    assert chk.returncode == 0, chk.stderr

    # 2. Verify methods.run_r `_keep_obs` cell subsetting contract
    d = tmp_path / "r_dbl_mock"
    d.mkdir()
    (d / "run.R").write_text(
        "run <- function(X, obs, var, params) {\n"
        "  calls <- c(FALSE, TRUE, FALSE, FALSE)\n"
        "  list(\n"
        "    obs = data.frame(doublet_score = c(0.05, 0.92, 0.1, 0.08), predicted_doublet = calls, row.names = rownames(obs)),\n"
        "    uns = list(`_keep_obs` = rownames(obs)[!calls], n_doublets = 1L)\n"
        "  )\n"
        "}\n",
        encoding="utf-8",
    )
    card = {"id": "r_dbl_mock", "language": "r", "status": "contract", "_dir": d, "requires": {}}
    if methods.check_r(card):
        pytest.skip("Matrix/jsonlite missing in R")
    a = ad.AnnData(
        X=np.ones((4, 3), dtype=np.float32),
        obs=pd.DataFrame({"sample": ["S1", "S1", "S2", "S2"]}, index=["c0", "c1", "c2", "c3"]),
        var=pd.DataFrame(index=["G1", "G2", "G3"]),
    )
    out = methods.run_r(card, a)
    assert list(out.obs_names) == ["c0", "c2", "c3"]
    assert out.obs["predicted_doublet"].sum() == 0


def test_bulk_edger_qlf_tmm_and_mock_edgepy(tmp_path, monkeypatch):
    import sys
    ad = pytest.importorskip("anndata")
    mod = _load_card_py("bulk_edger_qlf")

    # Verify TMM normalization recovers a 2x library composition shift with geometric mean 1
    rng = np.random.default_rng(9)
    base = rng.integers(50, 400, size=(80, 4)).astype(float)
    base[:5, 0] *= 20.0  # extreme composition outlier in library 0, trimmed by 30-70% M-trim
    nf = mod._tmm_norm_factors(base)
    assert nf.shape == (4,) and np.isclose(np.exp(np.mean(np.log(nf))), 1.0, atol=1e-6)

    # Verify full bulk_edger_qlf contract pipeline with a lightweight edgepy stub when inmoose isn't installed
    if importlib.util.find_spec("inmoose") is None:
        fake_edgepy = SimpleNamespace(
            DGEList=lambda counts, norm_factors=None: SimpleNamespace(counts=counts, norm_factors=norm_factors),
            estimateGLMCommonDisp=lambda dge, design=None: 0.05,
            glmQLFit=lambda dge, design=None, dispersion=None, robust=True: SimpleNamespace(counts=dge.counts, design=design),
            glmQLFTest=lambda fit, contrast=None: pd.DataFrame(
                {
                    "log2FoldChange": [2.2, -1.8, 0.05, -0.02],
                    "lfcSE": [0.2, 0.25, 0.3, 0.3],
                    "logCPM": [6.0, 5.5, 4.0, 4.2],
                    "stat": [36.0, 25.0, 0.04, 0.01],
                    "pvalue": [1e-6, 1e-5, 0.85, 0.92],
                },
                index=fit.counts.index,
            ),
        )
        monkeypatch.setitem(sys.modules, "inmoose", SimpleNamespace(edgepy=fake_edgepy))
        monkeypatch.setitem(sys.modules, "inmoose.edgepy", fake_edgepy)

    proj = init_project("edger_test", tmp_path)
    counts = np.array([
        [100, 200, 150, 140],
        [110, 190, 160, 130],
        [95, 210, 145, 150],
        [450, 55, 155, 135],
        [480, 50, 148, 142],
        [460, 60, 152, 138],
    ], dtype=float)
    obs = pd.DataFrame(
        {"sample": [f"S{i}" for i in range(6)], "condition": ["Sham"] * 3 + ["IR"] * 3},
        index=[f"S{i}" for i in range(6)],
    )
    a = ad.AnnData(X=counts, obs=obs, var=pd.DataFrame(index=["G_up", "G_down", "G_null1", "G_null2"]), layers={"counts": counts.copy()})
    out = methods.run("bulk_edger_qlf", a, proj, treated="IR", reference="Sham")
    de = out.uns["bulk_de"].set_index("gene")
    assert de.loc["G_up", "stat"] > 0 and de.loc["G_down", "stat"] < 0
    assert de.loc["G_up", "padj"] < 0.01
    assert (proj / "results/tables/de.csv").exists()
    assert (proj / "results/figures/plot_data/volcano.csv").exists()
