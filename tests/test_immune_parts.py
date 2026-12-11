"""Immune infiltration small cards added 2026-12-11 (ESTIMATE, quanTIseq, EPIC guard). The bit-for-bit vignette
references are in methods/bulk_immune_infiltration/verify.yaml; these are the receipts with known answers."""
import numpy as np
import pandas as pd
import pytest

from bioflow import methods, rcall


def _need(*pk):
    if rcall.missing(list(pk)):
        pytest.skip(f"R packages {pk} not installed")


def test_estimate_part_reproduces_the_package_stored_output():
    """The estimate package ships its example's expected scores (extdata/sample_estimate.gct, platform affymetrix)."""
    _need("estimate")
    import subprocess

    from bioflow import refdata
    a = refdata.estimate_example()
    out = methods.run("bulk_immune_infiltration", a, None, species="human", estimate_platform="affymetrix",
                      parts={"mcpcounter": False, "estimate": True})
    s = out.uns["immune_scores"]
    got = s.pivot(index="cell_type", columns="sample", values="score")
    gct = subprocess.run(["Rscript", "-e", 'cat(system.file("extdata", "sample_estimate.gct", package="estimate"))'],
                         capture_output=True, text=True, check=True).stdout
    want = pd.read_csv(gct, sep="\t", skiprows=2, index_col=0).drop(columns="Description")
    rows = {"Stromal141_UP": "StromalScore", "Immune141_UP": "ImmuneScore", "ESTIMATE": "ESTIMATEScore"}
    want = want.rename(index=rows)
    assert np.allclose(got.loc[list(rows.values()), want.columns], want.loc[list(rows.values())], atol=1e-6)
    assert "TumorPurity" in got.index and got.loc["TumorPurity"].between(0, 1).all()
    assert out.uns["immune_infiltration"]["parts"] == ["estimate"]


def test_quantiseq_fractions_sum_to_one_and_human_only():
    _need("quantiseqr")
    from bioflow.bench_cases_bulk import _immune_toy
    a, _ = _immune_toy(n=6)
    out = methods.run("bulk_immune_infiltration", a, None, species="human",
                      parts={"mcpcounter": False, "quantiseq": True})
    s = out.uns["immune_scores"]
    tot = s.groupby("sample")["score"].sum()
    assert np.allclose(tot, 1.0, atol=1e-6) and "Other" in set(s["cell_type"])
    with pytest.raises(ValueError, match="human signatures"):
        methods.run("bulk_immune_infiltration", a, None, species="mouse",
                    parts={"mcpcounter": False, "quantiseq": True})


def test_epic_part_is_never_installed_for_the_user():
    if not rcall.missing(["EPIC"]):
        pytest.skip("EPIC installed here")
    from bioflow.bench_cases_bulk import _immune_toy
    a, _ = _immune_toy(n=4)
    with pytest.raises(ValueError, match="academic"):
        methods.run("bulk_immune_infiltration", a, None, species="human", parts={"mcpcounter": False, "epic": True})


def test_bulk_immune_figure_from_plot_data(tmp_path):
    """The immune big-card figure draws from plot_data alone: MCP heatmap, ESTIMATE and MCP boxes, fraction bars."""
    from bioflow import recipes_bulk
    from bioflow.project import init_project
    proj = init_project("imm_fig", tmp_path)
    d = proj / "results" / "figures" / "plot_data" / "toy"
    d.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(2)
    samples = [f"S{i}" for i in range(6)]
    cond = dict(zip(samples, ["Sham"] * 3 + ["IR"] * 3))
    rows = []
    for m, cts in (("mcpcounter", ["T cells", "B lineage", "NK cells", "Neutrophils"]),
                   ("estimate", ["StromalScore", "ImmuneScore", "ESTIMATEScore"]),
                   ("quantiseq", ["B.cells", "T.cells.CD8", "Other"])):
        for smp in samples:
            v = rng.dirichlet(np.ones(len(cts))) if m == "quantiseq" else rng.normal(size=len(cts))
            rows += [(m, ct, smp, cond[smp], float(x)) for ct, x in zip(cts, v)]
    sc = pd.DataFrame(rows, columns=["method", "cell_type", "sample", "condition", "score"])
    sc.to_csv(d / "immune_scores.csv", index=False)
    t = sc[sc["method"] != "quantiseq"].drop_duplicates(["method", "cell_type"])[["method", "cell_type"]]
    t.assign(padj=0.2).to_csv(d / "immune_test.csv", index=False)
    hm = sc[sc["method"] == "mcpcounter"].pivot(index="cell_type", columns="sample", values="score")
    hm.rename_axis("cell_type").reset_index().to_csv(d / "immune_mcpcounter_heatmap.csv", index=False)
    pd.DataFrame({"sample": samples, "condition": [cond[s] for s in samples]}).to_csv(d / "immune_samples.csv",
                                                                                     index=False)
    out = recipes_bulk.bulk_immune_figure(proj, "toy")
    assert out.with_suffix(".png").exists()


def test_ssgsea28_uses_the_28_published_sets():
    _need("GSVA")
    from bioflow.bench_cases_bulk import _immune_toy
    from bioflow.enrich import charoentong_immune_sets
    sets = charoentong_immune_sets()
    assert sets["set"].nunique() == 28 and len(sets) == 782
    a, _ = _immune_toy(n=6)
    a = a[:, :]   # toy genes: add the metagenes so every set has members
    import anndata as ad
    genes = sorted(set(sets["gene"]))
    rng = np.random.default_rng(1)
    extra = ad.AnnData(rng.lognormal(2, 1, (a.n_obs, len(genes))), obs=a.obs)
    extra.var_names = genes
    b = ad.concat([a, extra], axis=1, merge="same")
    b.layers["tpm"] = np.asarray(b.X, dtype=float)
    out = methods.run("bulk_immune_infiltration", b, None, species="human",
                      parts={"mcpcounter": False, "ssgsea28": True})
    s = out.uns["immune_scores"]
    assert set(s["method"]) == {"ssgsea28"} and s["cell_type"].nunique() == 28


def test_xcell_part_on_the_vignette_data():
    """xCell on the vignette's SDY420 arrays: 64 cell types plus the three summary scores; B cells follow CyTOF."""
    _need("xCell")
    from bioflow import refdata
    a = refdata.xcell_sdy420()
    out = methods.run("bulk_immune_infiltration", a, None, species="human", xcell_rnaseq=False,
                      parts={"mcpcounter": False, "xcell": True})
    s = out.uns["immune_scores"].pivot(index="cell_type", columns="sample", values="score")
    assert s.shape[0] == 67 and {"ImmuneScore", "StromaScore", "MicroenvironmentScore"} <= set(s.index)
    fcs = a.uns["truth"]
    cols = [c for c in s.columns if c in fcs.columns]
    r = np.corrcoef(s.loc["B-cells", cols].astype(float), pd.to_numeric(fcs.loc["B-cells", cols]))[0, 1]
    assert r > 0   # direction only; the measured r (0.67) is in the card's pitfalls
