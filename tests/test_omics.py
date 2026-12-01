"""Proteomics and metabolomics cards on synthetic data with known answers."""
import warnings

import numpy as np
import pandas as pd
import pytest

pytest.importorskip("scipy")

from bioflow import methods, omics, toydata  # noqa: E402
from bioflow.project import init_project  # noqa: E402

warnings.filterwarnings("ignore")


def test_moderated_t_matches_known_answers():
    rng = np.random.default_rng(1)
    n, m, d0, s0 = 8, 3000, 6.0, 0.04
    s2 = s0 * d0 / rng.chisquare(d0, m)  # scaled inverse chi-square prior, as limma assumes
    Y = rng.normal(0, 1, (n, m)) * np.sqrt(s2)
    Y[4:, :100] += 1.0
    design = np.column_stack([np.ones(n), np.r_[np.zeros(4), np.ones(4)]])
    r = omics.moderated_t(Y, design, coef=1)
    assert abs(r["d0"].iloc[0] - d0) < 2.0 and abs(r["s2_prior"].iloc[0] - s0) / s0 < 0.2
    assert (r.padj[:100] < 0.05).mean() > 0.8 and (r.padj[100:] < 0.05).mean() < 0.01
    lm = pytest.importorskip("inmoose.limma")  # the Python port of limma, when installed
    fit = lm.eBayes(lm.lmFit(pd.DataFrame(Y.T), design=pd.DataFrame(design, columns=["a", "b"])))
    t_ref = np.asarray(fit.t)[:, 1]
    assert np.allclose(r["stat"].values, t_ref, rtol=1e-4)


def test_proteomics_pipeline_recovers_planted(tmp_path):
    proj = init_project("prot", tmp_path)
    a = toydata.make_proteomics()
    a = methods.run("prot_qc_normalize", a, proj)
    assert a.uns["omics_qc"]["log_transformed"]
    med = np.nanmedian(a.X, axis=1)
    assert np.ptp(med) < 1e-9  # loading offsets removed
    a = methods.run("impute_left_censored", a, proj)
    assert not np.isnan(a.X).any()
    a = methods.run("limma_moderated_t", a, proj, treated="IR", reference="Sham")
    de = pd.read_csv(proj / "results/tables/de.csv").set_index("gene")
    up = de.loc[[g for g in toydata.PROT_UP if g in de.index]]
    down = de.loc[[g for g in toydata.PROT_DOWN if g in de.index]]
    assert len(up) >= 20 and (up.padj < 0.05).mean() > 0.8 and (down.padj < 0.05).mean() > 0.8
    assert abs(up.log2FoldChange.median() - toydata.OMICS_LFC) < 0.3
    bg = de.drop(toydata.PROT_UP + toydata.PROT_DOWN, errors="ignore")
    assert (bg.padj < 0.05).mean() < 0.02
    a = methods.run("gsea_prerank", a, proj, de_key="de", tmin=5, times=300,
                    gene_sets={"PLANTED": toydata.PROT_UP[:20], "NULL_SET": [f"Gene{i:04d}" for i in range(500, 530)]})
    g = pd.read_csv(proj / "results/tables/gsea.csv").set_index("set")
    assert g.loc["PLANTED", "padj"] < 0.05 and g.loc["NULL_SET", "padj"] > 0.05


def test_metabolomics_pipeline_recovers_planted(tmp_path):
    proj = init_project("met", tmp_path)
    a = toydata.make_metabolomics()
    a = methods.run("metab_qc_normalize", a, proj)
    q = a.uns["omics_qc"]
    assert q["qc_injections"] == 4 and q["rsd_removed"] >= 15
    assert "QC" not in set(a.obs["condition"].astype(str))
    assert not set(toydata.METAB_UNSTABLE) & set(a.var_names[:0])
    assert len(set(toydata.METAB_UNSTABLE) & set(a.var_names)) <= 3
    a = methods.run("impute_left_censored", a, proj, method="halfmin")
    a = methods.run("limma_moderated_t", a, proj, treated="IR", reference="Sham")
    de = a.uns["de"].set_index("gene")
    up = de.loc[[m for m in toydata.METAB_UP if m in de.index]]
    assert len(up) >= 10 and (up.padj < 0.05).mean() > 0.9
    assert abs(up.log2FoldChange.median() - toydata.OMICS_LFC) < 0.3  # PQN removed dilution
    a = methods.run("ora_hypergeom", a, proj, sets=toydata.METAB_SETS)
    t = pd.read_csv(proj / "results/tables/ora.csv")
    top = t.iloc[0]
    assert top["set"] == "Purine metabolism" and top["direction"] == "up" and top["padj"] < 0.05
    assert (t[t["set"] == "Random pathway"]["padj"] > 0.05).all()


def _approve(P):
    P["status"] = "approved"
    return P


def test_pride_profile_plan_run_report(tmp_path):
    from bioflow import draft, plan, recipes, report, repos

    a = toydata.make_proteomics(raw=True)
    tab = pd.DataFrame(a.X.T, columns=[f"LFQ intensity {s}" for s in a.obs_names])
    tab.insert(0, "Gene names", a.var_names)
    tab.insert(0, "Majority protein IDs", [f"P{i:05d}" for i in range(a.n_vars)])
    tab["Reverse"] = ""
    tab.loc[0, "Reverse"] = "+"  # a decoy row must be dropped
    f = tmp_path / "proteinGroups.txt"
    tab.to_csv(f, sep="\t", index=False)
    prof = repos.pride_profile("PXD999", meta={"title": "Toy IR liver proteome",
                                               "organisms": [{"name": "Mus musculus (Mouse)"}]},
                               files=[{"name": "proteinGroups.txt", "category": "SEARCH", "url": str(f)}],
                               columns=list(tab.columns))
    g = prof.groups["proteomics"]
    assert g["replicates"] == {"Sham": 4, "IR": 4} and g["table"]["kind"] == "maxquant"
    proj = tmp_path / "proj"
    proj.mkdir()
    plan.draft(proj, ["PXD999"], profiles={"PXD999": prof})
    P = plan.load(proj)
    d = P["datasets"][0]
    assert d["recipe"] == "omics_condition" and d["contrast"]["reference"] == "Sham"
    assert [s["card"] for s in d["steps"]] == ["prot_qc_normalize", "impute_left_censored",
                                               "limma_moderated_t", "gsea_prerank"]
    d["params"]["enrichment"] = {"gene_sets": {"PLANTED": toydata.PROT_UP[:20]}, "tmin": 5, "times": 300}
    assert plan.check(_approve(P), proj) == []
    out = recipes.run_plan(proj, P, data_dir=tmp_path / "data")
    s = out["PXD999_prot"]
    assert s["n_features"] < 1200 and s["de"]["up"] >= 18 and "PLANTED" in s["gsea"]["up"]
    rep = draft.draft_report(proj)
    assert "moderated t" in rep.read_text(encoding="utf-8")
    assert all(v == [] for v in report.check_all(proj, rep).values()), report.check_all(proj, rep)


def test_mwb_profile_plan_run(tmp_path, monkeypatch):
    from bioflow import io, plan, recipes, repos

    a = toydata.make_metabolomics()
    rows = [{"local_sample_id": s, "factors": f"Treatment:{c}" if c != "QC" else "Treatment:Pooled QC"}
            for s, c in zip(a.obs_names, a.obs["condition"].astype(str))]
    prof = repos.mwb_profile("ST999", rows=rows, analyses=[{"analysis_id": "AN999", "units": "peak area"}],
                             summary={"study_title": "Toy IR liver metabolome"}, species="Mus musculus")
    g = prof.groups["metabolomics"]
    assert len(g["qc_samples"]) == 4 and g["replicates"] == {"Sham": 6, "IR": 6}
    recs = [{"analysis_id": "AN999", "metabolite_name": m, "refmet_name": m,
             "DATA": {s: ("" if np.isnan(v) else str(v)) for s, v in zip(a.obs_names, a[:, m].X.ravel())}}
            for m in a.var_names]
    monkeypatch.setattr(io, "read_mwb", lambda st, an, samples, qc=(): io.mwb_records_to_anndata(recs, samples, qc))
    proj = tmp_path / "proj"
    proj.mkdir()
    plan.draft(proj, ["ST999"], profiles={"ST999": prof})
    P = plan.load(proj)
    d = P["datasets"][0]
    assert d["steps"][-1]["card"] is None  # no pathway sets yet
    plan.set_step_card(proj, d["id"], "enrichment", "ora_hypergeom")
    P = plan.load(proj)
    P["datasets"][0]["params"]["enrichment"] = {"sets": toydata.METAB_SETS}
    assert plan.check(_approve(P), proj) == []
    out = recipes.run_plan(proj, P, data_dir=tmp_path / "data")
    s = out["ST999_metab"]
    assert s["qc_injections"] == 4 and s["rsd_removed"] >= 15
    assert s["ora"]["up"][0].startswith("Purine metabolism")


def test_accession_only_table_maps_to_gene_names(tmp_path, monkeypatch):
    import pandas as pd
    from bioflow import io
    t = pd.DataFrame({"Protein.Group": ["P62806", "Q9Y6K9-2", "P99999"],
                      "S1": [1.0, 2.0, 3.0], "S2": [2.0, 3.0, 4.0]})
    f = tmp_path / "report.pg_matrix.tsv"
    t.to_csv(f, sep="\t", index=False)
    monkeypatch.setattr(io, "uniprot_genes", lambda acc, cache=None: {"P62806": "H4c1", "Q9Y6K9": "IKBKG"})
    samples = [{"sample": s, "condition": c, "column": s} for s, c in (("S1", "A"), ("S2", "B"))]
    a = io.read_protein_table(f, samples)
    assert sorted(a.var_names) == ["H4c1", "IKBKG", "P99999"]  # unmapped accessions are kept
