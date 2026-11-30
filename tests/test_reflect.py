"""Post-run reflection, bounded retries, attempt disclosure and recurring-lesson proposals."""
import json
import shutil
from pathlib import Path

import pandas as pd
import yaml

from bioflow import decisions, draft, learn, notebook as nb, provenance, recipes, reflect
from bioflow.project import ROOT


def _make_project(tmp_path: Path, name: str = "proj_a", steps=None, params=None,
                  samples=None, recipe: str = "bulk_condition", modality: str = "bulk RNA-seq"):
    proj = tmp_path / name
    proj.mkdir(parents=True, exist_ok=True)
    nb.init_notebook(proj)
    ds = "GSE1_bulk" if recipe == "bulk_condition" else "GSE1_scRNA"
    samples = samples or [
        {"gsm": "GSM1", "sample": "S1", "condition": "Ctrl", "batch": "B1", "reader": "table", "files": []},
        {"gsm": "GSM2", "sample": "S2", "condition": "Ctrl", "batch": "B2", "reader": "table", "files": []},
        {"gsm": "GSM3", "sample": "S3", "condition": "Trt", "batch": "B1", "reader": "table", "files": []},
        {"gsm": "GSM4", "sample": "S4", "condition": "Trt", "batch": "B2", "reader": "table", "files": []},
    ]
    steps = steps or [
        {"step": "qc", "card": "bulk_qc_filter", "why": "default", "alternatives": []},
        {"step": "de", "card": "bulk_deseq2", "why": "default",
         "alternatives": [{"card": "bulk_wilcoxon", "when": "large cohort"}]},
    ]
    params = params or {"qc": {"min_count": 10}, "de": {"covariates": []}}
    plan = {
        "topic": name,
        "organism": "Mus musculus",
        "seed": 0,
        "status": "approved",
        "hypothesis": [],
        "datasets": [{
            "id": ds,
            "gse": "GSE1",
            "modality": modality,
            "recipe": recipe,
            "title": name,
            "organism": "Mus musculus",
            "contrast": {"key": "condition", "reference": "Ctrl", "treated": "Trt"},
            "samples": samples,
            "counts": {"source": "series", "url": "counts.tsv"},
            "features": {"n_samples": len(samples), "min_reps": 2, "n_batches": 2, "batch_confounded": False},
            "steps": steps,
            "params": params,
        }],
    }
    (proj / "plan.yaml").write_text(yaml.safe_dump(plan, sort_keys=False), encoding="utf-8")
    return proj, plan, ds


def test_error_retry_only_uses_plan_alternatives_and_caps_at_2(tmp_path, monkeypatch):
    # First check package-guard: cards requiring uninstalled packages are rejected if missing
    monkeypatch.setattr(reflect.importlib.util, "find_spec", lambda name: None if name == "scipy" else object())
    ok_missing, reason = reflect._card_available("bulk_wilcoxon")
    assert not ok_missing and "scipy" in reason

    # For retry mechanics test, treat plan alternatives as installed
    monkeypatch.setattr(reflect, "_card_available", lambda cid: (True, ""))
    proj, plan, ds = _make_project(
        tmp_path,
        steps=[
            {"step": "qc", "card": "bulk_qc_filter", "why": "default", "alternatives": []},
            {"step": "de", "card": "bulk_deseq2", "why": "default",
             "alternatives": [{"card": "bulk_wilcoxon", "when": "alt1"},
                              {"card": "limma_moderated_t", "when": "alt2"},
                              {"card": "ora_hypergeom", "when": "alt3"}]},
        ],
    )
    d = plan["datasets"][0]
    seen_cards = []

    def runner(p, pl, cur_d, ctx):
        card = next(s["card"] for s in cur_d["steps"] if s["step"] == "de")
        seen_cards.append(card)
        nb.set_step(p, ds, "04", "failed" if card != "limma_moderated_t" else "done", card, "test")
        if card != "limma_moderated_t":
            raise RuntimeError(f"{card} failed")
        return {"id": ds, "modality": cur_d["modality"], "n_samples": 4, "n_genes": 100,
                "genes_before_filter": 120, "replicates": {"Ctrl": 2, "Trt": 2},
                "contrast": cur_d["contrast"], "de": {"up": 5, "down": 3, "tested": 100}}

    res = reflect.run_block_with_reflection(proj, plan, d, {}, runner, "run_001")
    assert res is not None
    assert seen_cards == ["bulk_deseq2", "bulk_wilcoxon", "limma_moderated_t"]
    rf = reflect.load_reflection(proj, "run_001")
    assert rf is not None
    err_entries = [e for e in rf["entries"] if e["category"] == "error"]
    assert len(err_entries) == 2 and all(e["helped"] is True for e in err_entries)
    assert any("reflect:error_retry_1" in x["key"] for x in decisions.load(proj))

    # Exhausting >2 retries stops at 2 and escalates to ask
    proj2, plan2, ds2 = _make_project(tmp_path, name="proj_fail", steps=plan["datasets"][0]["steps"])
    seen2 = []

    def always_fail(p, pl, cur_d, ctx):
        card = next(s["card"] for s in cur_d["steps"] if s["step"] == "de")
        seen2.append(card)
        nb.set_step(p, ds2, "04", "failed", card, "boom")
        raise RuntimeError(f"{card} failed")

    res2 = reflect.run_block_with_reflection(proj2, plan2, plan2["datasets"][0], {}, always_fail, "run_002")
    assert res2 is None
    assert seen2 == ["bulk_deseq2", "bulk_wilcoxon", "limma_moderated_t"]  # 1 initial + 2 retries
    assert any(q["key"] == f"{ds2}:reflect:error" and q["level"] == "ask" for q in decisions.pending(proj2))

    # Non-alternative cards are never suggested
    d_no_alt = {**d, "steps": [{"step": "qc", "card": "bulk_qc_filter", "alternatives": []}]}
    assert reflect.plan_error_repair(d_no_alt, RuntimeError("qc failed"), failed_step="qc") is None


def test_quality_retry_fixes_batch_covariate_and_high_unassigned(tmp_path):
    # 1) batch_not_modelled adds batch covariate and retries once
    proj, plan, ds = _make_project(tmp_path, name="proj_batch")
    d = plan["datasets"][0]
    tdir = proj / "results" / "tables" / ds
    tdir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({
        "gene": ["G1", "G2", "G3"],
        "log2FoldChange": [2.0, -1.5, 0.1],
        "pvalue": [0.001, 0.01, 0.5],
        "padj": [0.003, 0.015, 0.5],
        "n_samples_treated": [2, 2, 2],
        "n_samples_reference": [2, 2, 2],
    }).to_csv(tdir / "de.csv", index=False)

    designs = []

    def batch_runner(p, pl, cur_d, ctx):
        covs = cur_d["params"]["de"]["covariates"]
        designs.append(list(covs))
        design = "~ batch + condition" if "batch" in covs else "~ condition"
        return {"id": ds, "modality": cur_d["modality"], "n_samples": 4, "n_genes": 100,
                "genes_before_filter": 120, "replicates": {"Ctrl": 2, "Trt": 2},
                "contrast": cur_d["contrast"], "design": design, "de": {"up": 1, "down": 1, "tested": 3}}

    res = reflect.run_block_with_reflection(proj, plan, d, {}, batch_runner, "run_b1")
    assert res["design"] == "~ batch + condition"
    assert designs == [[], ["batch"]]
    rf = reflect.load_reflection(proj, "run_b1")
    q = next(e for e in rf["entries"] if e["cause_key"] == "batch_not_modelled")
    assert q["retry_used"] == 1 and q["helped"] is True

    # 2) high_unassigned lowers min_score with floor >= 0.05
    proj_sc, plan_sc, ds_sc = _make_project(
        tmp_path, name="proj_sc", recipe="sc_condition", modality="scRNA-seq",
        steps=[{"step": "annotation", "card": "leiden_marker_annotation", "alternatives": []}],
        params={"qc": {"max_pct_mt": "auto"}, "annotation": {"min_score": 0.2}},
    )
    scores_seen = []

    def sc_runner(p, pl, cur_d, ctx):
        ms = cur_d["params"]["annotation"]["min_score"]
        scores_seen.append(ms)
        return {"id": ds_sc, "modality": "scRNA-seq", "n_cells": 100, "replicates": {"Ctrl": 2, "Trt": 2},
                "cell_types": {"Unassigned": 50, "T": 50} if ms >= 0.2 else {"Unassigned": 10, "T": 90},
                "contrast": cur_d["contrast"], "de": {}}

    res_sc = reflect.run_block_with_reflection(proj_sc, plan_sc, plan_sc["datasets"][0], {}, sc_runner, "run_sc1")
    assert scores_seen == [0.2, 0.1]
    assert res_sc["cell_types"]["Unassigned"] == 10
    assert reflect.load_reflection(proj_sc, "run_sc1")["entries"][0]["helped"] is True

    # 3) fixed max_pct_mt with >30% loss switches to auto
    proj_qc, plan_qc, ds_qc = _make_project(
        tmp_path, name="proj_qc", recipe="sc_condition", modality="scRNA-seq",
        steps=[{"step": "qc", "card": "qc_mad_filtering", "alternatives": []}],
        params={"qc": {"max_pct_mt": 8.0}},
    )
    qdir = proj_qc / "results" / "tables" / ds_qc
    qdir.mkdir(parents=True, exist_ok=True)
    mt_seen = []

    def qc_runner(p, pl, cur_d, ctx):
        mt = cur_d["params"]["qc"]["max_pct_mt"]
        mt_seen.append(mt)
        flag = "check: >30% removed" if mt != "auto" else ""
        pd.DataFrame({"sample": ["S1"], "flag": [flag]}).to_csv(qdir / "qc_summary.csv", index=False)
        return {"id": ds_qc, "modality": "scRNA-seq", "n_cells": 90, "replicates": {"Ctrl": 2, "Trt": 2},
                "cell_types": {"T": 90}, "contrast": cur_d["contrast"], "de": {}}

    reflect.run_block_with_reflection(proj_qc, plan_qc, plan_qc["datasets"][0], {}, qc_runner, "run_qc1")
    assert mt_seen == [8.0, "auto"]


def test_scientific_issues_never_auto_retry(tmp_path):
    proj, plan, ds = _make_project(tmp_path, name="proj_sci")
    d = plan["datasets"][0]
    decisions.record(proj, f"{ds}:hypothesis:0", "ask", "Result runs against the hypothesis",
                     "Expected up; found down", dataset=ds, step="report",
                     options=[{"id": "report", "label": "Report", "consequence": "ok"}], recommended="report")
    calls = []

    def sci_runner(p, pl, cur_d, ctx):
        calls.append(1)
        return {"id": ds, "modality": cur_d["modality"], "n_samples": 4, "n_genes": 100,
                "genes_before_filter": 100, "replicates": {"Ctrl": 2, "Trt": 2},
                "contrast": cur_d["contrast"], "de": {"up": 0, "down": 0, "tested": 100}}

    reflect.run_block_with_reflection(proj, plan, d, {}, sci_runner, "run_sci1")
    assert len(calls) == 1  # zero retries for hypothesis contradiction & zero DE genes
    causes = {e["cause_key"] for e in reflect.load_reflection(proj, "run_sci1")["entries"]}
    assert {"hypothesis_contradicted", "zero_de_genes"} <= causes


def test_bench_fail_flagged_in_review(tmp_path, monkeypatch):
    proj, plan, ds = _make_project(tmp_path, name="proj_bench")
    monkeypatch.setattr(reflect.bench, "summary",
                        lambda cid: {"grade": "fail", "failed": ["bulk_null"]} if cid == "bulk_deseq2"
                        else {"grade": "pass", "failed": []})
    res = reflect.review_project(proj, run_id="run_bchk")
    assert any(e["category"] == "bench" and e["cause_key"] == "bench_fail:bulk_deseq2" for e in res["entries"])


def test_attempt_disclosure_at_threshold_and_report_integration(tmp_path):
    proj, plan, ds = _make_project(tmp_path, name="proj_att")
    d = plan["datasets"][0]
    contrast = reflect.contrast_label(d)
    (proj / "results" / "summary").mkdir(parents=True, exist_ok=True)
    (proj / "results" / "summary" / f"{ds}.json").write_text(json.dumps({
        "id": ds, "modality": "bulk RNA-seq", "n_samples": 4, "n_genes": 10, "genes_before_filter": 12,
        "replicates": {"Ctrl": 2, "Trt": 2}, "contrast": d["contrast"],
    }), encoding="utf-8")

    reflect.record_attempt(proj, "r1", ds, contrast, "initial", [], "ok")
    reflect.record_attempt(proj, "r2", ds, contrast, "quality_retry", ["p1"], "ok")
    assert reflect.attempts_report_section(proj) == []
    rep1 = draft.draft_report(proj).read_text(encoding="utf-8")
    assert "Reruns and parameter adjustments" not in rep1

    reflect.record_attempt(proj, "r3", ds, contrast, "manual", ["p2"], "ok")
    sec = "\n".join(reflect.attempts_report_section(proj))
    assert "Reruns and parameter adjustments" in sec and "| 3 |" in sec
    rep2 = draft.draft_report(proj).read_text(encoding="utf-8")
    assert "Reruns and parameter adjustments" in rep2


def test_promote_recurring_lessons_with_provenance_and_load_run(tmp_path):
    root = tmp_path / "repo"
    shutil.copytree(ROOT / "methods", root / "methods")
    shutil.copy(ROOT / "LESSONS.md", root / "LESSONS.md")
    (root / "learn").mkdir()
    shutil.copy(ROOT / "learn" / "watch.yaml", root / "learn" / "watch.yaml")

    base = tmp_path / "projects"
    p1, _, ds1 = _make_project(base, name="liver_a")
    p2, _, ds2 = _make_project(base, name="liver_b")
    e1 = reflect._entry(p1, ds1, "Trt vs Ctrl", "run_101", "quality", "high_unassigned",
                        "35% Unassigned", "min_score too strict", "lowered min_score", card="leiden_marker_annotation")
    e2 = reflect._entry(p2, ds2, "Trt vs Ctrl", "run_202", "quality", "high_unassigned",
                        "42% Unassigned", "min_score too strict", "lowered min_score", card="leiden_marker_annotation")
    reflect.write_reflection(p1, "run_101", [e1])
    reflect.write_reflection(p2, "run_202", [e2])

    # provenance.load_run attaches reflection.json
    rdir = p1 / "results" / "runs" / "run_101"
    (rdir / "run.json").write_text(json.dumps({"id": "run_101", "status": "done"}), encoding="utf-8")
    loaded = provenance.load_run(p1, "run_101")
    assert loaded["reflection"]["entries"][0]["cause_key"] == "high_unassigned"

    before_lessons = (root / "LESSONS.md").read_text(encoding="utf-8")
    proposed = reflect.promote_recurring(base, min_projects=2, root=root)
    assert len(proposed) == 1
    assert (root / "LESSONS.md").read_text(encoding="utf-8") == before_lessons  # untouched before user accept
    src = proposed[0]["source"]
    assert "liver_a@run_101" in src and "liver_b@run_202" in src
    assert not (root / "learn" / "seen.json").exists()  # reflection source never pollutes seen.json

    # Accepting writes origin 'reflection' and preserves provenance
    assert learn.accept("lesson", proposed[0]["id"], root=root) == "LESSONS.md"
    first_bullet = next(l for l in (root / "LESSONS.md").read_text(encoding="utf-8").splitlines() if l.startswith("- ["))
    assert "· reflection]" in first_bullet and "liver_a@run_101" in first_bullet

    # Re-running promote_recurring does not duplicate
    assert reflect.promote_recurring(base, min_projects=2, root=root) == []


def test_cli_reflect_command(tmp_path, capsys):
    from bioflow.cli import main
    proj, _, _ = _make_project(tmp_path, name="cli_proj")
    main(["reflect", str(proj), "--run", "r_cli", "--json"])
    data = json.loads(capsys.readouterr().out)
    assert data["run_id"] == "r_cli" and (proj / "results/runs/r_cli/reflection.json").exists()


def test_error_retry_guards_disable_unknown_step_and_prior_failed_row(tmp_path, monkeypatch):
    monkeypatch.setattr(reflect, "_card_available", lambda cid: (True, ""))
    proj, plan, ds = _make_project(
        tmp_path,
        steps=[
            {"step": "doublets", "card": "doublet_scrublet", "alternatives": [{"card": None, "when": "skip"}]},
            {"step": "de", "card": "pseudobulk_deseq2", "alternatives": [{"card": None, "when": "skip"}]},
        ],
    )
    d = plan["datasets"][0]
    # 1) failed_step=None must never scan or disable other steps
    assert reflect.plan_error_repair(d, RuntimeError("boom"), failed_step=None) is None
    # 2) plan_error_repair must never switch a non-None card to None
    assert reflect.plan_error_repair(d, RuntimeError("pseudobulk_deseq2 failed"), failed_step="de") is None
    assert reflect.plan_error_repair(d, RuntimeError("doublet_scrublet failed"), failed_step="doublets") is None

    # 3) An earlier caught failed row in progress.md + later bioflow.plots crash must NOT re-trigger step 01
    nb.set_step(proj, ds, "01", "failed", "doublet_scrublet", "earlier caught warning")
    calls = []

    def plot_crash(p, pl, cur_d, ctx):
        calls.append(1)
        nb.set_step(p, ds, "09", "running", "bioflow.plots", "drawing qc plot")
        raise RuntimeError("qc figure render crashed")

    res = reflect.run_block_with_reflection(proj, plan, d, {}, plot_crash, "run_plot_err")
    assert res is None
    assert len(calls) == 1  # escalated immediately without mutating unrelated steps


def test_quality_retry_suppressed_by_hypothesis_and_persists_effective_plan(tmp_path, monkeypatch):
    from bioflow import gate

    # 1) Hypothesis ask + quality heuristic must NOT auto-retry
    proj_h, plan_h, ds_h = _make_project(tmp_path, name="proj_hyp_cooccur")
    tdir_h = proj_h / "results" / "tables" / ds_h
    tdir_h.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({
        "gene": ["G1"], "log2FoldChange": [2.0], "pvalue": [0.001], "padj": [0.002],
        "n_samples_treated": [2], "n_samples_reference": [2],
    }).to_csv(tdir_h / "de.csv", index=False)
    decisions.record(proj_h, f"{ds_h}:hypothesis:0", "ask", "Opposite direction",
                     "Expected up; got down", dataset=ds_h, step="report",
                     options=[{"id": "report", "label": "Report", "consequence": "ok"}], recommended="report")
    seen_covs = []

    def hyp_runner(p, pl, cur_d, ctx):
        seen_covs.append(list(cur_d["params"]["de"]["covariates"]))
        return {"id": ds_h, "modality": cur_d["modality"], "n_samples": 4, "n_genes": 100,
                "replicates": {"Ctrl": 2, "Trt": 2}, "contrast": cur_d["contrast"], "de": {"up": 1, "down": 1, "tested": 10}}

    reflect.run_block_with_reflection(proj_h, plan_h, plan_h["datasets"][0], {}, hyp_runner, "run_h1")
    assert seen_covs == [[]]

    # 2) Quality retry crash escalates to ask and returns None (never stale run-1 result)
    proj_c, plan_c, ds_c = _make_project(tmp_path, name="proj_qcrash")
    tdir_c = proj_c / "results" / "tables" / ds_c
    tdir_c.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({
        "gene": ["G1"], "log2FoldChange": [2.0], "pvalue": [0.001], "padj": [0.002],
        "n_samples_treated": [2], "n_samples_reference": [2],
    }).to_csv(tdir_c / "de.csv", index=False)
    attempt_no = 0

    def qcrash_runner(p, pl, cur_d, ctx):
        nonlocal attempt_no
        attempt_no += 1
        if attempt_no == 2:
            raise RuntimeError("cov failure")
        return {"id": ds_c, "modality": cur_d["modality"], "n_samples": 4, "n_genes": 100,
                "replicates": {"Ctrl": 2, "Trt": 2}, "contrast": cur_d["contrast"], "de": {"up": 1, "down": 1, "tested": 10}}

    assert reflect.run_block_with_reflection(proj_c, plan_c, plan_c["datasets"][0], {}, qcrash_runner, "run_qc_err") is None
    assert any(q["key"] == f"{ds_c}:reflect:quality_retry_error" for q in decisions.pending(proj_c))

    # 3) End-to-end recipes.run_plan persists effective repaired plan into draft_report & review_project
    monkeypatch.setattr(reflect, "_card_available", lambda cid: (True, ""))
    proj_e, plan_e, ds_e = _make_project(
        tmp_path,
        name="proj_e2e",
        steps=[
            {"step": "qc", "card": "bulk_qc_filter", "why": "default", "alternatives": []},
            {"step": "de", "card": "bulk_deseq2", "why": "default",
             "alternatives": [{"card": "limma_moderated_t", "when": "fallback"}]},
            {"step": "enrichment", "card": "ora_hypergeom", "why": "default", "alternatives": []},
        ],
    )
    tdir = proj_e / "results" / "tables" / ds_e
    tdir.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({
        "gene": ["G1", "G2"], "log2FoldChange": [2.0, -1.5], "pvalue": [0.001, 0.01],
        "padj": [0.002, 0.02], "n_samples_treated": [2, 2], "n_samples_reference": [2, 2],
    }).to_csv(tdir / "de.csv", index=False)

    def fake_bulk_recipe(p, cur_d, ctx):
        de_card = next(s["card"] for s in cur_d["steps"] if s["step"] == "de")
        covs = cur_d["params"]["de"]["covariates"]
        if de_card == "bulk_deseq2":
            nb.set_step(p, ds_e, "04", "failed", "bulk_deseq2", "rank fail")
            raise RuntimeError("bulk_deseq2 failed")
        return {"id": ds_e, "modality": cur_d["modality"], "n_samples": 4, "n_genes": 50,
                "genes_before_filter": 60, "replicates": {"Ctrl": 2, "Trt": 2},
                "design": "~ batch + condition" if "batch" in covs else "~ condition",
                "contrast": cur_d["contrast"], "de": {"up": 1, "down": 1, "tested": 2}, "de_order": ["G1"]}

    monkeypatch.setitem(recipes.RECIPES, "bulk_condition", fake_bulk_recipe)
    out = recipes.run_plan(proj_e, plan_e, data_dir=tmp_path)
    assert ds_e in out and out[ds_e]["design"] == "~ batch + condition"
    rpt = draft.draft_report(proj_e).read_text(encoding="utf-8")
    assert "Card `limma_moderated_t`." in rpt and "Card `bulk_deseq2`." not in rpt
    assert "~ batch + condition" in rpt
    # Standalone review_project uses persisted effective plan and does not re-suggest already-applied batch repair
    standalone = reflect.review_project(proj_e, dataset=ds_e, write=False)
    assert not any(e["cause_key"] == "batch_not_modelled" and e["outcome"] == "repair_suggested"
                   for e in standalone["entries"])
    assert gate.recheck(proj_e, ds_e)[0]["status"] != "block"
    # Markdown escaping check
    reflect.record_attempt(proj_e, "r|1\nx", ds_e, "A|B", "retry\n1", ["x|y\nz"], "ok|done")
    reflect.record_attempt(proj_e, "r2", ds_e, "A|B", "retry2", ["a"], "ok")
    reflect.record_attempt(proj_e, "r3", ds_e, "A|B", "retry3", ["b"], "ok")
    sec = "\n".join(reflect.attempts_report_section(proj_e))
    assert "A\\|B" in sec and "x\\|y z" in sec and "r\\|1 x" in sec
