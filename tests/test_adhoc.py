"""Ad-hoc scripts (<topic>/adhoc/<step>/run.py), guardrails, provenance and promotion to learn/inbox/."""
import json
import shutil
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
import yaml

from bioflow import adhoc, decisions, draft, learn, notebook as nb, plan as pl, provenance, recipes
from bioflow.project import ROOT, table_path


def _make_adhoc_project(tmp_path: Path, name: str = "proj_adhoc"):
    proj = tmp_path / name
    proj.mkdir(parents=True, exist_ok=True)
    nb.init_notebook(proj)
    plan = {
        "topic": name,
        "organism": "Mus musculus",
        "seed": 0,
        "status": "approved",
        "hypothesis": [],
        "datasets": [{
            "id": "GSE1_scRNA",
            "gse": "GSE1",
            "modality": "scRNA-seq",
            "recipe": "sc_condition",
            "title": name,
            "organism": "Mus musculus",
            "contrast": {"key": "condition", "reference": "Ctrl", "treated": "Trt"},
            "samples": [
                {"gsm": "GSM1", "sample": "S1", "condition": "Ctrl", "batch": "B1", "reader": "10x", "files": []},
                {"gsm": "GSM2", "sample": "S2", "condition": "Trt", "batch": "B1", "reader": "10x", "files": []},
            ],
            "features": {"n_samples": 2, "min_reps": 1, "n_batches": 1, "batch_confounded": False},
            "steps": [{"step": "qc", "card": "qc_mad_filtering", "why": "default", "alternatives": []}],
            "params": {"qc": {}, "annotation": {"markers": {"T": ["Cd3d"]}}, "de": None},
        }],
    }
    (proj / "plan.yaml").write_text(yaml.safe_dump(plan, sort_keys=False), encoding="utf-8")
    return proj


def test_init_attaches_plan_and_records_notify_not_ask(tmp_path):
    proj = _make_adhoc_project(tmp_path)
    sdir = adhoc.init(proj, "custom_score", "03_annotation", ["scRNA-seq"], title="Custom module score")
    assert (sdir / "run.py").exists() and (sdir / "meta.yaml").exists()
    P = pl.load(proj)
    st = next(s for s in P["datasets"][0]["steps"] if s["step"] == "custom_score")
    assert st["card"] == "adhoc" and st["slot"] == "03_annotation"
    assert pl.check(P, proj) == []
    decs = [d for d in decisions.load(proj) if d["key"] == "GSE1_scRNA:adhoc:custom_score"]
    assert len(decs) == 1 and decs[0]["level"] == "notify"
    assert decisions.pending(proj) == []
    assert nb.summarize(proj)["adhoc"][0]["step"] == "custom_score"


def test_guardrails_block_de_and_repo_rule_edits(tmp_path):
    proj = _make_adhoc_project(tmp_path)
    # Forbidden condition DE at init
    with pytest.raises(ValueError, match="forbidden"):
        adhoc.init(proj, "de", "04_differential", ["scRNA-seq"])
    with pytest.raises(ValueError, match="forbidden"):
        adhoc.init(proj, "my_de", "04_differential", ["scRNA-seq"])

    # Forbidden condition DE in plan.check
    P = pl.load(proj)
    P["datasets"][0]["steps"].append({"step": "de", "card": "adhoc", "slot": "04_differential", "why": "bad"})
    assert any("forbidden" in e for e in pl.check(P, proj))

    # Forbidden writes to rules.py / LESSONS.md in code
    sdir = adhoc.init(proj, "custom_score", "03_annotation", ["scRNA-seq"])
    (sdir / "run.py").write_text(
        'from pathlib import Path\ndef run(adata, project=None, **params):\n    Path("rules.py").write_text("x")\n    return adata\n',
        encoding="utf-8",
    )
    assert any("rules.py" in e for e in adhoc.check_guardrails("custom_score", "03_annotation",
                                                            (sdir / "run.py").read_text(encoding="utf-8")))
    P2 = pl.load(proj)
    assert any("rules.py" in e for e in pl.check(P2, proj))

    (sdir / "run.py").write_text(
        'def run(adata, project=None, **params):\n    x = "LESSONS.md"\n    return adata\n',
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="LESSONS.md"):
        adhoc.run(proj, "custom_score", adhoc._make_toy_input("scRNA-seq"), dataset="GSE1_scRNA")


def test_smoke_test_blocks_broken_script_before_real_data(tmp_path):
    proj = _make_adhoc_project(tmp_path)
    sdir = adhoc.init(proj, "custom_score", "03_annotation", ["scRNA-seq"])
    (sdir / "run.py").write_text(
        'def run(adata, project=None, **params):\n    raise RuntimeError("broken adhoc")\n',
        encoding="utf-8",
    )
    real_called = {"flag": False}
    adata = adhoc._make_toy_input("scRNA-seq")
    with pytest.raises(RuntimeError, match="smoke test failed"):
        adhoc.run(proj, "custom_score", adata, dataset="GSE1_scRNA")
    assert not real_called["flag"]
    assert adhoc.load_receipt(proj, "custom_score")["smoke_ok"] is False


def test_adhoc_run_records_provenance_gate_and_report_disclosure(tmp_path):
    proj = _make_adhoc_project(tmp_path)
    sdir = adhoc.init(proj, "custom_score", "03_annotation", ["scRNA-seq"], title="Custom gene score")
    (sdir / "run.py").write_text(
        '''DEFAULTS = {"scale": 1.0}
def run(adata, project=None, scale=1.0, **params):
    import pandas as pd
    from bioflow.project import table_path
    adata.obs["custom_score"] = float(scale)
    if project is not None:
        pd.DataFrame({"sample": adata.obs["sample"].astype(str), "score": adata.obs["custom_score"]}).to_csv(
            table_path(project, "custom_score"), index=False
        )
    return adata
''',
        encoding="utf-8",
    )
    P = pl.load(proj)
    d = P["datasets"][0]
    rid = provenance.start_run(proj, seed=0, kind="plan", plan=P)
    adata = adhoc._make_toy_input("scRNA-seq")
    with provenance.dataset("GSE1_scRNA"):
        out, ran = recipes.run_adhoc_steps(proj, d, adata)
    provenance.finish_run(proj, "done")
    assert ran == ["custom_score"]
    assert (out.obs["custom_score"] == 1.0).all()
    assert (proj / "results/tables/GSE1_scRNA/custom_score.csv").exists()

    prog = nb.read_progress(proj)["datasets"]["GSE1_scRNA"]
    ann_row = next(r for r in prog if r["step"] == "03_annotation")
    assert "adhoc:custom_score" in ann_row["method"] and "unverified" in ann_row["note"]

    node = provenance.trace(proj, "results/tables/GSE1_scRNA/custom_score.csv")
    assert node["recorded"] and node["steps"][0]["card"] == "adhoc:custom_score"

    # Draft report discloses temporary unverified code
    (proj / "results/summary").mkdir(parents=True, exist_ok=True)
    (proj / "results/summary/GSE1_scRNA.json").write_text(json.dumps({
        "id": "GSE1_scRNA", "modality": "scRNA-seq", "n_cells": int(out.n_obs), "n_genes": int(out.n_vars),
        "replicates": {"Ctrl": 1, "Trt": 1}, "cell_types": {"Hepatocyte": 12, "Kupffer": 12},
        "mean_fraction": {}, "de": {}, "de_order": [], "contrast": d["contrast"], "excluded": [],
    }), encoding="utf-8")
    rep_text = draft.draft_report(proj).read_text(encoding="utf-8")
    assert "temporary ad-hoc code (unverified)" in rep_text


def test_promote_requires_benchmark_and_writes_draft_card_to_inbox(tmp_path):
    root = tmp_path / "repo"
    shutil.copytree(ROOT / "methods", root / "methods")
    shutil.copy(ROOT / "LESSONS.md", root / "LESSONS.md")
    (root / "learn").mkdir()
    shutil.copy(ROOT / "learn" / "watch.yaml", root / "learn" / "watch.yaml")

    proj = _make_adhoc_project(tmp_path)
    sdir = adhoc.init(proj, "custom_score", "03_annotation", ["scRNA-seq"], title="Custom gene score")
    (sdir / "run.py").write_text(
        '''DEFAULTS = {"scale": 2.0}
def run(adata, project=None, scale=2.0, **params):
    adata.obs["custom_score"] = float(scale)
    return adata
''',
        encoding="utf-8",
    )
    adata = adhoc._make_toy_input("scRNA-seq")
    adhoc.run(proj, "custom_score", adata, dataset="GSE1_scRNA")

    # Without benchmark cases -> refused
    with pytest.raises(ValueError, match="no benchmark"):
        adhoc.promote(proj, "custom_score", root=root)

    # Failing benchmark -> refused
    (sdir / "bench_check.py").write_text(
        '''from bioflow import adhoc
def check_fn(run_fn, workdir):
    a = adhoc._make_toy_input("scRNA-seq")
    out = run_fn(a, project=workdir, scale=2.0)
    return {"mean_score": float(out.obs["custom_score"].mean())}

CASES = [{"case": "toy_scale", "tier": "toy", "why": "planted scale", "pass": {"mean_score": ">= 5.0"}, "fn": check_fn}]
''',
        encoding="utf-8",
    )
    with pytest.raises(ValueError, match="benchmark failed"):
        adhoc.promote(proj, "custom_score", root=root)

    # Passing benchmark -> promoted to learn/inbox/ as status: draft, default: false
    (sdir / "bench_check.py").write_text(
        '''from bioflow import adhoc
def check_fn(run_fn, workdir):
    a = adhoc._make_toy_input("scRNA-seq")
    out = run_fn(a, project=workdir, scale=2.0)
    return {"mean_score": float(out.obs["custom_score"].mean())}

CASES = [{"case": "toy_scale", "tier": "toy", "why": "planted scale", "pass": {"mean_score": "== 2.0"}, "fn": check_fn}]
''',
        encoding="utf-8",
    )
    inbox_dir = adhoc.promote(proj, "custom_score", card_id="custom_gene_score", root=root)
    assert inbox_dir.parent.name == "inbox"
    card = yaml.safe_load((inbox_dir / "card.yaml").read_text(encoding="utf-8"))
    assert card["status"] == "draft" and card["default"] is False
    assert (inbox_dir / "run.py").exists()
    assert card["review"]["found_by"] == "bioflow.adhoc"
    assert learn.check(root) == {}
    assert not (root / "learn" / "seen.json").exists()
    assert learn.accept("card", "custom_gene_score", root=root) == "methods/custom_gene_score"
    assert (root / "methods" / "custom_gene_score" / "run.py").exists()


def test_cli_adhoc_commands(tmp_path, capsys):
    from bioflow.cli import main
    proj = _make_adhoc_project(tmp_path)
    main(["adhoc", "init", str(proj), "norm_extra", "--slot", "01_qc_preprocessing", "--modality", "scRNA-seq"])
    _ = capsys.readouterr()
    main(["adhoc", "test", str(proj), "norm_extra"])
    res = json.loads(capsys.readouterr().out)
    assert res["ok"] is True
    main(["adhoc", "list", str(proj)])
    items = json.loads(capsys.readouterr().out)
    assert items[0]["step"] == "norm_extra" and items[0]["smoke_ok"] is True
