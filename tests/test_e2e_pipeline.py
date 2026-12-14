"""Offline lifecycle for all modalities and recipes. All input files are local."""

from copy import deepcopy
import json

import pytest
import yaml

pytest.importorskip("anndata")
pytest.importorskip("pydeseq2")
pytest.importorskip("decoupler")
pytest.importorskip("scanpy")

from bioflow import (
    draft,
    edits,
    gate,
    notebook_server,
    paper,
    plan,
    provenance,
    recipes,
    quality,
    report,
    review,
    toydata,
)
from bioflow.project import init_project


@pytest.mark.parametrize("modality", list(plan.RECIPE_FOR))
def test_offline_lifecycle(tmp_path, modality):
    project = init_project("lifecycle", tmp_path)
    inputs = tmp_path / "inputs"
    inputs.mkdir()
    recipe = plan.RECIPE_FOR[modality]
    ds = recipe.split("_")[0]
    block = {
        "id": ds,
        "gse": ds,
        "recipe": recipe,
        "modality": modality,
        "samples": [],
        "params": {},
        "contrast": {"key": "condition", "reference": "Sham", "treated": "IR"},
    }
    if modality in ("scRNA-seq", "snRNA-seq", "spatial"):
        if modality == "spatial":
            pytest.importorskip("squidpy")
            parts = [
                (f"{condition}{n}", condition, toydata.make_spatial(20, 20, seed=n + 3 * j))
                for j, condition in enumerate(["Sham", "IR"])
                for n in range(3)
            ]
            params = deepcopy(plan.SPATIAL_DEFAULTS)
            params["domains"]["markers"] = toydata.ZONATION
            params["stats"]["n_perms"] = 20
        else:
            a = toydata.make_sc()
            parts = [
                (str(s), str(sub.condition.iloc[0]), a[sub.index].copy())
                for s, sub in a.obs.groupby("sample", observed=True)
            ]
            params = deepcopy(plan.SC_DEFAULTS)
            params["annotation"]["markers"] = toydata.CELL_TYPES
        block["params"] = params
        for sample, condition, part in parts:
            path = inputs / f"{sample}.h5ad"
            part.obs["library_id"] = sample
            part.write_h5ad(path)
            block["samples"].append(
                dict(sample=sample, condition=condition, gsm=sample, reader="read_h5ad", files=[str(path)])
            )
    else:
        a = {
            "bulk RNA-seq": toydata.make_bulk,
            "proteomics": toydata.make_proteomics,
            "metabolomics": toydata.make_metabolomics,
        }[modality]()
        block["samples"] = a.obs[["sample", "condition"]].astype(str).to_dict("records")
        if modality == "bulk RNA-seq":
            path = inputs / "counts.tsv"
            a.to_df().T.rename_axis("gene").to_csv(path, sep="\t")
            block["counts"] = {"source": "table", "url": str(path)}
        else:
            path = inputs / "assay.tsv"
            a.to_df().T.rename_axis("feature").to_csv(path, sep="\t")
            block["table"] = {"source": "table", "url": str(path)}
            if "sample_type" in a.obs:
                block["samples"] = (
                    a.obs[["sample", "condition", "sample_type"]].astype(str).to_dict("records")
                )
        block["steps"] = [
            {"step": step, "card": None} for step in ("enrichment", "activity", "deconvolution")
        ]
    approved = {
        "topic": "Offline lifecycle",
        "status": "approved",
        "seed": 0,
        "share": False,
        "datasets": [block],
        "hypothesis": [],
    }
    (project / "plan.yaml").write_text(yaml.safe_dump(approved))
    assert plan.check(approved, project) == []
    out = recipes.run_plan(project, approved, data_dir=inputs)
    assert ds in out and not out[ds].get("paused"), out
    assert gate.recheck(project)
    assert isinstance(quality.check_project(project), list)
    assert not review.check_execution(project)
    assert quality.load_attempts(project, dataset=ds)[-1]["outcome"] == "ok"
    fig = project / "results/figures" / f"Figure_{ds}.png"
    chk = json.loads(fig.with_suffix(".check.json").read_text())
    assert fig.is_file() and chk["ok"] is True, chk
    assert provenance.trace(project, fig)["recorded"]
    rid = provenance.list_runs(project)[0]["id"]
    assert provenance.compare(project, rid, rid)["count"]["identical"] > 0
    assert draft.draft_report(project).exists()
    checks = report.check_all(project)
    assert "numbers" in checks and not checks["result checks"]
    paper.draft(project)
    c = paper.add_comment(project, 0, "Use final title")
    paper.save_version(project, paper.text(project) + "\nRevision.\n", done=[c["id"]])
    pchk = paper.check(project)
    assert not pchk["open_comments"] and not pchk["result checks"]
    edits.record(project, "title", "initial", "final")
    assert edits.load(project)[-1]["item"] == "title"
    assert notebook_server._state(tmp_path)
