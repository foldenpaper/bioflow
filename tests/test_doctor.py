import json
import yaml

from bioflow import cli, doctor, notebook, project


def test_conflicts_and_broken_plan(tmp_path, monkeypatch):
    monkeypatch.setenv("BIOFLOW_PROJECTS", str(tmp_path))
    (tmp_path / "plan (1).yaml").touch()
    (tmp_path / "genetic_conflict.pdf").touch()  # legitimate filename, must NOT be flagged
    (tmp_path / "plan.yaml").write_text("bad: [", encoding="utf-8")
    monkeypatch.setattr(doctor.colab_monitor, "colab_bin", lambda: None)
    rows = {r["name"]: r for r in doctor.inspect(tmp_path)}
    assert rows["colab"]["status"] == "WARN"
    assert rows["plan.yaml"]["status"] == "FAIL"
    assert "plan (1).yaml" in rows["sync conflicts"]["detail"]
    assert "genetic_conflict.pdf" not in rows["sync conflicts"]["detail"]
    assert all(r["fix"] for r in rows.values() if r["status"] != "PASS")


def test_subtopic_and_fresh_project_pass_file_checks(tmp_path, monkeypatch):
    monkeypatch.setenv("BIOFLOW_PROJECTS", str(tmp_path))
    prog = project.init_project("ir_liver", tmp_path)
    notebook.init_notebook(prog, [{"id": "GSE1", "modality": "scRNA-seq", "status": "candidate"}])
    valid_plan = {
        "topic": "IR liver",
        "status": "approved",
        "datasets": [{
            "id": "GSE1", "modality": "scRNA-seq", "recipe": "sc_condition",
            "samples": [{"sample": f"s{i}", "condition": group} for i, group in enumerate("AABB")],
            "contrast": {"reference": "A", "treated": "B"},
        }],
    }
    (prog / "plan.yaml").write_text(yaml.safe_dump(valid_plan), encoding="utf-8")
    sub = project.new_topic(prog, "Neutrophil subtopic", slug="neut")
    notebook.init_notebook(sub)
    (sub / "plan.yaml").write_text(yaml.safe_dump(valid_plan), encoding="utf-8")

    rows_sub = {r["name"]: r for r in doctor.inspect(sub)}
    assert rows_sub["plan.yaml"]["status"] == "PASS", rows_sub["plan.yaml"]
    assert rows_sub["datasets.yaml"]["status"] == "PASS", rows_sub["datasets.yaml"]
    assert rows_sub["decisions.yaml"]["status"] == "PASS", rows_sub["decisions.yaml"]
    assert rows_sub["progress.md"]["status"] == "PASS", rows_sub["progress.md"]
    assert rows_sub["gate"]["status"] == "PASS", rows_sub["gate"]
    assert rows_sub["benchmarks"]["status"] == "PASS", rows_sub["benchmarks"]


def test_doctor_flags_an_approved_plan_without_datasets(tmp_path, monkeypatch):
    monkeypatch.setenv("BIOFLOW_PROJECTS", str(tmp_path))
    root = project.init_project("empty", tmp_path)
    (root / "plan.yaml").write_text("status: approved\ndatasets: []\n", encoding="utf-8")
    check = next(row for row in doctor.inspect(root) if row["name"] == "plan.yaml")
    assert check["status"] == "FAIL"
    assert "no datasets selected" in check["detail"]


def test_json_schema(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("BIOFLOW_PROJECTS", str(tmp_path))
    cli.main(["doctor", "--json"])
    assert all(set(x) == {"name", "status", "detail", "fix"} for x in json.loads(capsys.readouterr().out)["checks"])
