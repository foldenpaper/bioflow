"""Big projects with sub-topics: layout, shared ledger and decisions, shared processed data, web view."""
import json
import threading
import urllib.request

import numpy as np
import pytest
import yaml

from bioflow import decisions as dc, notebook as nb, shared
from bioflow.project import is_subtopic, new_topic, program_of, resolve_topic, topic_id


def _program(tmp_path, name="ir"):
    p = tmp_path / name
    p.mkdir()
    (p / "project.json").write_text(json.dumps({"topic": "IR liver injury"}), encoding="utf-8")
    nb.init_notebook(p, [{"id": "GSE1_scRNA", "modality": "scRNA-seq", "role": "主数据集", "status": "downloaded"}])
    plan = {"topic": "IR liver injury", "status": "approved", "seed": 0,
            "hypothesis": [{"cell_type": "Neutrophil", "measure": "fraction", "direction": "up"}],
            "datasets": [{"id": "GSE1_scRNA", "recipe": "sc_condition", "modality": "scRNA-seq", "samples": [],
                          "steps": [{"step": "qc", "card": "qc_mad_filtering"}], "params": {"qc": {"nmads": 5}}},
                         {"id": "GSE2_spatial", "recipe": "spatial_condition", "modality": "spatial", "samples": []}]}
    (p / "plan.yaml").write_text(yaml.safe_dump(plan, allow_unicode=True), encoding="utf-8")
    (p / "results" / "tables" / "GSE1_scRNA").mkdir(parents=True)
    (p / "results" / "tables" / "GSE1_scRNA" / "de_Neutrophil.csv").write_text("gene,padj\nThbs1,0.001\n", encoding="utf-8")
    return p


def test_new_topic_layout_plan_and_origin(tmp_path):
    p = _program(tmp_path)
    t = new_topic(p, "Neutrophil THBS1 signalling", slug="neutrophil_thbs1", datasets=["GSE1_scRNA"],
                  derived_from="ir", result="results/tables/GSE1_scRNA/de_Neutrophil.csv", note="top DE gene")
    assert t == p / "topics" / "neutrophil_thbs1" and is_subtopic(t) and program_of(t) == p
    assert topic_id(t) == "ir/neutrophil_thbs1" and resolve_topic(tmp_path, "ir/neutrophil_thbs1") == t
    assert resolve_topic(tmp_path, "ir/topics/neutrophil_thbs1") == t and resolve_topic(tmp_path, "ir") == p
    with pytest.raises(ValueError):
        resolve_topic(tmp_path, "ir/../x")
    meta = json.loads((t / "project.json").read_text(encoding="utf-8"))
    assert meta["parent"] == "ir" and meta["derived_from"]["result"].endswith("de_Neutrophil.csv")
    plan = yaml.safe_load((t / "plan.yaml").read_text(encoding="utf-8"))
    assert plan["status"] == "draft" and plan["hypothesis"] == [] and [d["id"] for d in plan["datasets"]] == ["GSE1_scRNA"]
    assert plan["inherits"] == {"from": "ir", "datasets": ["GSE1_scRNA"]}
    # changing the topic's plan leaves the program's alone
    plan["datasets"][0]["params"]["qc"]["nmads"] = 3
    (t / "plan.yaml").write_text(yaml.safe_dump(plan), encoding="utf-8")
    assert yaml.safe_load((p / "plan.yaml").read_text(encoding="utf-8"))["datasets"][0]["params"]["qc"]["nmads"] == 5
    with pytest.raises(FileExistsError):
        new_topic(p, "again", slug="neutrophil_thbs1")
    with pytest.raises(FileNotFoundError):
        new_topic(p, "bad origin", result="results/tables/none.csv")
    with pytest.raises(ValueError):
        new_topic(p, "bad dataset", datasets=["GSE9"])
    # a sub-topic of a sub-topic: derived from the first one, still in the same program
    t2 = new_topic(t, "THBS1 receptor on endothelium", derived_from="neutrophil_thbs1")
    assert t2.parent == p / "topics" and json.loads((t2 / "project.json").read_text(encoding="utf-8"))["derived_from"]["topic"] == "ir/neutrophil_thbs1"
    assert "新建小课题" in nb.read_progress(p)["log"][0]


def test_ledger_and_decisions_are_shared(tmp_path):
    p = _program(tmp_path)
    t = new_topic(p, "Kupffer cells", slug="kupffer")
    assert not (t / "datasets.yaml").exists()
    nb.set_step(t, "GSE1_scRNA", "04", "done", method="pseudobulk_deseq2")
    assert [d["id"] for d in nb.read_datasets(t)] == ["GSE1_scRNA"]
    assert next(d for d in nb.read_datasets(p) if d["id"] == "GSE1_scRNA")["status"] == "analyzing"
    assert "GSE1_scRNA" in nb.read_progress(t)["datasets"]  # progress stays the topic's own
    # data decisions (sample, QC, design) live in the program and every topic sees them ...
    dc.notify(t, "GSE1_scRNA:qc:S1", "Sample S1 lost 40%", options=[{"id": "keep", "label": "Keep"},
              {"id": "exclude", "label": "Drop"}], recommended="keep")
    assert dc.find(p, "GSE1_scRNA:qc:S1") and not (t / "decisions.yaml").exists()
    dc.resolve(t, "GSE1_scRNA:qc:S1", "exclude")
    assert dc.find(p, "GSE1_scRNA:qc:S1")["chosen"] == "exclude"
    # ... method and hypothesis decisions stay in the topic
    dc.auto(t, "GSE1_scRNA:method:de", "de: pseudobulk_deseq2")
    assert dc.find(t, "GSE1_scRNA:method:de") and not dc.find(p, "GSE1_scRNA:method:de")
    dc.mark_seen(t)
    assert not dc.unseen_notices(p)


def test_snapshot_groups_topics(tmp_path):
    p = _program(tmp_path)
    legacy = tmp_path / "dss"
    legacy.mkdir()
    (legacy / "project.json").write_text(json.dumps({"topic": "DSS colitis"}), encoding="utf-8")
    nb.init_notebook(legacy)
    new_topic(p, "Neutrophil THBS1", slug="thbs1")
    snap = nb.snapshot(tmp_path)
    progs = {g["name"]: g for g in snap["programs"]}
    assert progs["dss"]["topics"] == ["dss"]  # an old project = a big project with one topic
    assert progs["ir"]["topics"] == ["ir", "ir/thbs1"]  # the program's own plan is its main topic
    kinds = {x["name"]: x["kind"] for x in snap["projects"]}
    assert kinds == {"dss": "main", "ir": "main", "ir/thbs1": "topic"}
    assert progs["ir"]["stats"]["n_topics"] == 2
    # a program without work of its own lists only its sub-topics
    empty = tmp_path / "liver_atlas"
    empty.mkdir()
    (empty / "project.json").write_text(json.dumps({"topic": "Liver atlas"}), encoding="utf-8")
    new_topic(empty, "Zonation", slug="zonation")
    assert nb.program_topics(empty) == [empty / "topics" / "zonation"]


def test_shared_object_reused_until_settings_change(tmp_path):
    ad = pytest.importorskip("anndata")
    p = _program(tmp_path)
    a = new_topic(p, "Topic A", slug="a")
    b = new_topic(p, "Topic B", slug="b")
    x = ad.AnnData(np.ones((5, 3), dtype="float32"))
    settings = {"qc": {"nmads": 5}, "steps": {"integration": "harmony_integration"}}
    sig = shared.signature(settings)
    assert shared.restore(a, "GSE1_scRNA", "annotated", sig) is None
    nb.set_step(a, "GSE1_scRNA", "01", "done", method="qc_mad_filtering", note="kept 5")
    tdir = a / "results" / "tables" / "GSE1_scRNA"
    tdir.mkdir(parents=True)
    (tdir / "qc_summary.csv").write_text("sample,n\nS1,5\n", encoding="utf-8")
    assert shared.store(a, "GSE1_scRNA", "annotated", sig, x, settings)
    assert (p / "data" / "processed" / "GSE1_scRNA" / f"annotated_{sig}.h5ad").exists()
    y = shared.restore(b, "GSE1_scRNA", "annotated", sig)
    assert y.shape == (5, 3)
    assert (b / "results" / "tables" / "GSE1_scRNA" / "qc_summary.csv").exists()
    row = next(r for r in nb.read_progress(b)["datasets"]["GSE1_scRNA"] if r["step"] == "01_qc_preprocessing")
    assert row["status"] == "done" and "复用共用数据（ir/a" in row["note"]
    assert dc.find(b, "GSE1_scRNA:reuse:annotated")["chosen"] == sig
    m = shared.index(p)[0]
    assert m["producer"] == "ir/a" and m["used_by"] == ["ir/a", "ir/b"]
    # another QC threshold is another object: topic B would compute and store its own
    other = shared.signature({**settings, "qc": {"nmads": 3}})
    assert other != sig and shared.restore(b, "GSE1_scRNA", "annotated", other) is None


def test_prefix_settings_follow_the_plan(tmp_path):
    from bioflow import recipes
    p = _program(tmp_path)
    d = yaml.safe_load((p / "plan.yaml").read_text(encoding="utf-8"))["datasets"][0]
    s1 = shared.signature(recipes.prefix_settings(p, d, {"seed": 0}))
    d["params"]["de"] = {"min_reps": 3}  # downstream settings do not change the shared object
    assert shared.signature(recipes.prefix_settings(p, d, {"seed": 0})) == s1
    d["params"]["qc"]["nmads"] = 3
    assert shared.signature(recipes.prefix_settings(p, d, {"seed": 0})) != s1


def test_sync_brings_topics_back(tmp_path):
    local, vm = tmp_path / "local", tmp_path / "vm"
    local.mkdir(), vm.mkdir()
    p = _program(local)
    t = new_topic(p, "Topic A", slug="a")
    nb.add_todo(t, "local todo")
    vt = vm / "ir" / "topics" / "a"
    (vt / "results").mkdir(parents=True)
    (vt / "results" / "r.csv").write_text("x\n", encoding="utf-8")
    nb.write_progress(vt, {"datasets": {"GSE1_scRNA": [{"step": "04_differential", "label": "差异分析", "status": "done",
                                                        "method": "pseudobulk_deseq2", "updated": "2099-01-01 00:00", "note": ""}]},
                           "log": []})
    assert nb.sync_projects(vm, local) == ["ir", "ir/a"]
    assert (t / "results" / "r.csv").exists() and "GSE1_scRNA" in nb.read_progress(t)["datasets"]
    assert any(x["text"] == "local todo" for x in nb.read_todos(t))


def test_web_view_topics(tmp_path):
    from http.server import ThreadingHTTPServer
    from bioflow import notebook_server
    p = _program(tmp_path)
    t = new_topic(p, "Topic A", slug="a")
    (t / "results" / "figures" / "F.png").write_bytes(b"\x89PNG\r\n")
    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{srv.server_address[1]}"

    def post(path, body):
        req = urllib.request.Request(url + path, method="POST", data=json.dumps(body).encode(),
                                     headers={"Content-Type": "application/json"})
        return json.load(urllib.request.urlopen(req))
    try:
        st = post("/api/todo", {"project": "ir/a", "action": "add", "text": "sub todo"})["state"]
        assert any(x["text"] == "sub todo" for x in next(q for q in st["projects"] if q["name"] == "ir/a")["todos"])
        assert urllib.request.urlopen(url + "/fig/ir%2Fa/F.png").read().startswith(b"\x89PNG")
        out = post("/api/topic", {"program": "ir", "question": "Endothelial THBS1 receptors", "slug": "endo",
                                  "from": "a", "note": "follow-up"})
        assert out["id"] == "ir/endo" and "ir/endo" in out["state"]["programs"][0]["topics"]
    finally:
        srv.shutdown()
