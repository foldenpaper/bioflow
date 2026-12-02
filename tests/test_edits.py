"""Edit log: every save in the notebook page is recorded with before/after; agents read what is new."""
import json
import threading
import urllib.request

import yaml

from bioflow import cli, edits, notebook as nb
from bioflow.project import new_topic


def _program(tmp_path, name="ir"):
    p = tmp_path / name
    p.mkdir()
    (p / "project.json").write_text(json.dumps({"topic": "IR liver injury"}), encoding="utf-8")
    nb.init_notebook(p, [{"id": "GSE1", "modality": "scRNA-seq", "role": "主数据集", "status": "downloaded"}])
    plan = {"topic": "IR", "status": "draft", "seed": 0, "hypothesis": [],
            "datasets": [{"id": "GSE1", "recipe": "sc_condition", "modality": "scRNA-seq", "samples": [],
                          "steps": [{"step": "integration", "card": "harmony_integration",
                                     "alternatives": [{"card": "scvi_integration", "when": "many batches"}]}],
                          "params": {}}]}
    (p / "plan.yaml").write_text(yaml.safe_dump(plan, allow_unicode=True), encoding="utf-8")
    return p


def _post(url, path, body):
    req = urllib.request.Request(url + path, method="POST", data=json.dumps(body).encode(),
                                 headers={"Content-Type": "application/json"})
    try:
        return json.load(urllib.request.urlopen(req))
    except urllib.error.HTTPError as e:
        return json.load(e)


def test_record_unread_mark(tmp_path):
    p = _program(tmp_path)
    t = new_topic(p, "Neutrophils", slug="neu")
    assert edits.record(p, "待办", "a", "a") is None  # no change, no entry
    edits.record(p, "数据集", "candidate", "downloaded", where="datasets.yaml GSE1 · status")
    edits.record(t, "待办", "", "- [ ] check Ly6g", "新增", "todo.md")
    other = new_topic(p, "Macrophages", slug="mac")
    edits.record(other, "待办", "", "- [ ] other", "新增", "todo.md")
    assert [e["n"] for e in edits.load(p)] == [1, 2, 3]
    assert (p / edits.FILE).exists() and not (t / edits.FILE).exists()  # one log per big project
    # a sub-topic sees its own entries and the big project's, not its siblings'
    assert [e["n"] for e in edits.unread(t)] == [1, 2]
    edits.mark_read(t)
    assert edits.unread(t) == [] and [e["n"] for e in edits.unread(p)] == [1, 2, 3]
    assert [e["n"] for e in edits.unread(t, agent="antigravity")] == [1, 2]  # own marker per agent
    edits.record(t, "待办", "- [ ] check Ly6g", "- [x] check Ly6g", where="todo.md 第 4 行")
    assert [e["after"] for e in edits.unread(t)] == ["- [x] check Ly6g"]
    s = nb.summarize(t)
    assert s["edits"][0]["unread"] and not s["edits"][-1]["unread"]
    txt = edits.text(edits.unread(t))
    assert "改前: - [ ] check Ly6g" in txt and "改后: - [x] check Ly6g" in txt
    assert edits.diff("a\nb", "a\nc") == ["@@ -1,2 +1,2 @@", " a", "-b", "+c"]


def test_page_saves_are_logged(tmp_path, monkeypatch, capsys):
    from http.server import ThreadingHTTPServer
    from bioflow import notebook_server
    p = _program(tmp_path)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        _post(url, "/api/todo", {"project": "ir", "action": "add", "text": "下载 GSE1"})
        line = nb.read_todos(p)[0]["line"]
        _post(url, "/api/todo", {"project": "ir", "action": "edit", "line": line, "expect": "下载 GSE1", "done": True})
        _post(url, "/api/todo", {"project": "ir", "action": "edit", "line": line, "expect": "stale", "done": False})
        _post(url, "/api/step", {"project": "ir", "dataset": "GSE1", "step": "03", "status": "skip"})
        _post(url, "/api/dataset", {"project": "ir", "id": "GSE1", "status": "analyzing"})
        _post(url, "/api/plan/step", {"project": "ir", "dataset": "GSE1", "step": "integration",
                                      "card": "scvi_integration"})
        st = _post(url, "/api/topic", {"program": "ir", "question": "Neutrophil THBS1"})["state"]
    finally:
        srv.shutdown()
    E = edits.load(p)
    assert [(e["item"], e["action"]) for e in E] == [("待办", "新增"), ("待办", "修改"), ("步骤状态", "修改"),
                                                    ("数据集", "修改"), ("方案方法", "修改"), ("小课题", "新建")]
    assert E[1]["before"] == "- [ ] 下载 GSE1" and E[1]["after"] == "- [x] 下载 GSE1"  # stale edit not logged
    assert (E[2]["before"], E[2]["after"]) == ("todo", "skip")
    assert (E[3]["before"], E[3]["after"]) == ("downloaded", "analyzing")
    assert (E[4]["before"], E[4]["after"]) == ("harmony_integration", "scvi_integration")
    assert all(e["by"] == "user" for e in E)
    g = next(x for x in st["programs"] if x["name"] == "ir")
    assert len(g["edits"]) == 6 and g["edits"][0]["item"] == "小课题"
    monkeypatch.setenv("BIOFLOW_PROJECTS", str(tmp_path))
    cli.main(["edits", "ir"])
    out = capsys.readouterr().out
    assert "6 条新修改" in out and "改后: scvi_integration" in out
    cli.main(["edits", "ir"])
    assert "没有新的修改" in capsys.readouterr().out


def test_two_readers_have_independent_positions(tmp_path):
    p = _program(tmp_path)
    edits.record(p, "decision", "A", "B")
    edits.mark_read(p, agent="first")
    assert len(edits.unread(p, agent="second")) == 1
    assert edits.unread(p, agent="first") == []
