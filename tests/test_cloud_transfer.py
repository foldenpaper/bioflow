"""Exercise actual copy/verify/receipt logic with isolated stores; no account or runtime needed."""
import csv
import hashlib
import io
import json
import subprocess
import zipfile
from pathlib import Path

import pytest

from bioflow import cli, cloud, drive_sync, ssh
from bioflow.transfer import bridge, ssh_worker, stores


def md5(data):
    return hashlib.md5(data).hexdigest()


class Bucket:
    program = "study"

    def __init__(self, files, google=False):
        self.files = dict(files)
        self.google = google
        self.versions = []
        self.writes = []
        self.reads = []
        self.bad = False

    def stat(self, key):
        if key not in self.files:
            return None
        value = self.files[key]
        attr = "md5" if self.google else "revision"
        return {"id": key, "size": len(value), attr: md5(value)}

    def scan(self):
        return {k: self.stat(k) for k in self.files}

    def get(self, key, meta, path):
        self.reads.append(key)
        path.write_bytes(self.files[key])

    def put(self, key, path, replace=False, version=False):
        if version:
            self.versions.append(path.read_bytes())
            return
        assert (key in self.files) == replace
        self.writes.append(key)
        self.files[key] = (b"x" * path.stat().st_size if self.bad else path.read_bytes())


def actions(result):
    return {k: v["action"] for k, v in result["actions"].items()}


def test_bidirectional_cycle_versions_and_no_delete():
    g = Bucket({"report/a": b"old", "raw/original": b"raw"}, True)
    b = Bucket({"from ssh": b"bio", "raw/original": b"raw"})
    plan = bridge.reconcile(g, b, {})
    assert actions(plan) == {"report/a": "to-baidu", "from ssh": "to-drive", "raw/original": "compare"}
    assert not g.writes and not b.writes and not g.reads and not b.reads
    first = bridge.reconcile(g, b, {}, True)
    assert g.files == b.files
    assert len(first["state"]) == 3
    g.reads.clear()
    b.reads.clear()
    assert not bridge.reconcile(g, b, first["state"], True)["actions"]
    assert not g.reads and not b.reads

    g.files["report/a"] = b"new"
    b.files["from ssh"] = b"second"
    b.files["raw/original"] = b"RAW"
    second = bridge.reconcile(g, b, first["state"], True)
    assert actions(second) == {"report/a": "to-baidu", "from ssh": "to-drive", "raw/original": "conflict"}
    assert g.versions == [b"bio"] and b.versions == [b"old"]
    assert g.files["raw/original"] == b"raw"
    assert g.files["from ssh"] == b"second" and b.files["report/a"] == b"new"
    del b.files["from ssh"]
    g.files["report/a"] = b"111"
    b.files["report/a"] = b"222"
    third = bridge.reconcile(g, b, second["state"], True)
    assert actions(third)["from ssh"] == "missing"
    assert actions(third)["report/a"] == "conflict"
    assert g.files["report/a"] != b.files["report/a"]
    assert g.files["from ssh"] == b"second" and "from ssh" not in b.files


def test_readback_corruption_does_not_advance_receipt():
    g = Bucket({"new": b"aaa"}, True)
    b = Bucket({})
    b.bad = True
    result = bridge.reconcile(g, b, {}, True)
    assert not result["state"]
    assert actions(result)["new"] == "failed"
    assert actions(bridge.reconcile(g, b, {}, True))["new"] == "conflict"


def test_concurrent_destination_change(monkeypatch):
    g, b = Bucket({"a": b"123"}, True), Bucket({})
    def changed(key):
        return {"id": 4, "size": 3}
    monkeypatch.setattr(b, "stat", changed)
    assert actions(bridge.reconcile(g, b, {}, True)) == {"a": "failed"}
    assert not b.writes


def test_initial_snapshot_does_not_recreate_or_overwrite():
    archived = {"size": 3, "archive": True, "md5": md5(b"old")}
    g = {"size": 3, "id": 1, "md5": md5(b"new")}
    assert bridge.classify("a", None, archived, None) == "archive-only"
    assert bridge.classify("a", g, archived, None) == "to-baidu"
    assert bridge.classify("a", g, {**archived, "ambiguous": True}, None) == "conflict"
    assert bridge.classify("a", g, archived, {"drive": g, "baidu": {"id": 5}}) == "missing"
    assert bridge.classify("data/raw/a", g, archived, None) == "conflict"


def test_notes_and_no_delete_or_size_only_match():
    g = Bucket({"a": b"xx", "empty": b""}, True)
    b = Bucket({"a": b"yy", "topics/t/todo.md": b"new"})
    result = bridge.reconcile(g, b, {}, True)
    assert actions(result) == {"a": "conflict", "topics/t/todo.md": "conflict", "empty": "failed"}
    assert not g.writes and not b.writes


@pytest.mark.parametrize("path", ["", "../tmp", "/abc", "a//b", "a/./b", "ab:c", "a\\b", "-cmd", "x\ny"])
def test_path_rejection(path):
    with pytest.raises(ValueError):
        stores.relative(path)


@pytest.mark.parametrize("path", ["data/.env", "a/b.aria2", ".licenses/x", "a/rclone.conf", "_runs/bf",
                                  "results/unfinished.part", "test/.ipynb_checkpoints/temp", "q/.env.local"])
def test_excludes(path):
    assert not stores.allowed(path)


def test_baidu_pagination_paths_and_upload_receipt(monkeypatch, tmp_path):
    calls = []
    def command(*args, **kwargs):
        calls.append(args)
        if args[0] == "upload":
            return {"saved_path": "/apps/bdpan/" + args[2] + "(1)"}
        n = int(args[-1])
        return [{"path": f"/apps/bdpan/root/{i}", "isdir": False} for i in range(n, min(503, n+500))]
    monkeypatch.setattr(stores, "bdpan", command)
    b = stores.Baidu("study")
    assert len(b.ls("root")) == 503 and calls[1][-1] == "500"
    path = tmp_path/"a"
    path.write_bytes(b"a")
    with pytest.raises(RuntimeError, match="重命名"):
        b.put("a", path)
    assert calls[-1][2] == "bioflow_projects/study/a"
    assert "--overwrite" not in calls[-1]


def test_listing_error_and_secrets(monkeypatch):
    monkeypatch.setattr(stores, "invoke", lambda *a: subprocess.CompletedProcess([], 1, b'{"error":"SECRET"}', b""))
    with pytest.raises(RuntimeError) as err:
        stores.Baidu("study").scan()
    assert "SECRET" not in str(err.value)


def test_duplicate_drive_paths(monkeypatch):
    d = stores.Drive("study", "gdrive", "bioflow_projects", "cfg")
    f = {"Path": "a", "IsDir": False, "Hashes": {"md5": md5(b"a")}, "Size": 1}
    listings = iter([[{"Name": "study", "IsDir": True}], [f, f, {**f, "Path": "b"}]])
    monkeypatch.setattr(d, "call", lambda *a, **kw: next(listings))
    files = d.scan()
    assert files["a"]["ambiguous"] and not files["b"].get("ambiguous")


def test_ssh_download_and_upload_only_outputs(tmp_path):
    store = Bucket({"data/raw/a": b"x", "results/b": b"y", "other": b"not wanted"})
    files = store.scan()
    before = ssh_worker.fetch(store, tmp_path, files, ["data/raw", "results/b"], "", {"todo.md": "local"})
    assert not (tmp_path/"other").exists()
    assert before == {"data/raw/a": md5(b"x"), "results/b": md5(b"y")}
    (tmp_path/"results/b").write_bytes(b"new")
    (tmp_path/"results/c").write_bytes(b"out")
    (tmp_path/"results/log.tmp").touch()
    assert ssh_worker.upload_outputs(store, tmp_path, before, files) == 2
    assert store.writes == ["results/b", "results/c"]
    assert store.versions == [b"y"]
    (tmp_path/"data/raw/a").write_bytes(b"changed")
    with pytest.raises(RuntimeError, match="原始数据"):
        ssh_worker.upload_outputs(store, tmp_path, before, files)


def test_ssh_subtopic_and_stale_baseline(tmp_path):
    b = Bucket({"topics/one/a": b"1", "topics/two/b": b"2", "main.txt": b"3"})
    before = ssh_worker.fetch(b, tmp_path, b.scan(), [], "one", {})
    assert list(before) == ["topics/one/a"]
    with pytest.raises(RuntimeError, match="版本"):
        ssh_worker.fetch(b, tmp_path, b.scan(), [], "two", {}, {"topics/two/b": {"baidu": {}}})
    with pytest.raises(RuntimeError, match="未找到"):
        ssh_worker.fetch(b, tmp_path, b.scan(), ["missing"], "", {})


def seed(base):
    p = base/"mouse_liver"
    t = p/"topics"/"spatial"
    t.mkdir(parents=True)
    (p/"project.json").write_text('{"topic":"小鼠肝损伤","aliases":["主实验"]}')
    (t/"project.json").write_text('{"topic":"小鼠肝损伤空间转录组"}')
    (p/"plan.yaml").write_text("status: approved")
    (p/"datasets.yaml").write_text("- id: GSE999\n")


def test_local_resolution_and_ambiguous_no_ssh(tmp_path, monkeypatch):
    seed(tmp_path)
    assert cloud.resolve(tmp_path, "mouse_liver") == "mouse_liver"
    assert cloud.resolve(tmp_path, "主实验") == "mouse_liver"
    # BioFlow's children share their parent's datasets.yaml.
    with pytest.raises(ValueError, match="mouse_liver/spatial"):
        cloud.resolve(tmp_path, "GSE999")
    assert cloud.resolve(tmp_path, "GSE999 空间") == "mouse_liver/spatial"
    assert cloud.resolve(tmp_path, "LIVER 空间") == "mouse_liver/spatial"
    monkeypatch.setenv("BIOFLOW_PROJECTS", str(tmp_path))
    monkeypatch.setattr(ssh, "ssh", lambda *a: pytest.fail("should not invoke SSH"))
    with pytest.raises(ValueError, match="候选"):
        ssh.main(["小鼠肝损伤", "--authorize"])
    with pytest.raises(ValueError):
        ssh.main(["主实验", "--pull", "../a", "--authorize"])


def test_manifest_is_read_only(tmp_path):
    csvfile = tmp_path/"backup.csv"
    with csvfile.open("w", encoding="utf-8-sig") as f:
        writer = csv.writer(f)
        writer.writerow(["原始相对路径","文件字节数","保存形式","百度目录内的相对路径","MD5"])
        for name in ("a", "a", "b", "_runs/a"):
            path = "bioflow_projects/study/"+name
            writer.writerow([path, 2, "整文件", path, md5(b"12")])
    index = cloud.archive_index("study", csvfile)
    assert index["a"]["ambiguous"] and index["b"]["md5"] == md5(b"12")
    assert set(index) == {"a", "b"}


def test_queue_dry_run_and_concurrent_events(tmp_path, monkeypatch):
    monkeypatch.setenv("BIOFLOW_SYNC_STATE", str(tmp_path/"state"))
    monkeypatch.setenv("BIOFLOW_BACKUP_CSV", str(tmp_path/"absent"))
    cloud.enqueue(tmp_path, "study/t", "baidu")
    def fake(session, task):
        if session == "raced":
            cloud.enqueue(tmp_path, "study", "gdrive")
        return {"total": 1, "state": {}, "actions": {}}
    monkeypatch.setattr(cloud, "bridge_job", fake)
    cloud.sync_one(tmp_path, "study", "sync", False)
    assert "study" in cloud.summary(tmp_path)["pending"]
    cloud.sync_one(tmp_path, "study", "raced", True)
    assert set(cloud.summary(tmp_path)["pending"]["study"]["origins"]) >= {"baidu", "gdrive"}
    cloud.sync_one(tmp_path, "study", "sync", True)
    assert not cloud.summary(tmp_path)["pending"]


def test_only_selected_remote_and_no_lifecycle(tmp_path, monkeypatch):
    cfg = tmp_path/"rclone.conf"
    cfg.write_text("[gdrive]\ntype = drive\ntoken = GOOD\n[other]\ntoken = BAD\n")
    monkeypatch.setattr(cloud.baidu_sync, "find_rclone_conf", lambda: cfg)
    uploaded, cells = {}, []
    def upload(session, path, remote, label):
        uploaded[Path(remote).name] = Path(path).read_bytes()
    def execute(session, code, *args, **kwargs):
        cells.append(code)
        compile(code, "remote", "exec")
    def download(op, *args, **kw):
        assert op == "download"
        Path(args[-1]).write_text('{"state": {}}')
        return subprocess.CompletedProcess([], 0, "", "")
    monkeypatch.setattr(drive_sync, "_exec_code", execute)
    monkeypatch.setattr(drive_sync, "_upload", upload)
    monkeypatch.setattr(drive_sync, "_colab", download)
    task = {"program": "study", "remote": "gdrive"}
    assert cloud.bridge_job("dedicated", task) == {"state": {}}
    assert b"GOOD" in uploaded["rclone.conf"] and b"BAD" not in uploaded["rclone.conf"]
    assert all("GOOD" not in cell for cell in cells)
    assert "rmtree" in cells[-1]
    with zipfile.ZipFile(io.BytesIO(uploaded["worker.zip"])) as z:
        assert "transfer/bridge.py" in z.namelist()
        assert all(name.endswith(".py") for name in z.namelist())


def test_cli_status_no_network(tmp_path, monkeypatch, capsys):
    monkeypatch.setenv("BIOFLOW_PROJECTS", str(tmp_path))
    cli.main(["colab", "sync", "--status"])
    assert json.loads(capsys.readouterr().out) == {"last": None, "pending": {}}


def test_initial_ssh_result_uses_migration_as_ancestor():
    g = Bucket({"x": b"before", "plan.yaml": b"old"}, google=True)
    b = Bucket({"x": b"after", "plan.yaml": b"new"})
    b.archive = {"x": {"size": 6, "md5": md5(b"before")},
                 "plan.yaml": {"size": 3, "md5": md5(b"old")}}
    result = bridge.reconcile(g, b, {}, True)
    assert actions(result) == {"x": "to-drive", "plan.yaml": "conflict"}
    assert g.files["x"] == b"after" and g.files["plan.yaml"] == b"old"


def test_resume_limited_batch():
    g, b = Bucket({"a": b"1", "b": b"2"}, True), Bucket({})
    first = bridge.reconcile(g, b, {}, True, 1)
    assert actions(first) == {"a": "to-baidu", "b": "deferred"}
    second = bridge.reconcile(g, b, first["state"], True, 1)
    assert actions(second) == {"b": "to-baidu"}
    assert b.writes == ["a", "b"]


def test_real_ssh_protocol_without_cloud(monkeypatch, tmp_path):
    seed(tmp_path)
    task = {}
    def fake(host, request, base):
        task.update(request)
        return 0
    monkeypatch.setattr(ssh, "ssh", fake)
    monkeypatch.setenv("BIOFLOW_PROJECTS", str(tmp_path))
    monkeypatch.setenv("BIOFLOW_SYNC_STATE", str(tmp_path/"_sync"))
    script = tmp_path/"analysis.py"
    script.write_text("print(1)")
    assert ssh.main(["空间", "--pull", "data/raw", "--script", str(script), "--authorize"]) == 0
    assert task["program"] == "mouse_liver"
    assert task["topic"] == "spatial" and task["notes"]["plan.yaml"].startswith("status:")
    assert "gdrive" not in json.dumps(task)
    cloud.enqueue(tmp_path, "mouse_liver", "gdrive")
    with pytest.raises(RuntimeError, match="待同步"):
        ssh.main(["空间", "--authorize"])


def test_baidu_live_over_snapshot_and_verified_empty(tmp_path, monkeypatch):
    backup = {"a": {"size": 2, "md5": md5(b"ab")}, "e": {"size": 0, "md5": md5(b"")}}
    b = stores.Baidu("study", backup)
    m = {stores.ARCHIVE: {"study": {"isdir": True}}, "": {stores.LIVE: {"isdir": True}},
         stores.LIVE: {"study": {"isdir": True}},
         b.root: {"a": {"isdir": False, "fsid": 342, "size": 7}}}
    monkeypatch.setattr(b, "ls", lambda folder: m[folder])
    files = b.scan()
    assert files["e"]["archive"] and not files["a"].get("archive")
    assert b.stat("a")["id"] == "342" and files["a"]["size"] == 7
    assert stores.download(b, "e", files["e"], tmp_path/"e") == md5(b"")
    m[stores.ARCHIVE] = {}
    with pytest.raises(RuntimeError, match="账号"):
        b.scan()


def test_interrupted_first_apply_stays_queued(tmp_path, monkeypatch):
    monkeypatch.setenv("BIOFLOW_SYNC_STATE", str(tmp_path/"state"))
    monkeypatch.setenv("BIOFLOW_BACKUP_CSV", str(tmp_path/"absent"))
    def interrupted(*a):
        raise KeyboardInterrupt()
    monkeypatch.setattr(cloud, "bridge_job", interrupted)
    with pytest.raises(KeyboardInterrupt):
        cloud.sync_one(tmp_path, "first", "sync", True)
    assert cloud.summary(tmp_path)["pending"]["first"]["origins"] == ["incomplete"]
    assert not (cloud.state_dir(tmp_path)/"first.state.json").exists()


def test_ssh_auth_stays_in_selected_session(monkeypatch, capsys):
    import sys
    calls = []
    monkeypatch.setattr(sys, "stdin", io.StringIO("\n"))
    def login(cmd):
        calls.append(cmd)
        data = ({"auth_url": "https://pan.baidu.com/authorize"} if len(calls) == 1
                else {"status": "authenticated", "token": "never print me"})
        return subprocess.CompletedProcess(cmd, 0, json.dumps({"data": data}))
    monkeypatch.setattr(ssh_worker, "invoke", login)
    ssh_worker.authorize()
    assert "--confirmed" in calls[0] and "--confirmed" not in calls[1]
    out = capsys.readouterr().out
    assert "pan.baidu.com" in out and "never print me" not in out
