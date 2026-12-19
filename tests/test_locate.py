"""Projects keep their ID wherever their folder sits: group folders, renames, duplicates, sync."""
import base64
import json
import tarfile

import pytest

from bioflow import datalinks, drive_sync as ds, locate as L, notebook as nb
from bioflow.project import init_project, new_topic, projects_base, resolve_topic, topic_id
from bioflow.transfer import stores


def _proj(folder, pid=None, topic="t"):
    folder.mkdir(parents=True)
    meta = {"topic": topic}
    if pid:
        meta["id"] = pid
    (folder / "project.json").write_text(json.dumps(meta), encoding="utf-8")
    nb.init_notebook(folder)
    return folder


def test_flat_projects_work_as_before(tmp_path):
    p = _proj(tmp_path / "ir")
    assert L.locate(tmp_path, "ir") == p and resolve_topic(tmp_path, "ir") == p and topic_id(p) == "ir"
    assert resolve_topic(tmp_path, "new_one") == tmp_path / "new_one"  # unknown: where a new one goes
    with pytest.raises(L.ProjectNotFound):
        L.locate(tmp_path, "new_one")
    with pytest.raises(ValueError):
        resolve_topic(tmp_path, "../x")
    with pytest.raises(ValueError):
        L.locate(tmp_path, "_runs")


def test_groups_rename_and_index(tmp_path):
    a = _proj(tmp_path / "CRLM" / "空间转录组" / "原位力学研究", pid="crlm_insitu")
    b = _proj(tmp_path / "IR" / "hepatic_ir")
    _proj(tmp_path / "_runs" / "not_a_project")            # underscore folders are never scanned
    _proj(tmp_path / "CRLM" / "x" / "y" / "z" / "too_deep")  # deeper than MAX_DEPTH
    (b / "results" / "nested").mkdir(parents=True)
    _proj(b / "data" / "inner")                             # never enters a project
    assert L.locate(tmp_path, "crlm_insitu") == a and topic_id(a) == "crlm_insitu"
    assert L.locate(tmp_path, "hepatic_ir") == b
    idx = L.read_index(tmp_path)
    assert idx == {"crlm_insitu": "CRLM/空间转录组/原位力学研究", "hepatic_ir": "IR/hepatic_ir"}
    assert L.check(tmp_path)["groups"] == ["CRLM", "CRLM/空间转录组", "IR"]
    assert projects_base(a) == tmp_path and projects_base(a / "topics" / "s") == tmp_path
    # the folder moves and is renamed: the stale index is noticed and rebuilt
    moved = tmp_path / "归档" / "旧的力学"
    moved.parent.mkdir()
    a.rename(moved)
    assert L.locate(tmp_path, "crlm_insitu") == moved
    assert L.read_index(tmp_path)["crlm_insitu"] == "归档/旧的力学"
    assert [topic_id(p) for p in nb.list_projects(tmp_path)] == ["crlm_insitu", "hepatic_ir"]


def test_subtopics_follow_their_program(tmp_path):
    p = _proj(tmp_path / "CRLM" / "zlj", pid="zlj")
    t = new_topic(p, "natural course", slug="nc")
    assert topic_id(t) == "zlj/nc" and resolve_topic(tmp_path, "zlj/nc") == t
    assert json.loads((t / "project.json").read_text(encoding="utf-8"))["parent"] == "zlj"
    t2 = new_topic(p, "from nc", slug="nc2", derived_from="nc")
    assert json.loads((t2 / "project.json").read_text(encoding="utf-8"))["derived_from"]["topic"] == "zlj/nc"
    snap = nb.snapshot(tmp_path)
    g = snap["programs"][0]
    assert g["name"] == "zlj" and g["group"] == "CRLM" and g["folder"] == "zlj"
    assert {"zlj/nc", "zlj/nc2"} <= {t["name"] for t in snap["projects"]}
    assert all(t["program"] == "zlj" for t in snap["projects"])


def test_duplicates_stop_reads_and_writes(tmp_path):
    _proj(tmp_path / "apap")
    _proj(tmp_path / "肝损伤" / "apap")           # e.g. an old machine re-created the flat copy
    with pytest.raises(L.DuplicateProjectError):
        L.locate(tmp_path, "apap")
    with pytest.raises(L.DuplicateProjectError):
        resolve_topic(tmp_path, "apap")
    rep = L.check(tmp_path)
    assert rep["duplicates"] == {"apap": ["apap", "肝损伤/apap"]}
    snap = nb.snapshot(tmp_path)
    assert snap["duplicates"] and not snap["programs"]
    # the fast path also catches it once the index knows the other copy
    (tmp_path / "apap" / "project.json").unlink()
    for f in ("datasets.yaml", "progress.md", "todo.md"):
        (tmp_path / "apap" / f).unlink(missing_ok=True)
    assert L.locate(tmp_path, "apap") == tmp_path / "肝损伤" / "apap"


def test_init_project_reuses_a_moved_project(tmp_path):
    p = init_project("My Topic", tmp_path)
    assert json.loads((p / "project.json").read_text(encoding="utf-8"))["id"] == "my_topic"
    grp = tmp_path / "接单" / "my_topic"
    grp.parent.mkdir()
    p.rename(grp)
    assert init_project("My Topic", tmp_path) == grp and not (tmp_path / "my_topic").exists()


def test_stamp_ids(tmp_path):
    a = _proj(tmp_path / "G" / "alpha")
    b = tmp_path / "beta"
    b.mkdir()
    (b / "progress.md").write_text("# x\n", encoding="utf-8")  # an old project without project.json
    assert L.stamp_ids(tmp_path, dry_run=True) == ["alpha", "beta"]
    assert "id" not in json.loads((a / "project.json").read_text(encoding="utf-8"))
    assert L.stamp_ids(tmp_path) == ["alpha", "beta"]
    meta = json.loads((a / "project.json").read_text(encoding="utf-8"))
    assert meta["id"] == "alpha" and meta["topic"] == "t"
    assert json.loads((b / "project.json").read_text(encoding="utf-8")) == {"id": "beta"}
    assert L.stamp_ids(tmp_path) == [] and not L.check(tmp_path)["unstamped"]
    a.rename(tmp_path / "G" / "改名后")
    assert L.locate(tmp_path, "alpha") == tmp_path / "G" / "改名后"


def test_sync_back_writes_into_the_grouped_project(tmp_path):
    drive = tmp_path / "drive"
    p = _proj(drive / "CRLM" / "原位", pid="crlm_x")
    (p / "topics" / "s").mkdir(parents=True)
    vm = tmp_path / "vm"                       # the VM keeps the flat <base>/<id>
    v = _proj(vm / "crlm_x", pid="crlm_x")
    (v / "results" / "tables").mkdir(parents=True)
    (v / "results" / "tables" / "a.csv").write_text("x\n1\n", encoding="utf-8")
    (v / "topics" / "s" / "results").mkdir(parents=True)
    (v / "topics" / "s" / "results" / "b.txt").write_text("b", encoding="utf-8")
    assert nb.sync_projects(vm, drive) == ["crlm_x", "crlm_x/s"]
    assert (p / "results" / "tables" / "a.csv").is_file() and (p / "topics" / "s" / "results" / "b.txt").is_file()
    assert not (drive / "crlm_x").exists()
    _proj(drive / "crlm_x", pid="crlm_x")
    with pytest.raises(L.DuplicateProjectError):
        nb.sync_projects(vm, drive)


def _payload(script):
    b64 = script.split('b64decode("', 1)[1].split('"', 1)[0]
    return json.loads(base64.b64decode(b64).decode("utf-8"))


def test_drive_side_uses_the_group_path_vm_side_stays_flat(tmp_path):
    p = _proj(tmp_path / "CRLM" / "原位", pid="crlm_x")
    assert ds.drive_rel(tmp_path, "crlm_x/topics/s") == "CRLM/原位"
    pl = _payload(ds.render_vm_script("push", "crlm_x", rel=ds.drive_rel(tmp_path, "crlm_x")))
    assert pl["dst"] == "gdrive:bioflow_projects/CRLM/原位" and pl["local"].endswith("/bioflow_projects/crlm_x")
    assert _payload(ds.render_vm_script("push", "prog"))["dst"] == "gdrive:bioflow_projects/prog"
    with pytest.raises(ValueError):
        ds.render_vm_script("push", "crlm_x", rel="../x")
    assert ds._notebook_members(tmp_path, "crlm_x") == sorted(
        f for f in (p / n for n in ("project.json", "datasets.yaml", "progress.md")) if f.is_file())
    (tmp_path / "_data_links.json").write_text(json.dumps({"links": {}}), encoding="utf-8")
    out = ds._tar(ds._notebook_members(tmp_path, "crlm_x"), p, tmp_path / "in.tgz", prefix="crlm_x/",
                  extra=[(tmp_path / "_data_links.json", "_data_links.json")])
    with tarfile.open(out) as t:
        names = t.getnames()
    assert "crlm_x/project.json" in names and "_data_links.json" in names
    assert stores.Drive("crlm_x", "gdrive", "bioflow_projects", "c", "CRLM/原位").root == "gdrive:bioflow_projects/CRLM/原位"
    assert stores.Drive("crlm_x", "gdrive", "bioflow_projects", "c").root == "gdrive:bioflow_projects/crlm_x"


def test_data_links_follow_a_moved_folder(tmp_path, monkeypatch):
    root = tmp_path / "MyDrive"
    base = root / "bioflow_projects"
    monkeypatch.setenv("BIOFLOW_MYDRIVE", str(root))
    p = _proj(base / "CRLM" / "insitu", pid="insitu")
    (p / "datasets.yaml").write_text(
        "- id: GSE1\n  source: MyDrive/CRLM_InSitu_Spatial/03/processed/x.RDS\n"
        "- id: GSE2\n  source: MyDrive/Gone_Folder/a\n- id: GSE3\n  source: GEO\n", encoding="utf-8")
    data = root / "CRLM_InSitu_Spatial" / "03" / "processed"
    data.mkdir(parents=True)
    (data / "x.RDS").write_text("r", encoding="utf-8")
    assert datalinks.split_ref("/content/drive/MyDrive/A/b/c") == ("A", "b/c")
    assert datalinks.split_ref("/Users/u/Library/CloudStorage/GoogleDrive-a@b.c/我的云端硬盘/A/b") == ("A", "b")
    rep = datalinks.check(base)
    assert [r["state"] for r in rep["refs"]] == ["ok", "missing"]
    # the user moves the data folder into a group: found, registered, followed
    (root / "CRLM").mkdir()
    (root / "CRLM_InSitu_Spatial").rename(root / "CRLM" / "CRLM_InSitu_Spatial")
    assert datalinks.check(base, heal=False)["refs"][0]["state"] == "missing"
    assert datalinks.find("CRLM_InSitu_Spatial", base) == ["CRLM/CRLM_InSitu_Spatial"]
    rep = datalinks.check(base, heal=True)
    assert rep["refs"][0]["state"] == "moved" and rep["links"] == {"CRLM_InSitu_Spatial": "CRLM/CRLM_InSitu_Spatial"}
    assert datalinks.data_path("MyDrive/CRLM_InSitu_Spatial/03/processed/x.RDS", base).read_text() == "r"
    assert datalinks.remote_path("CRLM_InSitu_Spatial/03", base) == "gdrive:CRLM/CRLM_InSitu_Spatial/03"
    with pytest.raises(FileNotFoundError):
        datalinks.relink("X", "nowhere", base)
    (root / "CRLM" / "CRLM_InSitu_Spatial").rename(root / "CRLM_InSitu_Spatial")
    datalinks.relink("CRLM_InSitu_Spatial", "CRLM_InSitu_Spatial", base)  # back to its old place: entry dropped
    assert datalinks.read_links(base) == {}


def test_program_meta_is_display_only(tmp_path):
    p = _proj(tmp_path / "CRLM" / "insitu", pid="insitu")
    q = _proj(tmp_path / "plain")
    assert nb.set_program_meta(q, {}) == {} and json.loads((q / "project.json").read_text(encoding="utf-8"))["id"] == "plain"
    before = sorted(x.relative_to(tmp_path) for x in tmp_path.rglob("*") if x.name not in ("project.json", "_index.json"))
    assert nb.set_program_meta(p, {"group": " 接单 / 胃 ", "tags": "急, 付费，急", "starred": 1}) == {
        "group": "接单/胃", "tags": ["急", "付费"], "starred": True}
    g = nb.snapshot(tmp_path)["programs"][0]
    assert (g["group"], g["folder_group"], g["location"], g["tags"], g["starred"]) == (
        "接单/胃", "CRLM", "CRLM/insitu", ["急", "付费"], True)
    assert nb.set_program_meta(p, {"group": "", "starred": False, "archived": True}) == {
        "group": "", "starred": False, "archived": True}
    meta = json.loads((p / "project.json").read_text(encoding="utf-8"))
    assert meta["id"] == "insitu" and "group" not in meta and meta["archived"] is True
    assert nb.snapshot(tmp_path)["programs"][0]["group"] == "CRLM"
    after = sorted(x.relative_to(tmp_path) for x in tmp_path.rglob("*") if x.name not in ("project.json", "_index.json"))
    assert before == after  # nothing moved
    for bad in ({"group": "../x"}, {"tags": ["x" * 31]}, {"tags": [str(i) for i in range(13)]}):
        with pytest.raises(ValueError):
            nb.set_program_meta(p, bad)
