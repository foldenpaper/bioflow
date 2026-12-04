"""环境 pane: kernel inventory, per-step object records, joining them to steps and Drive archives."""
import io
import json
import threading
import types
from contextlib import redirect_stdout
from http.server import ThreadingHTTPServer
from urllib.error import HTTPError
from urllib.request import Request, urlopen

import numpy as np
import pandas as pd
import pytest

from bioflow import _envprobe, envinspect
from bioflow import notebook as nb
from bioflow import provenance as pv


@pytest.fixture(autouse=True)
def _close_runs():
    yield
    for k in list(pv._ACTIVE):
        pv.finish_run(pv._ACTIVE[k]["project"])


def _adata(n_obs=50, n_vars=20, ds="GSE1"):
    import anndata as ad
    import scipy.sparse as sp
    a = ad.AnnData(sp.random(n_obs, n_vars, density=0.2, format="csr", dtype=np.float32),
                   obs=pd.DataFrame({"sample": ["S1"] * n_obs, "cell_type": ["T"] * n_obs},
                                    index=[f"c{i}" for i in range(n_obs)]))
    a.layers["counts"] = a.X.copy()
    a.obsm["X_pca"] = np.zeros((n_obs, 5), dtype=np.float32)
    a.uns["dataset"] = ds
    return a


def _kernel_ns():
    return {"adata": _adata(), "pca": np.ones((10, 3)), "df": pd.DataFrame({"a": [1, 2]}), "k": 3,
            "name": "liver", "genes": ["Alb", "Cyp2e1"], "np": np, "f": lambda x: x, "_hidden": 1,
            "In": [], "mod": types.ModuleType("m")}


def test_probe_lists_user_objects_and_anndata_slots():
    snap = _envprobe.snapshot(_kernel_ns())
    by = {v["name"]: v for v in snap["vars"]}
    assert set(by) == {"adata", "pca", "df", "k", "name", "genes"}  # no modules, functions, _private, In
    a = by["adata"]
    assert (a["kind"], a["n_obs"], a["n_vars"]) == ("anndata", 50, 20)
    assert a["obs"] == ["sample", "cell_type"] and a["layers"] == ["counts"] and a["obsm"] == ["X_pca"]
    assert "dataset" in a["uns"] and a["dataset"] == "GSE1" and a["x"].startswith("csr")
    assert a["bytes"] == sum(a["parts"].values()) and a["parts"]["obsm"] == 50 * 5 * 4
    assert by["pca"]["shape"] == [10, 3] and by["pca"]["bytes"] == 240
    assert by["k"]["value"] == "3" and by["genes"]["value"] == "['Alb', 'Cyp2e1']"
    assert snap["vars"][0]["name"] == "adata"  # largest first
    assert "python" in snap["system"]


def test_cell_runs_in_its_own_namespace_and_parses():
    ns = _kernel_ns()
    ns["__builtins__"] = __builtins__
    before = set(ns)
    buf = io.StringIO()
    with redirect_stdout(buf):
        exec(envinspect.cell(), ns)
    assert set(ns) == before  # the kernel keeps nothing from the probe
    snap = envinspect.parse("some output\n" + buf.getvalue())
    assert {v["name"] for v in snap["vars"]} >= {"adata", "pca"}
    assert len(buf.getvalue()) < 8000  # a few KB, never the object
    with pytest.raises(ValueError):
        envinspect.parse("Traceback: boom")


def test_method_steps_record_their_object(tmp_path):
    from bioflow import methods
    pv.start_run(tmp_path, seed=0)
    a = _adata(n_obs=60)
    a.obs["sample"] = ["S1", "S2"] * 30
    methods.run("normalize_hvg_pca", a, project=tmp_path, dataset="GSE1", n_top_genes=10, n_comps=5, force=True)
    pv.finish_run(tmp_path, "done")
    st = envinspect.step_objects(tmp_path)
    assert st and st[0]["card"] == "normalize_hvg_pca" and st[0]["dataset"] == "GSE1"
    o = st[0]["object"]
    assert o["n_obs"] == 60 and "X_pca" in o["obsm"] and o["bytes"] > 0


def test_panel_links_live_objects_to_step_and_drive_archive(tmp_path):
    prog = tmp_path / "liver"
    prog.mkdir()
    (prog / "project.json").write_text(json.dumps({"topic": "Liver"}), encoding="utf-8")
    pv.start_run(prog, seed=0)
    card = {"id": "leiden_marker_annotation", "slot": "03_annotation", "_dir": tmp_path}
    sid = pv.begin_step(prog, card, "GSE1", {})
    pv.end_step(prog, sid, "done", "", obj=envinspect.describe_step(_adata()))
    pv.finish_run(prog, "done")
    d = prog / "data" / "processed" / "GSE1"
    d.mkdir(parents=True)
    (d / "annotated_ab12.json").write_text(json.dumps({"dataset": "GSE1", "stage": "annotated", "n_obs": 50,
                                                       "n_vars": 20, "time": "2026-12-03T10:00:00"}), encoding="utf-8")
    (d / "annotated_ab12.h5ad").write_bytes(b"x" * 1000)
    ns = {"adata": _adata(), "sub": _adata(n_obs=7)}
    envinspect.save(tmp_path, "bf", _envprobe.snapshot(ns), project="liver", source="auto")
    envinspect.save(tmp_path, "other", _envprobe.snapshot({"x": 1}), project="kidney")
    out = envinspect.panel(tmp_path, prog)
    assert [s["session"] for s in out["live"]] == ["bf"]  # only this topic's sessions
    by = {v["name"]: v for v in out["live"][0]["vars"]}
    assert by["adata"]["origin"]["slot"] == "03_annotation" and by["adata"]["origin"]["exact"]
    assert by["adata"]["archive"]["path"].endswith("annotated_ab12.h5ad")
    assert by["sub"]["origin"] is None and by["sub"]["archive"] is None
    assert out["steps"][0]["card"] == "leiden_marker_annotation"
    assert len(envinspect.panel(tmp_path)["live"]) == 2  # the Colab page shows every session


def test_env_api_and_refresh(tmp_path, monkeypatch):
    from bioflow import colab_monitor as cm
    from bioflow import drive_sync as ds
    from bioflow import notebook_server
    p = tmp_path / "p"
    p.mkdir()
    (p / "project.json").write_text(json.dumps({"topic": "Liver IR"}), encoding="utf-8")
    nb.init_notebook(p, [{"id": "GSE1", "modality": "scRNA-seq", "role": "主数据集", "status": "downloaded"}])
    monkeypatch.setattr(cm, "status", lambda base, max_age=10.0: {"sessions": [{"name": "bf", "project": "p"}]})

    def fake_exec(session, code, what, timeout=300):
        ns = {"adata": _adata(), "__builtins__": __builtins__}
        buf = io.StringIO()
        with redirect_stdout(buf):
            exec(code, ns)
        return buf.getvalue()
    monkeypatch.setattr(ds, "_exec_code", fake_exec)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path))
    port = srv.server_address[1]
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{port}"

    def post(path, body):
        return urlopen(Request(url + path, data=json.dumps(body).encode(), method="POST",
                               headers={"Content-Type": "application/json"}))
    try:
        assert json.loads(urlopen(url + "/api/env?project=p").read())["live"] == []
        with pytest.raises(HTTPError) as e:
            post("/api/env/refresh", {"session": "nope"})
        assert e.value.code == 404
        out = json.loads(post("/api/env/refresh", {"session": "bf", "project": "p"}).read())
        snap = out["live"][0]
        assert snap["session"] == "bf" and snap["project"] == "p" and snap["source"] == "manual"
        assert snap["vars"][0]["name"] == "adata" and snap["vars"][0]["archive"] is None
        assert (tmp_path / "_runs" / "env" / "bf.json").exists()
        html = urlopen(url + "/").read().decode()
        assert "/assets/env.js" in html and "envSection" in urlopen(url + "/assets/env.js").read().decode()
    finally:
        srv.shutdown()


def test_run_script_takes_a_snapshot_after_the_script(tmp_path, monkeypatch):
    import subprocess
    from bioflow import colab_monitor as cm
    calls = []
    monkeypatch.setattr(cm, "colab_bin", lambda: "colab")
    monkeypatch.setattr(cm.subprocess, "run", lambda cmd, **kw: subprocess.CompletedProcess(cmd, 1, "", ""))
    monkeypatch.setattr(envinspect, "snapshot", lambda base, s, project=None, source="manual", timeout=90:
                        calls.append((s, project, source)))
    with pytest.raises(RuntimeError):  # the parameter cell failed
        cm.run_script(tmp_path, "bf", "x.py", {}, None, None)
    assert calls == [("bf", None, "auto")]  # the snapshot is still taken
