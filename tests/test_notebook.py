"""Project notebook: plain-text files round-trip, step updates, todos, Colab merge, web view."""
import json
import threading
import urllib.request

from bioflow import notebook as nb


def _proj(tmp_path, name="p"):
    p = tmp_path / name
    p.mkdir()
    (p / "project.json").write_text(json.dumps({"topic": "Liver IR", "status": "analysis"}), encoding="utf-8")
    nb.init_notebook(p, [{"id": "GSE1", "modality": "scRNA-seq", "role": "主数据集", "status": "downloaded"},
                         {"id": "GSE2", "modality": "spatial", "status": "candidate"}])
    return p


def test_init_and_steps(tmp_path):
    p = _proj(tmp_path)
    prog = nb.read_progress(p)
    assert list(prog["datasets"]) == ["GSE1"]  # only datasets with a role get step rows
    assert [r["step"] for r in prog["datasets"]["GSE1"]] == nb.SC_STEPS
    nb.set_step(p, "GSE1", "01", "done", method="qc_mad_filtering", note="kept 900")
    nb.set_step(p, "GSE1", "01_qc_preprocessing", "done", method="normalize_hvg_pca")
    row = next(r for r in nb.read_progress(p)["datasets"]["GSE1"] if r["step"] == "01_qc_preprocessing")
    assert row["status"] == "done" and row["method"] == "qc_mad_filtering, normalize_hvg_pca"
    assert row["note"] == "kept 900"
    assert next(d for d in nb.read_datasets(p) if d["id"] == "GSE1")["status"] == "analyzing"
    nb.set_step(p, "GSE2", "06", "failed", note="a | b")  # pipe must not break the table
    s = nb.summarize(p)
    assert s["stats"]["steps_done"] == 1 and s["stats"]["failed"] == 1
    assert nb.read_progress(p)["log"][0].endswith("a | b")


def test_record_method_run_never_raises(tmp_path):
    nb.record_method_run(None, {"slot": "01_qc_preprocessing", "id": "x"}, None, "done")
    p = _proj(tmp_path)
    nb.record_method_run(p, {"slot": "nonsense", "id": "x"}, "GSE1", "done")  # prints, no raise


def test_todos(tmp_path):
    p = _proj(tmp_path)
    nb.add_todo(p, "审阅 plan.md", due="2026-12-01", important=True)
    nb.add_todo(p, "下载 GSE1")
    t = nb.read_todos(p)
    assert [x["text"] for x in t] == ["审阅 plan.md", "下载 GSE1"]
    assert t[0]["due"] == "2026-12-01" and t[0]["important"] and not t[1]["important"]
    assert not nb.edit_todo(p, t[1]["line"], "stale text", done=True)
    assert nb.edit_todo(p, t[1]["line"], "下载 GSE1", done=True)
    assert nb.read_todos(p)[1]["done"]
    assert nb.edit_todo(p, t[0]["line"], "审阅 plan.md", delete=True)
    assert [x["text"] for x in nb.read_todos(p)] == ["下载 GSE1"]


def test_sync_from_colab_merges(tmp_path):
    local = tmp_path / "local"
    vm = tmp_path / "vm"
    local.mkdir(), vm.mkdir()
    a = _proj(local)
    nb.add_todo(a, "local todo")
    nb.set_step(a, "GSE1", "00", "done", note="local")
    b = vm / "p"
    b.mkdir()
    (b / "results").mkdir()
    (b / "results" / "t.csv").write_text("x\n1\n", encoding="utf-8")
    nb.write_progress(b, {"datasets": {"GSE1": [{"step": "03_annotation", "label": "聚类注释", "status": "done",
                                                 "method": "leiden", "updated": "2099-01-01 00:00", "note": ""}]},
                          "log": ["2099-01-01 00:00 · GSE1 · 03 聚类注释 → done"]})
    (b / "todo.md").write_text("# 待办\n- [ ] vm todo\n", encoding="utf-8")
    assert nb.sync_projects(vm, local) == ["p"]
    rows = {r["step"]: r for r in nb.read_progress(a)["datasets"]["GSE1"]}
    assert rows["00_data"]["note"] == "local" and rows["03_annotation"]["status"] == "done"
    assert [t["text"] for t in nb.read_todos(a)] == ["local todo"]  # todo.md stays local
    assert (a / "results" / "t.csv").exists()
    assert nb.read_progress(a)["log"][0].startswith("2099")


def test_web_view(tmp_path):
    from http.server import ThreadingHTTPServer
    from bioflow import notebook_server
    _proj(tmp_path)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{srv.server_address[1]}"
    try:
        st = json.load(urllib.request.urlopen(url + "/api/state"))
        assert st["projects"][0]["topic"] == "Liver IR" and st["style"]["palettes"]["categorical"]
        req = urllib.request.Request(url + "/api/todo", method="POST", data=json.dumps(
            {"project": "p", "action": "add", "text": "from web"}).encode(),
            headers={"Content-Type": "application/json"})
        st = json.load(urllib.request.urlopen(req))["state"]
        assert st["projects"][0]["todos"][0]["text"] == "from web"
        assert b"BioFlow" in urllib.request.urlopen(url + "/").read()
    finally:
        srv.shutdown()
    out = notebook_server.export_html(tmp_path, tmp_path / "snap.html")
    assert "window.__STATIC__" in out.read_text(encoding="utf-8")


def test_clock_and_auto_note(tmp_path, monkeypatch):
    from datetime import datetime
    from zoneinfo import ZoneInfo
    assert nb.now() == datetime.now(ZoneInfo(nb.TZ)).strftime("%Y-%m-%d %H:%M")  # same on UTC VMs
    p = _proj(tmp_path)
    nb.set_step(p, "GSE1", "03", "done", note="accuracy 1.0")
    nb.record_method_run(p, {"slot": "03_annotation", "id": "leiden"}, "GSE1", "done", "900 × 300", auto_note=True)
    row = next(r for r in nb.read_progress(p)["datasets"]["GSE1"] if r["step"] == "03_annotation")
    assert row["note"] == "accuracy 1.0" and "leiden" in row["method"]


def test_step_detail_and_params(tmp_path):
    p = _proj(tmp_path)
    card = {"slot": "01_qc_preprocessing", "id": "qc_mad_filtering"}
    nb.record_method_run(p, card, "GSE1", "done", "kept 900", params={"nmads": 4, "max_pct_mt": "auto"})
    d = nb.step_detail(p, "GSE1", "01")
    c = d["cards"][0]
    assert c["id"] == "qc_mad_filtering" and c["defaults"]["nmads"] == 5
    assert c["used"]["nmads"] == 4 and "def run" in c["code"] and c["when_to_use"]
    nb.set_step(p, "GSE1", "00", "done", method="bioflow.io")
    assert nb.step_detail(p, "GSE1", "00")["other_methods"] == ["bioflow.io"]


def test_colab_monitor_parsing(tmp_path, monkeypatch):
    from bioflow import colab_monitor as cm
    out = {"usage": "Current balance: 712.07 compute units\nUsage rate: 3.26/hr\n",
           "sessions": "[bf] gpu-g4-abc | Hardware: G4 | Shape: Standard | Variant: GPU\n"
                       "[?] tpu-v5e1-xyz | Hardware: V5E1 | Shape: Standard | Variant: TPU\n"}
    monkeypatch.setattr(cm, "_run", lambda *a, **k: out[a[0]])
    monkeypatch.setattr(cm, "CFG", tmp_path)
    log = tmp_path / "run.log"
    log.write_text("step 1\n\x1b[34mINFO\x1b[0m step 2\n", encoding="utf-8")
    cm.register(tmp_path, "bf", "dss", "notebooks/run_plan.py", str(log))
    s = cm.status(tmp_path, 0)
    assert s["balance"] == 712.07 and s["rate"] == 3.26
    assert s["sessions"][0]["kind"] == "GPU G4" and s["sessions"][0]["project"] == "dss"
    assert s["sessions"][0]["log"][-1] == "INFO step 2"
    assert s["orphans"][0]["kind"] == "TPU v5e1"


def test_knowledge_base(tmp_path):
    from bioflow import knowledge
    p = _proj(tmp_path)
    nb.record_method_run(p, {"slot": "01_qc_preprocessing", "id": "qc_mad_filtering"}, "GSE1", "done",
                         params={"nmads": 4})
    idx = knowledge.index(tmp_path)
    assert {c["id"] for c in idx["cards"]} >= {"qc_mad_filtering", "pseudobulk_deseq2"}
    assert next(c for c in idx["cards"] if c["id"] == "qc_mad_filtering")["n_projects"] == 1
    assert idx["skills"] and idx["style"]["palettes"] and "Lessons" in idx["lessons"]
    m = knowledge.method(tmp_path, "qc_mad_filtering")
    assert m["defaults"]["nmads"] == 5 and m["usage"][0]["params"]["nmads"] == 4 and "id:" in m["card_yaml"]


def test_colab_allocation_ledger_and_fallback(tmp_path, monkeypatch):
    import subprocess
    from bioflow import colab_monitor as cm
    calls = []

    def fake_run(cmd, **kw):
        calls.append(cmd[1:])
        if cmd[1] == "new" and "v5e1" in cmd:
            raise subprocess.TimeoutExpired(cmd, kw.get("timeout"))
        return subprocess.CompletedProcess(cmd, 0, "assigned", "")
    monkeypatch.setattr(cm, "colab_bin", lambda: "colab")
    monkeypatch.setattr(cm.subprocess, "run", fake_run)
    monkeypatch.setattr(cm, "_run", lambda *a, **k: calls.append(list(a)) or "")
    monkeypatch.setattr(cm, "orphans", lambda release=False: calls.append(["orphans", release]) or [])
    assert cm.new_runtime("bf", tmp_path, tpu_wait=1, gpu_wait=1) == "G4"
    assert ["stop", "-s", "bf"] in calls and ["orphans", True] in calls   # v5e1 timeout cleaned up
    a = cm.allocations(tmp_path)
    assert a["summary"]["v5e1"] == {"attempts": 1, "ok": 0, "timeout": 1, "failed": 0,
                                    "median_wait": None, "max_wait": None}
    assert a["summary"]["G4"]["ok"] == 1 and [r["result"] for r in a["recent"]] == ["timeout", "ok"]
    assert cm.new_runtime("bf", tmp_path, tpu_wait=1, gpu_wait=0) is None
    cm.record_allocation(tmp_path, "v5e1", 40, "ok")
    cm.record_allocation(tmp_path, "v5e1", 60, "ok")
    assert cm.allocations(tmp_path)["summary"]["v5e1"]["median_wait"] == 50


def test_colab_run_params(tmp_path, monkeypatch):
    import subprocess
    import pytest
    from bioflow import colab_monitor as cm
    env = cm.run_env("dss", quick=True, extra=["SEED=7"])
    assert env == {"BIOFLOW_PROJECT": "dss", "BIOFLOW_QUICK": "1", "SEED": "7"}
    ns = {}
    exec(cm.env_cell({"BIOFLOW_DATA": "/content/x'\"; import sys"}), ns)   # value stays a string
    import os
    assert os.environ.pop("BIOFLOW_DATA") == "/content/x'\"; import sys"
    with pytest.raises(ValueError):
        cm.env_cell({"bad name": "1"})
    sent = []
    monkeypatch.setattr(cm, "colab_bin", lambda: "colab")
    monkeypatch.setattr(cm.subprocess, "run",
                        lambda cmd, **kw: sent.append((cmd, kw.get("input"))) or subprocess.CompletedProcess(cmd, 0, "", ""))
    log = tmp_path / "run.log"
    assert cm.run_script(tmp_path, "bf", "notebooks/run_plan.py", env, "dss", str(log)) == 0
    assert "BIOFLOW_QUICK" in sent[0][1] and sent[1][0][-4:] == ["-f", "notebooks/run_plan.py", "--timeout", "0"]
    reg = json.loads((tmp_path / "_runs" / "bf.json").read_text(encoding="utf-8"))
    assert reg["env"]["BIOFLOW_QUICK"] == "1" and reg["project"] == "dss"


def test_notebook_server_token_readonly_and_tailscale_ip(tmp_path, monkeypatch):
    import threading
    from http.server import ThreadingHTTPServer
    from urllib.error import HTTPError
    from urllib.request import HTTPRedirectHandler, Request, build_opener, urlopen
    from bioflow import notebook_server

    p = _proj(tmp_path)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path, token="secret123", readonly=True))
    port = srv.server_address[1]
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    try:
        # 1. Missing token -> 401
        try:
            urlopen(f"http://127.0.0.1:{port}/api/state")
            raise AssertionError("expected 401")
        except HTTPError as e:
            assert e.code == 401

        # 2. Query ?token=... -> 302 with Set-Cookie and clean Location
        class _NoRedir(HTTPRedirectHandler):
            def redirect_request(self, req, fp, code, msg, headers, newurl):
                return None

        opener = build_opener(_NoRedir)
        try:
            opener.open(f"http://127.0.0.1:{port}/?token=secret123")
            raise AssertionError("expected 302")
        except HTTPError as e:
            assert e.code == 302
            assert e.headers.get("Location") == "/"
            assert "bioflow_token=secret123" in (e.headers.get("Set-Cookie") or "")

        # 3. Cookie or X-BioFlow-Token -> 200 and readonly=True
        r_ck = json.loads(urlopen(Request(
            f"http://127.0.0.1:{port}/api/state", headers={"Cookie": "bioflow_token=secret123"}
        )).read().decode("utf-8"))
        assert r_ck["readonly"] is True

        r_hd = json.loads(urlopen(Request(
            f"http://127.0.0.1:{port}/api/state", headers={"X-BioFlow-Token": "secret123"}
        )).read().decode("utf-8"))
        assert r_hd["readonly"] is True

        # 4. POST with token in readonly mode -> 403; POST without token -> 401
        for hdrs, want in (({}, 401), ({"X-BioFlow-Token": "secret123"}, 403)):
            try:
                urlopen(Request(
                    f"http://127.0.0.1:{port}/api/todo",
                    data=json.dumps({"project": p.name, "action": "add", "text": "x"}).encode("utf-8"),
                    headers={"Content-Type": "application/json", **hdrs},
                    method="POST",
                ))
                raise AssertionError(f"expected {want}")
            except HTTPError as e:
                assert e.code == want
    finally:
        srv.shutdown()
        srv.server_close()

    # tailscale_ip() parses `tailscale ip -4`
    monkeypatch.setattr(notebook_server.shutil, "which", lambda n: "/usr/bin/tailscale")
    monkeypatch.setattr(notebook_server.Path, "exists", lambda self: True)
    monkeypatch.setattr(notebook_server.subprocess, "check_output", lambda *a, **k: "100.116.70.114\n")
    assert notebook_server.tailscale_ip() == "100.116.70.114"


def test_cli_notebook_mobile_args(monkeypatch, tmp_path):
    from bioflow import notebook_server
    from bioflow.cli import main

    captured = {}
    monkeypatch.setattr(notebook_server, "serve", lambda *a, **kw: captured.update(kw))
    main(["notebook", "--base", str(tmp_path), "--tailscale", "--token", "--readonly", "--no-open"])
    assert captured["tailscale"] is True
    assert captured["token"] == "auto"
    assert captured["readonly"] is True
    assert captured["no_token"] is False

    captured.clear()
    main(["notebook", "--base", str(tmp_path), "--host", "0.0.0.0", "--no-token", "--no-open"])
    assert captured["no_token"] is True


def test_notebook_security_cgnat_redirect_csrf_and_bat(tmp_path, monkeypatch):
    import socket
    import threading
    from http.server import ThreadingHTTPServer
    from urllib.error import HTTPError
    from urllib.request import HTTPRedirectHandler, Request, build_opener, urlopen
    import pytest
    from bioflow import notebook_server

    # 1. CGNAT getaddrinfo fallback must NOT be trusted when Tailscale CLI unavailable or Stopped
    with monkeypatch.context() as mp:
        mp.setattr(notebook_server.shutil, "which", lambda n: None)
        mp.setattr(notebook_server.Path, "exists", lambda self: False)
        mp.setattr(socket, "getaddrinfo",
                   lambda *a, **k: [(socket.AF_INET, socket.SOCK_STREAM, 6, "", ("100.64.1.99", 0))])
        assert notebook_server.tailscale_ip() is None

        mp.setattr(notebook_server.shutil, "which", lambda n: "/usr/bin/tailscale")
        mp.setattr(notebook_server.Path, "exists", lambda self: True)
        mp.setattr(
            notebook_server.subprocess, "check_output",
            lambda *a, **k: json.dumps({"BackendState": "Stopped", "Self": {"TailscaleIPs": ["100.116.70.114"]}}),
        )
        assert notebook_server.tailscale_ip() is None
        mp.setattr(
            notebook_server.subprocess, "check_output",
            lambda *a, **k: json.dumps({"BackendState": "Running", "Self": {"TailscaleIPs": ["fd7a:115c::1", "100.116.70.114"]}}),
        )
        assert notebook_server.tailscale_ip() == "100.116.70.114"

    # 2. Non-loopback defaults to auto token unless no_token=True, and invalid tokens are rejected
    with pytest.raises(ValueError, match="invalid token"):
        notebook_server.make_handler(tmp_path, token="bad;token")
    with pytest.raises(ValueError, match="invalid token"):
        notebook_server.make_handler(tmp_path, token="ab")

    created_tokens = []

    class _DummySrv:
        def serve_forever(self):
            raise KeyboardInterrupt()

        def server_close(self):
            pass

    with monkeypatch.context() as mp:
        mp.setattr(notebook_server, "_bind_server", lambda addr, port, handler: _DummySrv())
        mp.setattr(notebook_server, "make_handler",
                   lambda base, token=None, readonly=False: created_tokens.append(token) or (lambda *a: None))
        notebook_server.serve(tmp_path, open_browser=False, host="0.0.0.0")
        assert created_tokens[-1] and len(created_tokens[-1]) >= 16
        notebook_server.serve(tmp_path, open_browser=False, host="0.0.0.0", no_token=True)
        assert created_tokens[-1] is None

    # 3. Protocol-relative open redirect stripped + Origin / Content-Type enforced on POST
    p = _proj(tmp_path)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path, token="secret123"))
    port = srv.server_address[1]
    t = threading.Thread(target=srv.serve_forever, daemon=True)
    t.start()
    try:
        class _NoRedir(HTTPRedirectHandler):
            def redirect_request(self, req, fp, code, msg, headers, newurl):
                return None

        opener = build_opener(_NoRedir)
        with pytest.raises(HTTPError) as ei:
            opener.open(f"http://127.0.0.1:{port}///evil.com?token=secret123")
        assert ei.value.code == 302
        assert ei.value.headers.get("Location") == "/evil.com"

        with pytest.raises(HTTPError) as ei_ori:
            urlopen(Request(
                f"http://127.0.0.1:{port}/api/todo",
                data=json.dumps({"project": p.name, "action": "add", "text": "x"}).encode("utf-8"),
                headers={"X-BioFlow-Token": "secret123", "Origin": f"http://127.0.0.1:{port + 1}",
                         "Content-Type": "application/json"},
                method="POST",
            ))
        assert ei_ori.value.code == 403

        with pytest.raises(HTTPError) as ei_ct:
            urlopen(Request(
                f"http://127.0.0.1:{port}/api/todo",
                data=b"project=p",
                headers={"X-BioFlow-Token": "secret123", "Content-Type": "application/x-www-form-urlencoded"},
                method="POST",
            ))
        assert ei_ct.value.code == 415
    finally:
        srv.shutdown()
        srv.server_close()

    # 4. Windows Tailscale launcher is pure ASCII with chcp 65001 before invocation
    from pathlib import Path
    bat = Path(__file__).resolve().parent.parent / "打开项目笔记本_手机Tailscale.bat"
    raw = bat.read_bytes()
    text = raw.decode("ascii")
    assert "chcp 65001" in text and "--tailscale" in text and b"\r\n" in raw


def test_report_detail_and_live_mtime(tmp_path):
    p = _proj(tmp_path)
    missing = nb.report_detail(p)
    assert missing["exists"] is False and missing["has_draft_alt"] is False

    rdir = p / "report"
    rdir.mkdir()
    (rdir / "report.draft.md").write_text("# Draft\n", encoding="utf-8")
    assert nb.report_detail(p)["has_draft_alt"] is True

    rf = rdir / "report.md"
    rf.write_text(
        "# Test Study Report\n\n"
        "## 1. Summary\n"
        "Line one with `CRLM_Zilongjin_14d`.\n\n"
        "```python\n"
        "# comment inside fence\n\n"
        "print(1)\n"
        "```\n\n"
        "![Figure 1](../results/figures/fig1.png)\n\n"
        "<!-- AGENT: add discussion -->\n",
        encoding="utf-8",
    )
    (rdir / "report.docx").write_bytes(b"PK\x03\x04dummy")

    d = nb.report_detail(p)
    assert d["exists"] is True
    assert d["project"] == p.name
    assert d["title"] == "Test Study Report"
    assert d["agent_items"] == 1
    assert d["exports"] == ["docx"]
    assert d["headings"] == [{"idx": 1, "level": 2, "text": "1. Summary"}]
    assert any("# comment inside fence\n\nprint(1)" in b for b in d["blocks"])
    assert "![Figure 1](../results/figures/fig1.png)" in d["blocks"]

    s1 = nb.summarize(p)
    assert s1["has_report"] is True and s1["report_exports"] == ["docx"]
    v1 = nb.snapshot(tmp_path)["version"]

    import os
    st = rf.stat()
    os.utime(rf, ns=(st.st_atime_ns, st.st_mtime_ns + 2_000_000_000))
    v2 = nb.snapshot(tmp_path)["version"]
    assert v2 != v1

    draft_alt = rdir / "report.draft.md"
    st_alt = draft_alt.stat()
    os.utime(draft_alt, ns=(st_alt.st_atime_ns, st_alt.st_mtime_ns + 4_000_000_000))
    v3 = nb.snapshot(tmp_path)["version"]
    assert v3 != v2


def test_report_blocks_fences_and_crlf():
    md_text = (
        "# Title\r\n\r\n"
        "~~~r\r\n"
        "# heading inside tilde fence\r\n\r\n"
        "x <- 1\r\n"
        "~~~\r\n\r\n"
        "````markdown\r\n"
        "```\r\n"
        "inner fence\r\n"
        "```\r\n"
        "````\r\n\r\n"
        "```inline``` leading prose\r\n\r\n"
        "## Real Heading\r\n"
    )
    blocks = nb._report_blocks(md_text)
    assert any("~~~r\n# heading inside tilde fence\n\nx <- 1\n~~~" == b for b in blocks)
    assert any("````markdown\n```\ninner fence\n```\n````" == b for b in blocks)
    assert "## Real Heading" in blocks
    assert any(b.startswith("```inline``` leading prose") for b in blocks)


def test_draft_export_temp_cleanup_and_stderr(tmp_path, monkeypatch):
    import shutil
    import subprocess
    import pytest
    from bioflow import draft

    p = _proj(tmp_path)
    rdir = p / "report"
    rdir.mkdir()
    (rdir / "report.md").write_text("# Report\n\nBody.\n", encoding="utf-8")

    monkeypatch.setattr(shutil, "which", lambda exe: "/usr/bin/pandoc" if exe == "pandoc" else None)

    def fail_rc(cmd, cwd=None, capture_output=False, text=False):
        return subprocess.CompletedProcess(cmd, 1, stdout="", stderr="pandoc: unknown option --bad")

    monkeypatch.setattr(subprocess, "run", fail_rc)
    with pytest.raises(RuntimeError, match="unknown option --bad"):
        draft.export(p, to="docx")
    assert not list(rdir.glob("*.export.*.md"))

    def fail_exc(cmd, cwd=None, capture_output=False, text=False):
        raise subprocess.CalledProcessError(2, cmd, stderr="fatal error")

    monkeypatch.setattr(subprocess, "run", fail_exc)
    with pytest.raises(subprocess.CalledProcessError):
        draft.export(p, to="docx")
    assert not list(rdir.glob("*.export.*.md"))


def test_safe_report_file_symlink_guards(tmp_path, monkeypatch):
    from pathlib import Path

    p = _proj(tmp_path)
    rdir = p / "report"
    rdir.mkdir()
    (rdir / "report.md").write_text("# Report\n", encoding="utf-8")
    (rdir / "report.pdf").write_bytes(b"%PDF-1.4\n")

    assert nb._safe_report_file(p, "report.md") == (rdir / "report.md").resolve()

    # Simulated file symlink -> rejected everywhere
    orig_is_symlink = Path.is_symlink
    monkeypatch.setattr(Path, "is_symlink", lambda self: self.name == "report.pdf" or orig_is_symlink(self))
    assert nb._safe_report_file(p, "report.pdf") is None
    assert "pdf" not in nb.report_detail(p)["exports"]
    assert "pdf" not in nb.summarize(p)["report_exports"]

    # Simulated report/ directory symlink -> rejected everywhere
    monkeypatch.setattr(Path, "is_symlink", lambda self: self.name == "report" or orig_is_symlink(self))
    assert nb._safe_report_file(p, "report.md") is None
    assert nb.report_detail(p)["exists"] is False
    assert nb.summarize(p)["has_report"] is False


def test_notebook_server_report_endpoints(tmp_path, monkeypatch):
    import os
    from http.server import ThreadingHTTPServer
    from urllib.error import HTTPError
    from urllib.request import Request, urlopen
    import pytest
    from bioflow import draft, notebook_server, project as pj

    p = _proj(tmp_path)
    sub = pj.new_topic(p, "Subtopic Question", slug="subq")
    (p / "report").mkdir(exist_ok=True)
    report_txt = "# Main Report\n\n## Summary\nAll values look clean.\n"
    (p / "report" / "report.md").write_text(report_txt, encoding="utf-8")
    (sub / "report").mkdir(exist_ok=True)
    (sub / "report" / "report.md").write_text("# Sub Report\n\n## Results\nSub body.\n", encoding="utf-8")

    # Outside file & dir used to verify symlink traversal guards
    secret = tmp_path / "secret.pdf"
    secret.write_bytes(b"%PDF-1.4\nsecret")
    outside_dir = tmp_path / "outside_report"
    outside_dir.mkdir()
    (outside_dir / "report.md").write_text("# Secret Outside Report\n", encoding="utf-8")
    (outside_dir / "report.pdf").write_bytes(b"%PDF-1.4\noutside-dir")
    p_dirsym = _proj(tmp_path, name="p_dirsym")
    p_mdsym = _proj(tmp_path, name="p_mdsym")
    (p_mdsym / "report").mkdir()
    try:
        os.symlink(secret, p / "report" / "report.pdf")
        os.symlink(outside_dir, p_dirsym / "report", target_is_directory=True)
        os.symlink(outside_dir / "report.md", p_mdsym / "report" / "report.md")
        has_symlink = True
    except (OSError, NotImplementedError):
        has_symlink = False

    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path, token="tok123", readonly=False))
    srv_ro = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path, token="tok123", readonly=True))
    port = srv.server_address[1]
    port_ro = srv_ro.server_address[1]
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    threading.Thread(target=srv_ro.serve_forever, daemon=True).start()

    try:
        # 1. Missing token -> 401 on report endpoints (GET and POST)
        for ep in (f"/api/report?project={p.name}", f"/api/report/check?project={p.name}",
                   f"/api/report/download?project={p.name}&fmt=md"):
            with pytest.raises(HTTPError) as ei:
                urlopen(f"http://127.0.0.1:{port}{ep}")
            assert ei.value.code == 401
        for ep in ("/api/report/draft", "/api/report/export"):
            with pytest.raises(HTTPError) as ei_post:
                urlopen(Request(
                    f"http://127.0.0.1:{port}{ep}",
                    data=json.dumps({"project": p.name}).encode("utf-8"),
                    headers={"Content-Type": "application/json"},
                    method="POST",
                ))
            assert ei_post.value.code == 401

        hdr = {"X-BioFlow-Token": "tok123"}

        # 2. Main topic & sub-topic GET /api/report
        main_rep = json.loads(urlopen(Request(f"http://127.0.0.1:{port}/api/report?project={p.name}", headers=hdr)).read())
        assert main_rep["exists"] is True and main_rep["project"] == p.name and main_rep["title"] == "Main Report"
        assert main_rep["headings"] == [{"idx": 1, "level": 2, "text": "Summary"}]

        sub_rep = json.loads(urlopen(Request(
            f"http://127.0.0.1:{port}/api/report?project={p.name}/subq", headers=hdr
        )).read())
        assert sub_rep["exists"] is True and sub_rep["project"] == f"{p.name}/subq" and sub_rep["title"] == "Sub Report"

        # 3. GET /api/report/check works in both normal and --readonly mode
        chk = json.loads(urlopen(Request(f"http://127.0.0.1:{port}/api/report/check?project={p.name}", headers=hdr)).read())
        assert chk["ok"] is True and set(chk["checks"]) == {"numbers", "directions", "units", "result checks", "errors", "warnings"}
        chk_ro = json.loads(urlopen(Request(f"http://127.0.0.1:{port_ro}/api/report/check?project={p.name}", headers=hdr)).read())
        assert chk_ro["ok"] is True

        # 4. GET /api/report/download security & formats (including sub-topic filename)
        resp = urlopen(Request(f"http://127.0.0.1:{port}/api/report/download?project={p.name}&fmt=md", headers=hdr))
        assert resp.read() == (p / "report" / "report.md").read_bytes()
        assert "attachment;" in (resp.headers.get("Content-Disposition") or "")
        assert resp.headers.get("X-Content-Type-Options") == "nosniff"

        sub_dl = urlopen(Request(
            f"http://127.0.0.1:{port}/api/report/download?project={p.name}/subq&fmt=md", headers=hdr
        ))
        assert f'filename="{p.name}_subq_report.md"' in (sub_dl.headers.get("Content-Disposition") or "")

        with pytest.raises(HTTPError) as ei_fmt:
            urlopen(Request(f"http://127.0.0.1:{port}/api/report/download?project={p.name}&fmt=txt", headers=hdr))
        assert ei_fmt.value.code == 400

        with pytest.raises(HTTPError) as ei_miss:
            urlopen(Request(f"http://127.0.0.1:{port}/api/report/download?project={p.name}&fmt=docx", headers=hdr))
        assert ei_miss.value.code == 404

        if has_symlink:
            assert "pdf" not in main_rep["exports"]
            assert "pdf" not in nb.summarize(p)["report_exports"]
            with pytest.raises(HTTPError) as ei_sym:
                urlopen(Request(f"http://127.0.0.1:{port}/api/report/download?project={p.name}&fmt=pdf", headers=hdr))
            assert ei_sym.value.code == 404

            for sym_proj in (p_dirsym.name, p_mdsym.name):
                sym_rep = json.loads(urlopen(Request(
                    f"http://127.0.0.1:{port}/api/report?project={sym_proj}", headers=hdr
                )).read())
                assert sym_rep["exists"] is False and sym_rep["exports"] == []
                assert nb.summarize(tmp_path / sym_proj)["has_report"] is False
                for ep in (f"/api/report/check?project={sym_proj}", f"/api/report/download?project={sym_proj}&fmt=md"):
                    with pytest.raises(HTTPError) as ei_s:
                        urlopen(Request(f"http://127.0.0.1:{port}{ep}", headers=hdr))
                    assert ei_s.value.code == 404
                with pytest.raises(HTTPError) as ei_se:
                    urlopen(Request(
                        f"http://127.0.0.1:{port}/api/report/export",
                        data=json.dumps({"project": sym_proj, "to": "docx"}).encode("utf-8"),
                        headers={"Content-Type": "application/json", **hdr},
                        method="POST",
                    ))
                assert ei_se.value.code == 404

        # 5. POST /api/report/draft -> 409 pre-run (plan without summaries, or intake-only), 200 with import_manifest, 403 readonly & cross-origin
        p_prerun = _proj(tmp_path, name="p_prerun")
        (p_prerun / "plan.yaml").write_text("topic: Test\ndatasets: []\n", encoding="utf-8")
        with pytest.raises(HTTPError) as ei_pre:
            urlopen(Request(
                f"http://127.0.0.1:{port}/api/report/draft",
                data=json.dumps({"project": p_prerun.name}).encode("utf-8"),
                headers={"Content-Type": "application/json", **hdr},
                method="POST",
            ))
        assert ei_pre.value.code == 409
        assert not (p_prerun / "report" / "report.md").exists()

        p_intake = _proj(tmp_path, name="p_intake")
        with pytest.raises(HTTPError) as ei_int:
            urlopen(Request(
                f"http://127.0.0.1:{port}/api/report/draft",
                data=json.dumps({"project": p_intake.name}).encode("utf-8"),
                headers={"Content-Type": "application/json", **hdr},
                method="POST",
            ))
        assert ei_int.value.code == 409
        assert str(tmp_path) not in ei_int.value.read().decode("utf-8")

        p_empty = _proj(tmp_path, name="p_empty")
        (p_empty / "import_manifest.json").write_text('{"source_root": "/legacy", "copied": []}', encoding="utf-8")
        draft_res = json.loads(urlopen(Request(
            f"http://127.0.0.1:{port}/api/report/draft",
            data=json.dumps({"project": p_empty.name}).encode("utf-8"),
            headers={"Content-Type": "application/json", **hdr},
            method="POST",
        )).read())
        assert draft_res["ok"] is True and (p_empty / "report" / "report.md").is_file()

        with pytest.raises(HTTPError) as ei_ro:
            urlopen(Request(
                f"http://127.0.0.1:{port_ro}/api/report/draft",
                data=json.dumps({"project": p.name}).encode("utf-8"),
                headers={"Content-Type": "application/json", **hdr},
                method="POST",
            ))
        assert ei_ro.value.code == 403

        with pytest.raises(HTTPError) as ei_cs:
            urlopen(Request(
                f"http://127.0.0.1:{port}/api/report/draft",
                data=json.dumps({"project": p.name}).encode("utf-8"),
                headers={"Content-Type": "application/json", "Origin": f"http://127.0.0.1:{port + 10}", **hdr},
                method="POST",
            ))
        assert ei_cs.value.code == 403

        # 6. POST /api/report/export -> 400 on bad fmt / missing pandoc, 200 when exported, 403 on readonly
        with pytest.raises(HTTPError) as ei_to:
            urlopen(Request(
                f"http://127.0.0.1:{port}/api/report/export",
                data=json.dumps({"project": p.name, "to": "odt"}).encode("utf-8"),
                headers={"Content-Type": "application/json", **hdr},
                method="POST",
            ))
        assert ei_to.value.code == 400

        def fail_pandoc(project, to="docx", report=None):
            raise RuntimeError("pandoc not found")

        monkeypatch.setattr(draft, "export", fail_pandoc)
        with pytest.raises(HTTPError) as ei_pd:
            urlopen(Request(
                f"http://127.0.0.1:{port}/api/report/export",
                data=json.dumps({"project": p.name, "to": "docx"}).encode("utf-8"),
                headers={"Content-Type": "application/json", **hdr},
                method="POST",
            ))
        assert ei_pd.value.code == 400

        def fail_pandoc_cpe(project, to="docx", report=None):
            import subprocess
            raise subprocess.CalledProcessError(
                2, ["pandoc", "report.md", "--resource-path", str(tmp_path / p.name / "report")],
                stderr=f"bad file at {tmp_path / p.name / 'report'}",
            )

        monkeypatch.setattr(draft, "export", fail_pandoc_cpe)
        with pytest.raises(HTTPError) as ei_cpe:
            urlopen(Request(
                f"http://127.0.0.1:{port}/api/report/export",
                data=json.dumps({"project": p.name, "to": "docx"}).encode("utf-8"),
                headers={"Content-Type": "application/json", **hdr},
                method="POST",
            ))
        assert ei_cpe.value.code == 400
        err_body = ei_cpe.value.read().decode("utf-8")
        assert str(tmp_path) not in err_body and "pandoc export failed (2)" in err_body

        def ok_export(project, to="docx", report=None):
            out = project / "report" / f"report.{to}"
            out.write_bytes(b"PK\x03\x04exported")
            return out

        monkeypatch.setattr(draft, "export", ok_export)
        exp_res = json.loads(urlopen(Request(
            f"http://127.0.0.1:{port}/api/report/export",
            data=json.dumps({"project": p.name, "to": "docx"}).encode("utf-8"),
            headers={"Content-Type": "application/json", **hdr},
            method="POST",
        )).read())
        assert exp_res["ok"] is True and exp_res["file"] == "report.docx"
        assert "docx" in exp_res["report"]["exports"]

        with pytest.raises(HTTPError) as ei_exp_ro:
            urlopen(Request(
                f"http://127.0.0.1:{port_ro}/api/report/export",
                data=json.dumps({"project": p.name, "to": "docx"}).encode("utf-8"),
                headers={"Content-Type": "application/json", **hdr},
                method="POST",
            ))
        assert ei_exp_ro.value.code == 403
    finally:
        srv.shutdown()
        srv.server_close()
        srv_ro.shutdown()
        srv_ro.server_close()


def test_notebook_markdown_rendering():
    import re
    import shutil
    import subprocess
    from html.parser import HTMLParser
    import pytest
    from bioflow import notebook_server

    node = shutil.which("node")
    if node is None:
        pytest.skip("node not available")

    html = notebook_server.render_html()
    m_esc = re.search(r"^const esc = .*$", html, re.M)
    m_hl = re.search(r"^const KW = .*?\nfunction hl\(code\)\{.*?\n\}(?=\n)", html, re.M | re.S)
    m_md = re.search(r"^function md\(src\)\{.*?\n\}(?=\n)", html, re.M | re.S)
    assert m_esc and m_hl and m_md

    cases = {
        "bold_code": "**`Matrix stiffness-related genes/`** — 描述",
        "bold_mixed": "**配置 `rclone` remote**",
        "italic_code": "*`Homo sapiens`*",
        "link_code": "[`code`](https://example.com)",
        "xss_tag": "<script>alert(1)</script>",
        "xss_js_link": "[x](javascript:alert(1))",
        "xss_backtick_url": "[x](https://example.com/`bad`)",
        "nested_list": (
            "1. **`A/`** — one\n"
            "   - `a1.pdf`\n"
            "   - `a2.xlsx`\n"
            "2. **`B/`** — two\n"
            "   - `b1.pdf`\n"
            "   - `b2.xlsx`\n"
        ),
        "cont_and_trailing": (
            "6. Run check:\n"
            "   - units: P values must rest on replicates, never\n"
            "     n = cells or spots;\n"
            "   - result checks: none blocked.\n"
            "   The gate's warnings are listed below.\n"
        ),
        "list_fenced_code": (
            "1. **Configure**:\n"
            "   ```bash\n"
            "   rclone config\n"
            "   ```\n"
            "   Verify it works.\n"
        ),
        "loose_ordered": "3. a\n\n4. b",
        "hr": "a\n\n---\n\nb",
    }

    js = "\n".join([
        m_esc.group(0),
        m_hl.group(0),
        m_md.group(0),
        "const cases = JSON.parse(process.argv[1]);",
        "const out = {};",
        "for (const [k, v] of Object.entries(cases)) out[k] = md(v);",
        "process.stdout.write(JSON.stringify(out));",
    ])
    proc = subprocess.run(
        [node, "-e", js, json.dumps(cases)],
        capture_output=True, text=True, encoding="utf-8", check=True,
    )
    rendered = json.loads(proc.stdout)

    assert "<b><code>Matrix stiffness-related genes/</code></b> — 描述" in rendered["bold_code"]
    assert "**" not in rendered["bold_code"]
    assert "<b>配置 <code>rclone</code> remote</b>" in rendered["bold_mixed"]
    assert "<em><code>Homo sapiens</code></em>" in rendered["italic_code"]
    assert '<a href="https://example.com" target="_blank" rel="noopener noreferrer"><code>code</code></a>' in rendered["link_code"]

    assert "<script>" not in rendered["xss_tag"]
    assert "&lt;script&gt;alert(1)&lt;/script&gt;" in rendered["xss_tag"]
    assert '<span class="lk">x</span>' in rendered["xss_js_link"]
    assert "href=" not in rendered["xss_js_link"]
    assert '<span class="lk">x</span>' in rendered["xss_backtick_url"]
    assert "href=" not in rendered["xss_backtick_url"]

    class _ListTree(HTMLParser):
        def __init__(self):
            super().__init__()
            self.stack = []
            self.top_lists = []

        def handle_starttag(self, tag, attrs):
            if tag in ("ol", "ul", "li"):
                node_d = {"tag": tag, "attrs": dict(attrs), "children": [], "text": []}
                if self.stack:
                    self.stack[-1]["children"].append(node_d)
                elif tag in ("ol", "ul"):
                    self.top_lists.append(node_d)
                self.stack.append(node_d)

        def handle_endtag(self, tag):
            if tag in ("ol", "ul", "li") and self.stack and self.stack[-1]["tag"] == tag:
                self.stack.pop()

        def handle_data(self, data):
            if self.stack:
                self.stack[-1]["text"].append(data)

    def _parse_lists(raw_html):
        p = _ListTree()
        p.feed(raw_html)
        return p.top_lists

    nested_ol = _parse_lists(rendered["nested_list"])
    assert len(nested_ol) == 1 and nested_ol[0]["tag"] == "ol"
    assert len(nested_ol[0]["children"]) == 2
    for li in nested_ol[0]["children"]:
        sub_uls = [c for c in li["children"] if c["tag"] == "ul"]
        assert len(sub_uls) == 1 and len(sub_uls[0]["children"]) == 2

    cont_ol = _parse_lists(rendered["cont_and_trailing"])
    assert len(cont_ol) == 1 and cont_ol[0]["attrs"].get("start") == "6"
    assert len(cont_ol[0]["children"]) == 1
    li6 = cont_ol[0]["children"][0]
    sub_ul6 = [c for c in li6["children"] if c["tag"] == "ul"]
    assert len(sub_ul6) == 1 and len(sub_ul6[0]["children"]) == 2
    assert "never n = cells or spots;" in "".join(sub_ul6[0]["children"][0]["text"])
    assert "The gate" in "".join(li6["text"]) and "warnings are listed below." in "".join(li6["text"])

    fence_ol = _parse_lists(rendered["list_fenced_code"])
    assert len(fence_ol) == 1 and len(fence_ol[0]["children"]) == 1
    assert '<div class="code"' in rendered["list_fenced_code"]
    assert "<div>rclone config</div>" in rendered["list_fenced_code"]
    assert "Verify it works." in "".join(fence_ol[0]["children"][0]["text"])

    loose_ol = _parse_lists(rendered["loose_ordered"])
    assert len(loose_ol) == 1 and loose_ol[0]["attrs"].get("start") == "3"
    assert ["".join(li["text"]).strip() for li in loose_ol[0]["children"]] == ["a", "b"]

    assert '<hr class="mdhr">' in rendered["hr"]
    assert "<p>---</p>" not in rendered["hr"]


def test_version_mtime_matches_snapshot_and_api_version_skips_snapshot(tmp_path, monkeypatch):
    from http.server import ThreadingHTTPServer
    from bioflow import edits, figure_review, gate, notebook_server
    from bioflow.project import new_topic

    prog = _proj(tmp_path, "liver")
    sub = new_topic(prog, "Neutrophil subset", slug="sub")
    nb.init_notebook(sub, [{"id": "GSE1", "modality": "scRNA-seq", "role": "主数据集", "status": "analyzing"}])

    fdir = sub / "results" / "figures"
    fdir.mkdir(parents=True, exist_ok=True)
    (fdir / "FigA.png").write_bytes(b"\x89PNG\r\n\x1a\n" + b"\x00" * 32)
    (fdir / "FigA.pdf").write_bytes(b"%PDF-1.4\n")
    (fdir / "FigA.check.json").write_text(json.dumps({"ok": True, "issues": []}), encoding="utf-8")
    figure_review.add_comment(sub, "FigA", "Fix label")
    cid2 = figure_review.add_comment(sub, "FigA", "Done note")["id"]
    figure_review.set_comment(sub, "FigA", cid2, status="done")

    (sub / "report").mkdir(parents=True, exist_ok=True)
    (sub / "report" / "report.md").write_text("# Report\n", encoding="utf-8")
    (sub / "report" / "report.docx").write_bytes(b"PK\x03\x04")
    (sub / "results" / gate.DIR).mkdir(parents=True, exist_ok=True)
    (sub / "results" / gate.DIR / "GSE1.json").write_text(json.dumps({"status": "warn"}), encoding="utf-8")
    edits.record(sub, "待办", "", "test", "新增", "todo.md")

    # Symlinked PNG must be ignored by list_figures()
    secret = tmp_path / "secret.png"
    secret.write_bytes(b"\x89PNG\r\n\x1a\n" + b"\x00" * 32)
    try:
        (fdir / "Escape.png").symlink_to(secret)
    except (OSError, NotImplementedError):
        pass

    figs = figure_review.list_figures(sub)
    assert [f["name"] for f in figs] == ["FigA.png"]
    assert figs[0]["formats"] == ["png", "pdf"]
    assert figs[0]["check_ok"] is True
    assert figs[0]["open"] == 1 and figs[0]["closed"] == 1

    snap = nb.snapshot(tmp_path)
    ver = nb.version_mtime(tmp_path)
    assert ver == snap["version"]
    assert ver > 0

    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    try:
        def _boom(*_a, **_kw):
            raise AssertionError("nb.snapshot must not be called by /api/version")
        monkeypatch.setattr(nb, "snapshot", _boom)
        with urllib.request.urlopen(f"http://127.0.0.1:{srv.server_address[1]}/api/version") as resp:
            payload = json.load(resp)
        assert payload["version"] == ver
    finally:
        srv.shutdown()
        srv.server_close()


def test_core_js_load_error_and_null_state_poll():
    import shutil
    import subprocess
    import pytest
    from bioflow import notebook_server

    node = shutil.which("node")
    if node is None:
        pytest.skip("node not available")

    core_js = (notebook_server.ASSETS / "core.js").read_text(encoding="utf-8")
    preamble = r"""
let versionCalls = 0;
const app = { innerHTML: "" };
const dot = { classList: { add(){}, remove(){} } };
const syncText = { textContent: "" };
const els = { "#app": app, "#dot": dot, "#syncText": syncText };
global.window = {};
global.location = { hash: "" };
global.document = {
  querySelector: s => els[s] || { classList: { add(){}, remove(){} }, textContent: "", innerHTML: "" },
  documentElement: { style: { setProperty(){} } },
  body: { classList: { add(){}, remove(){} } },
  activeElement: null,
};
global.localStorage = { getItem: () => null, setItem(){} };
global.route = () => ({});
global.render = () => {};
global.LIB = { list: null, item: {} };
global.fetch = async (url) => {
  if (url === "/api/version") {
    versionCalls++;
    return { ok: true, json: async () => ({ version: 1, stale: "" }) };
  }
  return { ok: false, status: 500, json: async () => ({ error: "boom" }) };
};
"""
    checks = r"""
(async () => {
  await poll();
  if (versionCalls !== 0) throw new Error("poll fetched /api/version while S === null");
  await load();
  if (!app.innerHTML.includes("项目加载失败") || !app.innerHTML.includes("boom")) {
    throw new Error("load error UI missing: " + app.innerHTML);
  }
  console.log("OK");
})();
"""
    script = preamble + "\n" + core_js + "\n" + checks
    proc = subprocess.run(
        [node, "-e", script],
        capture_output=True, text=True, encoding="utf-8", check=True,
    )
    assert proc.stdout.strip() == "OK"
