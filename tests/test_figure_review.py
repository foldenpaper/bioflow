"""Figure visual review: auto-versioning, box annotations, Figure Studio state, Colab sync, web API, CLI."""
from __future__ import annotations

import json
import os
import re
import shutil
import struct
import subprocess
import threading
import urllib.error
import urllib.request
import zlib
from http.server import ThreadingHTTPServer

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd
import pytest

from bioflow import cli, edits, figure_review as fr, figures, notebook as nb, notebook_server, provenance as pv
from bioflow.project import init_project, new_topic


def _make_png_bytes(width: int = 20, height: int = 12, rgb: tuple[int, int, int] = (43, 63, 92)) -> bytes:
    """Create a valid minimal RGB PNG with an IHDR chunk."""
    raw = b"".join(b"\x00" + bytes(rgb) * width for _ in range(height))

    def chunk(tag: bytes, data: bytes) -> bytes:
        return struct.pack(">I", len(data)) + tag + data + struct.pack(">I", zlib.crc32(tag + data) & 0xFFFFFFFF)

    ihdr = struct.pack(">IIBBBBB", width, height, 8, 2, 0, 0, 0)
    return b"\x89PNG\r\n\x1a\n" + chunk(b"IHDR", ihdr) + chunk(b"IDAT", zlib.compress(raw)) + chunk(b"IEND", b"")


def _topic(tmp_path, name: str = "dss", topic: str | None = None):
    p = init_project(topic or name, tmp_path)
    nb.init_notebook(p, [{"id": "GSE1", "modality": "scRNA-seq", "role": "主数据集", "status": "analyzing"}])
    return p


@pytest.fixture(autouse=True)
def _close_runs():
    yield
    for k in list(pv._ACTIVE):
        pv.finish_run(pv._ACTIVE[k]["project"])
    pv._READS.clear()


def test_save_figure_auto_versioning_and_legacy_archive(tmp_path):
    proj = _topic(tmp_path)
    fdir = proj / "results" / "figures"

    # Legacy PNG present before any review/ directory exists -> archived as v001 before overwrite
    legacy_bytes = _make_png_bytes(16, 10, (10, 20, 30))
    (fdir / "Fig1.png").write_bytes(legacy_bytes)

    fig1, ax1 = plt.subplots(figsize=(3, 2))
    ax1.plot([1, 2], [1, 2])
    figures.save_figure(fig1, fdir / "Fig1", check=True, version_note="first mpl redraw")
    plt.close(fig1)

    m = fr.meta(proj, "Fig1")
    assert m["current"] == 2 and len(m["versions"]) == 2
    assert fr.safe_version_png(proj, "Fig1", 1).read_bytes() == legacy_bytes
    v2_bytes = fr.safe_version_png(proj, "Fig1", 2).read_bytes()
    assert v2_bytes == (fdir / "Fig1.png").read_bytes()
    assert v2_bytes != legacy_bytes
    assert m["versions"][1]["note"] == "first mpl redraw"
    assert m["versions"][1]["has_check"] is True
    assert fr.safe_figure_file(proj, "review", "Fig1", "versions", "v002.check.json") is not None

    # Identical PNG + check -> deduplicated (no v003)
    before_bytes = (fdir / "Fig1.png").read_bytes()
    v_same = fr.snapshot(proj, "Fig1", by="bioflow")
    assert v_same["v"] == 2
    assert fr.meta(proj, "Fig1")["current"] == 2
    assert (fdir / "Fig1.png").read_bytes() == before_bytes

    # Distinct plot -> v003, v002 unchanged
    fig2, ax2 = plt.subplots(figsize=(3, 2))
    ax2.bar(["A", "B"], [3, 7])
    figures.save_figure(fig2, fdir / "Fig1", check=True, version_note="bar version")
    plt.close(fig2)
    m2 = fr.meta(proj, "Fig1")
    assert m2["current"] == 3 and len(m2["versions"]) == 3
    assert fr.safe_version_png(proj, "Fig1", 2).read_bytes() == v2_bytes

    # Non-project folder must NOT create review/
    other = tmp_path / "scratch"
    other.mkdir()
    fig3, ax3 = plt.subplots(figsize=(2, 2))
    ax3.plot([0, 1], [0, 1])
    figures.save_figure(fig3, other / "plain", check=False)
    plt.close(fig3)
    assert not (other / "review").exists()


def test_box_validation_annotations_and_revision_lifecycle(tmp_path):
    proj = _topic(tmp_path)
    fdir = proj / "results" / "figures"
    png_v1 = _make_png_bytes(400, 200, (50, 60, 70))
    (fdir / "Figure_GSE1.png").write_bytes(png_v1)
    (fdir / "Figure_GSE1.check.json").write_text(
        json.dumps({"figure": "Figure_GSE1", "style_version": "0.2", "ok": False, "issues": ["text overlap: a / b"]}),
        encoding="utf-8",
    )
    (fdir / "plot_data" / "GSE1").mkdir(parents=True, exist_ok=True)
    (fdir / "plot_data" / "GSE1" / "umap.csv").write_text("x,y,cluster\n1,2,A\n", encoding="utf-8")

    # Invalid boxes & empty comment rejected before writing anything
    for bad_box in (
        {"x": -0.1, "y": 0.1, "w": 0.2, "h": 0.2},
        {"x": 0.9, "y": 0.1, "w": 0.2, "h": 0.2},
        {"x": 0.1, "y": 0.1, "w": 0.001, "h": 0.2},
        {"x": float("nan"), "y": 0.1, "w": 0.2, "h": 0.2},
        "not-a-dict",
    ):
        with pytest.raises(ValueError):
            fr.add_comment(proj, "Figure_GSE1", "fix", box=bad_box)
    with pytest.raises(ValueError):
        fr.add_comment(proj, "Figure_GSE1", "   ")
    assert not (fdir / "review").exists()

    # Valid box + whole-figure comment
    c1 = fr.add_comment(
        proj,
        "Figure_GSE1.png",
        "Move legend out of scatter points",
        box={"x": 0.72, "y": 0.08, "w": 0.20, "h": 0.18},
        label="Panel b legend",
    )
    c2 = fr.add_comment(proj, "Figure_GSE1", "Use slightly larger height", box=None)
    assert c1["id"] == "c1" and c1["v"] == 1 and c1["box"] == {"x": 0.72, "y": 0.08, "w": 0.2, "h": 0.18}
    assert c2["id"] == "c2" and c2["box"] is None
    assert fr.box_region_label(c1["box"], zh=True) == "右上"
    assert fr.box_region_label(None, zh=True) == "整图"

    req = fr.request_revision(proj, "Figure_GSE1", note="before meeting")
    assert req["comments"] == ["c1", "c2"]

    txt = fr.comments_text(proj)
    assert "Figure_GSE1.png · current v001" in txt
    assert "Revision requested by the user" in txt
    assert "[c1] open" in txt and "top-right" in txt and "px≈(288,16)-(368,52) on 400×200" in txt
    assert "Panel b legend" in txt and "whole figure" in txt
    assert "text overlap: a / b" in txt
    assert "results/figures/plot_data/GSE1/umap.csv" in txt
    assert "bioflow fig save" in txt

    # Unknown comment id on snapshot refuses and writes nothing
    (fdir / "Figure_GSE1.png").write_bytes(_make_png_bytes(400, 240, (80, 90, 100)))
    with pytest.raises(KeyError):
        fr.snapshot(proj, "Figure_GSE1", by="agent", done=["c99"])
    assert fr.meta(proj, "Figure_GSE1")["current"] == 1

    # Valid snapshot closes c1, marks c2 wontfix, replies, and clears request
    v2 = fr.snapshot(
        proj,
        "Figure_GSE1",
        by="agent",
        note="moved legend",
        done=["c1"],
        wontfix=["c2"],
        replies={"c1": "moved to top-right outside axes", "c2": "journal height cap reached"},
        clear_request=True,
    )
    assert v2["v"] == 2 and v2["width"] == 400 and v2["height"] == 240
    assert fr.meta(proj, "Figure_GSE1")["request"] is None
    assert fr.open_comments(proj, "Figure_GSE1") == []
    cmts = {c["id"]: c for c in fr.comments(proj, "Figure_GSE1")}
    assert cmts["c1"]["status"] == "done" and cmts["c1"]["resolved_in"] == 2
    assert cmts["c2"]["status"] == "wontfix" and cmts["c2"]["reply"] == "journal height cap reached"

    # Reopen and delete
    fr.set_comment(proj, "Figure_GSE1", "c2", status="open")
    assert [c["id"] for c in fr.open_comments(proj, "Figure_GSE1")] == ["c2"]
    fr.delete_comment(proj, "Figure_GSE1", "c2")
    assert [c["id"] for c in fr.comments(proj, "Figure_GSE1")] == ["c1"]


def test_readonly_state_bundle_and_provenance_exclusion(tmp_path):
    proj = _topic(tmp_path)
    pv.start_run(proj, seed=1)
    with pv.dataset("GSE1"):
        figures.save_plot_data(pd.DataFrame({"cell": ["c1", "c2"], "score": [0.4, 0.8]}), proj, "GSE1/scores")
    df = figures.load_plot_data(proj, "GSE1/scores")
    fig, ax = plt.subplots(figsize=(3, 2))
    ax.bar(df["cell"], df["score"])
    # Save with snapshot=False to test read-only virtual state without review/ dir on disk
    figures.save_figure(fig, proj / "results" / "figures" / "FigVirtual", check=True, snapshot=False)
    plt.close(fig)
    (proj / "results" / "figures" / "FigVirtual.caption.md").write_text("**FigVirtual.** Bar chart.", encoding="utf-8")
    (proj / "results" / "figures" / "scripts" / "plot_virtual.py").write_text("print('hi')\n", encoding="utf-8")

    st = fr.state(proj, "FigVirtual")
    assert not (proj / "results" / "figures" / "review").exists()  # strictly read-only
    assert st["virtual"] is True and st["v"] == 1 and st["version"]["virtual"] is True
    assert st["check"]["figure"] == "FigVirtual"
    assert "Bar chart" in st["caption"]
    assert st["trace"]["recorded"] is True
    assert st["plot_data"][0]["path"] == "results/figures/plot_data/GSE1/scores.csv"
    assert st["plot_data"][0]["n_rows"] == 2 and st["plot_data"][0]["inferred"] is False
    assert st["scripts"][0]["name"] == "plot_virtual.py"
    assert st["all_figures"][0]["stem"] == "FigVirtual"

    # Also test provenance.sweep skips results/figures/review/
    fr.add_comment(proj, "FigVirtual", "adjust axis label")
    assert (proj / "results" / "figures" / "review" / "FigVirtual" / "comments.json").exists()
    pv.sweep(proj, since=0.0)
    run_id = pv.finish_run(proj, "done")
    outs = pv.load_run(proj, run_id)["outputs"]
    assert not any("review" in o["path"] for o in outs)

    # Test plot_data fallback by dataset name when provenance has no record
    (proj / "results" / "figures" / "Figure_GSE1.png").write_bytes(_make_png_bytes())
    st_fb = fr.state(proj, "Figure_GSE1")
    assert st_fb["plot_data"][0]["inferred"] is True
    assert st_fb["plot_data"][0]["path"] == "results/figures/plot_data/GSE1/scores.csv"


def test_colab_sync_preserves_review_and_snapshots(tmp_path):
    local = tmp_path / "local"
    vm = tmp_path / "vm"
    local.mkdir()
    vm.mkdir()
    dst = _topic(local, name="proj")
    dst_figs = dst / "results" / "figures"
    v1_bytes = _make_png_bytes(30, 20, (10, 10, 10))
    (dst_figs / "FigA.png").write_bytes(v1_bytes)
    c1 = fr.add_comment(dst, "FigA", "fix font", box={"x": 0.1, "y": 0.1, "w": 0.2, "h": 0.2})

    src = vm / "proj"
    (src / "results" / "figures").mkdir(parents=True)
    v2_bytes = _make_png_bytes(30, 20, (200, 100, 50))
    (src / "results" / "figures" / "FigA.png").write_bytes(v2_bytes)
    (src / "results" / "figures" / "FigB.png").write_bytes(_make_png_bytes(25, 25, (0, 128, 0)))
    # Simulate stale/conflicting review dir inside VM bundle
    (src / "results" / "figures" / "review" / "FigA").mkdir(parents=True)
    (src / "results" / "figures" / "review" / "FigA" / "comments.json").write_text("[]", encoding="utf-8")

    assert nb.sync_projects(vm, local) == ["proj"]
    # Local comments preserved; v001 is pre-sync local, v002 is synced Colab image
    assert fr.comments(dst, "FigA") == [c1]
    assert fr.meta(dst, "FigA")["current"] == 2
    assert fr.meta(dst, "FigA")["versions"][1]["by"] == "colab"
    assert fr.safe_version_png(dst, "FigA", 1).read_bytes() == v1_bytes
    assert fr.safe_version_png(dst, "FigA", 2).read_bytes() == v2_bytes
    # New Colab-only figure FigB also gets snapshotted
    assert fr.meta(dst, "FigB")["current"] == 1

    summ = nb.summarize(dst)
    assert summ["figures"] == ["FigA.png", "FigB.png"]
    assert [x["stem"] for x in summ["figure_meta"]] == ["FigA", "FigB"]


def test_web_api_subtopic_and_security(tmp_path):
    base = tmp_path
    prog = _topic(base, name="liver")
    sub = new_topic(prog, "Neutrophil subset", slug="sub")
    nb.init_notebook(sub, [{"id": "GSE1", "modality": "scRNA-seq", "role": "主数据集", "status": "analyzing"}])

    fdir = sub / "results" / "figures"
    png_v1 = _make_png_bytes(100, 80, (10, 40, 80))
    (fdir / "FigSub.png").write_bytes(png_v1)
    (fdir / "FigSub.pdf").write_bytes(b"%PDF-1.4\n%fake\n")
    (fdir / "FigSub.check.json").write_text(json.dumps({"figure": "FigSub", "ok": True, "issues": []}), encoding="utf-8")
    (fdir / "plot_data" / "GSE1").mkdir(parents=True, exist_ok=True)
    (fdir / "plot_data" / "GSE1" / "dots.csv").write_text("gene,pct\nThbs1,0.75\n", encoding="utf-8")

    # Also test symlink escape blocked cleanly
    outside = tmp_path / "secret.png"
    outside.write_bytes(b"SECRET")
    has_symlink = True
    try:
        os.symlink(outside, fdir / "Escape.png")
    except (OSError, NotImplementedError):
        has_symlink = False

    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(base, token="tok123"))
    srv_ro = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(base, token="tok123", readonly=True))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    threading.Thread(target=srv_ro.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{srv.server_address[1]}"
    url_ro = f"http://127.0.0.1:{srv_ro.server_address[1]}"
    hdr = {"X-BioFlow-Token": "tok123"}
    tid = "liver/sub"
    tid_q = urllib.parse.quote(tid, safe="")

    def get(u, headers=hdr):
        return urllib.request.urlopen(urllib.request.Request(u, headers=headers))

    def post(u, body, headers=hdr):
        req = urllib.request.Request(
            u,
            method="POST",
            data=json.dumps({"project": tid, **body}).encode("utf-8"),
            headers={"Content-Type": "application/json", **headers},
        )
        return json.load(urllib.request.urlopen(req))

    try:
        # Unauthorized -> 401
        with pytest.raises(urllib.error.HTTPError) as ei:
            urllib.request.urlopen(f"{url}/api/figure?project={tid_q}&figure=FigSub")
        assert ei.value.code == 401

        # Read-only GET must create zero files on disk
        st_ro = json.load(get(f"{url_ro}/api/figure?project={tid_q}&figure=FigSub"))
        assert st_ro["virtual"] is True and not (fdir / "review").exists()

        # Plot data download & PDF download
        pd_resp = get(f"{url}/api/figure/plotdata?project={tid_q}&path=results/figures/plot_data/GSE1/dots.csv&download=1")
        assert b"Thbs1" in pd_resp.read()
        assert "dots.csv" in (pd_resp.headers.get("Content-Disposition") or "")
        pdf_resp = get(f"{url}/api/figure/file?project={tid_q}&figure=FigSub&fmt=pdf&download=1")
        assert pdf_resp.read().startswith(b"%PDF")

        # Comment -> Status -> Request -> Overwrite PNG -> Snapshot -> Compare -> Delete
        st = post(f"{url}/api/figure/comment", {
            "figure": "FigSub",
            "box": {"x": 0.1, "y": 0.2, "w": 0.3, "h": 0.25},
            "label": "Legend",
            "text": "Move legend",
        })
        assert st["ok"] is True and len(st["comments"]) == 1 and st["meta"]["current"] == 1
        assert st["state"]["programs"]  # full notebook state returned

        st = post(f"{url}/api/figure/request", {"figure": "FigSub", "note": "ASAP"})
        assert st["meta"]["request"]["comments"] == ["c1"]

        png_v2 = _make_png_bytes(120, 90, (200, 10, 10))
        (fdir / "FigSub.png").write_bytes(png_v2)
        st = post(f"{url}/api/figure/snapshot", {"figure": "FigSub", "note": "manual upload"})
        assert st["meta"]["current"] == 2

        v1_dl = get(f"{url}/api/figure/file?project={tid_q}&figure=FigSub&v=1")
        assert v1_dl.read() == png_v1
        cmp_st = json.load(get(f"{url}/api/figure?project={tid_q}&figure=FigSub&v=2&compare=1"))
        assert cmp_st["compare"] == 1 and cmp_st["compare_version"]["v"] == 1

        st = post(f"{url}/api/figure/comment/status", {"figure": "FigSub", "id": "c1", "status": "done"})
        assert st["comments"][0]["status"] == "done"
        st = post(f"{url}/api/figure/comment/delete", {"figure": "FigSub", "id": "c1"})
        assert st["comments"] == []

        # Security: readonly POST -> 403, cross-origin POST -> 403
        with pytest.raises(urllib.error.HTTPError) as ei_ro:
            post(f"{url_ro}/api/figure/comment", {"figure": "FigSub", "text": "nope"})
        assert ei_ro.value.code == 403

        with pytest.raises(urllib.error.HTTPError) as ei_co:
            post(f"{url}/api/figure/comment", {"figure": "FigSub", "text": "nope"}, headers={"Origin": "http://evil.example", **hdr})
        assert ei_co.value.code == 403

        # Bad query params -> 400, traversal / symlinks -> 400/404 without path leak
        with pytest.raises(urllib.error.HTTPError) as ei_badv:
            get(f"{url}/api/figure?project={tid_q}&figure=FigSub&v=abc")
        assert ei_badv.value.code == 400
        with pytest.raises(urllib.error.HTTPError) as ei_fmt:
            get(f"{url}/api/figure/file?project={tid_q}&figure=FigSub&fmt=exe")
        assert ei_fmt.value.code == 400
        for bad_url in (
            f"{url}/api/figure?project={tid_q}&figure=../secret",
            f"{url}/api/figure/plotdata?project={tid_q}&path=../../secret.csv",
            f"{url}/fig/{tid_q}/..%2Fsecret.png",
        ):
            with pytest.raises(urllib.error.HTTPError) as ei_trav:
                get(bad_url)
            assert ei_trav.value.code in (400, 404)
            assert str(tmp_path) not in ei_trav.value.read().decode("utf-8", errors="replace")
        if has_symlink:
            for sym_url in (
                f"{url}/fig/{tid_q}/Escape.png",
                f"{url}/api/figure?project={tid_q}&figure=Escape",
                f"{url}/api/figure/file?project={tid_q}&figure=Escape",
            ):
                with pytest.raises(urllib.error.HTTPError) as ei_sym:
                    get(sym_url)
                assert ei_sym.value.code == 404
    finally:
        srv.shutdown()
        srv.server_close()
        srv_ro.shutdown()
        srv_ro.server_close()

    E = edits.load(sub)
    assert [e["item"] for e in E] == ["图表批注", "图表", "图表", "图表批注", "图表批注"]


def test_fig_cli_workflow(tmp_path, monkeypatch, capsys):
    proj = _topic(tmp_path)
    fdir = proj / "results" / "figures"
    (fdir / "FigCLI.png").write_bytes(_make_png_bytes(100, 100, (1, 2, 3)))
    fr.add_comment(proj, "FigCLI", "tighten panel margin", box={"x": 0.2, "y": 0.3, "w": 0.4, "h": 0.2})

    monkeypatch.setenv("BIOFLOW_PROJECTS", str(tmp_path))
    cli.main(["fig", "list", "dss"])
    out = capsys.readouterr().out
    assert "FigCLI" in out and "open=1" in out

    cli.main(["fig", "comments", "dss"])
    out = capsys.readouterr().out
    assert "[c1] open" in out and "tighten panel margin" in out

    cli.main(["fig", "reply", "dss", "FigCLI", "c1", "will fix in next pass"])
    capsys.readouterr()

    (fdir / "FigCLI.png").write_bytes(_make_png_bytes(100, 100, (9, 8, 7)))
    cli.main(["fig", "save", "dss", "FigCLI", "--done", "c1", "--reply", "c1=adjusted wspace", "--note", "fixed margin"])
    out = capsys.readouterr().out
    assert "saved v002" in out

    cli.main(["fig", "history", "dss", "FigCLI"])
    out = capsys.readouterr().out
    assert "v001" in out and "v002" in out and "closed c1" in out


def test_notebook_html_figure_studio_js():
    html = notebook_server.render_html()
    for marker in ("figPage", "/api/figure", "fig-overlay", "fig-slider", "data-ftab", "tablesView", "planView"):
        assert marker in html
    node = shutil.which("node")
    if node is None:
        pytest.skip("node not available")
    scripts = re.findall(r"<script>([\s\S]*?)</script>", html)
    assert len(scripts) >= 6  # core, project, paper, library, studio, tables
    for idx, src in enumerate(scripts):
        proc = subprocess.run([node, "--check", "-"], input=src, text=True, encoding="utf-8", capture_output=True)
        assert proc.returncode == 0, f"script[{idx}] failed: {proc.stderr}"
    joined = subprocess.run([node, "--check", "-"], input="\n".join(scripts), text=True, encoding="utf-8", capture_output=True)
    assert joined.returncode == 0, joined.stderr
