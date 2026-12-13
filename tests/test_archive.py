"""Tests for bioflow.archive (lossless archiving/restoring of superseded figures & tables)."""
from __future__ import annotations

import json
import subprocess
import sys
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pytest

from bioflow import archive as ar, figure_review as fr, notebook as nb, notebook_server, notebook_studio as studio, status


def _make_project(tmp_path: Path) -> Path:
    base = tmp_path / "projects"
    proj = base / "demo_proj"
    (proj / "results" / "figures" / "plot_data" / "DS1").mkdir(parents=True)
    (proj / "results" / "tables" / "DS1").mkdir(parents=True)
    (proj / "results" / "runs" / "r001").mkdir(parents=True)
    (proj / "project.json").write_text(json.dumps({"topic": "Demo Cohort"}), encoding="utf-8")
    (proj / "datasets.yaml").write_text("datasets: []\n", encoding="utf-8")
    (proj / "progress.md").write_text("# 进度\n", encoding="utf-8")
    (proj / "todo.md").write_text("# 待办\n", encoding="utf-8")

    # Minimal 1x1 valid PNG bytes
    png_bytes = (
        b"\x89PNG\r\n\x1a\n\x00\x00\x00\rIHDR\x00\x00\x00\x01\x00\x00\x00\x01"
        b"\x08\x02\x00\x00\x00\x90wS\xde\x00\x00\x00\x0cIDATx\x9cc```\x00\x00"
        b"\x00\x04\x00\x01\xf6\x178U\x00\x00\x00\x00IEND\xaeB`\x82"
    )
    fdir = proj / "results" / "figures"
    for stem in ("Figure01_Old", "Figure02_Keep"):
        (fdir / f"{stem}.png").write_bytes(png_bytes)
        (fdir / f"{stem}.pdf").write_bytes(b"%PDF-1.4\n%%EOF\n")
        (fdir / f"{stem}.check.json").write_text(
            json.dumps({"figure": stem, "ok": True, "style_version": "1.3", "issues": []}), encoding="utf-8"
        )
        (fdir / f"{stem}.caption.md").write_text(f"# {stem}\n", encoding="utf-8")
    # Create review history for Figure01_Old
    fr.snapshot(proj, "Figure01_Old", by="agent", note="v1")

    tdir = proj / "results" / "tables" / "DS1"
    (tdir / "de_old_unadj.csv").write_text("gene,log2FoldChange,padj\nYAP1,1.2,0.01\n", encoding="utf-8")
    (tdir / "de_new_adj.csv").write_text("gene,log2FoldChange,padj\nYAP1,0.9,0.02\n", encoding="utf-8")
    (proj / "results" / "figures" / "plot_data" / "DS1" / "old_curve.csv").write_text("x,y\n1,2\n", encoding="utf-8")
    (proj / "results" / "runs" / "r001" / "run.json").write_text('{"id":"r001"}', encoding="utf-8")
    return proj


def test_archive_figure_and_table_hides_from_main_and_restores(tmp_path):
    proj = _make_project(tmp_path)
    assert [f["stem"] for f in fr.list_figures(proj)] == ["Figure01_Old", "Figure02_Keep"]
    assert studio.tables(proj) == ["DS1/de_new_adj.csv", "DS1/de_old_unadj.csv"]

    # Archive Figure01_Old + old table + old plot_data into one named bundle
    r_fig = ar.archive_figure(
        proj, "Figure01_Old", bundle="legacy_unadj", title="Legacy Unadjusted", note="superseded"
    )
    r_tbl = ar.archive_table(proj, "DS1/de_old_unadj.csv", bundle="legacy_unadj", note="superseded")
    r_pd = ar.archive_plot_data(proj, "DS1/old_curve.csv", bundle="legacy_unadj")

    assert r_fig["bundle"] == "legacy_unadj"
    assert r_tbl["item"]["kind"] == "table"
    assert r_pd["item"]["kind"] == "plot_data"

    # Main figure gallery, studio tables, and status must hide archived items
    assert [f["stem"] for f in fr.list_figures(proj)] == ["Figure02_Keep"]
    assert not (proj / "results" / "figures" / "Figure01_Old.pdf").exists()
    assert not (proj / "results" / "figures" / "review" / "Figure01_Old").exists()
    assert studio.tables(proj) == ["DS1/de_new_adj.csv"]

    st = status.project_status(proj)
    assert [f["name"] for f in st["figures"]] == ["Figure02_Keep"]
    assert st["archive"]["n_bundles"] == 1
    assert st["archive"]["n_figures"] == 1
    assert st["archive"]["n_tables"] == 1
    assert st["archive"]["n_plot_data"] == 1
    assert "Archived:" in status.format_project(st)

    # Thumbnail resolver works for archived figure
    png_p = ar.safe_archived_png(proj, "legacy_unadj", r_fig["item"]["id"])
    assert png_p is not None and png_p.is_file()
    assert ar.safe_archived_png(proj, "legacy_unadj", r_tbl["item"]["id"]) is None

    # Provenance runs remain untouched
    assert (proj / "results" / "runs" / "r001" / "run.json").is_file()

    # Restore single table item first
    res1 = ar.restore(proj, "legacy_unadj", item_id=r_tbl["item"]["id"])
    assert res1["n_items"] == 1
    assert res1["bundle_removed"] is False
    assert "DS1/de_old_unadj.csv" in studio.tables(proj)
    assert [f["stem"] for f in fr.list_figures(proj)] == ["Figure02_Keep"]

    # Collision check: if a live file exists with same name, restore refuses without overwrite
    (proj / "results" / "figures" / "Figure01_Old.png").write_bytes(b"live")
    with pytest.raises(FileExistsError):
        ar.restore(proj, "legacy_unadj")
    # Ensure nothing was partially moved when collision aborted
    assert ar.list_archives(proj)["n_items"] == 2
    (proj / "results" / "figures" / "Figure01_Old.png").unlink()

    # Restore remainder of bundle cleanly removes empty bundle and _archive dir
    res2 = ar.restore(proj, "legacy_unadj")
    assert res2["n_items"] == 2
    assert res2["bundle_removed"] is True
    assert not (proj / "results" / "_archive").exists()
    assert [f["stem"] for f in fr.list_figures(proj)] == ["Figure01_Old", "Figure02_Keep"]
    assert (proj / "results" / "figures" / "review" / "Figure01_Old").is_dir()
    assert (proj / "results" / "figures" / "plot_data" / "DS1" / "old_curve.csv").is_file()


def test_archive_security_rejects_traversal_outside_results(tmp_path):
    proj = _make_project(tmp_path)
    with pytest.raises(ValueError):
        ar.validate_bundle_id("../escape")
    with pytest.raises(ValueError):
        ar.archive_table(proj, "../../project.json")
    with pytest.raises(ValueError):
        ar.archive_table(proj, "results/runs/r001/run.json")


def test_archive_rejects_symlinks(tmp_path, make_symlink):
    proj = _make_project(tmp_path)
    outside = tmp_path / "secret.csv"
    outside.write_text("a,b\n1,2\n", encoding="utf-8")
    link = proj / "results" / "tables" / "DS1" / "link.csv"
    make_symlink(link, outside)
    with pytest.raises(ValueError):
        ar.archive_table(proj, "DS1/link.csv")


def test_archive_cli_and_notebook_api(tmp_path):
    proj = _make_project(tmp_path)
    base = proj.parent

    # CLI put + list + restore
    cp = subprocess.run(
        [
            sys.executable, "-m", "bioflow", "fig", "archive", "put", str(proj),
            "--bundle", "cli_b1", "--note", "old run",
            "--fig", "Figure01_Old",
            "--table", "DS1/*unadj*.csv",
        ],
        capture_output=True, text=True, check=True,
    )
    assert "archived 2 item(s)" in cp.stdout
    cp_ls = subprocess.run(
        [sys.executable, "-m", "bioflow", "fig", "archive", "list", str(proj), "--json"],
        capture_output=True, text=True, check=True,
    )
    ls_data = json.loads(cp_ls.stdout)
    assert ls_data["n_items"] == 2
    assert ls_data["n_figures"] == 1
    assert ls_data["n_tables"] == 1

    # Start notebook HTTP server and test GET /api/archive, /api/archive/file, POST /api/archive/restore & put
    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(base))
    port = srv.server_address[1]
    th = threading.Thread(target=srv.serve_forever, daemon=True)
    th.start()
    try:
        def _get(url: str):
            with urllib.request.urlopen(f"http://127.0.0.1:{port}{url}", timeout=5) as r:
                return r.status, r.headers.get("Content-Type", ""), r.read()

        def _post(url: str, payload: dict):
            req = urllib.request.Request(
                f"http://127.0.0.1:{port}{url}",
                data=json.dumps(payload).encode("utf-8"),
                headers={"Content-Type": "application/json"},
                method="POST",
            )
            with urllib.request.urlopen(req, timeout=5) as r:
                return r.status, json.loads(r.read().decode("utf-8"))

        code, _, raw = _get("/api/archive?project=demo_proj")
        assert code == 200
        arch = json.loads(raw.decode("utf-8"))
        assert arch["n_items"] == 2
        fig_id = next(it["id"] for it in arch["bundles"][0]["items"] if it["kind"] == "figure")

        # Serve archived PNG thumbnail
        code, ctype, img = _get(f"/api/archive/file?project=demo_proj&bundle=cli_b1&item={fig_id}")
        assert code == 200 and ctype == "image/png" and img.startswith(b"\x89PNG")

        # Restore whole bundle via POST
        code, res = _post("/api/archive/restore", {"project": "demo_proj", "bundle": "cli_b1"})
        assert code == 200 and res["ok"] is True and res["archive"]["n_items"] == 0
        assert "Figure01_Old.png" in res["state"]["projects"][0]["figures"]

        # Archive figure via POST
        code, res = _post(
            "/api/archive/put",
            {"project": "demo_proj", "kind": "figure", "target": "Figure01_Old", "bundle": "ui_b1", "note": "hide"},
        )
        assert code == 200 and res["ok"] is True and res["archive"]["n_figures"] == 1
        assert "Figure01_Old.png" not in res["state"]["projects"][0]["figures"]
    finally:
        srv.shutdown()
        srv.server_close()

    # Readonly server must reject POST /api/archive/put with 403
    srv_ro = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(base, readonly=True))
    port_ro = srv_ro.server_address[1]
    th_ro = threading.Thread(target=srv_ro.serve_forever, daemon=True)
    th_ro.start()
    try:
        req = urllib.request.Request(
            f"http://127.0.0.1:{port_ro}/api/archive/put",
            data=json.dumps({"project": "demo_proj", "kind": "figure", "target": "Figure02_Keep"}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
            method="POST",
        )
        with pytest.raises(urllib.error.HTTPError) as exc:
            urllib.request.urlopen(req, timeout=5)
        assert exc.value.code == 403
    finally:
        srv_ro.shutdown()
        srv_ro.server_close()
