from __future__ import annotations

import json
import math
from contextlib import contextmanager
from http.server import ThreadingHTTPServer
from threading import Thread
from urllib.error import HTTPError
from urllib.request import ProxyHandler, Request, build_opener

import pandas as pd
import pytest
import yaml

from bioflow import decisions, edits, figures, notebook_server as server, plots, recipes_bulk
from bioflow.project import init_project
from unittest.mock import patch


@contextmanager
def http(base, **kwargs):
    srv = ThreadingHTTPServer(("127.0.0.1", 0), server.make_handler(base, **kwargs))
    thread = Thread(target=srv.serve_forever, daemon=True)
    thread.start()
    opener = build_opener(ProxyHandler({}))

    def request(path, body=None, auth=None):
        headers = {"Content-Type": "application/json"}
        if auth:
            headers["X-BioFlow-Token"] = auth
        req = Request(
            f"http://127.0.0.1:{srv.server_port}" + path,
            data=json.dumps(body).encode("utf-8") if body is not None else None,
            headers=headers,
        )
        try:
            with opener.open(req) as r:
                raw = r.read()
                if r.headers.get_content_type() == "application/json":
                    return r.status, json.loads(raw)
                return r.status, raw, dict(r.headers)
        except HTTPError as e:
            raw = e.read()
            try:
                return e.code, json.loads(raw)
            except Exception:  # noqa: BLE001
                return e.code, raw

    try:
        yield request
    finally:
        srv.shutdown()
        thread.join()
        srv.server_close()


def test_studio_routes_plan_edge_cases_and_snapshot(tmp_path):
    p = init_project("topic", tmp_path)
    (p / "plan.yaml").write_text(
        "# User note at top of plan.yaml\n"
        + yaml.safe_dump(
            {
                "status": "draft",
                "datasets": [
                    {
                        "id": "d",
                        "modality": "bulk RNA-seq",
                        "recipe": "bulk_condition",
                        "samples": [
                            {"sample": "s1", "condition": "A"},
                            {"sample": "s2", "condition": "A"},
                            {"sample": "t1", "condition": "B"},
                            {"sample": "t2", "condition": "B"},
                        ],
                        # Descriptive dataset edge case: params.de is explicitly null
                        "params": {"de": None},
                        "features": {"n_samples": 4, "groups": {"A": 2, "B": 2}, "min_reps": 2, "n_batches": 1, "batch_confounded": False},
                    }
                ],
            },
            sort_keys=False,
        ),
        encoding="utf-8",
    )
    base = p / "results" / "tables" / "d"
    base.mkdir(parents=True)
    (base / "de.csv").write_text(
        "gene,log2FoldChange,pvalue,padj\nA,2,.01,.02\nB,-1,.1,.2\n",
        encoding="utf-8",
    )
    (base / "summary.TSV").write_text("metric\tvalue\nn_genes\tNaN\n", encoding="utf-8")

    with http(tmp_path) as req:
        assert req("/assets/studio.js")[0] == 200
        assert req("/assets/%2e%2e/plan.yaml")[0] == 404
        assert req("/api/tables?project=topic")[1] == ["d/de.csv", "d/summary.TSV"]
        tbl = req("/api/table?project=topic&path=d/de.csv&padj_max=.05&sort=gene")[1]
        assert tbl["rows"][0]["gene"] == "A" and tbl["has_padj"] is True and tbl["has_lfc"] is True
        tsv_tbl = req("/api/table?project=topic&path=d/summary.TSV")[1]
        assert tsv_tbl["rows"][0]["value"] is None and tsv_tbl["has_padj"] is False
        dl_status, dl_raw, dl_hdrs = req("/api/table?project=topic&path=d/de.csv&download=1")
        assert dl_status == 200 and 'filename="de.csv"' in dl_hdrs.get("Content-Disposition", "")
        assert req("/api/table?project=topic&path=../plan.yaml")[0] == 404
        assert req("/api/gene?project=topic&symbol=a")[1][0]["dataset"] == "d"
        assert req("/api/bench")[1]["cards"]
        assert req("/api/plan/check?project=topic")[1]["issues"]

        # Reject TODO or empty contrast
        assert req("/api/plan/update", {"project": "topic", "dataset": "d", "contrast": {"treated": "TODO", "reference": "A"}})[0] == 400
        # Reject reserved covariate names ("condition", "sample", Python keywords)
        assert req("/api/plan/update", {"project": "topic", "dataset": "d", "covariates": ["condition"]})[0] == 400
        assert req("/api/plan/update", {"project": "topic", "dataset": "d", "covariates": ["class"]})[0] == 400

        # Updating covariates + sample exclusion when params.de is None works cleanly and preserves header comments
        reply = req(
            "/api/plan/update",
            {
                "project": "topic",
                "dataset": "d",
                "contrast": {"treated": "B", "reference": "A"},
                "covariates": ["batch"],
                "excluded": ["t2"],
            },
        )
        assert reply[0] == 200
        updated_ds = reply[1]["plan"]["datasets"][0]
        assert updated_ds["contrast"]["treated"] == "B"
        assert updated_ds["params"]["de"]["covariates"] == ["batch"]
        assert sum(1 for s in updated_ds["samples"] if s.get("excluded")) == 1
        assert "studio_excluded" not in updated_ds
        assert updated_ds["features"]["n_samples"] == 3
        assert (p / "plan.yaml").read_text(encoding="utf-8").startswith("# User note at top of plan.yaml\n")
        assert "state" in reply[1]

        valid_col = figures.lock()["palettes"]["categorical"][2]
        pal_res = req("/api/palette", {"project": "topic", "palette": {"condition": {"A": valid_col}}})
        assert pal_res[0] == 200 and "state" in pal_res[1]
        assert req("/api/palette?project=topic")[1]["palette"]["condition"]["A"] == valid_col
        assert req("/api/palette", {"project": "../topic", "palette": {}})[0] in (400, 404)
        assert req("/api/figures/redraw", {"project": "topic", "style": "../x"})[0] == 400

        # Redraw records edit and enforces gate blocks
        (p / "results" / "summary").mkdir(parents=True, exist_ok=True)
        (p / "results" / "summary" / "d.json").write_text("{}", encoding="utf-8")
        figures.save_plot_data(
            pd.DataFrame({"PC1 (60%)": [0.0, 1.0], "PC2 (20%)": [0.0, 1.0], "condition": ["A", "B"], "sample": ["s1", "t1"]}),
            p,
            "d/pca",
        )
        with patch.object(recipes_bulk, "bulk_figure", lambda proj, blk, s: plots.pca(proj, "d/pca", name="Figure_d")[0].with_suffix("")):
            rd = req("/api/figures/redraw", {"project": "topic"})
            assert rd[0] == 200 and rd[1]["report"]["d"]["ok"] is True and "state" in rd[1]
            with pytest.raises(decisions.DecisionPending):
                decisions.ask(p, "d:gate:replicates", "Single replicate", [{"id": "fix", "label": "Fix"}], "fix", dataset="d")
            rd_blocked = req("/api/figures/redraw", {"project": "topic"})
            assert rd_blocked[0] == 200 and rd_blocked[1]["report"]["d"]["ok"] is False

    assert {"分析方案", "配色", "重绘图表"} <= {e["item"] for e in edits.load(p)}
    html = server.export_html(tmp_path, tmp_path / "snapshot.html").read_text(encoding="utf-8")
    assert 'src="/assets/' not in html and 'href="/assets/' not in html and "function tablesView" in html


def test_clean_json_replaces_nan_and_inf():
    payload = {"a": math.nan, "b": [1.0, math.inf, -math.inf, {"c": float("nan")}]}
    cleaned = server._clean_json(payload)
    encoded = json.dumps(cleaned, allow_nan=False)
    assert json.loads(encoded) == {"a": None, "b": [1.0, None, None, {"c": None}]}


def test_readonly_and_token(tmp_path):
    init_project("topic", tmp_path)
    with http(tmp_path, readonly=True, token="abcd") as req:
        for route in ("palette", "plan/update", "figures/redraw"):
            assert req("/api/" + route, {"project": "topic"})[0] == 401
            assert req("/api/" + route, {"project": "topic"}, auth="abcd")[0] == 403
