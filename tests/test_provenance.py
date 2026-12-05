"""Reproducibility and provenance: run records, environment lock, lineage of figures and tables,
comparison of two runs."""
import json
import random

import numpy as np
import pandas as pd
import pytest

from bioflow import provenance as pv


@pytest.fixture(autouse=True)
def _close_runs():
    yield
    for k in list(pv._ACTIVE):
        pv.finish_run(pv._ACTIVE[k]["project"])
    pv._READS.clear()


def test_start_run_writes_environment_lock_and_seeds(tmp_path):
    rid = pv.start_run(tmp_path, seed=7, kind="plan", plan={"seed": 7, "datasets": []})
    a = (random.random(), np.random.rand())
    pv.set_seeds(7)
    assert (random.random(), np.random.rand()) == a  # same seed, same draws
    d = tmp_path / "results" / "runs" / rid
    run = json.loads((d / "run.json").read_text(encoding="utf-8"))
    assert run["seed"] == 7 and {"random", "numpy"} <= set(run["seeded"]) and run["status"] == "running"
    assert run["env"]["python"] and "numpy" in run["env"]["core"] and run["env"]["code"]["bioflow"]
    assert "numpy==" in (d / "requirements.txt").read_text(encoding="utf-8")
    assert "numpy==" in (d / "freeze.txt").read_text(encoding="utf-8")
    assert (d / "plan.yaml").exists() and run["plan_sha256"]
    pv.finish_run(tmp_path, "done")
    run = json.loads((d / "run.json").read_text(encoding="utf-8"))
    assert run["status"] == "done" and run["ended"] and run["runtime_min"] is not None
    assert pv.list_runs(tmp_path)[0]["id"] == rid


def test_commit_from_git_archive(tmp_path, monkeypatch):
    monkeypatch.setattr(pv, "ROOT", tmp_path)  # no .git here: read bioflow/_commit.txt
    v = pv.code_version()
    assert v["bioflow"] and v["source"] in ("unknown", "archive")  # the clone holds the $Format placeholder


def _card_step(project, card_id="qc_mad_filtering", params=None, rows=3, ds="GSE1"):
    from bioflow import methods
    card = methods.get(card_id)
    sid = pv.begin_step(project, card, ds, params or {"nmads": 5})
    t = project / "results" / "tables" / ds
    t.mkdir(parents=True, exist_ok=True)
    pd.DataFrame({"sample": [f"S{i}" for i in range(rows)], "n": range(rows)}).to_csv(t / "qc_summary.csv", index=False)
    pv.end_step(project, sid, "done", "ok")
    return sid


def test_figure_traces_to_plot_data_step_params_and_inputs(tmp_path):
    from bioflow import figures
    raw = tmp_path / "raw.tsv"
    raw.write_text("gene\tS1\nA\t1\n", encoding="utf-8")
    pv.start_run(tmp_path, seed=0)
    with pv.dataset("GSE1"):
        pv.note_input(raw, url="https://example.org/raw.tsv")
        _card_step(tmp_path, params={"nmads": 3, "min_genes": 200})
        figures.save_plot_data(pd.DataFrame({"x": [1.0, 2.0], "y": [3.0, 4.0]}), tmp_path, "GSE1/scatter")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    df = figures.load_plot_data(tmp_path, "GSE1/scatter")
    fig, ax = plt.subplots()
    ax.plot(df["x"], df["y"])
    figures.save_figure(fig, tmp_path / "results" / "figures" / "Fig1", check=False)
    plt.close(fig)
    node = pv.trace(tmp_path, "results/figures/Fig1.png")
    assert node["kind"] == "figure" and node["recorded"]
    pdn = node["from"][0]
    assert pdn["path"] == "results/figures/plot_data/GSE1/scatter.csv" and pdn["kind"] == "plot_data"
    step = pdn["steps"][0]
    assert step["card"] == "qc_mad_filtering" and step["params"]["nmads"] == 3
    assert step["changed"].get("nmads") == 3  # differs from the card default
    assert step["card_version"]["code"] and step["card_version"]["status"] == "verified"
    assert pdn["inputs"][0]["file"] == "raw.tsv" and pdn["inputs"][0]["url"].endswith("raw.tsv")
    table = pv.trace(tmp_path, "results/tables/GSE1/qc_summary.csv")
    assert table["kind"] == "table" and table["steps"][0]["card"] == "qc_mad_filtering"
    assert table["fingerprint"]["rows"] == 3
    text = pv.trace_text(node)
    assert "qc_mad_filtering" in text and "nmads=3" in text and "raw.tsv" in text
    # `origin --chain` and the old `trace` print the same chain
    import contextlib
    import io
    from bioflow import cli
    outs = []
    for argv in (["origin", str(tmp_path), "results/figures/Fig1.png", "--chain"],
                 ["trace", str(tmp_path), "results/figures/Fig1.png"]):
        buf = io.StringIO()
        with contextlib.redirect_stdout(buf):
            cli.main(argv)
        outs.append(buf.getvalue())
    assert outs[0] == outs[1] and "qc_mad_filtering" in outs[0]
    # a later edit of the plot data shows up: the figure is stale
    (tmp_path / "results/figures/plot_data/GSE1/scatter.csv").write_text("x,y\n9,9\n", encoding="utf-8")
    assert "改" in pv.trace(tmp_path, "results/figures/Fig1.png")["from"][0]["note"]


def test_untracked_file_says_so(tmp_path):
    f = tmp_path / "results" / "tables" / "old.csv"
    f.parent.mkdir(parents=True)
    f.write_text("a\n1\n", encoding="utf-8")
    node = pv.trace(tmp_path, f)
    assert not node["recorded"] and "没有运行记录" in node["note"]


def test_compare_runs(tmp_path):
    a = pv.start_run(tmp_path, seed=0)
    _card_step(tmp_path)
    pv.finish_run(tmp_path)
    b = pv.start_run(tmp_path, seed=0)
    _card_step(tmp_path)
    pv.finish_run(tmp_path)
    c = pv.compare(tmp_path, a, b)
    assert c["reproduced"] and c["count"] == {"identical": 1} and c["env"] == {}
    d = pv.start_run(tmp_path, seed=1)
    _card_step(tmp_path, rows=4)
    pv.finish_run(tmp_path)
    c = pv.compare(tmp_path, a, d)
    assert not c["reproduced"] and c["files"][0]["result"] == "differs" and c["seed"] == [0, 1]


def test_same_numbers_ignores_float_formatting(tmp_path):
    x, y = tmp_path / "x.csv", tmp_path / "y.csv"
    x.write_text("g,v\nA,0.1\nB,0.2\n", encoding="utf-8")
    y.write_text("g,v\nB,0.2000000001\nA,0.1\n", encoding="utf-8")
    assert pv.sha256(x) != pv.sha256(y)
    assert pv.same_numbers(pv.fingerprint(x), pv.fingerprint(y))
    y.write_text("g,v\nA,0.1\nB,0.3\n", encoding="utf-8")
    assert not pv.same_numbers(pv.fingerprint(x), pv.fingerprint(y))


def test_env_diff():
    old = {"python": "3.12.1", "core": {"scanpy": "1.10.0", "numpy": "2.0.2"}, "code": {"bioflow": "0.13.0"}}
    new = {"python": "3.12.1", "core": {"scanpy": "1.11.0", "numpy": "2.0.2"}, "code": {"bioflow": "0.13.0"}}
    assert pv.env_diff(old, new) == {"packages": {"scanpy": ["1.10.0", "1.11.0"]}}


def test_reused_shared_tables_keep_their_lineage(tmp_path):
    ad = pytest.importorskip("anndata")
    import yaml
    from bioflow import notebook as nb, shared
    from bioflow.project import new_topic
    p = tmp_path / "prog"
    p.mkdir()
    (p / "project.json").write_text(json.dumps({"topic": "T"}), encoding="utf-8")
    nb.init_notebook(p, [{"id": "GSE1", "modality": "scRNA-seq", "status": "downloaded"}])
    (p / "plan.yaml").write_text(yaml.safe_dump({"topic": "T", "status": "approved", "datasets": []}), encoding="utf-8")
    ta, tb = new_topic(p, "A", slug="a"), new_topic(p, "B", slug="b")
    raw = tmp_path / "raw.tsv"
    raw.write_text("x\n", encoding="utf-8")
    pv.start_run(ta, seed=0)
    with pv.dataset("GSE1"):
        pv.note_input(raw, project=ta)
        _card_step(ta)
    x = ad.AnnData(np.ones((4, 2), dtype="float32"))
    assert shared.store(ta, "GSE1", "annotated", "sig1", x, {"qc": 1})
    pv.finish_run(ta)
    pv.start_run(tb, seed=0)
    assert shared.restore(tb, "GSE1", "annotated", "sig1") is not None
    node = pv.trace(tb, "results/tables/GSE1/qc_summary.csv")
    assert node["recorded"] and node["reused_from"]["producer"] == "prog/a"
    assert node["steps"][0]["card"] == "qc_mad_filtering" and node["inputs"][0]["file"] == "raw.tsv"


def test_plan_run_is_recorded_and_reproducible(tmp_path):
    pytest.importorskip("pydeseq2")
    pytest.importorskip("decoupler")
    import test_bulk as tb
    from bioflow import geo, plan, recipes, toydata
    prof = geo.profile("GSE9", organism="Mus musculus", text=tb.BULK_SOFT)
    proj = tmp_path / "proj"
    proj.mkdir()
    plan.draft(proj, ["GSE9"], organism="Mus musculus", profiles={"GSE9": prof})
    P = plan.load(proj)
    d = P["datasets"][0]
    a = toydata.make_bulk(n_per_group=4)
    table = tmp_path / "GSE9_raw_counts.tsv"
    pd.DataFrame(a.X.T.astype(int), index=a.var_names, columns=a.obs_names).rename_axis("gene_id") \
        .to_csv(table, sep="\t")
    d["counts"]["url"] = str(table)
    d["params"]["enrichment"] = {"gene_sets": toydata.BULK_SETS, "tmin": 5, "times": 300}
    d["params"]["activity"] = {"tf_net": toydata.BULK_NET, "pathway_net": None}
    P["status"] = "approved"
    recipes.run_plan(proj, P, data_dir=tmp_path / "data")
    recipes.run_plan(proj, P, data_dir=tmp_path / "data")
    runs = pv.list_runs(proj)
    assert len(runs) == 2 and all(r["status"] == "done" and r["kind"] == "plan" for r in runs)
    c = pv.compare(proj, runs[1]["id"], runs[0]["id"])
    assert c["reproduced"], [f for f in c["files"] if f["result"] == "differs"]
    assert c["plan_same"] and c["count"].get("identical", 0) + c["count"].get("same_numbers", 0) > 5
    node = pv.trace(proj, "results/figures/Figure_GSE9_bulk.png")
    assert node["recorded"] and node["from"]
    cards = {s["card"] for f in node["from"] for s in f.get("steps") or []}
    assert "bulk_deseq2" in cards
    assert any(i["file"] == "GSE9_raw_counts.tsv" for f in node["from"] for i in f.get("inputs") or [])
    man = json.loads((proj / "results/run_manifest.json").read_text(encoding="utf-8"))
    assert man["run_id"] == runs[0]["id"] and man["code"]["bioflow"]
