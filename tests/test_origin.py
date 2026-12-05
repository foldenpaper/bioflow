"""出处: one call gives a figure's code (kept script copy), steps, inputs, environment and review."""
import json

import pandas as pd
import pytest

from bioflow import origin, provenance as pv


@pytest.fixture(autouse=True)
def _close_runs():
    yield
    for k in list(pv._ACTIVE):
        pv.finish_run(pv._ACTIVE[k]["project"])
    pv._READS.clear()


def make_figure(project, script):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from bioflow import figures, methods
    raw = project / "raw.tsv"
    raw.write_text("gene\tS1\nA\t1\n", encoding="utf-8")
    rid = pv.start_run(project, seed=3, argv=[str(script), "--fast"])
    with pv.dataset("GSE1"):
        pv.note_input(raw, url="https://example.org/raw.tsv")
        sid = pv.begin_step(project, methods.get("qc_mad_filtering"), "GSE1", {"nmads": 3})
        t = project / "results" / "tables" / "GSE1"
        t.mkdir(parents=True, exist_ok=True)
        pd.DataFrame({"sample": ["S1"], "n": [1]}).to_csv(t / "qc_summary.csv", index=False)
        pv.end_step(project, sid, "done", "ok")
        figures.save_plot_data(pd.DataFrame({"x": [1.0, 2.0], "y": [3.0, 4.0]}), project, "GSE1/scatter")
    df = figures.load_plot_data(project, "GSE1/scatter")
    fig, ax = plt.subplots()
    ax.plot(df["x"], df["y"])
    figures.save_figure(fig, project / "results" / "figures" / "Figure01", check=False)
    plt.close(fig)
    pv.finish_run(project, "done")
    return rid


def test_origin_has_code_log_env_and_review(tmp_path):
    proj = tmp_path / "proj"
    proj.mkdir()
    script = tmp_path / "make_fig.py"
    script.write_text("print('draw figure 1')\n", encoding="utf-8")
    rid = make_figure(proj, script)
    script.write_text("print('changed later')\n", encoding="utf-8")       # the kept copy still shows the old code
    (proj / "results" / "figures" / "Figure01.check.json").write_text(json.dumps({"ok": False, "issues": ["font too small"]}))
    o = origin.origin(proj, "results/figures/Figure01.png")
    assert o["recorded"] and o["runs"][0]["id"] == rid and o["runs"][0]["t_start"] and o["runs"][0]["t_end"]
    s = o["code"]["script"]
    assert s["kept"] and "draw figure 1" in s["text"] and s["changed_since"]
    assert o["code"]["argv"][1] == "--fast"
    assert [x["card"] for x in o["log"]["steps"]] == ["qc_mad_filtering"]
    assert o["log"]["steps"][0]["changed"].get("nmads") == 3
    assert o["log"]["inputs"][0]["file"] == "raw.tsv"
    assert any(c["kind"] == "plot_data" for c in o["log"]["chain"])
    assert o["env"]["python"] and o["env"]["seed"] == 3 and "numpy" in o["env"]["packages"]
    assert o["review"]["check"]["issues"] == ["font too small"]
    t = origin.text(o)
    assert "make_fig.py" in t and "qc_mad_filtering" in t and "种子 3" in t


def test_bioflow_entry_points_are_not_copied(tmp_path):
    from bioflow import provenance
    rid = pv.start_run(tmp_path, argv=[str(provenance.ROOT / "bioflow" / "__main__.py"), "run"])
    pv.finish_run(tmp_path)
    assert not list((tmp_path / "results" / "runs" / rid).glob("script.*"))


def test_unrecorded_file_says_so(tmp_path):
    f = tmp_path / "results" / "figures" / "Figure09.png"
    f.parent.mkdir(parents=True)
    f.write_bytes(b"png")
    o = origin.origin(tmp_path, f)
    assert not o["recorded"] and o["note"] and o["runs"] == []
