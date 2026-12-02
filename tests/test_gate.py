"""Result gate: planted statistical problems are caught before the figure (no scanpy needed)."""
import json

import numpy as np
import pandas as pd
import pytest

from bioflow import decisions as dc, gate, notebook as nb, report
from bioflow.decisions import DecisionPending


def block(ds="D", modality="bulk", n=(3, 3), batches=None, card="bulk_deseq2"):
    conds = ["IR"] * n[0] + ["Sham"] * n[1]
    batches = batches or [None] * len(conds)
    return {"id": ds, "modality": modality, "recipe": "bulk_condition",
            "contrast": {"treated": "IR", "reference": "Sham"},
            "samples": [{"sample": f"s{i}", "condition": c, "batch": b} for i, (c, b) in enumerate(zip(conds, batches))],
            "steps": [{"step": "de", "card": card}]}


def de_table(project, ds="D", name="de", n=(3, 3), correct=True, padj=True, units=True, n_genes=300, sig=0.05, seed=0):
    rng = np.random.default_rng(seed)
    p = rng.uniform(size=n_genes)
    p[: int(sig * n_genes)] = 1e-6
    t = pd.DataFrame({"gene": [f"g{i}" for i in range(n_genes)], "log2FoldChange": rng.normal(size=n_genes),
                      "pvalue": p})
    if padj:
        t["padj"] = gate_bh(p) if correct else p
    if units:
        t["n_samples_treated"], t["n_samples_reference"] = n
    f = project / "results" / "tables" / ds / f"{name}.csv"
    f.parent.mkdir(parents=True, exist_ok=True)
    t.to_csv(f, index=False)
    return t


def gate_bh(p):
    p = np.asarray(p)
    o = np.argsort(p)
    q = p[o] * len(p) / np.arange(1, len(p) + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out = np.empty_like(q)
    out[o] = np.minimum(q, 1)
    return out


def fake_figure(project, d, summary):
    out = project / "results" / "figures" / f"Figure_{d['id']}"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.with_suffix(".png").write_bytes(b"png")
    out.with_suffix(".caption.md").write_text("a, PCA.\n", encoding="utf-8")
    return out


def ids(project, ds="D"):
    g = json.loads((project / "results" / "gate" / f"{ds}.json").read_text(encoding="utf-8"))
    return {i["id"]: i["level"] for i in g["issues"]}, g["status"]


def test_clean_run_passes_and_draws(tmp_path):
    d = block()
    de_table(tmp_path)
    s = gate.guard(tmp_path, d, {"replicates": {"IR": 3, "Sham": 3}, "design": "~condition"}, fake_figure)
    assert s["gate"]["status"] == "pass"
    assert (tmp_path / "results" / "figures" / "Figure_D.png").exists()
    assert ids(tmp_path)[1] == "pass"
    assert not report._gate_blocks(tmp_path)


@pytest.mark.parametrize("kw,issue", [({"padj": False}, "no_padj"), ({"correct": False}, "uncorrected")])
def test_missing_correction_blocks_and_reopens(tmp_path, kw, issue):
    d = block()
    de_table(tmp_path, **kw)
    with pytest.raises(DecisionPending):
        gate.guard(tmp_path, d, {"replicates": {"IR": 3, "Sham": 3}}, fake_figure)
    assert not (tmp_path / "results" / "figures" / "Figure_D.png").exists()  # no figure
    assert ids(tmp_path)[0][issue] == "block"
    q = dc.find(tmp_path, f"D:gate:{issue}")
    assert q["status"] == "pending" and "accept" not in [o["id"] for o in q["options"]]  # hard: no override
    assert report._gate_blocks(tmp_path)
    dc.resolve(tmp_path, f"D:gate:{issue}", "fix")  # says fixed, but the table is unchanged
    with pytest.raises(DecisionPending):
        gate.guard(tmp_path, d, {"replicates": {"IR": 3, "Sham": 3}}, fake_figure)
    assert dc.find(tmp_path, f"D:gate:{issue}")["status"] == "pending"
    de_table(tmp_path)  # really fixed
    s = gate.guard(tmp_path, d, {"replicates": {"IR": 3, "Sham": 3}}, fake_figure)
    assert s["gate"]["status"] == "pass"


def test_cell_level_de_in_single_cell_blocks(tmp_path):
    d = block(modality="scRNA-seq", card="pseudobulk_deseq2")
    de_table(tmp_path, name="de_Kupffer", units=False)
    with pytest.raises(DecisionPending):
        gate.guard(tmp_path, d, {"replicates": {"IR": 3, "Sham": 3}}, fake_figure)
    assert ids(tmp_path)[0]["cell_level_de"] == "block"


def test_cells_counted_as_replicates_block(tmp_path):
    d = block(modality="scRNA-seq", card="pseudobulk_deseq2")
    de_table(tmp_path, name="de_Kupffer", n=(250, 240))
    with pytest.raises(DecisionPending):
        gate.guard(tmp_path, d, {"replicates": {"IR": 3, "Sham": 3}}, fake_figure)
    assert ids(tmp_path)[0]["unit_mismatch"] == "block"


def test_one_replicate_test_blocks(tmp_path):
    d = block(n=(1, 3))
    de_table(tmp_path, n=(1, 3))
    with pytest.raises(DecisionPending):
        gate.guard(tmp_path, d, {"replicates": {"IR": 1, "Sham": 3}}, fake_figure)
    assert ids(tmp_path)[0]["n1_test"] == "block"


def test_two_replicates_warn_in_caption_and_report(tmp_path):
    d = block(n=(2, 2))
    de_table(tmp_path, n=(2, 2))
    s = gate.guard(tmp_path, d, {"replicates": {"IR": 2, "Sham": 2}}, fake_figure)
    assert s["gate"]["status"] == "warn"
    cap = (tmp_path / "results" / "figures" / "Figure_D.caption.md").read_text(encoding="utf-8")
    assert cap.startswith("a, PCA.") and "Result checks:" in cap and "exploratory" in cap
    assert dc.find(tmp_path, "D:gate:two_reps")["level"] == "notify"
    assert any("exploratory" in x for x in gate.limitations(tmp_path))


def test_confounded_batch_asks_then_accept_labels(tmp_path):
    d = block(batches=["b1"] * 3 + ["b2"] * 3)
    de_table(tmp_path)
    with pytest.raises(DecisionPending):
        gate.guard(tmp_path, d, {"replicates": {"IR": 3, "Sham": 3}}, fake_figure)
    q = dc.find(tmp_path, "D:gate:batch_confounded")
    assert "accept" in [o["id"] for o in q["options"]]  # soft block: the user may go on
    dc.resolve(tmp_path, "D:gate:batch_confounded", "accept")
    s = gate.guard(tmp_path, d, {"replicates": {"IR": 3, "Sham": 3}}, fake_figure)
    assert s["gate"]["status"] == "warn"
    assert "batch" in (tmp_path / "results" / "figures" / "Figure_D.caption.md").read_text(encoding="utf-8")
    assert not report._gate_blocks(tmp_path)


def test_answer_at_plan_time_counts(tmp_path):
    d = block(batches=["b1"] * 3 + ["b2"] * 3)
    dc.record(tmp_path, "D:batch_confounded", "ask", "Batch and condition coincide",
              options=[{"id": "proceed", "label": "go on"}], recommended="proceed")
    dc.resolve(tmp_path, "D:batch_confounded", "proceed")
    de_table(tmp_path)
    s = gate.guard(tmp_path, d, {"replicates": {"IR": 3, "Sham": 3}}, fake_figure)
    assert s["gate"]["status"] == "warn"


def test_batch_not_in_design_and_too_many_de(tmp_path):
    d = block(n=(4, 4), batches=["b1", "b2"] * 4)
    de_table(tmp_path, n=(4, 4), sig=0.7)
    s = gate.guard(tmp_path, d, {"replicates": {"IR": 4, "Sham": 4}, "design": "~condition"}, fake_figure)
    found = ids(tmp_path)[0]
    assert found["batch_not_modelled"] == "warn" and found["too_many_de"] == "warn"
    assert s["gate"]["status"] == "warn"
    de_table(tmp_path, n=(4, 4))
    s = gate.guard(tmp_path, d, {"replicates": {"IR": 4, "Sham": 4}, "design": "~batch + condition"}, fake_figure)
    assert s["gate"]["status"] == "pass"


def test_enrichment_without_correction_blocks(tmp_path):
    d = block()
    de_table(tmp_path)
    f = tmp_path / "results" / "tables" / "D" / "gsea.csv"
    pd.DataFrame({"set": ["A", "B"], "score": [1, -1], "pvalue": [0.01, 0.2]}).to_csv(f, index=False)
    with pytest.raises(DecisionPending):
        gate.guard(tmp_path, d, {"replicates": {"IR": 3, "Sham": 3}}, fake_figure)
    assert ids(tmp_path)[0]["no_padj"] == "block"


def test_drop_excludes_dataset(tmp_path):
    nb.init_notebook(tmp_path)
    d = block()
    de_table(tmp_path, padj=False)
    with pytest.raises(DecisionPending):
        gate.guard(tmp_path, d, {"replicates": {"IR": 3, "Sham": 3}}, fake_figure)
    dc.resolve(tmp_path, "D:gate:no_padj", "drop")
    s = gate.guard(tmp_path, d, {"replicates": {"IR": 3, "Sham": 3}}, fake_figure)
    assert s.get("dropped")
    assert [x for x in nb.read_datasets(tmp_path) if x["id"] == "D"][0]["status"] == "excluded"


def test_imputed_and_spatial_warnings():
    d = block(modality="proteomics")
    w = gate.check_modality(d, {"de": {"up": 10, "down": 10, "mostly_imputed": 8}})
    assert [i["id"] for i in w] == ["imputed_hits"]
    w = gate.check_modality(block(modality="spatial"), {"clusters_follow_condition": True, "de_group": "domain",
                                                        "de_order": ["Portal"]})
    assert [i["id"] for i in w] == ["domains_follow_condition"]


def test_notebook_shows_gate(tmp_path):
    nb.init_notebook(tmp_path)
    de_table(tmp_path, n=(2, 2))
    gate.guard(tmp_path, block(n=(2, 2)), {"replicates": {"IR": 2, "Sham": 2}}, fake_figure)
    s = nb.summarize(tmp_path)
    assert s["gate"][0]["dataset"] == "D" and s["stats"]["gate_warn"] == 1


def test_cli_recheck(tmp_path, capsys):
    import yaml
    from bioflow import cli
    d = block()
    (tmp_path / "plan.yaml").write_text(yaml.safe_dump({"datasets": [d]}), encoding="utf-8")
    de_table(tmp_path, correct=False)
    s = tmp_path / "results" / "summary"
    s.mkdir(parents=True)
    (s / "D.json").write_text(json.dumps({"replicates": {"IR": 3, "Sham": 3}}), encoding="utf-8")
    with pytest.raises(SystemExit) as e:
        cli.main(["gate", str(tmp_path)])
    assert e.value.code == 1 and "uncorrected" in capsys.readouterr().out
    assert not dc.pending(tmp_path)  # a re-check changes no decisions


def test_composition_rejects_cell_counts_as_replicates(tmp_path):
    import pandas as pd
    from bioflow import gate

    folder = tmp_path / "results/tables/cells"
    folder.mkdir(parents=True)
    pd.DataFrame(
        {"pvalue": [0.02], "padj": [0.04], "n_samples_treated": [300], "n_samples_reference": [3]}
    ).to_csv(folder / "composition_test.csv", index=False)
    d = {
        "id": "cells",
        "modality": "scRNA-seq",
        "contrast": {"treated": "B", "reference": "A"},
        "samples": [{"sample": f"{g}{i}", "condition": g} for g in "AB" for i in range(3)],
    }
    assert any(i["id"] == "composition_replicates" for i in gate.check(tmp_path, d, {}))

