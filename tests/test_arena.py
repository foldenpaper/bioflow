"""Card arena (bioflow.arena) and flaws-become-checks (bioflow.checks), on a tiny fake card."""
from __future__ import annotations

import json
import textwrap
from pathlib import Path

import numpy as np
import pytest
import yaml

from bioflow import arena, bench, bench_cases, checks, learn
from bioflow import methods as M

CHAMP_RUN = textwrap.dedent('''
    DEFAULTS = {}
    def run(adata, project=None, **params):
        adata.obs["hit"] = adata.obs["truth"].to_numpy() & (adata.obs_names.str.endswith("0"))
        return adata
''')
BETTER_RUN = textwrap.dedent('''
    DEFAULTS = {}
    def run(adata, project=None, **params):
        adata.obs["hit"] = adata.obs["truth"].to_numpy().copy()
        return adata
''')
NOISY_RUN = textwrap.dedent('''
    DEFAULTS = {}
    def run(adata, project=None, **params):
        adata.obs["hit"] = True
        return adata
''')


def _toy(planted: bool):
    import anndata as ad
    import pandas as pd
    n = 40
    truth = np.zeros(n, bool)
    if planted:
        truth[:10] = True
    return ad.AnnData(np.ones((n, 3), np.float32),
                      obs=pd.DataFrame({"truth": truth}, index=[f"c{i}" for i in range(n)]))


def _planted(params, workdir, cache):
    a = bench_cases._run("arena_toy", _toy(True), workdir, **params)
    return {"recall": float(a.obs["hit"][a.obs["truth"]].mean())}


def _null(params, workdir, cache):
    a = bench_cases._run("arena_toy", _toy(False), workdir, **params)
    return {"false_hits": float(a.obs["hit"].mean())}


CARD = {
    "id": "arena_toy", "title": "Arena toy", "slot": "01_qc_preprocessing", "modalities": ["scRNA-seq"],
    "status": "contract", "default": False, "language": "python", "implementation": {"kind": "generic"}, "when_to_use": "tests", "when_not_to_use": "real data",
    "requires": {}, "inputs": ["toy"], "outputs": ["obs['hit']"], "source": {"repo": "https://example.org/toy"},
    "benchmark": [
        {"case": "arena_planted", "tier": "toy", "why": "find the planted cells", "pass": {"recall": ">= 0.8"}},
        {"case": "arena_null", "tier": "trap", "why": "no planted cells", "pass": {"false_hits": "<= 0.05"}},
    ],
}


@pytest.fixture
def repo(tmp_path, monkeypatch):
    root = tmp_path / "repo"
    d = root / "methods" / "arena_toy"
    d.mkdir(parents=True)
    (d / "card.yaml").write_text(yaml.safe_dump(CARD, sort_keys=False), encoding="utf-8")
    (d / "run.py").write_text(CHAMP_RUN, encoding="utf-8")
    (root / "learn" / "inbox").mkdir(parents=True)
    (root / "LESSONS.md").write_text("# Lessons\n", encoding="utf-8")
    monkeypatch.setattr(M, "CARDS", root / "methods")
    monkeypatch.setitem(bench_cases.REGISTRY, "arena_planted", {"fn": _planted, "packages": ("anndata",), "doc": ""})
    monkeypatch.setitem(bench_cases.REGISTRY, "arena_null", {"fn": _null, "packages": ("anndata",), "doc": ""})
    return root


def _challenger(repo, code):
    d = arena.challenge("arena_toy", "recall 0.1 on planted cells", root=repo)
    (d / "run.py").write_text(code, encoding="utf-8")
    return d


def test_override_swaps_the_card_inside_the_block(repo):
    d = _challenger(repo, BETTER_RUN)
    assert M.get("arena_toy")["_dir"] == repo / "methods" / "arena_toy"
    with M.override("arena_toy", d):
        assert M.get("arena_toy")["_dir"] == d and M.version(M.get("arena_toy")) == 2
    assert M.get("arena_toy")["_dir"] == repo / "methods" / "arena_toy"


def test_better_challenger_wins_and_replaces_the_card(repo):
    d = _challenger(repo, BETTER_RUN)
    with pytest.raises(ValueError, match="arena"):  # no arena yet: cannot be accepted
        learn.accept("card", "arena_toy", root=repo)
    res = arena.compare("arena_toy", root=repo, log=lambda *_: None)
    assert res["verdict"] == "win"
    row = {r["case"]: r for r in res["rows"]}
    assert row["arena_planted"]["change"] == "fixed" and row["arena_null"]["change"] == "same"
    assert json.loads((d / "arena.json").read_text())["verdict"] == "win"
    out = learn.accept("card", "arena_toy", note="ok", root=repo)
    assert "v2" in out
    m = repo / "methods" / "arena_toy"
    card = yaml.safe_load((m / "card.yaml").read_text())
    assert card["version"] == 2 and card["status"] == "contract" and card["changelog"][0]["version"] == 2
    assert (m / "history" / "v1" / "run.py").read_text() == CHAMP_RUN
    assert (m / "run.py").read_text() == BETTER_RUN
    assert bench.summary(M.get("arena_toy"))["grade"] == "pass"
    assert not d.exists()


def test_challenger_that_breaks_a_trap_loses_and_is_refused(repo):
    _challenger(repo, NOISY_RUN)
    res = arena.compare("arena_toy", root=repo, log=lambda *_: None)
    assert res["verdict"] == "lose"
    assert any("arena_null" in r for r in res["reasons"])
    with pytest.raises(ValueError, match="lose"):
        learn.accept("card", "arena_toy", root=repo)


def test_identical_copy_has_no_gain(repo):
    _challenger(repo, CHAMP_RUN)
    assert arena.compare("arena_toy", root=repo, log=lambda *_: None)["verdict"] == "no_gain"


def test_loosened_rule_is_invalid_and_blocked(repo):
    d = _challenger(repo, BETTER_RUN)
    c = yaml.safe_load((d / "card.yaml").read_text())
    c["benchmark"][1]["pass"] = {"false_hits": "<= 0.5"}
    (d / "card.yaml").write_text(yaml.safe_dump(c, sort_keys=False))
    res = arena.compare("arena_toy", root=repo, log=lambda *_: None)
    assert res["verdict"] == "invalid"
    assert any("changed case arena_null" in g for g in arena.gate("arena_toy", repo))


def test_editing_after_the_arena_needs_a_rerun(repo):
    d = _challenger(repo, BETTER_RUN)
    arena.compare("arena_toy", root=repo, log=lambda *_: None)
    (d / "run.py").write_text(BETTER_RUN + "\n# tweak\n")
    assert not arena.status("arena_toy", repo)["fresh"]
    with pytest.raises(ValueError, match="changed after"):
        learn.accept("card", "arena_toy", root=repo)


def test_verified_champion_keeps_its_status_after_a_win(repo):
    f = repo / "methods" / "arena_toy" / "card.yaml"
    c = yaml.safe_load(f.read_text())
    c.update(status="verified", receipts={"test": "tests/test_arena.py"}, default=True)
    f.write_text(yaml.safe_dump(c, sort_keys=False))
    d = _challenger(repo, BETTER_RUN)
    prop = yaml.safe_load((d / "card.yaml").read_text())
    assert prop["status"] == "contract" and prop["default"] is False  # never verified or default while pending
    arena.compare("arena_toy", root=repo, log=lambda *_: None)
    learn.accept("card", "arena_toy", root=repo)
    new = yaml.safe_load(f.read_text())
    assert new["status"] == "verified" and new["default"] is True and new["version"] == 2


def test_inbox_shows_the_arena(repo):
    _challenger(repo, BETTER_RUN)
    ib = learn.inbox(repo)
    c = next(x for x in ib["cards"] if x["id"] == "arena_toy")
    assert c["blocked"] and c["arena"] is None
    arena.compare("arena_toy", root=repo, log=lambda *_: None)
    c = next(x for x in learn.inbox(repo)["cards"] if x["id"] == "arena_toy")
    assert c["arena"]["verdict"] == "win" and not c["blocked"] and not c["problems"]
    assert "win" in arena.summary_md(c["arena"])


# ---------------------------------------------------------------- checks (flaws become benchmark cases)
CHECK_CODE = textwrap.dedent('''
    import numpy as np
    from bioflow.bench_cases import _run, case

    @case("arena_half_planted", packages=("anndata",))
    def arena_half_planted(params, workdir, cache):
        import anndata as ad
        import pandas as pd
        truth = np.arange(40) % 2 == 0
        a = ad.AnnData(np.ones((40, 3), np.float32), obs=pd.DataFrame({"truth": truth}, index=[f"c{i}" for i in range(40)]))
        a = _run("arena_toy", a, workdir, **params)
        return {"recall": float(a.obs["hit"][a.obs["truth"]].mean())}
''')


def _spec():
    return {"case": "arena_half_planted", "tier": "trap", "why": "half the cells planted",
            "origin": "review", "source": "toy/results/review/latest.json",
            "applies_to": {"arena_toy": {"pass": {"recall": ">= 0.8"}}}}


@pytest.fixture
def clean_registry():
    yield
    bench_cases.REGISTRY.pop("arena_half_planted", None)


def test_propose_check_previews_and_accept_appends(repo, clean_registry):
    d = checks.propose(_spec(), CHECK_CODE, root=repo)
    spec = yaml.safe_load((d / "check.yaml").read_text())
    assert spec["preview"]["arena_toy"]["ok"] is False  # the champion is caught
    assert "arena_half_planted" not in bench_cases.REGISTRY  # pending cases are not live
    assert learn.inbox(repo)["checks"][0]["caught"] == ["arena_toy"]
    ch = _challenger(repo, BETTER_RUN)  # a pending challenger must face the new case too
    learn.accept("check", "arena_half_planted", root=repo)
    assert (repo / "bioflow" / "bench_extra" / "arena_half_planted.py").exists()
    card = yaml.safe_load((repo / "methods" / "arena_toy" / "card.yaml").read_text())
    assert card["benchmark"][-1]["case"] == "arena_half_planted"
    assert yaml.safe_load((ch / "card.yaml").read_text())["benchmark"][-1]["case"] == "arena_half_planted"
    assert not d.exists()


def test_check_needs_a_source_and_cannot_reuse_a_name(repo, clean_registry):
    s = _spec(); s["source"] = ""
    with pytest.raises(ValueError, match="source"):
        checks.propose(s, CHECK_CODE, root=repo)
    s = _spec(); s["case"] = "arena_planted"
    with pytest.raises(ValueError, match="already"):
        checks.propose(s, CHECK_CODE, root=repo)


def test_check_reject_removes_it(repo, clean_registry):
    checks.propose(_spec(), CHECK_CODE, root=repo, run_preview=False)
    learn.reject("check", "arena_half_planted", "not needed", root=repo)
    assert learn.inbox(repo)["checks"] == []


def test_append_keeps_flow_style_cards(tmp_path):
    f = tmp_path / "card.yaml"
    f.write_text("id: x\nbenchmark:\n  - case: a\n    tier: toy\n    pass: {m: '>= 1'}\n", encoding="utf-8")
    checks._append_case(f, {"case": "b", "tier": "trap", "why": "w", "pass": {"m": "<= 0"}})
    text = f.read_text()
    assert "pass: {m: '>= 1'}" in text and yaml.safe_load(text)["benchmark"][1]["case"] == "b"
    g = tmp_path / "card2.yaml"
    g.write_text("id: y\nbenchmark: []\n", encoding="utf-8")
    checks._append_case(g, {"case": "b", "tier": "trap", "why": "w", "pass": {"m": "<= 0"}})
    assert yaml.safe_load(g.read_text())["benchmark"][0]["case"] == "b"


def test_dream_lists_tools_to_improve(tmp_path):
    from bioflow import dream
    rep = dream.dream(base=tmp_path / "none", root=tmp_path, private_dirs=[], propose=False, write=False)
    assert "upgrades" in rep
    assert "Tools to improve" in dream.report_md(rep)
