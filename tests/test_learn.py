"""Literature watch: screening, proposals stay pending, review moves them, defaults untouched."""
import shutil

import pytest
import yaml

from bioflow import learn
from bioflow.project import ROOT


@pytest.fixture
def root(tmp_path):
    shutil.copytree(ROOT / "methods", tmp_path / "methods")
    shutil.copy(ROOT / "LESSONS.md", tmp_path / "LESSONS.md")
    (tmp_path / "learn").mkdir()
    shutil.copy(ROOT / "learn" / "watch.yaml", tmp_path / "learn" / "watch.yaml")
    (tmp_path / "bioflow").mkdir()
    shutil.copy(ROOT / "bioflow" / "rules.py", tmp_path / "bioflow" / "rules.py")
    return tmp_path


PAPERS = {
    "pubmed": [
        {"pmid": "1", "doi": "10.1/sc", "title": "scFoo: a scalable deep learning framework for single-cell RNA-seq integration",
         "journal": "Nature Methods", "date": "2026-11-20", "abstract": "", "url": "u1", "server": "pubmed"},
        {"pmid": "2", "doi": "", "title": "Liver injury in mice", "journal": "J Hepatol", "date": "2026-11-21",
         "abstract": "", "url": "u2", "server": "pubmed"},
    ],
    "biorxiv": [
        {"pmid": "", "doi": "10.1101/sp", "title": "Benchmarking spatial transcriptomics deconvolution with cell2location",
         "journal": "bioRxiv (bioinformatics)", "date": "2026-11-22", "abstract": "We benchmark tools.", "url": "u3",
         "server": "biorxiv"},
        {"pmid": "", "doi": "10.1101/dock", "title": "A docking benchmark for protein-ligand pose prediction",
         "journal": "bioRxiv (bioinformatics)", "date": "2026-11-22", "abstract": "We present a method.", "url": "u4",
         "server": "biorxiv"},
    ],
}


def _card(cid="scfoo_integration"):
    c = yaml.safe_load((ROOT / "methods" / "_template.yaml").read_text(encoding="utf-8"))
    c.update(id=cid, title="scFoo integration", slot="02_integration", modalities=["scRNA-seq"],
             when_to_use="many batches", when_not_to_use="one batch", default=True,
             source={"citation": "Foo et al., Nat Methods, 2026", "doi": "10.1/sc", "pmid": "1", "repo": ""})
    return c


def test_watch_scores_dedupes_and_remembers(root):
    d = learn.watch(root=root, fetched=PAPERS, today="2026-11-29")
    keys = [c["key"] for c in d["candidates"]]
    assert "pmid:2" not in keys  # no modality keyword
    assert keys[0] in ("doi:10.1/sc", "doi:10.1101/sp")  # priority-1 method papers rank first
    sp = next(c for c in d["candidates"] if c["key"] == "doi:10.1101/sp")
    assert "cell2location_deconvolution" in sp["related_cards"]
    dock = next(c for c in d["candidates"] if c["key"] == "doi:10.1101/dock")
    assert dock["score"] < sp["score"]  # docking is priority 3
    assert (root / "learn" / "digests" / "2026-11-29.md").exists()
    again = learn.watch(root=root, fetched=PAPERS, today="2026-11-30")
    assert again["n_candidates"] == 0  # already screened papers are not shown again


def test_proposal_stays_pending_and_never_default(root):
    d = learn.propose_card(_card(), found_by="PubMed MCP", evidence=["1"], why="handles 100+ batches", root=root)
    c = yaml.safe_load((d / "card.yaml").read_text(encoding="utf-8"))
    assert d.parent.name == "inbox" and c["default"] is False and c["status"] == "draft"
    assert c["review"]["state"] == "pending"
    assert not (root / "methods" / "scfoo_integration").exists()
    with pytest.raises(ValueError):
        learn.propose_card({**_card("x_card"), "status": "verified"}, "PubMed", ["1"], "w", root=root)
    with pytest.raises(ValueError):  # existing card needs updates=
        learn.propose_card(_card("harmony_integration"), "PubMed", ["1"], "w", root=root)
    assert learn.check(root) == {}
    assert learn.inbox(root)["cards"][0]["id"] == "scfoo_integration"


def test_accept_and_reject_card(root):
    learn.propose_card(_card(), "PubMed MCP", ["1"], "why", root=root)
    assert learn.accept("card", "scfoo_integration", note="ok", root=root) == "methods/scfoo_integration"
    c = yaml.safe_load((root / "methods" / "scfoo_integration" / "card.yaml").read_text(encoding="utf-8"))
    assert c["review"]["state"] == "accepted" and c["default"] is False
    assert not (root / "learn" / "inbox" / "scfoo_integration").exists()
    learn.propose_card(_card("other_card"), "bioRxiv MCP", ["10.1101/sp"], "why", root=root)
    learn.reject("card", "other_card", "duplicate of cell2location", root=root)
    seen = learn._read_json(root / "learn" / "seen.json", {})
    assert seen["doi:10.1101/sp"]["state"] == "rejected"
    assert [l["action"] for l in learn.inbox(root)["log"]] == ["reject", "accept"]


def test_update_proposal_keeps_default_and_code(root):
    old = yaml.safe_load((root / "methods" / "harmony_integration" / "card.yaml").read_text(encoding="utf-8"))
    new = {**old, "pitfalls": old.get("pitfalls", []) + ["over-corrects when batch = condition"]}
    learn.propose_card(new, "PubMed MCP", ["1"], "benchmark pitfall", updates="harmony_integration", root=root)
    learn.accept("card", "harmony_integration", root=root)
    c = yaml.safe_load((root / "methods" / "harmony_integration" / "card.yaml").read_text(encoding="utf-8"))
    assert c["default"] == bool(old.get("default")) and c["status"] == old["status"]
    assert "over-corrects when batch = condition" in c["pitfalls"]


def test_lessons_review(root):
    learn.propose_lesson("Check ambient RNA before doublets", "benchmark shows order matters", "slot 01",
                         "pmid:1", "PubMed MCP", lid="ambient_first", root=root)
    assert learn.inbox(root)["lessons"][0]["id"] == "ambient_first"
    before = (root / "LESSONS.md").read_text(encoding="utf-8")
    learn.accept("lesson", "ambient_first", root=root)
    after = (root / "LESSONS.md").read_text(encoding="utf-8")
    first = next(l for l in after.splitlines() if l.startswith("- ["))
    assert "literature watch] Check ambient RNA before doublets" in first and len(after) > len(before)
    assert learn.inbox(root)["lessons"] == []


def test_repo_inbox_is_valid():
    assert learn.check() == {}



def test_ingest_dedupes_and_cross_checks(root):
    learn.watch(root=root, fetched={"pubmed": PAPERS["pubmed"][:1], "biorxiv": []}, today="2026-11-20")
    found = [
        {"title": "scFoo: a scalable deep learning framework for single-cell RNA-seq integration",
         "doi": "https://doi.org/10.9/journal-version", "topic": "single_cell"},  # same title, new DOI
        {"title": "A new proteomics imputation benchmark for DIA data", "doi": "10.2/prot", "topic": "proteomics"},
        {"title": "A new proteomics imputation benchmark for DIA data", "doi": "10.2/prot", "topic": "proteomics"},
        {"title": "no id at all"},
    ]
    d = learn.ingest(found, "Antigravity", root=root, today="2026-11-29", fetched={"pubmed": [], "biorxiv": PAPERS["biorxiv"]})
    assert [p["doi"] for p in d["new"]] == ["10.2/prot"]
    assert len(d["duplicates"]) == 3
    assert {c["key"] for c in d["missed"]} == {"doi:10.1101/sp", "doi:10.1101/dock"}
    assert "spatial" in d["empty_topics"] and "proteomics" not in d["empty_topics"]
    assert d["window_days"] == 12  # 9 days since last run + 3 overlap, at least 7
    assert dict(learn.check_seen(["10.2/prot", "never seen title of a paper here"], root))["10.2/prot"]
    again = learn.ingest(found[1:2], "Antigravity", root=root, today="2026-12-06", fetched={"pubmed": [], "biorxiv": PAPERS["biorxiv"]})
    assert again["new"] == [] and again["missed"] == []


def test_stale_server_detection(monkeypatch):
    import bioflow
    from bioflow import notebook_server
    assert notebook_server._stale() == ""
    monkeypatch.setattr(bioflow, "__version__", "0.0.1")
    assert notebook_server._stale() != ""
