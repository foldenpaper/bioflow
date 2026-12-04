"""Tests for BioFlow Co-Scientist Workbench: core engine, Elo tournament, proximity,
empirical verification, inline provenance, promotion, CLI, memory/status/report, and Notebook API.
"""
from __future__ import annotations

import json
import threading
import urllib.error
import urllib.request
from http.server import ThreadingHTTPServer
from pathlib import Path

import pandas as pd
import pytest
import yaml

from bioflow import cli, co_scientist as cs, draft, edits, memory, notebook as nb, notebook_server, report, status


def _make_project(tmp_path: Path, name: str = "liver_fibrosis") -> Path:
    p = tmp_path / name
    for d in ("results/tables/GSE1_bulk", "results/summary", "results/figures", "literature", "report"):
        (p / d).mkdir(parents=True, exist_ok=True)
    (p / "project.json").write_text(
        json.dumps({"topic": "Macrophage-HSC signaling in liver fibrosis", "status": "analysis"}, ensure_ascii=False),
        encoding="utf-8",
    )
    nb.init_notebook(p, [{"id": "GSE1_bulk", "modality": "bulk RNA-seq", "role": "主数据集", "status": "analyzing"}])

    # Verified literature library entry
    lib = {
        "ramachandran2019": {
            "key": "ramachandran2019",
            "title": "Resolving the fibrotic niche of human liver cirrhosis at single-cell level",
            "authors": ["Ramachandran P", "Dobie R"],
            "journal": "Nature",
            "year": "2019",
            "pmid": "31597160",
            "doi": "10.1038/s41586-019-1631-3",
            "status": "verified",
        }
    }
    (p / "literature" / "library.json").write_text(json.dumps(lib, indent=2), encoding="utf-8")

    # Minimal plan.yaml
    plan = {
        "topic": "Macrophage-HSC signaling in liver fibrosis",
        "organism": "Homo sapiens",
        "seed": 0,
        "status": "approved",
        "hypothesis": [],
        "datasets": [{
            "id": "GSE1_bulk",
            "gse": "GSE1",
            "modality": "bulk RNA-seq",
            "recipe": "bulk_condition",
            "title": "Human fibrosis bulk RNA-seq",
            "organism": "Homo sapiens",
            "contrast": {"key": "condition", "reference": "Control", "treated": "Fibrosis"},
            "samples": [
                {"gsm": "GSM1", "sample": "C1", "condition": "Control", "files": []},
                {"gsm": "GSM2", "sample": "C2", "condition": "Control", "files": []},
                {"gsm": "GSM3", "sample": "F1", "condition": "Fibrosis", "files": []},
                {"gsm": "GSM4", "sample": "F2", "condition": "Fibrosis", "files": []},
            ],
            "steps": [],
            "params": {"qc": {"min_count": 10}, "de": {"covariates": []}, "enrichment": {"gene_sets": "hallmark"}},
        }],
    }
    (p / "plan.yaml").write_text(yaml.safe_dump(plan, sort_keys=False, allow_unicode=True), encoding="utf-8")

    # Synthetic DE, GSEA, summary & figure
    pd.DataFrame([
        {"gene": "SPP1", "log2FoldChange": 2.85, "padj": 1.2e-6},
        {"gene": "COL1A1", "log2FoldChange": 2.40, "padj": 3.5e-5},
        {"gene": "CD44", "log2FoldChange": 1.55, "padj": 0.004},
        {"gene": "ALB", "log2FoldChange": -2.10, "padj": 0.001},
        {"gene": "CXCL1", "log2FoldChange": -1.60, "padj": 0.008},
        {"gene": "FLAT1", "log2FoldChange": 0.12, "padj": 0.72},
    ]).to_csv(p / "results/tables/GSE1_bulk/de.csv", index=False)

    pd.DataFrame([
        {"term": "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION", "NES": 2.31, "padj": 0.0005},
        {"term": "HALLMARK_BILE_ACID_METABOLISM", "NES": -1.92, "padj": 0.004},
    ]).to_csv(p / "results/tables/GSE1_bulk/gsea_hallmark.csv", index=False)

    (p / "results/summary/GSE1_bulk.json").write_text(json.dumps({
        "dataset": "GSE1_bulk",
        "recipe": "bulk_condition",
        "contrast": {"key": "condition", "reference": "Control", "treated": "Fibrosis"},
        "replicates": {"Control": 2, "Fibrosis": 2},
        "n_samples": 4,
        "n_genes": 6,
        "genes_before_filter": 12000,
        "de": {"up": 3, "down": 2, "tested": 6},
        "deconvolution": {
            "reference": "GSE1_scRNA",
            "n_genes": 18,
            "mean_fraction": {
                "Control": {"Macrophage": 0.08, "Hepatocyte": 0.72},
                "Fibrosis": {"Macrophage": 0.24, "Hepatocyte": 0.51},
            },
        },
    }, indent=2), encoding="utf-8")

    (p / "results/figures/Figure_GSE1_bulk.png").write_bytes(b"\x89PNG\r\n\x1a\n")
    return p


def test_init_and_steering(tmp_path):
    p = _make_project(tmp_path)
    wb = cs.init_workbench(
        p, goal="Identify druggable macrophage-HSC fibrotic drivers",
        effort="deep", compute_tier="colab",
        constraints=["druggable membrane or secreted targets"],
        focus_areas=["SPP1", "HSC activation"],
        avoid=["broad cell-cycle genes"],
    )
    assert cs.exists(p)
    assert wb["effort"] == "deep" and wb["compute_tier"] == "colab"
    assert wb["focus_areas"] == ["SPP1", "HSC activation"]

    note = cs.add_steering_note(p, "IHC confirms SPP1+ macrophages at fibrotic septa", role="wet_lab")
    assert note["id"] == "S1" and note["status"] == "active"
    cs.set_steering_note_status(p, "S1", "addressed")
    assert cs.load_workbench(p)["steering_notes"][0]["status"] == "addressed"

    with pytest.raises(ValueError):
        cs.update_steering(p, effort="impossible")
    with pytest.raises(ValueError):
        cs.update_steering(p, compute_tier="quantum")


def test_hypothesis_elo_tournament_and_lineage(tmp_path):
    p = _make_project(tmp_path)
    cs.init_workbench(p)
    h1 = cs.add_hypothesis(
        p, "SPP1-CD44 profibrotic axis",
        "SPP1+ scar-associated macrophages activate HSCs via CD44 [@ramachandran2019].",
        mechanism="SPP1 -> CD44 -> COL1A1",
        genes=["SPP1", "CD44", "COL1A1"], pathways=["EMT"], cell_types=["Macrophage", "HSC"],
        predictions=["gene:SPP1:up", "fraction:Macrophage:up"],
        evidence=["results/tables/GSE1_bulk/de.csv", "results/figures/Figure_GSE1_bulk.png"],
    )
    h2 = cs.add_hypothesis(
        p, "CXCL1 neutrophil axis",
        "CXCL1 upregulation recruits neutrophils to drive acute fibrosis.",
        genes=["CXCL1"], pathways=["CHEMOKINE"], cell_types=["Neutrophil"],
        predictions=["gene:CXCL1:up"],
    )
    assert h1["id"] == "H1" and h2["id"] == "H2"
    assert h1["elo"] == 1200.0 and h2["elo"] == 1200.0
    assert any(e["kind"] == "literature" and e["ref"] == "ramachandran2019" for e in h1["evidence"])

    # Equal Elo win shifts +16 / -16
    m1 = cs.record_debate(p, "H1", "H2", "H1", "H1 matches verified cirrhosis niche and DE signal.")
    assert m1["elo_after"]["H1"] == pytest.approx(1216.0, abs=0.01)
    assert m1["elo_after"]["H2"] == pytest.approx(1184.0, abs=0.01)

    # Draw favors lower-rated player slightly
    m2 = cs.record_debate(p, "H1", "H2", "draw", "Comparable mechanistic plausibility in acute phase.")
    assert m2["elo_after"]["H1"] < 1216.0 and m2["elo_after"]["H2"] > 1184.0

    # Evolution inherits genes, evidence & top parent Elo
    h3 = cs.evolve_hypothesis(
        p, ["H1"], "Zonation-gated SPP1-CD44-COL1A1 remodeling",
        "Pericentral hypoxia amplifies SPP1+ macrophage CD44 signaling to HSCs [@ramachandran2019].",
        mode="refine",
    )
    assert h3["id"] == "H3" and h3["parents"] == ["H1"] and h3["status"] == "evolved"
    assert h3["elo"] == cs.get_hypothesis(p, "H1")["elo"]
    assert "SPP1" in h3["genes"]

    # Votes and collaborative comments
    cs.vote_hypothesis(p, "H3", "up")
    cs.vote_hypothesis(p, "H3", "pin")
    cmt = cs.comment_hypothesis(p, "H3", "We have anti-SPP1 antibody ready for organoid test.", role="wet_lab")
    assert cmt["id"] == "C1"
    ranked = cs.load_hypotheses(p)
    assert ranked[0]["id"] == "H3"  # pinned top


def test_proximity_clustering_and_match_scheduler(tmp_path):
    p = _make_project(tmp_path)
    cs.init_workbench(p)
    cs.add_hypothesis(p, "SPP1 macrophage fibrosis", "SPP1 and COL1A1 drive macrophage HSC fibrosis.",
                      genes=["SPP1", "COL1A1", "CD44"], pathways=["ECM"], cell_types=["Macrophage"])
    cs.add_hypothesis(p, "SPP1 CD44 collagen axis", "SPP1 CD44 COL1A1 drive macrophage HSC fibrosis.",
                      genes=["SPP1", "COL1A1", "CD44"], pathways=["ECM"], cell_types=["Macrophage"])
    cs.add_hypothesis(p, "Bile acid metabolic collapse", "Loss of hepatocyte bile acid metabolism drives cholestasis.",
                      genes=["ALB", "CYP7A1"], pathways=["BILE_ACID"], cell_types=["Hepatocyte"])

    prox = cs.compute_proximity(p, threshold=0.28)
    assert len(prox["clusters"]) == 2
    assert len(prox["near_duplicates"]) == 1
    assert {prox["near_duplicates"][0]["a"], prox["near_duplicates"][0]["b"]} == {"H1", "H2"}

    # Match scheduler should prioritize cross-cluster non-duplicate matchup first
    matches = cs.suggest_matches(p, n=2)
    assert matches and matches[0]["cross_cluster"] is True
    assert "H3" in (matches[0]["a"], matches[0]["b"])


def test_empirical_verification_seeding_and_auto_tournament(tmp_path):
    p = _make_project(tmp_path)
    cs.init_workbench(p)
    cs.add_hypothesis(
        p, "Supported SPP1 + EMT + Macrophage hypothesis",
        "SPP1, EMT pathway, and macrophage fraction all rise in fibrosis.",
        genes=["SPP1", "COL1A1"], pathways=["EPITHELIAL_MESENCHYMAL"],
        predictions=["gene:SPP1:up", "pathway:EPITHELIAL_MESENCHYMAL:up", "fraction:Macrophage:up"],
    )
    cs.add_hypothesis(
        p, "Contradicted CXCL1 upregulation hypothesis",
        "CXCL1 rises strongly in fibrosis.",
        genes=["CXCL1"], predictions=["gene:CXCL1:up"],
    )
    cs.add_hypothesis(
        p, "Mixed SPP1 up + ALB up hypothesis",
        "Both SPP1 and ALB are upregulated.",
        genes=["SPP1", "ALB"], predictions=["gene:SPP1:up", "gene:ALB:up"],
    )
    cs.add_hypothesis(
        p, "Inconclusive FLAT1 hypothesis",
        "FLAT1 rises in fibrosis.",
        genes=["FLAT1"], predictions=["gene:FLAT1:up"],
    )

    cs.verify_empirical(p)
    assert cs.get_hypothesis(p, "H1")["empirical"]["status"] == "supported"
    assert len(cs.get_hypothesis(p, "H1")["empirical"]["matches"]) == 3
    assert cs.get_hypothesis(p, "H2")["empirical"]["status"] == "contradicted"
    assert cs.get_hypothesis(p, "H3")["empirical"]["status"] == "mixed"
    assert cs.get_hypothesis(p, "H4")["empirical"]["status"] == "inconclusive"

    # Peer review + deterministic auto-tournament should rank H1 above H2
    cs.add_review(p, "H1", novelty=4.5, plausibility=5.0, testability=5.0, grounding=4.5,
                  verdict="strong", strengths=["Multi-modal evidence"], weaknesses=["Need spatial check"])
    cs.add_review(p, "H2", novelty=2.5, plausibility=2.0, testability=4.0, grounding=2.0,
                  verdict="reject", weaknesses=["Opposite sign in DE table"])
    matches = cs.run_empirical_tournament(p, n_matches=3)
    assert len(matches) >= 1
    assert cs.get_hypothesis(p, "H1")["elo"] > cs.get_hypothesis(p, "H2")["elo"]

    # Data-driven seeding on a fresh project
    p2 = _make_project(tmp_path, "seeded_proj")
    seeded = cs.seed_from_results(p2, max_hypotheses=3)
    assert len(seeded) == 3
    assert any("SPP1" in h["genes"] for h in seeded)
    assert any(h["empirical"]["status"] == "supported" for h in seeded)


def test_inline_provenance_audit_brief_and_meta_review(tmp_path):
    p = _make_project(tmp_path)
    cs.init_workbench(p, avoid=["cell-cycle"])
    h = cs.add_hypothesis(
        p, "Cell-cycle hypothesis with broken refs",
        "MKI67 drives cell-cycle proliferation [@ramachandran2019] and [@nonexistent2024].",
        genes=["MKI67"],
        evidence=[
            "results/tables/GSE1_bulk/de.csv",
            "results/tables/GSE1_bulk/missing.csv",
            {"kind": "table", "ref": "../../etc/passwd", "label": "traversal"},
        ],
    )
    resolved = cs.resolve_evidence(p, h["evidence"])
    by_ref = {e["ref"]: e for e in resolved}
    assert by_ref["ramachandran2019"]["verified"] is True
    assert by_ref["nonexistent2024"]["status"] == "missing"
    assert by_ref["results/tables/GSE1_bulk/de.csv"]["verified"] is True
    assert by_ref["results/tables/GSE1_bulk/missing.csv"]["verified"] is False
    assert by_ref["../../etc/passwd"]["verified"] is False

    aud = cs.audit_hypothesis(p, h)
    assert aud["ok"] is False
    assert any("Unresolved literature" in i for i in aud["issues"])
    assert any("Missing result files" in i for i in aud["issues"])
    assert any("avoid" in i.lower() for i in aud["issues"])

    for role in cs.ROLES:
        b = cs.agent_brief(p, role)
        assert b["role"] == role and b["instruction"] and "ramachandran2019" in b["available_literature_keys"]

    md_text = cs.draft_meta_review(p)
    assert "Co-Scientist Meta-Review" in md_text and "H1" in md_text
    assert cs.load_meta_review(p).strip() == md_text.strip()


def test_promote_spawn_report_memory_status(tmp_path):
    p = _make_project(tmp_path)
    cs.init_workbench(p, goal="SPP1 macrophage signaling")
    cs.add_hypothesis(
        p, "SPP1 macrophage activation",
        "SPP1 and Macrophage fraction increase in fibrosis [@ramachandran2019].",
        genes=["SPP1"], cell_types=["Macrophage"],
        predictions=["gene:SPP1:up", "fraction:Macrophage:up"],
    )
    cs.verify_empirical(p)
    cs.draft_meta_review(p)

    # Promote to plan.yaml (idempotent)
    res = cs.promote_to_plan(p, "H1")
    assert len(res["added"]) == 2
    res2 = cs.promote_to_plan(p, "H1")
    assert len(res2["added"]) == 0
    raw_plan = yaml.safe_load((p / "plan.yaml").read_text(encoding="utf-8"))
    assert len(raw_plan["hypothesis"]) == 2
    assert raw_plan["hypothesis"][0]["source_hypothesis"] == "H1"

    # Draft report includes Co-Scientist Workbench and passes number check cleanly
    rpt = draft.draft_report(p)
    rtext = rpt.read_text(encoding="utf-8")
    assert "## Co-Scientist Hypothesis Workbench" in rtext
    assert "SPP1 macrophage activation" in rtext
    assert report.check_numbers(p, rpt) == []

    # Spawn validation sub-topic
    sub = cs.spawn_subtopic(p, "H1", note="Follow-up validation")
    assert sub.is_dir() and (sub / "plan.yaml").is_file()
    sub_plan = yaml.safe_load((sub / "plan.yaml").read_text(encoding="utf-8"))
    assert len(sub_plan["hypothesis"]) == 2
    assert cs.get_hypothesis(p, "H1")["status"] == "testing"

    # Memory FTS5 indexing & incremental update
    db = tmp_path / "mem.sqlite"
    info = memory.build_index(base=tmp_path, db_path=db, force=True)
    assert info["counts"].get("hypothesis", 0) >= 2
    hits = memory.search("SPP1 macrophage", kind="hypothesis", base=tmp_path, db_path=db, log_lesson_hits=False)
    assert any(h["entity_id"] == "H1" for h in hits)

    # Status integration
    ov = status.overview(base=tmp_path)
    p_ov = next(x for x in ov["projects"] if x["id"] == "liver_fibrosis")
    assert p_ov["co_scientist"]["n_hypotheses"] == 1
    ps = status.project_status("liver_fibrosis", base=tmp_path)
    assert ps["co_scientist"]["top"]["id"] == "H1"
    assert "Co-Scientist Workbench:" in status.format_project(ps)


def test_cli_cosci_workflow(tmp_path, capsys):
    p = _make_project(tmp_path)
    cli.main(["cosci", "init", str(p), "--goal", "Liver fibrosis targets", "--effort", "quick"])
    cli.main(["cosci", "steer", str(p), "--focus", "SPP1", "--note", "Prioritize secreted proteins", "--role", "wet_lab"])
    cli.main(["cosci", "seed", str(p), "-n", "2"])
    cli.main(["cosci", "add", str(p), "--title", "Custom H", "--statement", "CD44 drives ECM [@ramachandran2019]",
              "--genes", "CD44,COL1A1", "--predict", "gene:CD44:up"])
    cli.main(["cosci", "review", str(p), "H1", "--novelty", "4", "--plausibility", "4",
              "--testability", "5", "--grounding", "4", "--verdict", "strong"])
    cli.main(["cosci", "proximity", str(p)])
    cli.main(["cosci", "match", str(p), "-n", "2"])
    cli.main(["cosci", "debate", str(p), "H1", "H2", "--winner", "H1", "--rationale", "Stronger DE support"])
    cli.main(["cosci", "evolve", str(p), "H1", "--mode", "refine", "--title", "Evolved H1", "--statement", "Refined SPP1"])
    cli.main(["cosci", "verify", str(p)])
    cli.main(["cosci", "meta-review", str(p), "--draft"])
    cli.main(["cosci", "brief", str(p), "rank", "--json"])
    cli.main(["cosci", "promote", str(p), "H1"])
    cli.main(["cosci", "status", str(p)])
    out = capsys.readouterr().out
    assert "Co-Scientist Workbench" in out and "Evolved H1" in out


def test_notebook_api_and_static_export(tmp_path):
    p = _make_project(tmp_path)
    srv = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path))
    threading.Thread(target=srv.serve_forever, daemon=True).start()
    url = f"http://127.0.0.1:{srv.server_address[1]}"

    def post(path, body):
        req = urllib.request.Request(
            url + path, method="POST",
            data=json.dumps(body).encode("utf-8"),
            headers={"Content-Type": "application/json"},
        )
        return json.load(urllib.request.urlopen(req))

    try:
        # Workbench JS asset served cleanly
        js = urllib.request.urlopen(url + "/assets/workbench.js").read().decode("utf-8")
        assert "workbenchPage" in js

        st0 = json.load(urllib.request.urlopen(url + "/api/cosci?project=liver_fibrosis"))
        assert st0["exists"] is False

        r = post("/api/cosci/init", {"project": "liver_fibrosis", "goal": "Fibrosis niche", "effort": "standard"})
        assert r["ok"] is True and r["exists"] is True

        r = post("/api/cosci/steer", {
            "project": "liver_fibrosis", "effort": "deep", "compute_tier": "local",
            "note": "Test in primary HSCs", "role": "wet_lab",
        })
        assert r["workbench"]["effort"] == "deep" and r["note"]["id"] == "S1"
        r = post("/api/cosci/note/status", {"project": "liver_fibrosis", "id": "S1", "status": "addressed"})
        assert r["workbench"]["steering_notes"][0]["status"] == "addressed"

        r = post("/api/cosci/hypothesis", {
            "project": "liver_fibrosis", "title": "SPP1 axis",
            "statement": "SPP1 activates HSCs [@ramachandran2019].",
            "genes": ["SPP1", "CD44"], "predictions": ["gene:SPP1:up"],
        })
        assert r["hypothesis"]["id"] == "H1"
        r = post("/api/cosci/seed", {"project": "liver_fibrosis", "n": 2})
        assert len(r["hypotheses"]) >= 2

        r = post("/api/cosci/vote", {"project": "liver_fibrosis", "id": "H1", "action": "up"})
        assert r["hypothesis"]["human_votes"]["up"] == 1
        r = post("/api/cosci/comment", {"project": "liver_fibrosis", "id": "H1", "text": "Feasible by qPCR", "role": "wet_lab"})
        assert r["comment"]["id"] == "C1"
        r = post("/api/cosci/review", {
            "project": "liver_fibrosis", "id": "H1",
            "novelty": 4, "plausibility": 5, "testability": 5, "grounding": 4, "verdict": "strong",
        })
        assert r["review"]["id"] == "R1"
        r = post("/api/cosci/debate", {
            "project": "liver_fibrosis", "a": "H1", "b": "H2", "winner": "H1", "rationale": "Stronger grounding",
        })
        assert r["debate"]["id"] == "M1"
        r = post("/api/cosci/evolve", {
            "project": "liver_fibrosis", "parents": ["H1"], "mode": "refine",
            "title": "Refined SPP1", "statement": "SPP1 activates COL1A1 via CD44.",
        })
        assert r["hypothesis"]["parents"] == ["H1"]
        r = post("/api/cosci/verify", {"project": "liver_fibrosis"})
        assert any(h["empirical"]["status"] == "supported" for h in r["hypotheses"])
        r = post("/api/cosci/meta-review", {"project": "liver_fibrosis", "draft": True})
        assert "Co-Scientist Meta-Review" in r["meta_review"]
        r = post("/api/cosci/promote", {"project": "liver_fibrosis", "id": "H1"})
        assert r["promoted"]["hypothesis"] == "H1"
        r = post("/api/cosci/spawn", {"project": "liver_fibrosis", "id": "H1"})
        assert r["topic_id"].startswith("liver_fibrosis/")

        brief = json.load(urllib.request.urlopen(url + "/api/cosci/brief?project=liver_fibrosis&role=rank"))
        assert brief["role"] == "rank" and "suggested_matches" in brief

        # Edits log captured user web actions
        ed = edits.load(p)
        assert any(e["item"] == "科学假设" for e in ed)
        assert any(e["item"] == "采纳假设到方案" for e in ed)
    finally:
        srv.shutdown()

    # Readonly server rejects POST with 403
    ro = ThreadingHTTPServer(("127.0.0.1", 0), notebook_server.make_handler(tmp_path, readonly=True))
    threading.Thread(target=ro.serve_forever, daemon=True).start()
    try:
        req = urllib.request.Request(
            f"http://127.0.0.1:{ro.server_address[1]}/api/cosci/init", method="POST",
            data=json.dumps({"project": "liver_fibrosis"}).encode("utf-8"),
            headers={"Content-Type": "application/json"},
        )
        with pytest.raises(urllib.error.HTTPError) as exc:
            urllib.request.urlopen(req)
        assert exc.value.code == 403
    finally:
        ro.shutdown()

    # Static HTML snapshot embeds workbench.js and co_scientist summary
    snap = notebook_server.export_html(tmp_path, tmp_path / "snap.html")
    html = snap.read_text(encoding="utf-8")
    assert "workbenchPage" in html and '"co_scientist"' in html


def test_colab_sync_preserves_local_workbench(tmp_path):
    local = tmp_path / "local"
    vm = tmp_path / "vm"
    local.mkdir(), vm.mkdir()
    lp = _make_project(local, "p")
    cs.init_workbench(lp, goal="Local human-steered goal")
    cs.add_steering_note(lp, "Keep wet-lab note safe", role="wet_lab")

    vp = vm / "p"
    vp.mkdir()
    cs.init_workbench(vp, goal="Stale VM goal")
    nb.sync_projects(vm, local)
    wb = cs.load_workbench(lp)
    assert wb["goal"] == "Local human-steered goal"
    assert len(wb["steering_notes"]) == 1
