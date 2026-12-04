"""Co-Scientist Workbench: multi-agent hypothesis generation, critique, Elo tournament,
proximity clustering, evolution, inline evidence provenance, and steerable compute.

Inspired by Google's AI Co-Scientist & Co-Scientist Workbench (Gottweis et al., Nature;
Google Labs), adapted to BioFlow's cross-agent, plain-file, zero-API-key architecture.
Any coding agent (Claude, Codex, Antigravity) or human collaborator (wet-lab / computational)
operates the same files under `<topic>/co_scientist/`:

    co_scientist/workbench.yaml    research goal, steerable compute, constraints, steering notes
    co_scientist/hypotheses.json   hypothesis pool, Elo ratings, lineage, evidence, empirical check
    co_scientist/reviews.jsonl     peer-review critiques (Reflection agent / human reviewers)
    co_scientist/debates.jsonl     pairwise tournament matches & Elo history (Ranking agent)
    co_scientist/proximity.json    similarity graph, clusters, near-duplicate flags (Proximity agent)
    co_scientist/meta_review.md    synthesis of debate patterns, blind spots & next experiments
"""
from __future__ import annotations

import datetime as _dt
import json
import math
import re
from pathlib import Path

import pandas as pd
import yaml

from . import decisions, notebook as nb, refs
from .project import new_topic, program_of, read_meta, topic_id

DIR = "co_scientist"
WORKBENCH_FILE = "workbench.yaml"
HYPOTHESES_FILE = "hypotheses.json"
REVIEWS_FILE = "reviews.jsonl"
DEBATES_FILE = "debates.jsonl"
PROXIMITY_FILE = "proximity.json"
META_REVIEW_FILE = "meta_review.md"

INITIAL_ELO = 1200.0
ELO_K = 32.0

EFFORT_LEVELS = ("quick", "standard", "deep")
COMPUTE_TIERS = ("auto", "local", "colab")
HYPOTHESIS_STATUSES = (
    "proposed", "reviewed", "evolved", "promoted", "testing",
    "supported", "contradicted", "mixed", "archived",
)
ROLES = ("generate", "reflect", "proximity", "rank", "evolve", "meta_review")
EVOLUTION_MODES = ("seed", "data_driven", "refine", "combine", "contrast", "human")
VERDICTS = ("strong", "revise", "weak", "reject")
COLLAB_ROLES = ("user", "wet_lab", "computational", "pi", "agent")
EVIDENCE_KINDS = ("literature", "table", "figure", "database", "note")

EFFORT_PROFILES: dict[str, dict] = {
    "quick": {
        "label": "快速扫描 (Quick)",
        "target_hypotheses": 3,
        "reviews_per_hypothesis": 1,
        "tournament_rounds": 1,
        "evolution_rounds": 0,
        "recommended_tier": "local",
        "description": "Rapid literature/data scan with 3 hypotheses and 1 ranking round (Tier-1 local).",
    },
    "standard": {
        "label": "标准锦标赛 (Standard)",
        "target_hypotheses": 5,
        "reviews_per_hypothesis": 1,
        "tournament_rounds": 2,
        "evolution_rounds": 1,
        "recommended_tier": "auto",
        "description": "Balanced Co-Scientist loop: 5 hypotheses, critique, 2 Elo tournament rounds, 1 evolution pass.",
    },
    "deep": {
        "label": "深度演化 (Deep)",
        "target_hypotheses": 8,
        "reviews_per_hypothesis": 2,
        "tournament_rounds": 3,
        "evolution_rounds": 2,
        "recommended_tier": "colab",
        "description": "Deep test-time reasoning: 8 hypotheses, multi-reviewer critique, 3 Elo rounds, 2 evolution cycles.",
    },
}

_ASCII_WORD = re.compile(r"[A-Za-z][A-Za-z0-9_.-]{1,}")
_CJK_RUN = re.compile(r"[\u4e00-\u9fff]+")
_STOPWORDS = {
    "the", "and", "for", "with", "that", "this", "from", "into", "over", "under", "between",
    "through", "during", "after", "before", "within", "across", "cells", "cell", "gene", "genes",
    "expression", "pathway", "pathways", "increased", "decreased", "associated", "mediated",
    "induced", "drives", "driven", "promotes", "inhibits", "leads", "results", "hypothesis",
    "could", "would", "should", "may", "might", "can", "will", "via", "are", "was", "were",
    "has", "have", "been", "not", "but", "all", "more", "less", "than", "their", "our", "its",
}


def _now() -> str:
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def cosci_dir(project: str | Path) -> Path:
    return Path(project) / DIR


def exists(project: str | Path) -> bool:
    d = cosci_dir(project)
    return (d / WORKBENCH_FILE).is_file() or (d / HYPOTHESES_FILE).is_file()


def _path(project: str | Path, name: str) -> Path:
    return cosci_dir(project) / name


def mtimes(project: str | Path) -> list[float]:
    d = cosci_dir(project)
    if not d.is_dir():
        return []
    out: list[float] = []
    for name in (WORKBENCH_FILE, HYPOTHESES_FILE, REVIEWS_FILE, DEBATES_FILE, PROXIMITY_FILE, META_REVIEW_FILE):
        p = d / name
        try:
            if p.is_file():
                out.append(p.stat().st_mtime)
        except OSError:
            continue
    return out


def _read_json(path: Path, default):
    if not path.is_file():
        return default
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return default


def _write_json(path: Path, payload) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, ensure_ascii=False, default=str), encoding="utf-8")


def _read_jsonl(path: Path) -> list[dict]:
    if not path.is_file():
        return []
    out: list[dict] = []
    for line in path.read_text(encoding="utf-8").splitlines():
        if not line.strip():
            continue
        try:
            row = json.loads(line)
            if isinstance(row, dict):
                out.append(row)
        except ValueError:
            continue
    return out


def _append_jsonl(path: Path, row: dict) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(row, ensure_ascii=False, default=str) + "\n")


def _clean_list(items) -> list[str]:
    if items is None:
        return []
    if isinstance(items, str):
        parts = re.split(r"[\n,;]+", items)
    else:
        parts = list(items)
    seen: set[str] = set()
    out: list[str] = []
    for x in parts:
        s = str(x or "").strip()
        if s and s not in seen:
            seen.add(s)
            out.append(s)
    return out


# ---------------------------------------------------------------- steering / workbench.yaml
def default_workbench(project: str | Path, goal: str = "") -> dict:
    project = Path(project)
    meta = read_meta(project)
    topic = goal.strip() or str(meta.get("topic") or project.name)
    now = _now()
    return {
        "goal": topic,
        "effort": "standard",
        "compute_tier": "auto",
        "constraints": [],
        "focus_areas": [],
        "avoid": [],
        "steering_notes": [],
        "round": 1,
        "created": now,
        "updated": now,
    }


def load_workbench(project: str | Path) -> dict:
    p = _path(project, WORKBENCH_FILE)
    base = default_workbench(project)
    if not p.is_file():
        return base
    try:
        raw = yaml.safe_load(p.read_text(encoding="utf-8")) or {}
    except yaml.YAMLError:
        raw = {}
    if not isinstance(raw, dict):
        raw = {}
    merged = {**base, **raw}
    if merged.get("effort") not in EFFORT_LEVELS:
        merged["effort"] = "standard"
    if merged.get("compute_tier") not in COMPUTE_TIERS:
        merged["compute_tier"] = "auto"
    for k in ("constraints", "focus_areas", "avoid"):
        merged[k] = _clean_list(merged.get(k))
    notes = merged.get("steering_notes")
    merged["steering_notes"] = notes if isinstance(notes, list) else []
    merged["round"] = max(1, int(merged.get("round") or 1))
    return merged


def save_workbench(project: str | Path, wb: dict) -> Path:
    p = _path(project, WORKBENCH_FILE)
    p.parent.mkdir(parents=True, exist_ok=True)
    wb = dict(wb)
    wb["updated"] = _now()
    p.write_text(yaml.safe_dump(wb, sort_keys=False, allow_unicode=True, width=100), encoding="utf-8")
    return p


def init_workbench(
    project: str | Path,
    goal: str = "",
    *,
    effort: str = "standard",
    compute_tier: str = "auto",
    constraints: list[str] | None = None,
    focus_areas: list[str] | None = None,
    avoid: list[str] | None = None,
) -> dict:
    if effort not in EFFORT_LEVELS:
        raise ValueError(f"effort must be one of {EFFORT_LEVELS}")
    if compute_tier not in COMPUTE_TIERS:
        raise ValueError(f"compute_tier must be one of {COMPUTE_TIERS}")
    wb = load_workbench(project)
    if goal.strip():
        wb["goal"] = goal.strip()
    wb["effort"] = effort
    wb["compute_tier"] = compute_tier
    if constraints is not None:
        wb["constraints"] = _clean_list(constraints)
    if focus_areas is not None:
        wb["focus_areas"] = _clean_list(focus_areas)
    if avoid is not None:
        wb["avoid"] = _clean_list(avoid)
    save_workbench(project, wb)
    hp = _path(project, HYPOTHESES_FILE)
    if not hp.is_file():
        _write_json(hp, {"next_id": 1, "hypotheses": []})
    return wb


def update_steering(
    project: str | Path,
    *,
    goal: str | None = None,
    effort: str | None = None,
    compute_tier: str | None = None,
    constraints: list[str] | str | None = None,
    focus_areas: list[str] | str | None = None,
    avoid: list[str] | str | None = None,
    round_num: int | None = None,
) -> dict:
    wb = load_workbench(project)
    if goal is not None and goal.strip():
        wb["goal"] = goal.strip()
    if effort is not None:
        if effort not in EFFORT_LEVELS:
            raise ValueError(f"effort must be one of {EFFORT_LEVELS}")
        wb["effort"] = effort
    if compute_tier is not None:
        if compute_tier not in COMPUTE_TIERS:
            raise ValueError(f"compute_tier must be one of {COMPUTE_TIERS}")
        wb["compute_tier"] = compute_tier
    if constraints is not None:
        wb["constraints"] = _clean_list(constraints)
    if focus_areas is not None:
        wb["focus_areas"] = _clean_list(focus_areas)
    if avoid is not None:
        wb["avoid"] = _clean_list(avoid)
    if round_num is not None:
        wb["round"] = max(1, int(round_num))
    save_workbench(project, wb)
    return wb


def add_steering_note(
    project: str | Path,
    text: str,
    *,
    by: str = "user",
    role: str = "wet_lab",
) -> dict:
    txt = str(text or "").strip()
    if not txt:
        raise ValueError("steering note text is required")
    if role not in COLLAB_ROLES:
        role = "user"
    wb = load_workbench(project)
    notes = list(wb.get("steering_notes") or [])
    nid = f"S{len(notes) + 1}"
    note = {"id": nid, "at": _now(), "by": by or "user", "role": role, "text": txt, "status": "active"}
    notes.append(note)
    wb["steering_notes"] = notes
    save_workbench(project, wb)
    return note


def set_steering_note_status(project: str | Path, note_id: str, status: str) -> dict:
    if status not in ("active", "addressed", "archived"):
        raise ValueError("status must be active, addressed, or archived")
    wb = load_workbench(project)
    for n in wb.get("steering_notes") or []:
        if n.get("id") == note_id:
            n["status"] = status
            save_workbench(project, wb)
            return n
    raise KeyError(note_id)


# ---------------------------------------------------------------- hypotheses store
def _load_store(project: str | Path) -> dict:
    raw = _read_json(_path(project, HYPOTHESES_FILE), None)
    if not isinstance(raw, dict):
        return {"next_id": 1, "hypotheses": []}
    hyps = raw.get("hypotheses")
    if not isinstance(hyps, list):
        hyps = []
    nxt = int(raw.get("next_id") or (len(hyps) + 1))
    return {"next_id": max(nxt, len(hyps) + 1), "hypotheses": hyps}


def _save_store(project: str | Path, store: dict) -> None:
    if not _path(project, WORKBENCH_FILE).is_file():
        save_workbench(project, load_workbench(project))
    _write_json(_path(project, HYPOTHESES_FILE), store)


def load_hypotheses(project: str | Path, *, include_archived: bool = True) -> list[dict]:
    hyps = _load_store(project)["hypotheses"]
    if not include_archived:
        hyps = [h for h in hyps if h.get("status") != "archived"]
    return sorted(
        hyps,
        key=lambda h: (
            bool((h.get("human_votes") or {}).get("pinned")),
            float(h.get("elo", INITIAL_ELO)),
            int(h.get("wins", 0)) - int(h.get("losses", 0)),
        ),
        reverse=True,
    )


def get_hypothesis(project: str | Path, hid: str) -> dict:
    for h in _load_store(project)["hypotheses"]:
        if h.get("id") == hid:
            return h
    raise KeyError(hid)


def _normalize_evidence(items) -> list[dict]:
    out: list[dict] = []
    seen: set[tuple[str, str]] = set()
    for it in items or []:
        if isinstance(it, str):
            s = it.strip()
            if not s:
                continue
            if s.startswith("@"):
                it = {"kind": "literature", "ref": s.lstrip("@"), "label": s}
            elif s.startswith("results/tables/"):
                it = {"kind": "table", "ref": s, "label": Path(s).name}
            elif s.startswith("results/figures/"):
                it = {"kind": "figure", "ref": s, "label": Path(s).name}
            else:
                it = {"kind": "note", "ref": s, "label": s}
        if not isinstance(it, dict):
            continue
        kind = str(it.get("kind") or "note").strip().lower()
        if kind not in EVIDENCE_KINDS:
            kind = "note"
        ref = str(it.get("ref") or "").strip()
        if kind == "literature":
            ref = ref.lstrip("@").strip("[]")
        if not ref:
            continue
        key = (kind, ref)
        if key in seen:
            continue
        seen.add(key)
        rec = {
            "kind": kind,
            "ref": ref,
            "label": str(it.get("label") or ref).strip(),
        }
        for opt in ("quote", "gene", "pathway", "dataset", "stats"):
            if it.get(opt) not in (None, ""):
                rec[opt] = it[opt]
        out.append(rec)
    return out


def _normalize_predictions(items) -> list[dict]:
    out: list[dict] = []
    for it in items or []:
        if isinstance(it, str):
            s = it.strip()
            if not s:
                continue
            # Parse shorthand: "gene:SPP1:up" or "fraction:Macrophage:up" or "pathway:TGF_BETA:up"
            parts = [p.strip() for p in s.split(":")]
            if len(parts) >= 3 and parts[0].lower() in ("gene", "expression", "fraction", "pathway"):
                kind = parts[0].lower()
                direction = "down" if parts[2].lower() in ("down", "-", "decrease", "decreased") else "up"
                if kind in ("gene", "expression"):
                    rec = {"measure": "expression", "gene": parts[1], "direction": direction}
                    if len(parts) >= 4 and parts[3]:
                        rec["cell_type"] = parts[3]
                elif kind == "fraction":
                    rec = {"measure": "fraction", "cell_type": parts[1], "direction": direction}
                else:
                    rec = {"measure": "pathway", "pathway": parts[1], "direction": direction}
                out.append(rec)
            else:
                out.append({"measure": "experimental", "readout": s, "direction": "expected"})
            continue
        if not isinstance(it, dict):
            continue
        rec = {k: v for k, v in it.items() if v not in (None, "")}
        if rec:
            if "direction" in rec:
                d = str(rec["direction"]).lower()
                if d in ("up", "down", "expected"):
                    rec["direction"] = d
            out.append(rec)
    return out


def add_hypothesis(
    project: str | Path,
    title: str,
    statement: str,
    *,
    mechanism: str = "",
    genes: list[str] | str | None = None,
    pathways: list[str] | str | None = None,
    cell_types: list[str] | str | None = None,
    predictions: list | None = None,
    evidence: list | None = None,
    citations: list[str] | str | None = None,
    parents: list[str] | None = None,
    evolution_mode: str = "seed",
    by: str = "generation_agent",
    initial_elo: float | None = None,
    status: str = "proposed",
) -> dict:
    title = str(title or "").strip()
    statement = str(statement or "").strip()
    if not title or not statement:
        raise ValueError("title and statement are required")
    if evolution_mode not in EVOLUTION_MODES:
        evolution_mode = "seed"
    if status not in HYPOTHESIS_STATUSES:
        status = "proposed"

    ev = _normalize_evidence(evidence)
    # Extract inline [@key] citations from statement & mechanism plus explicit citations
    inline_keys = refs.order(f"{statement}\n{mechanism}")
    for ck in [*_clean_list(citations), *inline_keys]:
        ck = ck.lstrip("@").strip("[]")
        if ck and not any(e["kind"] == "literature" and e["ref"] == ck for e in ev):
            ev.append({"kind": "literature", "ref": ck, "label": f"@{ck}"})

    store = _load_store(project)
    hid = f"H{store['next_id']}"
    store["next_id"] += 1
    now = _now()
    rec = {
        "id": hid,
        "title": title,
        "statement": statement,
        "mechanism": str(mechanism or "").strip(),
        "genes": _clean_list(genes),
        "pathways": _clean_list(pathways),
        "cell_types": _clean_list(cell_types),
        "predictions": _normalize_predictions(predictions),
        "evidence": ev,
        "status": status,
        "elo": round(float(INITIAL_ELO if initial_elo is None else initial_elo), 2),
        "wins": 0,
        "losses": 0,
        "draws": 0,
        "parents": [str(p) for p in (parents or []) if p],
        "evolution_mode": evolution_mode,
        "cluster": None,
        "human_votes": {"up": 0, "down": 0, "pinned": False},
        "comments": [],
        "empirical": {"status": "untested", "checked_at": "", "matches": [], "summary": ""},
        "by": by or "agent",
        "created": now,
        "updated": now,
    }
    store["hypotheses"].append(rec)
    _save_store(project, store)
    return rec


def evolve_hypothesis(
    project: str | Path,
    parent_ids: list[str],
    title: str,
    statement: str,
    *,
    mode: str = "refine",
    mechanism: str = "",
    genes: list[str] | str | None = None,
    pathways: list[str] | str | None = None,
    cell_types: list[str] | str | None = None,
    predictions: list | None = None,
    evidence: list | None = None,
    citations: list[str] | str | None = None,
    by: str = "evolution_agent",
) -> dict:
    if not parent_ids:
        raise ValueError("at least one parent hypothesis id is required")
    if mode not in ("refine", "combine", "contrast"):
        raise ValueError("mode must be refine, combine, or contrast")
    parents = [get_hypothesis(project, pid) for pid in parent_ids]
    merged_genes = _clean_list(genes) or _clean_list([g for p in parents for g in p.get("genes") or []])
    merged_pathways = _clean_list(pathways) or _clean_list([pw for p in parents for pw in p.get("pathways") or []])
    merged_cells = _clean_list(cell_types) or _clean_list([ct for p in parents for ct in p.get("cell_types") or []])
    merged_ev = list(evidence or []) + [e for p in parents for e in (p.get("evidence") or [])]
    merged_preds = predictions if predictions is not None else [pr for p in parents for pr in (p.get("predictions") or [])]
    start_elo = max(float(p.get("elo", INITIAL_ELO)) for p in parents)
    wb = load_workbench(project)
    wb["round"] = int(wb.get("round") or 1) + 1
    save_workbench(project, wb)
    return add_hypothesis(
        project,
        title,
        statement,
        mechanism=mechanism or " ; ".join(p.get("mechanism", "") for p in parents if p.get("mechanism")),
        genes=merged_genes,
        pathways=merged_pathways,
        cell_types=merged_cells,
        predictions=merged_preds,
        evidence=merged_ev,
        citations=citations,
        parents=[p["id"] for p in parents],
        evolution_mode=mode,
        by=by,
        initial_elo=start_elo,
        status="evolved",
    )


def set_status(project: str | Path, hid: str, status: str) -> dict:
    if status not in HYPOTHESIS_STATUSES:
        raise ValueError(f"status must be one of {HYPOTHESIS_STATUSES}")
    store = _load_store(project)
    for h in store["hypotheses"]:
        if h.get("id") == hid:
            h["status"] = status
            h["updated"] = _now()
            _save_store(project, store)
            return h
    raise KeyError(hid)


def vote_hypothesis(project: str | Path, hid: str, action: str) -> dict:
    if action not in ("up", "down", "pin", "unpin", "archive", "restore"):
        raise ValueError("action must be up, down, pin, unpin, archive, or restore")
    store = _load_store(project)
    for h in store["hypotheses"]:
        if h.get("id") == hid:
            hv = h.setdefault("human_votes", {"up": 0, "down": 0, "pinned": False})
            if action == "up":
                hv["up"] = int(hv.get("up", 0)) + 1
            elif action == "down":
                hv["down"] = int(hv.get("down", 0)) + 1
            elif action == "pin":
                hv["pinned"] = True
            elif action == "unpin":
                hv["pinned"] = False
            elif action == "archive":
                h["status"] = "archived"
            elif action == "restore":
                h["status"] = "proposed"
            h["updated"] = _now()
            _save_store(project, store)
            return h
    raise KeyError(hid)


def comment_hypothesis(
    project: str | Path,
    hid: str,
    text: str,
    *,
    by: str = "user",
    role: str = "wet_lab",
) -> dict:
    txt = str(text or "").strip()
    if not txt:
        raise ValueError("comment text is required")
    if role not in COLLAB_ROLES:
        role = "user"
    store = _load_store(project)
    for h in store["hypotheses"]:
        if h.get("id") == hid:
            cmts = h.setdefault("comments", [])
            rec = {"id": f"C{len(cmts) + 1}", "at": _now(), "by": by or "user", "role": role, "text": txt}
            cmts.append(rec)
            h["updated"] = _now()
            _save_store(project, store)
            return rec
    raise KeyError(hid)


# ---------------------------------------------------------------- Reflection / Critique Agent
def load_reviews(project: str | Path, hypothesis_id: str | None = None) -> list[dict]:
    rows = _read_jsonl(_path(project, REVIEWS_FILE))
    if hypothesis_id is not None:
        rows = [r for r in rows if r.get("hypothesis_id") == hypothesis_id]
    return rows


def add_review(
    project: str | Path,
    hypothesis_id: str,
    *,
    novelty: float,
    plausibility: float,
    testability: float,
    grounding: float,
    verdict: str = "revise",
    strengths: list[str] | str | None = None,
    weaknesses: list[str] | str | None = None,
    flaws: list[str] | str | None = None,
    suggestions: list[str] | str | None = None,
    evidence: list | None = None,
    reviewer: str = "reflection_agent",
) -> dict:
    get_hypothesis(project, hypothesis_id)  # validate existence
    if verdict not in VERDICTS:
        raise ValueError(f"verdict must be one of {VERDICTS}")
    scores = {}
    for k, v in (
        ("novelty", novelty),
        ("plausibility", plausibility),
        ("testability", testability),
        ("grounding", grounding),
    ):
        val = float(v)
        if not (1.0 <= val <= 5.0):
            raise ValueError(f"{k} score must be between 1 and 5")
        scores[k] = round(val, 2)
    scores["overall"] = round(sum(scores.values()) / 4.0, 2)
    existing = load_reviews(project)
    rec = {
        "id": f"R{len(existing) + 1}",
        "hypothesis_id": hypothesis_id,
        "at": _now(),
        "reviewer": reviewer or "reflection_agent",
        "scores": scores,
        "verdict": verdict,
        "strengths": _clean_list(strengths),
        "weaknesses": _clean_list(weaknesses),
        "flaws": _clean_list(flaws),
        "suggestions": _clean_list(suggestions),
        "evidence": _normalize_evidence(evidence),
    }
    _append_jsonl(_path(project, REVIEWS_FILE), rec)
    store = _load_store(project)
    for h in store["hypotheses"]:
        if h.get("id") == hypothesis_id and h.get("status") == "proposed":
            h["status"] = "reviewed"
            h["updated"] = _now()
            _save_store(project, store)
            break
    return rec


def _safe_project_file(project: Path, rel: str) -> Path | None:
    """Resolve a project-relative file path without following symlinks outside project."""
    raw = str(rel or "").strip()
    if not raw or raw.startswith(("/", "\\")):
        return None
    root = project.resolve()
    cand = project / raw
    if cand.is_symlink():
        return None
    try:
        resolved = cand.resolve(strict=True)
    except OSError:
        return None
    if not resolved.is_relative_to(root) or not resolved.is_file():
        return None
    return resolved


def audit_hypothesis(project: str | Path, h: dict, lib: dict | None = None) -> dict:
    """Deterministic scientific rigor & provenance audit of one hypothesis."""
    project = Path(project)
    lib = refs.library(project) if lib is None else lib
    wb = load_workbench(project)
    issues: list[str] = []
    checks: list[dict] = []

    preds = h.get("predictions") or []
    comp_preds = [p for p in preds if p.get("measure") in ("expression", "fraction", "pathway")]
    checks.append({"name": "testable_predictions", "ok": bool(preds),
                   "detail": f"{len(preds)} predictions ({len(comp_preds)} computational)"})
    if not preds:
        issues.append("No testable predictions specified (cannot verify computationally or in wet lab).")

    ev = h.get("evidence") or []
    lit_ev = [e for e in ev if e.get("kind") == "literature"]
    verified_lit = 0
    missing_lit = []
    for e in lit_ev:
        entry = lib.get(e["ref"])
        if not entry:
            missing_lit.append(e["ref"])
        elif entry.get("status") == "verified":
            verified_lit += 1
    checks.append({"name": "literature_grounding", "ok": bool(lit_ev) and not missing_lit,
                   "detail": f"{verified_lit}/{len(lit_ev)} verified in library.json"})
    if missing_lit:
        issues.append(f"Unresolved literature keys: {', '.join(missing_lit)}")

    data_ev = [e for e in ev if e.get("kind") in ("table", "figure")]
    missing_files = [e["ref"] for e in data_ev if _safe_project_file(project, e["ref"]) is None]
    checks.append({"name": "data_provenance", "ok": not missing_files,
                   "detail": f"{len(data_ev) - len(missing_files)}/{len(data_ev)} result files on disk"})
    if missing_files:
        issues.append(f"Missing result files: {', '.join(missing_files)}")

    avoid_terms = [a.lower() for a in wb.get("avoid") or []]
    blob = f"{h.get('title', '')} {h.get('statement', '')} {h.get('mechanism', '')} {' '.join(h.get('genes') or [])}".lower()
    hit_avoid = [a for a in avoid_terms if a and a in blob]
    checks.append({"name": "steering_alignment", "ok": not hit_avoid,
                   "detail": "aligned with constraints" if not hit_avoid else f"hits avoided: {', '.join(hit_avoid)}"})
    if hit_avoid:
        issues.append(f"Conflicts with steering avoid list: {', '.join(hit_avoid)}")

    return {"ok": not issues, "issues": issues, "checks": checks}


# ---------------------------------------------------------------- Proximity Agent
def _tokenize(text: str) -> set[str]:
    toks: set[str] = set()
    for m in _ASCII_WORD.finditer(text or ""):
        w = m.group(0).lower().strip("._-")
        if len(w) >= 2 and w not in _STOPWORDS:
            toks.add(w)
    for m in _CJK_RUN.finditer(text or ""):
        run = m.group(0)
        if len(run) == 1:
            toks.add(run)
        else:
            for i in range(len(run) - 1):
                toks.add(run[i:i + 2])
    return toks


def _jaccard(a: set[str], b: set[str]) -> float:
    if not a and not b:
        return 0.0
    return len(a & b) / len(a | b)


def _pair_similarity(a: dict, b: dict) -> dict:
    ga = {g.upper() for g in (a.get("genes") or [])}
    gb = {g.upper() for g in (b.get("genes") or [])}
    pa = {x.lower() for x in [*(a.get("pathways") or []), *(a.get("cell_types") or [])]}
    pb = {x.lower() for x in [*(b.get("pathways") or []), *(b.get("cell_types") or [])]}
    ta = _tokenize(f"{a.get('title', '')} {a.get('statement', '')} {a.get('mechanism', '')}")
    tb = _tokenize(f"{b.get('title', '')} {b.get('statement', '')} {b.get('mechanism', '')}")

    weights = []
    if ga or gb:
        weights.append((0.40, _jaccard(ga, gb)))
    if pa or pb:
        weights.append((0.30, _jaccard(pa, pb)))
    if ta or tb:
        weights.append((0.30, _jaccard(ta, tb)))
    total_w = sum(w for w, _ in weights) or 1.0
    score = sum(w * s for w, s in weights) / total_w
    return {
        "a": a["id"],
        "b": b["id"],
        "score": round(score, 3),
        "shared_genes": sorted(ga & gb),
        "shared_pathways": sorted(pa & pb),
        "shared_terms": sorted(ta & tb)[:8],
        "near_duplicate": score >= 0.65,
    }


def compute_proximity(project: str | Path, threshold: float = 0.28) -> dict:
    """Compute pairwise hypothesis similarity graph, connected-component clusters & duplicate flags."""
    store = _load_store(project)
    hyps = [h for h in store["hypotheses"] if h.get("status") != "archived"]
    pairs: list[dict] = []
    adj: dict[str, set[str]] = {h["id"]: set() for h in hyps}
    for i in range(len(hyps)):
        for j in range(i + 1, len(hyps)):
            sim = _pair_similarity(hyps[i], hyps[j])
            if sim["score"] >= 0.10:
                pairs.append(sim)
            if sim["score"] >= threshold:
                adj[hyps[i]["id"]].add(hyps[j]["id"])
                adj[hyps[j]["id"]].add(hyps[i]["id"])

    visited: set[str] = set()
    clusters: list[dict] = []
    cid_by_h: dict[str, int] = {}
    for h in sorted(hyps, key=lambda x: float(x.get("elo", INITIAL_ELO)), reverse=True):
        hid = h["id"]
        if hid in visited:
            continue
        comp: list[str] = []
        stack = [hid]
        while stack:
            cur = stack.pop()
            if cur in visited:
                continue
            visited.add(cur)
            comp.append(cur)
            stack.extend(sorted(adj[cur] - visited))
        cid = len(clusters) + 1
        for m in comp:
            cid_by_h[m] = cid
        members = [x for x in hyps if x["id"] in comp]
        top_genes = _clean_list([g for m in members for g in (m.get("genes") or [])])[:5]
        top_pw = _clean_list([pw for m in members for pw in (m.get("pathways") or [])])[:3]
        label = ", ".join(top_pw or top_genes) or members[0]["title"][:36]
        clusters.append({
            "id": cid,
            "label": label,
            "members": sorted(comp, key=lambda mid: -float(next(x["elo"] for x in members if x["id"] == mid))),
            "top_elo": round(max(float(m.get("elo", INITIAL_ELO)) for m in members), 1),
        })

    for h in store["hypotheses"]:
        h["cluster"] = cid_by_h.get(h["id"])
    _save_store(project, store)

    pairs.sort(key=lambda x: x["score"], reverse=True)
    payload = {
        "updated": _now(),
        "threshold": threshold,
        "clusters": clusters,
        "pairs": pairs,
        "near_duplicates": [p for p in pairs if p["near_duplicate"]],
    }
    _write_json(_path(project, PROXIMITY_FILE), payload)
    return payload


def load_proximity(project: str | Path) -> dict:
    return _read_json(_path(project, PROXIMITY_FILE), {
        "updated": "", "threshold": 0.28, "clusters": [], "pairs": [], "near_duplicates": [],
    })


# ---------------------------------------------------------------- Ranking Agent (Elo Tournament)
def load_debates(project: str | Path) -> list[dict]:
    return _read_jsonl(_path(project, DEBATES_FILE))


def elo_update(ra: float, rb: float, score_a: float, k: float = ELO_K) -> tuple[float, float]:
    """Standard Elo update. score_a: 1.0 if A wins, 0.0 if B wins, 0.5 for draw."""
    ea = 1.0 / (1.0 + math.pow(10.0, (rb - ra) / 400.0))
    eb = 1.0 - ea
    na = ra + k * (score_a - ea)
    nb_ = rb + k * ((1.0 - score_a) - eb)
    return round(na, 2), round(nb_, 2)


def record_debate(
    project: str | Path,
    hid_a: str,
    hid_b: str,
    winner: str,
    rationale: str,
    *,
    key_differences: list[str] | str | None = None,
    decisive_evidence: list | None = None,
    judge: str = "ranking_agent",
    round_num: int | None = None,
) -> dict:
    if hid_a == hid_b:
        raise ValueError("cannot debate a hypothesis against itself")
    if winner not in (hid_a, hid_b, "draw"):
        raise ValueError(f"winner must be {hid_a!r}, {hid_b!r}, or 'draw'")
    rationale = str(rationale or "").strip()
    if not rationale:
        raise ValueError("debate rationale is required")

    store = _load_store(project)
    ha = next((h for h in store["hypotheses"] if h["id"] == hid_a), None)
    hb = next((h for h in store["hypotheses"] if h["id"] == hid_b), None)
    if ha is None:
        raise KeyError(hid_a)
    if hb is None:
        raise KeyError(hid_b)

    ra = float(ha.get("elo", INITIAL_ELO))
    rb = float(hb.get("elo", INITIAL_ELO))
    score_a = 1.0 if winner == hid_a else (0.0 if winner == hid_b else 0.5)
    na, nb_ = elo_update(ra, rb, score_a)
    ha["elo"] = na
    hb["elo"] = nb_
    if winner == hid_a:
        ha["wins"] = int(ha.get("wins", 0)) + 1
        hb["losses"] = int(hb.get("losses", 0)) + 1
    elif winner == hid_b:
        hb["wins"] = int(hb.get("wins", 0)) + 1
        ha["losses"] = int(ha.get("losses", 0)) + 1
    else:
        ha["draws"] = int(ha.get("draws", 0)) + 1
        hb["draws"] = int(hb.get("draws", 0)) + 1
    now = _now()
    ha["updated"] = now
    hb["updated"] = now
    _save_store(project, store)

    wb = load_workbench(project)
    debates = load_debates(project)
    rec = {
        "id": f"M{len(debates) + 1}",
        "round": int(round_num or wb.get("round") or 1),
        "at": now,
        "judge": judge or "ranking_agent",
        "a": hid_a,
        "b": hid_b,
        "winner": winner,
        "elo_before": {hid_a: ra, hid_b: rb},
        "elo_after": {hid_a: na, hid_b: nb_},
        "delta": {hid_a: round(na - ra, 2), hid_b: round(nb_ - rb, 2)},
        "rationale": rationale,
        "key_differences": _clean_list(key_differences),
        "decisive_evidence": _normalize_evidence(decisive_evidence),
    }
    _append_jsonl(_path(project, DEBATES_FILE), rec)
    return rec


def suggest_matches(project: str | Path, n: int = 3) -> list[dict]:
    """Swiss/proximity-aware matchup scheduler: closest Elo, unplayed pairs, preferring distinct clusters."""
    hyps = load_hypotheses(project, include_archived=False)
    if len(hyps) < 2:
        return []
    played = {tuple(sorted((d["a"], d["b"]))) for d in load_debates(project)}
    prox = load_proximity(project)
    dup_pairs = {tuple(sorted((p["a"], p["b"]))) for p in prox.get("near_duplicates") or []}

    cands = []
    for i in range(len(hyps)):
        for j in range(i + 1, len(hyps)):
            a, b = hyps[i], hyps[j]
            key = tuple(sorted((a["id"], b["id"])))
            elo_gap = abs(float(a["elo"]) - float(b["elo"]))
            already = 1 if key in played else 0
            same_cluster = 1 if (a.get("cluster") is not None and a.get("cluster") == b.get("cluster")) else 0
            is_dup = 1 if key in dup_pairs else 0
            matches_played = (a["wins"] + a["losses"] + a["draws"]) + (b["wins"] + b["losses"] + b["draws"])
            cands.append(((already, is_dup, same_cluster, matches_played, elo_gap), a, b))

    cands.sort(key=lambda x: x[0])
    chosen: list[dict] = []
    used: set[str] = set()
    for _, a, b in cands:
        if len(chosen) >= n:
            break
        if a["id"] in used and b["id"] in used and len(cands) > n:
            continue
        chosen.append({
            "a": a["id"], "a_title": a["title"], "a_elo": a["elo"],
            "b": b["id"], "b_title": b["title"], "b_elo": b["elo"],
            "elo_gap": round(abs(float(a["elo"]) - float(b["elo"])), 1),
            "cross_cluster": a.get("cluster") != b.get("cluster"),
        })
        used.update((a["id"], b["id"]))
    return chosen


def _composite_evidence_score(project: Path, h: dict, reviews: list[dict], lib: dict) -> tuple[float, list[str]]:
    """Deterministic score combining empirical verification, peer reviews, provenance audit, and steering."""
    reasons: list[str] = []
    score = 0.0
    emp = h.get("empirical") or {}
    emp_st = emp.get("status", "untested")
    if emp_st == "supported":
        score += 3.0
        reasons.append("empirically supported by project tables")
    elif emp_st == "mixed":
        score += 1.0
        reasons.append("mixed empirical support")
    elif emp_st == "contradicted":
        score -= 2.5
        reasons.append("contradicted by empirical tables")

    h_revs = [r for r in reviews if r.get("hypothesis_id") == h["id"]]
    if h_revs:
        avg_rev = sum(float((r.get("scores") or {}).get("overall", 3.0)) for r in h_revs) / len(h_revs)
        score += avg_rev
        reasons.append(f"peer review mean {avg_rev:.2f}/5")

    aud = audit_hypothesis(project, h, lib)
    if aud["ok"]:
        score += 1.0
        reasons.append("clean provenance & steering audit")
    else:
        score -= 0.5 * len(aud["issues"])
        reasons.append(f"{len(aud['issues'])} audit issue(s)")

    hv = h.get("human_votes") or {}
    net_human = int(hv.get("up", 0)) - int(hv.get("down", 0))
    if net_human:
        score += max(-1.5, min(1.5, 0.5 * net_human))
        reasons.append(f"human net votes {net_human:+d}")

    return round(score, 3), reasons


def run_empirical_tournament(project: str | Path, n_matches: int | None = None) -> list[dict]:
    """Run deterministic evidence-grounded tournament matches (offline / reproducible ranking)."""
    project = Path(project)
    verify_empirical(project)
    compute_proximity(project)
    wb = load_workbench(project)
    eff = EFFORT_PROFILES.get(wb.get("effort", "standard"), EFFORT_PROFILES["standard"])
    k = n_matches if n_matches is not None else max(1, eff["tournament_rounds"] * 2)
    matches = suggest_matches(project, n=k)
    reviews = load_reviews(project)
    lib = refs.library(project)
    results = []
    for m in matches:
        ha = get_hypothesis(project, m["a"])
        hb = get_hypothesis(project, m["b"])
        sa, ra = _composite_evidence_score(project, ha, reviews, lib)
        sb, rb = _composite_evidence_score(project, hb, reviews, lib)
        if abs(sa - sb) < 0.25:
            winner = "draw"
            rationale = f"Draw on empirical & review composite ({ha['id']}={sa:.2f} vs {hb['id']}={sb:.2f})."
        elif sa > sb:
            winner = ha["id"]
            rationale = (
                f"{ha['id']} outranks {hb['id']} ({sa:.2f} vs {sb:.2f}): "
                f"{'; '.join(ra) or 'stronger grounding'}."
            )
        else:
            winner = hb["id"]
            rationale = (
                f"{hb['id']} outranks {ha['id']} ({sb:.2f} vs {sa:.2f}): "
                f"{'; '.join(rb) or 'stronger grounding'}."
            )
        results.append(record_debate(
            project, ha["id"], hb["id"], winner, rationale,
            key_differences=[f"{ha['id']}: {', '.join(ra) or 'baseline'}", f"{hb['id']}: {', '.join(rb) or 'baseline'}"],
            judge="bioflow.empirical_judge",
        ))
    return results


# ---------------------------------------------------------------- Empirical verification against results/
def _load_de_tables(project: Path) -> list[tuple[str, str, pd.DataFrame]]:
    """Return [(dataset, rel_path, normalized_df)] for results/tables/**/de*.csv|tsv."""
    tdir = project / "results" / "tables"
    if not tdir.is_dir():
        return []
    out = []
    for p in sorted(list(tdir.rglob("de*.csv")) + list(tdir.rglob("de*.tsv"))):
        try:
            df = pd.read_csv(p, sep="\t" if p.suffix == ".tsv" else ",", encoding="utf-8-sig",
                             encoding_errors="replace")
        except Exception:  # noqa: BLE001
            continue
        cols = {c.lower(): c for c in df.columns}
        g = next((cols[k] for k in ("gene", "gene_symbol", "symbol", "external_gene_name", "gene_name", "feature")
                  if k in cols), None)
        lfc = next((cols[k] for k in ("log2foldchange", "log2fc", "avg_log2fc", "logfc", "lfc") if k in cols), None)
        padj = next((cols[k] for k in ("padj", "p_val_adj", "adj.p.val", "fdr", "qvalue") if k in cols), None)
        if not g or not lfc:
            continue
        norm = pd.DataFrame({
            "gene": df[g].astype(str),
            "gene_u": df[g].astype(str).str.upper(),
            "lfc": pd.to_numeric(df[lfc], errors="coerce"),
            "padj": pd.to_numeric(df[padj], errors="coerce") if padj else float("nan"),
        }).dropna(subset=["lfc"])
        rel = p.relative_to(project).as_posix()
        parts = p.relative_to(tdir).parts
        ds = parts[0] if len(parts) > 1 else ""
        out.append((ds, rel, norm))
    return out


def _load_enrich_tables(project: Path) -> list[tuple[str, str, pd.DataFrame]]:
    tdir = project / "results" / "tables"
    if not tdir.is_dir():
        return []
    out = []
    pats = ("*gsea*.csv", "*ora*.csv", "*enrich*.csv", "*pathway*.csv", "*gsea*.tsv", "*ora*.tsv")
    seen: set[Path] = set()
    for pat in pats:
        for p in sorted(tdir.rglob(pat)):
            if p in seen:
                continue
            seen.add(p)
            try:
                df = pd.read_csv(p, sep="\t" if p.suffix == ".tsv" else ",", encoding="utf-8-sig",
                                 encoding_errors="replace")
            except Exception:  # noqa: BLE001
                continue
            cols = {c.lower(): c for c in df.columns}
            term = next((cols[k] for k in ("term", "pathway", "name", "geneset", "source", "set", "description")
                         if k in cols), None)
            stat = next((cols[k] for k in ("nes", "score", "estimate", "stat", "enrichment_score", "odds_ratio")
                         if k in cols), None)
            padj = next((cols[k] for k in ("fdr", "padj", "fdr q-val", "qvalue", "adj.p.val", "p_adj")
                         if k in cols), None)
            if not term or not stat:
                continue
            norm = pd.DataFrame({
                "term": df[term].astype(str),
                "term_l": df[term].astype(str).str.lower(),
                "stat": pd.to_numeric(df[stat], errors="coerce"),
                "padj": pd.to_numeric(df[padj], errors="coerce") if padj else float("nan"),
            }).dropna(subset=["stat"])
            rel = p.relative_to(project).as_posix()
            parts = p.relative_to(tdir).parts
            ds = parts[0] if len(parts) > 1 else ""
            out.append((ds, rel, norm))
    return out


def _load_summaries(project: Path) -> dict[str, dict]:
    sdir = project / "results" / "summary"
    if not sdir.is_dir():
        return {}
    out = {}
    for p in sorted(sdir.glob("*.json")):
        try:
            out[p.stem] = json.loads(p.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
    return out


def verify_empirical(project: str | Path, hid: str | None = None, padj_cutoff: float = 0.05) -> list[dict]:
    """Check hypothesis predictions (and genes) directly against results/tables and results/summary."""
    project = Path(project)
    de_tables = _load_de_tables(project)
    enr_tables = _load_enrich_tables(project)
    summaries = _load_summaries(project)
    plan_contrasts: dict[str, dict] = {}
    pf = project / "plan.yaml"
    if pf.is_file():
        try:
            raw_plan = yaml.safe_load(pf.read_text(encoding="utf-8")) or {}
            for d in raw_plan.get("datasets") or []:
                if d.get("id") and d.get("contrast"):
                    plan_contrasts[d["id"]] = d["contrast"]
        except yaml.YAMLError:
            pass

    store = _load_store(project)
    updated_hyps: list[dict] = []
    now = _now()

    for h in store["hypotheses"]:
        if hid is not None and h["id"] != hid:
            continue
        preds = list(h.get("predictions") or [])
        matches: list[dict] = []

        for pr in preds:
            measure = str(pr.get("measure") or "").lower()
            want_dir = str(pr.get("direction") or "up").lower()
            want_sign = 1 if want_dir == "up" else (-1 if want_dir == "down" else 0)
            ds_filter = pr.get("dataset")

            if measure == "expression" and pr.get("gene"):
                g_u = str(pr["gene"]).upper()
                ct_hint = str(pr.get("cell_type") or "").lower().replace(" ", "_")
                for ds, rel, df in de_tables:
                    if ds_filter and ds != ds_filter:
                        continue
                    if ct_hint and ct_hint not in Path(rel).stem.lower() and Path(rel).stem.lower() != "de":
                        continue
                    hit = df[df["gene_u"] == g_u]
                    if hit.empty:
                        continue
                    row = hit.iloc[0]
                    lfc = float(row["lfc"])
                    padj = None if pd.isna(row["padj"]) else float(row["padj"])
                    sig = True if padj is None else (padj < padj_cutoff)
                    obs_sign = 1 if lfc > 0 else (-1 if lfc < 0 else 0)
                    verdict = "inconclusive" if not sig else ("supported" if obs_sign == want_sign else "contradicted")
                    matches.append({
                        "kind": "expression", "dataset": ds, "table": rel,
                        "target": str(row["gene"]), "expected": want_dir,
                        "observed": f"log2FC={lfc:+.2f}" + (f", padj={padj:.2e}" if padj is not None else ""),
                        "lfc": round(lfc, 3), "padj": padj, "verdict": verdict,
                    })

            elif measure == "pathway" and pr.get("pathway"):
                pw_l = str(pr["pathway"]).lower()
                for ds, rel, df in enr_tables:
                    if ds_filter and ds != ds_filter:
                        continue
                    hit = df[df["term_l"].str.contains(re.escape(pw_l), na=False)]
                    if hit.empty:
                        continue
                    row = hit.iloc[0]
                    st = float(row["stat"])
                    padj = None if pd.isna(row["padj"]) else float(row["padj"])
                    sig = True if padj is None else (padj < padj_cutoff)
                    obs_sign = 1 if st > 0 else (-1 if st < 0 else 0)
                    verdict = "inconclusive" if not sig else ("supported" if obs_sign == want_sign else "contradicted")
                    matches.append({
                        "kind": "pathway", "dataset": ds, "table": rel,
                        "target": str(row["term"]), "expected": want_dir,
                        "observed": f"NES/stat={st:+.2f}" + (f", padj={padj:.2e}" if padj is not None else ""),
                        "stat": round(st, 3), "padj": padj, "verdict": verdict,
                    })

            elif measure == "fraction" and pr.get("cell_type"):
                ct = str(pr["cell_type"])
                for ds, summ in summaries.items():
                    if ds_filter and ds != ds_filter:
                        continue
                    fr = (summ.get("deconvolution") or {}).get("mean_fraction") or summ.get("mean_fraction") or {}
                    if not isinstance(fr, dict) or len(fr) < 2:
                        continue
                    c = plan_contrasts.get(ds) or {}
                    ref_k = c.get("reference")
                    trt_k = c.get("treated")
                    if ref_k not in fr or trt_k not in fr:
                        keys = sorted(fr.keys())
                        ref_k, trt_k = keys[0], keys[-1]
                    a = (fr.get(ref_k) or {}).get(ct)
                    b = (fr.get(trt_k) or {}).get(ct)
                    if a is None or b is None or a == b:
                        continue
                    obs_sign = 1 if b > a else -1
                    verdict = "supported" if obs_sign == want_sign else "contradicted"
                    matches.append({
                        "kind": "fraction", "dataset": ds, "table": f"results/summary/{ds}.json",
                        "target": ct, "expected": want_dir,
                        "observed": f"{100 * float(a):.1f}% → {100 * float(b):.1f}% ({ref_k} → {trt_k})",
                        "verdict": verdict,
                    })

        # Fallback: if no explicit computational predictions matched, inspect listed genes in DE tables
        if not matches and h.get("genes"):
            for g in (h.get("genes") or [])[:6]:
                g_u = g.upper()
                for ds, rel, df in de_tables:
                    hit = df[df["gene_u"] == g_u]
                    if hit.empty:
                        continue
                    row = hit.iloc[0]
                    lfc = float(row["lfc"])
                    padj = None if pd.isna(row["padj"]) else float(row["padj"])
                    if padj is not None and padj >= padj_cutoff:
                        continue
                    matches.append({
                        "kind": "gene_signal", "dataset": ds, "table": rel,
                        "target": str(row["gene"]), "expected": "changed",
                        "observed": f"log2FC={lfc:+.2f}" + (f", padj={padj:.2e}" if padj is not None else ""),
                        "lfc": round(lfc, 3), "padj": padj, "verdict": "supported",
                    })

        n_sup = sum(1 for m in matches if m["verdict"] == "supported")
        n_con = sum(1 for m in matches if m["verdict"] == "contradicted")
        if not matches:
            emp_status = "untested" if (not de_tables and not enr_tables and not summaries) else "inconclusive"
            summary = "No matching observations found in results/tables or results/summary."
        elif n_sup > 0 and n_con == 0:
            emp_status = "supported"
            summary = f"{n_sup}/{len(matches)} empirical checks supported."
        elif n_con > 0 and n_sup == 0:
            emp_status = "contradicted"
            summary = f"{n_con}/{len(matches)} empirical checks contradicted."
        elif n_sup > 0 and n_con > 0:
            emp_status = "mixed"
            summary = f"Mixed evidence: {n_sup} supported, {n_con} contradicted."
        else:
            emp_status = "inconclusive"
            summary = f"{len(matches)} observation(s) checked, none reached padj < {padj_cutoff}."

        h["empirical"] = {"status": emp_status, "checked_at": now, "matches": matches[:20], "summary": summary}
        # Attach verified empirical table links into evidence
        ev = list(h.get("evidence") or [])
        existing_refs = {(e.get("kind"), e.get("ref")) for e in ev}
        for m in matches[:4]:
            if m["table"].startswith("results/tables/") and ("table", m["table"]) not in existing_refs:
                ev.append({
                    "kind": "table", "ref": m["table"],
                    "label": f"{m['target']} ({m['observed']})",
                    "dataset": m["dataset"], "stats": m["observed"],
                })
                existing_refs.add(("table", m["table"]))
        h["evidence"] = ev
        if emp_status in ("supported", "contradicted", "mixed") and h.get("status") not in ("archived", "promoted"):
            h["status"] = emp_status
        h["updated"] = now
        updated_hyps.append(h)

    _save_store(project, store)
    return updated_hyps


# ---------------------------------------------------------------- Data-driven seeding
def seed_from_results(project: str | Path, max_hypotheses: int = 4) -> list[dict]:
    """Deterministically propose grounded starter hypotheses from existing DE / enrichment / literature."""
    project = Path(project)
    de_tables = _load_de_tables(project)
    enr_tables = _load_enrich_tables(project)
    lib = refs.library(project)
    existing_titles = {h["title"].lower() for h in load_hypotheses(project)}
    created: list[dict] = []

    # 1) Top upregulated & downregulated gene clusters from DE tables
    for ds, rel, df in de_tables:
        if len(created) >= max_hypotheses:
            break
        sig = df[df["padj"] < 0.05] if df["padj"].notna().any() else df
        up = sig[sig["lfc"] > 1.0].sort_values(["padj", "lfc"], ascending=[True, False]).head(5)
        if not up.empty:
            genes = list(up["gene"].astype(str))
            top = up.iloc[0]
            title = f"{ds or 'Cohort'} upregulated axis led by {genes[0]}"
            if title.lower() not in existing_titles:
                existing_titles.add(title.lower())
                created.append(add_hypothesis(
                    project,
                    title,
                    f"Condition-induced activation of {', '.join(genes[:4])} drives downstream tissue remodeling "
                    f"(lead signal {top['gene']}: log2FC={top['lfc']:+.2f}).",
                    mechanism=f"Co-upregulation of {', '.join(genes)} observed in {Path(rel).name}.",
                    genes=genes,
                    predictions=[{"measure": "expression", "gene": g, "direction": "up",
                                  **({"dataset": ds} if ds else {})} for g in genes[:3]],
                    evidence=[{"kind": "table", "ref": rel, "label": f"{Path(rel).name} ({top['gene']})",
                               "stats": f"log2FC={top['lfc']:+.2f}"}],
                    evolution_mode="data_driven",
                    by="bioflow.seed",
                ))
        if len(created) >= max_hypotheses:
            break
        down = sig[sig["lfc"] < -1.0].sort_values(["padj", "lfc"], ascending=[True, True]).head(5)
        if not down.empty:
            genes = list(down["gene"].astype(str))
            top = down.iloc[0]
            title = f"{ds or 'Cohort'} suppressed program led by {genes[0]}"
            if title.lower() not in existing_titles:
                existing_titles.add(title.lower())
                created.append(add_hypothesis(
                    project,
                    title,
                    f"Loss of homeostatic program centered on {', '.join(genes[:4])} contributes to pathology "
                    f"(lead signal {top['gene']}: log2FC={top['lfc']:+.2f}).",
                    mechanism=f"Coordinated repression of {', '.join(genes)} in {Path(rel).name}.",
                    genes=genes,
                    predictions=[{"measure": "expression", "gene": g, "direction": "down",
                                  **({"dataset": ds} if ds else {})} for g in genes[:3]],
                    evidence=[{"kind": "table", "ref": rel, "label": f"{Path(rel).name} ({top['gene']})",
                               "stats": f"log2FC={top['lfc']:+.2f}"}],
                    evolution_mode="data_driven",
                    by="bioflow.seed",
                ))

    # 2) Top enriched pathways from GSEA/ORA tables
    for ds, rel, df in enr_tables:
        if len(created) >= max_hypotheses:
            break
        sig = df[df["padj"] < 0.05] if df["padj"].notna().any() else df
        if sig.empty:
            continue
        top = sig.reindex(sig["stat"].abs().sort_values(ascending=False).index).iloc[0]
        direction = "up" if float(top["stat"]) >= 0 else "down"
        term = str(top["term"])
        title = f"{term} pathway {'activation' if direction == 'up' else 'suppression'}"
        if title.lower() not in existing_titles:
            existing_titles.add(title.lower())
            created.append(add_hypothesis(
                project,
                title,
                f"Perturbation of {term} (NES/stat={float(top['stat']):+.2f}) represents a mechanistic driver of the observed phenotype.",
                mechanism=f"Enrichment signal detected in {Path(rel).name}.",
                pathways=[term],
                predictions=[{"measure": "pathway", "pathway": term, "direction": direction,
                              **({"dataset": ds} if ds else {})}],
                evidence=[{"kind": "table", "ref": rel, "label": f"{Path(rel).name} ({term})",
                           "stats": f"stat={float(top['stat']):+.2f}"}],
                evolution_mode="data_driven",
                by="bioflow.seed",
            ))

    # 3) Literature fallback if no tables exist yet (intake stage)
    if not created and lib:
        for key, entry in list(lib.items())[:max_hypotheses]:
            t = str(entry.get("title") or key).strip()
            title = f"Literature mechanism: {t[:64]}"
            if title.lower() in existing_titles:
                continue
            existing_titles.add(title.lower())
            created.append(add_hypothesis(
                project,
                title,
                f"Test whether the mechanism reported in [@{key}] ({t}) holds in this project's cohorts.",
                mechanism=str(entry.get("abstract") or "")[:240],
                citations=[key],
                evolution_mode="seed",
                by="bioflow.seed",
            ))

    if created:
        compute_proximity(project)
        verify_empirical(project)
        return [get_hypothesis(project, h["id"]) for h in created]
    return created


# ---------------------------------------------------------------- Inline Provenance & Attribution
def resolve_evidence(project: str | Path, items: list[dict], lib: dict | None = None) -> list[dict]:
    """Resolve evidence items into verified inline attribution records for CLI & Notebook UI."""
    project = Path(project)
    lib = refs.library(project) if lib is None else lib
    out = []
    for e in items or []:
        rec = dict(e)
        kind = e.get("kind")
        ref = str(e.get("ref") or "")
        if kind == "literature":
            entry = lib.get(ref)
            if entry:
                rec["verified"] = entry.get("status") == "verified"
                rec["status"] = entry.get("status") or "unchecked"
                rec["citation"] = refs.format_entry(entry)
                rec["pmid"] = entry.get("pmid", "")
                rec["doi"] = entry.get("doi", "")
                rec["url"] = (
                    f"https://pubmed.ncbi.nlm.nih.gov/{entry['pmid']}/" if entry.get("pmid")
                    else f"https://doi.org/{entry['doi']}" if entry.get("doi") else ""
                )
            else:
                rec["verified"] = False
                rec["status"] = "missing"
                rec["citation"] = f"@{ref} (not in literature/library.json)"
        elif kind in ("table", "figure"):
            fp = _safe_project_file(project, ref)
            rec["verified"] = fp is not None
            rec["status"] = "on_disk" if fp is not None else "missing"
            if kind == "figure":
                rec["stem"] = Path(ref).stem
        else:
            rec["verified"] = True
            rec["status"] = "noted"
        out.append(rec)
    return out


# ---------------------------------------------------------------- Meta-Review Agent
def load_meta_review(project: str | Path) -> str:
    p = _path(project, META_REVIEW_FILE)
    return p.read_text(encoding="utf-8") if p.is_file() else ""


def write_meta_review(project: str | Path, text: str) -> Path:
    p = _path(project, META_REVIEW_FILE)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(str(text or "").rstrip() + "\n", encoding="utf-8")
    return p


def draft_meta_review(project: str | Path) -> str:
    """Deterministically compile a structured Meta-Review from leaderboard, critiques, debates & data checks."""
    project = Path(project)
    wb = load_workbench(project)
    hyps = load_hypotheses(project, include_archived=False)
    revs = load_reviews(project)
    debs = load_debates(project)
    prox = load_proximity(project)

    lines = [
        f"# Co-Scientist Meta-Review · {wb['goal']}",
        "",
        f"- **Updated**: {_now()[:16]} · **Effort**: `{wb['effort']}` · **Compute tier**: `{wb['compute_tier']}` · **Round**: {wb['round']}",
        f"- **Pool**: {len(hyps)} active hypotheses · {len(revs)} peer reviews · {len(debs)} tournament debates · {len(prox.get('clusters') or [])} proximity clusters",
        "",
    ]
    if wb.get("constraints") or wb.get("focus_areas") or wb.get("avoid"):
        lines.append("## Steering Directives")
        if wb.get("focus_areas"):
            lines.append(f"- **Focus**: {', '.join(wb['focus_areas'])}")
        if wb.get("constraints"):
            lines.append(f"- **Constraints**: {', '.join(wb['constraints'])}")
        if wb.get("avoid"):
            lines.append(f"- **Avoid**: {', '.join(wb['avoid'])}")
        lines.append("")

    lines.append("## Top-Ranked Hypotheses")
    if not hyps:
        lines.append("_No active hypotheses yet. Run `bioflow cosci seed` or `bioflow cosci add`._")
    else:
        lines += [
            "| Rank | ID | Elo | W-L-D | Empirical | Status | Title |",
            "|---|---|---|---|---|---|---|",
        ]
        for idx, h in enumerate(hyps[:8], 1):
            emp_st = (h.get("empirical") or {}).get("status", "untested")
            wld = f"{h['wins']}-{h['losses']}-{h['draws']}"
            lines.append(
                f"| {idx} | {h['id']} | {h['elo']:.1f} | {wld} | {emp_st} | {h['status']} | {h['title'].replace('|', '/')} |"
            )
    lines.append("")

    weaknesses = [w for r in revs for w in (r.get("weaknesses") or []) + (r.get("flaws") or [])]
    suggestions = [s for r in revs for s in (r.get("suggestions") or [])]
    lines.append("## Recurring Critique Patterns & Blind Spots")
    if weaknesses:
        for w in _clean_list(weaknesses)[:6]:
            lines.append(f"- {w}")
    else:
        lines.append("- No peer-review weaknesses logged yet; run the Reflection role (`bioflow cosci brief <project> reflect`).")
    if prox.get("near_duplicates"):
        lines.append(
            f"- **Redundancy alert**: {len(prox['near_duplicates'])} near-duplicate pair(s) detected "
            + "(" + ", ".join(f"{p['a']}≈{p['b']} ({p['score']:.2f})" for p in prox["near_duplicates"][:4]) + ")."
        )
    lines.append("")

    lines.append("## Recommended Next Experiments & Computational Validation")
    if hyps:
        lead = hyps[0]
        lines.append(f"- **Lead candidate ({lead['id']})**: {lead['title']} (Elo {lead['elo']:.1f}) — {lead['statement']}")
        for pr in (lead.get("predictions") or [])[:4]:
            if pr.get("measure") == "expression":
                lines.append(f"  - Computational check: `{pr.get('gene')}` {pr.get('direction')} in {pr.get('cell_type') or pr.get('dataset') or 'cohort'}.")
            elif pr.get("measure") == "fraction":
                lines.append(f"  - Composition check: `{pr.get('cell_type')}` fraction {pr.get('direction')}.")
            elif pr.get("measure") == "pathway":
                lines.append(f"  - Pathway check: `{pr.get('pathway')}` {pr.get('direction')}.")
            else:
                lines.append(f"  - Wet-lab readout: {pr.get('readout') or pr.get('assay') or pr}.")
    for s in _clean_list(suggestions)[:4]:
        lines.append(f"- Suggested refinement: {s}")
    lines.append("")
    text = "\n".join(lines)
    write_meta_review(project, text)
    return text


# ---------------------------------------------------------------- Promotion to plan.yaml & sub-topic
def _to_plan_hypotheses(h: dict) -> list[dict]:
    out = []
    for pr in h.get("predictions") or []:
        m = str(pr.get("measure") or "").lower()
        if m == "expression" and pr.get("gene"):
            item = {"gene": pr["gene"], "measure": "expression",
                    "direction": pr.get("direction", "up"), "source_hypothesis": h["id"]}
            if pr.get("cell_type"):
                item["cell_type"] = pr["cell_type"]
            if pr.get("dataset"):
                item["dataset"] = pr["dataset"]
            out.append(item)
        elif m == "fraction" and pr.get("cell_type"):
            item = {"cell_type": pr["cell_type"], "measure": "fraction",
                    "direction": pr.get("direction", "up"), "source_hypothesis": h["id"]}
            if pr.get("dataset"):
                item["dataset"] = pr["dataset"]
            out.append(item)
    if not out:
        for g in (h.get("genes") or [])[:3]:
            item = {"gene": g, "measure": "expression", "direction": "up", "source_hypothesis": h["id"]}
            if h.get("cell_types"):
                item["cell_type"] = h["cell_types"][0]
            out.append(item)
    return out


def promote_to_plan(project: str | Path, hid: str, *, by: str = "user") -> dict:
    """Promote a winning hypothesis into plan.yaml's hypothesis block and record provenance."""
    project = Path(project)
    h = get_hypothesis(project, hid)
    pf = project / "plan.yaml"
    if not pf.is_file():
        raise FileNotFoundError("plan.yaml not found; draft plan.yaml first with `bioflow plan`")
    raw = yaml.safe_load(pf.read_text(encoding="utf-8")) or {}
    new_items = _to_plan_hypotheses(h)
    cur = list(raw.get("hypothesis") or [])
    existing_keys = {
        (x.get("measure"), x.get("gene"), x.get("cell_type"), x.get("direction"), x.get("dataset"))
        for x in cur if isinstance(x, dict)
    }
    added = []
    for it in new_items:
        k = (it.get("measure"), it.get("gene"), it.get("cell_type"), it.get("direction"), it.get("dataset"))
        if k not in existing_keys:
            cur.append(it)
            existing_keys.add(k)
            added.append(it)
    raw["hypothesis"] = cur
    pf.write_text(yaml.safe_dump(raw, sort_keys=False, allow_unicode=True, width=100), encoding="utf-8")
    set_status(project, hid, "promoted")
    decisions.auto(
        project, f"cosci:promote:{hid}", f"Promoted hypothesis {hid} into plan.yaml",
        f"{h['title']} (Elo {h['elo']:.1f}); added {len(added)} testable prediction(s).",
        step="plan", chosen=hid,
    )
    nb.log(project, f"Co-Scientist · 采纳假设 {hid}（{h['title']}，Elo {h['elo']:.1f}）到 plan.yaml")
    return {"hypothesis": hid, "added": added, "total_plan_hypotheses": len(cur)}


def spawn_subtopic(
    project: str | Path,
    hid: str,
    *,
    question: str | None = None,
    datasets: list[str] | None = None,
    note: str = "",
) -> Path:
    """Create a dedicated BioFlow sub-topic to validate a winning hypothesis."""
    project = Path(project)
    h = get_hypothesis(project, hid)
    prog = program_of(project)
    q = (question or "").strip() or f"{h['id']}: {h['title']}"
    why = note.strip() or f"Spawned from Co-Scientist hypothesis {h['id']} (Elo {h['elo']:.1f}): {h['statement'][:160]}"
    t = new_topic(
        prog, q,
        datasets=datasets,
        derived_from=topic_id(project),
        result=f"{DIR}/{HYPOTHESES_FILE}",
        note=why,
    )
    pf = t / "plan.yaml"
    if pf.is_file():
        raw = yaml.safe_load(pf.read_text(encoding="utf-8")) or {}
        raw["hypothesis"] = _to_plan_hypotheses(h)
        pf.write_text(yaml.safe_dump(raw, sort_keys=False, allow_unicode=True, width=100), encoding="utf-8")
    # Seed the child topic's workbench with this hypothesis as its goal
    init_workbench(t, goal=q, effort=load_workbench(project).get("effort", "standard"))
    set_status(project, hid, "testing")
    nb.log(project, f"Co-Scientist · 由假设 {hid} 派生验证小课题 {topic_id(t)}")
    return t


# ---------------------------------------------------------------- Multi-Agent Prompt Briefs
def agent_brief(project: str | Path, role: str) -> dict:
    """Return a structured, steering-aware context packet for any of the 6 Co-Scientist roles."""
    if role not in ROLES:
        raise ValueError(f"role must be one of {ROLES}")
    project = Path(project)
    tid = topic_id(project)
    wb = load_workbench(project)
    eff = EFFORT_PROFILES.get(wb["effort"], EFFORT_PROFILES["standard"])
    hyps = load_hypotheses(project, include_archived=False)
    revs = load_reviews(project)
    debs = load_debates(project)
    prox = load_proximity(project)
    lib = refs.library(project)
    tables = [p.relative_to(project).as_posix() for p in sorted((project / "results" / "tables").rglob("*.csv"))[:20]] \
        if (project / "results" / "tables").is_dir() else []

    active_notes = [n for n in (wb.get("steering_notes") or []) if n.get("status") == "active"]
    instructions = {
        "generate": (
            f"Act as the Generation Agent. Target {eff['target_hypotheses']} distinct, falsifiable hypotheses "
            f"(currently {len(hyps)}). Ground claims with verified [@key] literature keys and real results/tables/. "
            f"Include concrete genes/pathways/predictions. Write each via `python -m bioflow cosci add {tid} ...`."
        ),
        "reflect": (
            f"Act as the Reflection (Critique) Agent. Rigorously peer-review hypotheses lacking {eff['reviews_per_hypothesis']} "
            f"review(s) on novelty, biological plausibility, testability, and evidence grounding (1-5). Flag logical flaws, "
            f"confounders, or missing citations. Write via `python -m bioflow cosci review {tid} <HID> ...`."
        ),
        "proximity": (
            f"Act as the Proximity Agent. Inspect similarity clusters and near-duplicates ({len(prox.get('near_duplicates') or [])} flagged). "
            f"Run `python -m bioflow cosci proximity {tid}` and advise which redundant hypotheses to merge or archive."
        ),
        "rank": (
            f"Act as the Ranking (Tournament) Agent. Debate the suggested matchups head-to-head on biological mechanism, "
            f"falsifiability, novelty, and alignment with empirical results + steering constraints. "
            f"Record each match via `python -m bioflow cosci debate {tid} <HA> <HB> --winner <HA|HB|draw> --rationale ...`."
        ),
        "evolve": (
            f"Act as the Evolution Agent. Take top-Elo hypotheses and their peer-review critiques to refine, combine, "
            f"or formulate a sharper contrasting hypothesis. Write via `python -m bioflow cosci evolve {tid} <PARENTS> --mode refine|combine|contrast ...`."
        ),
        "meta_review": (
            f"Act as the Meta-Review Agent (program chair). Synthesize the tournament leaderboard, recurring critique themes, "
            f"empirical verification results, blind spots, and recommended computational + wet-lab experiments. "
            f"Write via `python -m bioflow cosci meta-review {tid} --file ...`."
        ),
    }

    payload = {
        "role": role,
        "project": tid,
        "instruction": instructions[role],
        "steering": {
            "goal": wb["goal"],
            "effort": wb["effort"],
            "effort_profile": eff,
            "compute_tier": wb["compute_tier"],
            "constraints": wb["constraints"],
            "focus_areas": wb["focus_areas"],
            "avoid": wb["avoid"],
            "active_steering_notes": active_notes,
            "round": wb["round"],
        },
        "available_literature_keys": sorted(lib.keys())[:40],
        "available_tables": tables,
        "hypotheses": [
            {
                "id": h["id"], "title": h["title"], "elo": h["elo"],
                "record": f"{h['wins']}-{h['losses']}-{h['draws']}",
                "status": h["status"], "cluster": h.get("cluster"),
                "empirical": (h.get("empirical") or {}).get("status"),
                "n_reviews": sum(1 for r in revs if r.get("hypothesis_id") == h["id"]),
                "genes": h.get("genes") or [], "pathways": h.get("pathways") or [],
            }
            for h in hyps
        ],
    }
    if role == "rank":
        payload["suggested_matches"] = suggest_matches(project, n=max(3, eff["tournament_rounds"] * 2))
    elif role == "proximity":
        payload["proximity"] = prox
    elif role == "reflect":
        payload["unreviewed"] = [
            h["id"] for h in hyps
            if sum(1 for r in revs if r.get("hypothesis_id") == h["id"]) < eff["reviews_per_hypothesis"]
        ]
    elif role == "evolve":
        payload["top_hypotheses"] = hyps[:3]
        payload["recent_reviews"] = revs[-8:]
    elif role == "meta_review":
        payload["recent_debates"] = debs[-10:]
        payload["recent_reviews"] = revs[-10:]
    return payload


# ---------------------------------------------------------------- Full state & lightweight summary
def state(project: str | Path) -> dict:
    """Full workbench state for the Notebook Co-Scientist Workbench UI & JSON CLI."""
    project = Path(project)
    lib = refs.library(project)
    wb = load_workbench(project)
    hyps = load_hypotheses(project, include_archived=True)
    revs = load_reviews(project)
    debs = load_debates(project)
    prox = load_proximity(project)
    meta_md = load_meta_review(project)

    enriched_hyps = []
    for h in hyps:
        h_revs = [r for r in revs if r.get("hypothesis_id") == h["id"]]
        avg_scores = {}
        if h_revs:
            for axis in ("novelty", "plausibility", "testability", "grounding", "overall"):
                avg_scores[axis] = round(
                    sum(float((r.get("scores") or {}).get(axis, 0.0)) for r in h_revs) / len(h_revs), 2
                )
        enriched_hyps.append({
            **h,
            "evidence_resolved": resolve_evidence(project, h.get("evidence") or [], lib),
            "audit": audit_hypothesis(project, h, lib),
            "review_summary": {"count": len(h_revs), "scores": avg_scores},
        })

    # Resolve inline [@key] citations used in meta_review and hypothesis statements
    all_text = meta_md + "\n" + "\n".join(f"{h.get('statement', '')} {h.get('mechanism', '')}" for h in hyps)
    try:
        ref_summary = refs.summary(project, all_text)
    except Exception:  # noqa: BLE001
        ref_summary = {"cited": [], "entries": []}

    return {
        "project": topic_id(project),
        "exists": exists(project),
        "workbench": wb,
        "effort_profiles": EFFORT_PROFILES,
        "hypotheses": enriched_hyps,
        "reviews": revs,
        "debates": debs,
        "proximity": prox,
        "suggested_matches": suggest_matches(project, n=4),
        "meta_review": meta_md,
        "refs": ref_summary,
        "has_plan": (project / "plan.yaml").is_file(),
    }


def summary(project: str | Path) -> dict | None:
    """Lightweight summary embedded in notebook.summarize() and bioflow status."""
    project = Path(project)
    if not exists(project):
        return None
    wb = load_workbench(project)
    hyps = load_hypotheses(project, include_archived=False)
    revs = load_reviews(project)
    debs = load_debates(project)
    top = hyps[0] if hyps else None
    active_notes = sum(1 for n in (wb.get("steering_notes") or []) if n.get("status") == "active")
    return {
        "goal": wb.get("goal", ""),
        "effort": wb.get("effort", "standard"),
        "compute_tier": wb.get("compute_tier", "auto"),
        "round": wb.get("round", 1),
        "n_hypotheses": len(hyps),
        "n_reviews": len(revs),
        "n_debates": len(debs),
        "n_supported": sum(1 for h in hyps if (h.get("empirical") or {}).get("status") == "supported"),
        "n_contradicted": sum(1 for h in hyps if (h.get("empirical") or {}).get("status") == "contradicted"),
        "n_promoted": sum(1 for h in hyps if h.get("status") == "promoted"),
        "active_steering": active_notes,
        "has_meta_review": bool(load_meta_review(project).strip()),
        "top": {"id": top["id"], "title": top["title"], "elo": top["elo"], "status": top["status"]} if top else None,
    }


def report_section(project: str | Path) -> list[str]:
    """Concise Markdown block appended to drafted reports when the Co-Scientist Workbench was used."""
    project = Path(project)
    if not exists(project):
        return []
    hyps = load_hypotheses(project, include_archived=False)
    if not hyps:
        return []
    wb = load_workbench(project)
    debs = load_debates(project)
    revs = load_reviews(project)
    lines = [
        "## Co-Scientist Hypothesis Workbench",
        "",
        f"Research goal: {wb['goal']} (effort `{wb['effort']}`, {len(hyps)} hypotheses, "
        f"{len(revs)} peer reviews, {len(debs)} pairwise Elo debates).",
        "",
        "| Rank | ID | Elo | Record | Empirical | Status | Hypothesis |",
        "|---|---|---|---|---|---|---|",
    ]
    for idx, h in enumerate(hyps[:6], 1):
        emp = (h.get("empirical") or {}).get("status", "untested")
        wld = f"{h['wins']}-{h['losses']}-{h['draws']}"
        lines.append(
            f"| {idx} | {h['id']} | {h['elo']:.1f} | {wld} | {emp} | {h['status']} | {h['title'].replace('|', '/')} |"
        )
    lines.append("")
    if load_meta_review(project).strip():
        lines.append(f"Full meta-review and tournament provenance are recorded in `{DIR}/{META_REVIEW_FILE}` and `{DIR}/{DEBATES_FILE}`.")
        lines.append("")
    return lines
