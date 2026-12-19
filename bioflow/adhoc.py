"""Ad-hoc analysis scripts (<topic>/adhoc/<step>/run.py) and benchmark-gated promotion to learn/inbox/."""
from __future__ import annotations

import ast
import datetime as _dt
import hashlib
import importlib.util
import json
import re
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

from . import bench, bench_cases, decisions, learn, methods, notebook as nb, provenance
from .project import ROOT, output_group

DIR = "adhoc"
FORBIDDEN_STEPS = {"de", "differential", "04_differential"}
FORBIDDEN_SLOTS = {"04_differential"}
FORBIDDEN_WRITE_TARGETS = ("rules.py", "LESSONS.md", "methods/", "learn/inbox")


def _repo_guard_snapshot(root: Path) -> dict[str, tuple[int, int]]:
    """Snapshot protected repo rule/method/inbox paths to detect runtime writes during ad-hoc tests."""
    snap: dict[str, tuple[int, int]] = {}
    if not root.exists():
        return snap
    for rel in ("bioflow/rules.py", "LESSONS.md"):
        p = root / rel
        if p.exists():
            st = p.stat()
            snap[rel] = (st.st_mtime_ns, st.st_size)
    for folder in ("methods", "learn/inbox"):
        d = root / folder
        if d.exists():
            for p in sorted(d.rglob("*")):
                if p.is_file():
                    st = p.stat()
                    snap[p.relative_to(root).as_posix()] = (st.st_mtime_ns, st.st_size)
    return snap


def _de_table_snapshot(project: Path) -> dict[str, tuple[int, int]]:
    troot = Path(project) / "results" / "tables"
    if not troot.exists():
        return {}
    snap: dict[str, tuple[int, int]] = {}
    for p in sorted(troot.rglob("de*.csv")):
        if p.is_file():
            st = p.stat()
            snap[p.relative_to(project).as_posix()] = (st.st_mtime_ns, st.st_size)
    return snap


def _now() -> str:
    return _dt.datetime.now().astimezone().isoformat(timespec="seconds")


def _safe_step(step: str) -> str:
    return re.sub(r"[^A-Za-z0-9_.-]+", "_", str(step).strip()).strip("_") or "step"


def step_dir(project, step: str) -> Path:
    return Path(project) / DIR / _safe_step(step)


def code_sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_meta(project, step: str) -> dict:
    f = step_dir(project, step) / "meta.yaml"
    return (yaml.safe_load(f.read_text(encoding="utf-8")) or {}) if f.exists() else {}


def load_receipt(project, step: str) -> dict:
    f = step_dir(project, step) / "receipt.json"
    if not f.exists():
        return {}
    try:
        return json.loads(f.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _save_receipt(project, step: str, data: dict) -> Path:
    f = step_dir(project, step) / "receipt.json"
    f.parent.mkdir(parents=True, exist_ok=True)
    f.write_text(json.dumps(data, indent=2, ensure_ascii=False, default=str), encoding="utf-8")
    return f


def list_steps(project) -> list[dict]:
    root = Path(project) / DIR
    if not root.exists():
        return []
    out = []
    for d in sorted(p for p in root.iterdir() if p.is_dir()):
        meta = load_meta(project, d.name)
        rcpt = load_receipt(project, d.name)
        run_f = d / "run.py"
        sha = code_sha256(run_f) if run_f.exists() else ""
        out.append({
            "step": meta.get("step") or d.name,
            "slot": meta.get("slot") or "",
            "title": meta.get("title") or d.name,
            "modalities": meta.get("modalities") or [],
            "has_code": run_f.exists(),
            "code_sha256": sha,
            "smoke_ok": bool(rcpt.get("smoke_ok") and rcpt.get("code_sha256") == sha),
            "bench_ok": bool(rcpt.get("bench_ok") and rcpt.get("bench_sha256") == sha),
            "promoted_id": rcpt.get("promoted_id") or "",
            "last_run": rcpt.get("last_run"),
        })
    return out


def _docstring_nodes(tree: ast.AST) -> set[int]:
    ids = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node.body:
            first = node.body[0]
            if isinstance(first, ast.Expr) and isinstance(first.value, ast.Constant) and isinstance(first.value.value, str):
                ids.add(id(first.value))
    return ids


def _string_nodes_text(node: ast.AST) -> str | None:
    if isinstance(node, ast.Constant) and isinstance(node.value, str):
        return node.value
    if isinstance(node, ast.JoinedStr):
        parts = [v.value for v in node.values if isinstance(v, ast.Constant) and isinstance(v.value, str)]
        return "".join(parts)
    return None


def check_guardrails(step: str, slot: str | None = None, code: str | None = None,
                     require_slot: bool = False) -> list[str]:
    """Verify ad-hoc step obeys hard BioFlow guardrails."""
    errs = []
    if str(step).strip().lower() in FORBIDDEN_STEPS:
        errs.append(f"ad-hoc code is forbidden for condition DE step {step!r}; use a pseudobulk/sample-level card")
    slot_s = str(slot or "").strip()
    if slot_s in FORBIDDEN_SLOTS:
        errs.append(f"ad-hoc code is forbidden for slot {slot_s!r}; condition DE must use a verified card")
    elif (require_slot and not slot_s) or (slot_s and slot_s not in methods.SLOTS):
        errs.append(f"unknown or missing slot {slot!r}; choose from {sorted(methods.SLOTS)}")
    if code is not None:
        try:
            tree = ast.parse(code)
        except SyntaxError as e:
            errs.append(f"syntax error in run.py: {e}")
            return errs
        has_run = any(isinstance(n, ast.FunctionDef) and n.name == "run" for n in tree.body)
        if not has_run:
            errs.append("run.py must define top-level def run(adata, project=None, **params)")
        docs = _docstring_nodes(tree)
        for node in ast.walk(tree):
            txt = _string_nodes_text(node)
            if txt is not None and id(node) not in docs:
                norm = txt.replace("\\", "/").lower()
                for target in FORBIDDEN_WRITE_TARGETS:
                    if target.lower() in norm:
                        errs.append(f"ad-hoc code cannot reference or modify {target}")
                        break
    return errs


def _load_module(path: Path, name: str):
    import types
    mod = types.ModuleType(f"{name}_{code_sha256(path)[:8]}")
    mod.__file__ = str(path)
    exec(compile(path.read_text(encoding="utf-8"), str(path), "exec"), mod.__dict__)
    return mod


class _ToyAnnData:
    """Minimal AnnData-compatible container used only when anndata is not installed."""

    def __init__(self, X: np.ndarray, obs: pd.DataFrame, var: pd.DataFrame):
        self.X = X
        self.obs = obs
        self.var = var
        self.obs_names = obs.index
        self.var_names = var.index
        self.uns: dict = {}
        self.obsm: dict = {}
        self.layers: dict = {}

    @property
    def n_obs(self) -> int:
        return int(self.X.shape[0])

    @property
    def n_vars(self) -> int:
        return int(self.X.shape[1])

    def copy(self) -> "_ToyAnnData":
        out = _ToyAnnData(self.X.copy(), self.obs.copy(), self.var.copy())
        out.uns = dict(self.uns)
        out.obsm = {k: v.copy() for k, v in self.obsm.items()}
        out.layers = {k: v.copy() for k, v in self.layers.items()}
        return out


def _make_toy_input(modality: str | None = None, seed: int = 0):
    from . import toydata
    mod = (modality or "scRNA-seq").lower()
    if importlib.util.find_spec("anndata") is not None:
        if "spatial" in mod:
            return toydata.make_spatial(seed=seed)
        if "bulk" in mod:
            return toydata.make_bulk(seed=seed)
        if "prot" in mod:
            return toydata.make_proteomics(seed=seed)
        if "metab" in mod:
            return toydata.make_metabolomics(seed=seed)
        return toydata.make_sc(cells_per_sample=40, n_background=60, seed=seed)
    rng = np.random.default_rng(seed)
    X = rng.poisson(3.0, size=(24, 30)).astype(float)
    obs = pd.DataFrame({
        "sample": [f"S{i // 4}" for i in range(24)],
        "condition": ["Ctrl" if i < 12 else "Trt" for i in range(24)],
        "cell_type": ["Hepatocyte" if i % 2 == 0 else "Kupffer" for i in range(24)],
    }, index=[f"C{i}" for i in range(24)])
    var = pd.DataFrame(index=[f"G{j}" for j in range(30)])
    return _ToyAnnData(X, obs, var)


STARTER_RUN_PY = '''"""Temporary ad-hoc analysis step (unverified until benchmarked and promoted)."""
from __future__ import annotations

DEFAULTS = {}


def run(adata, project=None, **params):
    """Run ad-hoc step on adata and return adata."""
    return adata
'''

STARTER_BENCH_PY = '''"""Optional local benchmark cases for `bioflow adhoc test <project> <step> --bench`."""
from __future__ import annotations

# Define CASES = [{"case": "my_toy_case", "tier": "toy", "why": "...", "pass": {"metric": ">= 0.9"},
#                  "fn": lambda run_fn, workdir: {"metric": 1.0}}]
CASES = []
'''


def init(project, step: str, slot: str, modalities: list[str] | str, title: str = "",
         when_to_use: str = "", when_not_to_use: str = "", dataset: str | None = None,
         plan_attach: bool = True) -> Path:
    """Scaffold <project>/adhoc/<step>/run.py and optionally attach card: adhoc to plan.yaml."""
    if slot not in methods.SLOTS:
        raise ValueError(f"unknown slot {slot!r}; choose from {sorted(methods.SLOTS)}")
    errs = check_guardrails(step, slot)
    if errs:
        raise ValueError("; ".join(errs))

    project = Path(project)
    mods = [modalities] if isinstance(modalities, str) else list(modalities)
    sdir = step_dir(project, step)
    sdir.mkdir(parents=True, exist_ok=True)
    run_f = sdir / "run.py"
    if not run_f.exists():
        run_f.write_text(STARTER_RUN_PY, encoding="utf-8")
    bench_f = sdir / "bench_check.py"
    if not bench_f.exists():
        bench_f.write_text(STARTER_BENCH_PY, encoding="utf-8")

    meta = {
        "step": step,
        "slot": slot,
        "modalities": mods,
        "title": title or f"Ad-hoc {step}",
        "when_to_use": when_to_use or f"Temporary ad-hoc analysis for {step}.",
        "when_not_to_use": when_not_to_use or "Do not use for condition-level DE or unbenchmarked claims.",
        "created": _now(),
    }
    (sdir / "meta.yaml").write_text(yaml.safe_dump(meta, sort_keys=False, allow_unicode=True), encoding="utf-8")

    plan_f = project / "plan.yaml"
    if plan_attach and plan_f.exists():
        plan = yaml.safe_load(plan_f.read_text(encoding="utf-8")) or {}
        ds_list = plan.get("datasets") or []
        if dataset is not None:
            target = next((x for x in ds_list if x.get("id") == dataset), None)
        elif len(ds_list) <= 1:
            target = ds_list[0] if ds_list else None
        else:
            matches = [x for x in ds_list if x.get("modality") in mods]
            if len(matches) == 1:
                target = matches[0]
            else:
                raise ValueError("plan.yaml has multiple datasets; specify dataset= explicitly")
        if target is not None:
            steps = target.setdefault("steps", [])
            entry = {
                "step": step,
                "card": "adhoc",
                "slot": slot,
                "why": "no method card covers this step; temporary ad-hoc code (unverified)",
                "alternatives": [],
            }
            idx = next((i for i, st in enumerate(steps) if st.get("step") == step), None)
            if idx is None:
                steps.append(entry)
            else:
                steps[idx] = entry
            plan_f.write_text(yaml.safe_dump(plan, sort_keys=False, allow_unicode=True, width=100), encoding="utf-8")
            decisions.notify(
                project, f"{target['id']}:adhoc:{step}",
                f"Temporary ad-hoc code planned for {step}",
                "No method card covers this step; outputs will be marked temporary ad-hoc code (unverified).",
                dataset=target["id"], step=step,
            )
    return sdir


def smoke_test(project, step: str, modality: str | None = None, params: dict | None = None) -> dict:
    """Run the ad-hoc script on toydata first before touching real data."""
    project = Path(project)
    sdir = step_dir(project, step)
    run_f = sdir / "run.py"
    if not run_f.exists():
        raise FileNotFoundError(f"no ad-hoc script at {run_f}")
    meta = load_meta(project, step)
    code = run_f.read_text(encoding="utf-8")
    errs = check_guardrails(step, meta.get("slot"), code)
    if errs:
        raise ValueError("; ".join(errs))

    sha = code_sha256(run_f)
    mod_name = modality or ((meta.get("modalities") or ["scRNA-seq"])[0])
    rcpt = load_receipt(project, step)
    before_repo = _repo_guard_snapshot(ROOT)
    try:
        with tempfile.TemporaryDirectory(prefix="bioflow_adhoc_smoke_", ignore_cleanup_errors=True) as tmp:
            adata = _make_toy_input(mod_name)
            mod = _load_module(run_f, f"bioflow_adhoc_smoke_{_safe_step(step)}")
            used = {**getattr(mod, "DEFAULTS", {}), **(params or {})}
            out = mod.run(adata, project=Path(tmp), **used)
            if out is None:
                raise RuntimeError("run() returned None instead of an AnnData")
            after_repo = _repo_guard_snapshot(ROOT)
            if after_repo != before_repo:
                raise ValueError("ad-hoc code modified protected repo paths (rules.py / LESSONS.md / methods / inbox)")
        rcpt.update({"smoke_ok": True, "code_sha256": sha, "smoke_time": _now(), "error": ""})
        _save_receipt(project, step, rcpt)
        return {"ok": True, "code_sha256": sha, "error": ""}
    except Exception as exc:  # noqa: BLE001
        err = f"{type(exc).__name__}: {exc}"[:300]
        rcpt.update({"smoke_ok": False, "code_sha256": sha, "smoke_time": _now(), "error": err})
        _save_receipt(project, step, rcpt)
        return {"ok": False, "code_sha256": sha, "error": err}


def run(project, step: str, adata, dataset: str | None = None, smoke_first: bool = True, **params):
    """Execute <project>/adhoc/<step>/run.py under provenance, progress and notify tracking."""
    project = Path(project)
    sdir = step_dir(project, step)
    run_f = sdir / "run.py"
    if not run_f.exists():
        raise FileNotFoundError(f"no ad-hoc script at {run_f}")
    meta = load_meta(project, step)
    slot = meta.get("slot")
    code = run_f.read_text(encoding="utf-8")
    errs = check_guardrails(step, slot, code, require_slot=True)
    if errs:
        raise ValueError("; ".join(errs))

    if dataset is None and hasattr(adata, "uns"):
        dataset = adata.uns.get("dataset")
    ds_name = dataset or "dataset"
    decisions.notify(
        project, f"{ds_name}:adhoc:{step}",
        f"Ad-hoc temporary code used for {step}",
        f"Executed {DIR}/{_safe_step(step)}/run.py (unverified temporary code).",
        dataset=dataset, step=step,
    )

    sha = code_sha256(run_f)
    rcpt = load_receipt(project, step)
    if smoke_first and not (rcpt.get("smoke_ok") and rcpt.get("code_sha256") == sha):
        mod_hint = (meta.get("modalities") or [None])[0]
        sres = smoke_test(project, step, modality=mod_hint, params=params)
        if not sres["ok"]:
            raise RuntimeError(f"ad-hoc smoke test failed for {step}: {sres['error']}")
        rcpt = load_receipt(project, step)

    mod = _load_module(run_f, f"bioflow_adhoc_{_safe_step(step)}")
    mod_defaults = getattr(mod, "DEFAULTS", None)
    base_defaults = dict(mod_defaults) if isinstance(mod_defaults, dict) else methods.parameters({"_dir": sdir, "language": "python"})
    used_with_runtime = {**base_defaults, **params}
    used = provenance.unwrap_runtime_values(used_with_runtime)
    synth_card = {"id": f"adhoc:{step}", "slot": slot, "status": "adhoc_unverified", "_dir": sdir}
    sid = provenance.begin_step(project, synth_card, dataset, used_with_runtime)
    de_before = _de_table_snapshot(project)
    try:
        with output_group(dataset), provenance.dataset(dataset):
            out = mod.run(adata, project=project, **used)
        if out is None:
            raise RuntimeError(f"ad-hoc step {step!r} returned None instead of an AnnData")
        if _de_table_snapshot(project) != de_before:
            raise ValueError("ad-hoc code is forbidden from writing or modifying condition DE tables (de*.csv)")
    except Exception as exc:
        nb.record_method_run(project, synth_card, dataset, "failed", f"{type(exc).__name__}: {exc}"[:160])
        provenance.end_step(project, sid, "failed", f"{type(exc).__name__}: {exc}"[:300])
        raise

    shape_note = f"{out.n_obs:,} × {out.n_vars:,} · " if hasattr(out, "n_obs") else ""
    note = f"{shape_note}temporary ad-hoc code (unverified)"
    nb.record_method_run(project, synth_card, dataset, "done", note, auto_note=False, params=used_with_runtime)
    provenance.end_step(
        project, sid, "done", note,
        shape=[int(out.n_obs), int(out.n_vars)] if hasattr(out, "n_obs") else None,
    )
    rid = provenance.active_id(project) or ""
    rcpt.update({
        "last_run": {"run_id": rid, "dataset": dataset or "", "code_sha256": sha, "ok": True, "time": _now()},
    })
    _save_receipt(project, step, rcpt)
    return out


def verify_benchmark(project, step: str, benchmark_specs: list[dict] | None = None) -> dict:
    """Evaluate benchmark cases for an ad-hoc script; requires >= 1 toy case passing all rules."""
    project = Path(project)
    sdir = step_dir(project, step)
    run_f = sdir / "run.py"
    if not run_f.exists():
        raise FileNotFoundError(f"no ad-hoc script at {run_f}")
    meta = load_meta(project, step)
    code = run_f.read_text(encoding="utf-8")
    errs = check_guardrails(step, meta.get("slot"), code)
    if errs:
        raise ValueError("; ".join(errs))

    mod = _load_module(run_f, f"bioflow_adhoc_bench_{_safe_step(step)}")
    specs = list(benchmark_specs or [])
    if not specs and (sdir / "bench_check.py").exists():
        bmod = _load_module(sdir / "bench_check.py", f"bioflow_adhoc_bchk_{_safe_step(step)}")
        specs = list(getattr(bmod, "CASES", []) or [])
    if not specs:
        raise ValueError(f"no benchmark cases found for ad-hoc step {step!r} (define CASES in bench_check.py)")
    if not any(s.get("tier") == "toy" for s in specs):
        raise ValueError("benchmark requires at least one 'toy' case with known truth")

    sha = code_sha256(run_f)
    results = []
    with tempfile.TemporaryDirectory(prefix="bioflow_adhoc_bench_", ignore_cleanup_errors=True) as tmp:
        for spec in specs:
            name = spec.get("case", "unnamed")
            tier = spec.get("tier")
            if tier not in bench.TIERS:
                raise ValueError(f"unknown benchmark tier {tier!r}")
            rules_map = spec.get("pass") or {}
            if not rules_map:
                raise ValueError(f"benchmark case {name!r} needs pass rules")
            for m, rule in rules_map.items():
                bench.parse_rule(rule)

            fn = spec.get("fn")
            try:
                if not callable(fn):
                    raise ValueError(f"benchmark case {name!r} must provide a callable fn(run_fn, workdir) testing mod.run")
                vals = fn(mod.run, Path(tmp))
                metrics = {}
                case_ok = True
                for m, rule in rules_map.items():
                    v = vals.get(m)
                    good = bench.holds(v, rule)
                    case_ok &= good
                    metrics[m] = {"value": None if v is None else round(float(v), 4), "rule": str(rule), "ok": good}
                results.append({"case": name, "tier": tier, "why": spec.get("why", ""), "metrics": metrics,
                                "ok": bool(case_ok), "error": ""})
            except Exception as exc:  # noqa: BLE001
                results.append({"case": name, "tier": tier, "why": spec.get("why", ""), "metrics": {},
                                "ok": False, "error": f"{type(exc).__name__}: {exc}"[:300]})

    all_ok = bool(results) and all(r["ok"] for r in results)
    rcpt = load_receipt(project, step)
    rcpt.update({"bench_ok": all_ok, "bench_sha256": sha, "bench_cases": results, "bench_time": _now()})
    _save_receipt(project, step, rcpt)
    return {"ok": all_ok, "cases": results, "code_sha256": sha}


def promote(project, step: str, card_id: str | None = None, why: str = "", citation: str = "",
            doi: str = "", pmid: str = "", repo: str = "", benchmark_specs: list[dict] | None = None,
            by: str = "agent", root: Path = ROOT) -> Path:
    """Promote a passing, benchmarked ad-hoc script into learn/inbox/<card_id>/ as status: draft."""
    import shutil

    project = Path(project)
    sdir = step_dir(project, step)
    run_f = sdir / "run.py"
    if not run_f.exists():
        raise FileNotFoundError(f"no ad-hoc script at {run_f}")
    meta = load_meta(project, step)
    slot = meta.get("slot") or ""
    code = run_f.read_text(encoding="utf-8")
    errs = check_guardrails(step, slot, code, require_slot=True)
    if errs:
        raise ValueError("; ".join(errs))

    sha = code_sha256(run_f)
    rcpt = load_receipt(project, step)
    last_run = rcpt.get("last_run") or {}
    if not last_run.get("ok") or last_run.get("code_sha256") != sha:
        raise ValueError("ad-hoc script must run cleanly on the current code before promotion")

    if not (rcpt.get("bench_ok") and rcpt.get("bench_sha256") == sha):
        bres = verify_benchmark(project, step, benchmark_specs=benchmark_specs)
        if not bres["ok"]:
            failed = [c["case"] for c in bres["cases"] if not c["ok"]]
            raise ValueError(f"ad-hoc benchmark failed ({', '.join(failed)}); cannot promote")
        rcpt = load_receipt(project, step)

    specs_source = list(benchmark_specs or [])
    if not specs_source and (sdir / "bench_check.py").exists():
        bmod = _load_module(sdir / "bench_check.py", f"bioflow_adhoc_bchk_{_safe_step(step)}")
        specs_source = list(getattr(bmod, "CASES", []) or [])

    cid = card_id or re.sub(r"[^a-z0-9]+", "_", step.lower()).strip("_")
    bench_decl = []
    local_specs = []
    for s in specs_source:
        spec_meta = {
            "case": s.get("case"), "tier": s.get("tier"), "why": s.get("why", ""), "pass": dict(s.get("pass") or {}),
        }
        local_specs.append(spec_meta)
        if s.get("case") in bench_cases.REGISTRY:
            bench_decl.append(spec_meta)

    reqs = meta.get("requires") if isinstance(meta.get("requires"), dict) else {}
    reqs = {"obs": list(reqs.get("obs") or ["sample"]), "packages": list(reqs.get("packages") or []),
            **{k: v for k, v in reqs.items() if k not in ("obs", "packages")}}
    pitfalls = list(meta.get("pitfalls") or [])
    if "Promoted from project ad-hoc script; add a tests/ toy-data test before marking verified." not in pitfalls:
        pitfalls.append("Promoted from project ad-hoc script; add a tests/ toy-data test before marking verified.")

    card = {
        "id": cid,
        "title": meta.get("title") or f"Promoted {cid}",
        "slot": slot,
        "modalities": meta.get("modalities") or ["scRNA-seq"],
        "status": "draft",  # AGENTS.md hard rule: verified requires a toy-data test in tests/
        "default": False,
        "language": "python",
        # project code; set kind/package before review (official/wrapper if it calls the method's own package)
        "implementation": meta.get("implementation") or {"kind": "generic"},
        "when_to_use": meta.get("when_to_use") or f"Use for {step}.",
        "when_not_to_use": meta.get("when_not_to_use") or "Do not use outside tested conditions.",
        "requires": reqs,
        "inputs": list(meta.get("inputs") or ["AnnData"]),
        "outputs": list(meta.get("outputs") or ["Updated AnnData / results/tables"]),
        "pitfalls": pitfalls,
        "source": {
            "citation": citation or f"Promoted from ad-hoc step {step} in {project.name}",
            "doi": doi,
            "pmid": pmid,
            "repo": repo or "https://github.com/foldenpaper/bioflow",
        },
        "benchmark": bench_decl,
    }
    ev_id = f"adhoc:{project.name}:{step}:{last_run.get('run_id') or 'run'}"
    inbox_dir = learn.propose_card(
        card,
        found_by="bioflow.adhoc",
        evidence=[ev_id],
        why=why or f"Promoted from ad-hoc script ({step}) after passing smoke and toy benchmarks.",
        run_py=code,
        by=by,
        root=root,
    )
    if (sdir / "bench_check.py").exists():
        shutil.copy2(sdir / "bench_check.py", inbox_dir / "bench_check.py")
    card_f = inbox_dir / "card.yaml"
    stored = yaml.safe_load(card_f.read_text(encoding="utf-8"))
    stored.setdefault("review", {})["benchmark_receipt"] = {
        "code_sha256": rcpt.get("bench_sha256") or sha,
        "bench_time": rcpt.get("bench_time") or _now(),
        "cases": rcpt.get("bench_cases") or local_specs,
        "local_specs": local_specs,
    }
    card_f.write_text(yaml.safe_dump(stored, sort_keys=False, allow_unicode=True, width=100), encoding="utf-8")
    rcpt["promoted_id"] = cid
    _save_receipt(project, step, rcpt)
    return inbox_dir
