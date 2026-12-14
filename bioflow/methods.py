"""Method cards: methods/<id>/card.yaml (metadata) + methods/<id>/run.py (code).

run.py exposes run(adata, project=None, **params) -> AnnData. Before it is called,
the card's structured `requires` is checked against the AnnData.
"""
from __future__ import annotations

import importlib.util
from contextlib import contextmanager
import re
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parent.parent
CARDS = ROOT / "methods"
CARD_CODE = ("run.py", "run.R", "official.R")
CARD_FILES = (*CARD_CODE, "verify.yaml")

SLOTS = {
    "01_qc_preprocessing": "QC, ambient RNA, doublets, normalization",
    "02_integration": "Batch correction and data integration",
    "03_annotation": "Clustering and cell type annotation",
    "04_differential": "Condition-level differential expression and composition",
    "05_cell_communication": "Ligand-receptor and cell-cell communication",
    "06_spatial_domain": "Spatial domains and niches",
    "07_spatial_deconvolution": "Mapping cell types onto spots",
    "08_trajectory": "Trajectory, pseudotime, RNA velocity",
    "09_figures": "Publication figures and statistical visual summaries",
    # steps shared by every omics layer (the modality is in each card's `modalities`)
    "11_enrichment": "Gene set enrichment, pathway and transcription-factor activity",
    "12_composition": "Cell-type composition of bulk samples (deconvolution)",
    "13_targets": "Candidate target ranking from combined evidence (hypotheses, not validation)",
    "14_survival": "Clinical survival, time-to-event, and prognostic modeling",
    "15_spatial_genes": "Spatially variable genes",
    "16_subtyping": "Molecular subtypes: consensus clustering and template prediction",
    "17_phenotype_link": "Linking bulk phenotypes or outcomes to single-cell subpopulations",
    "18_multigroup": "Three-group designs (control / model / drug): rescue, rank-rank overlap, expression patterns",
    "19_network": "Protein-protein interaction networks and hub genes",
    "23_multiomics": "Multi-omics and multimodal integration",
    "24_docking": "Molecular docking and structure-based screening",
}
STATUSES = {
    "draft": "idea only, no code",
    "contract": "run.py written against the real API, not yet run here",
    "verified": "passes a toy-data test in tests/ (see receipts)",
}
REQUIRED = ["id", "title", "slot", "modalities", "status", "language", "when_to_use",
            "when_not_to_use", "requires", "inputs", "outputs", "source"]
# implementation.kind: whose code produces the numbers. The report's methods text depends on it.
IMPLEMENTATIONS = {
    "official": "calls the method's own package (Python package or binary)",
    "wrapper": "calls the method's own R package through Rscript",
    "port": "a third-party package that re-implements the method (e.g. InMoose for edgeR)",
    "reimplementation": "BioFlow's own code written from the paper; not the authors' package",
    "generic": "standard statistics with no single owning package",
}
_IMPORT_NAMES = {
    "pyyaml": "yaml",
    "scikit-learn": "sklearn",
    "scikit-image": "skimage",
    "scikit-misc": "skmisc",
    "scvi-tools": "scvi",
    "python-docx": "docx",
    "pybanksy": "banksy",
}


def available_cpus() -> int:
    """CPU cores this process may use: the affinity mask, capped by a cgroup v2 quota (containers, Colab)."""
    import os
    try:
        n = len(os.sched_getaffinity(0))
    except (AttributeError, OSError):
        n = os.cpu_count() or 1
    try:
        quota, period = Path("/sys/fs/cgroup/cpu.max").read_text().split()[:2]
        if quota != "max":
            n = min(n, max(1, int(int(quota) // int(period))))
    except (OSError, ValueError):
        pass
    return max(1, n)


def default_n_cpus(requested: int | None = None, *, n_features: int | None = None, cap: int | None = None) -> int:
    """Worker count for multi-core steps: `requested`, else BIOFLOW_N_CPUS, else every available core but one
    (all of them on machines with <= 4). Tiny inputs (n_features < 300) stay on one core: forking workers costs
    more than it saves there. `cap` limits the automatic choice only."""
    import os
    if requested is not None and int(requested) >= 1:
        return int(requested)
    from . import provenance
    env = (os.environ.get("BIOFLOW_N_CPUS") or "").strip()
    if env.isdigit() and int(env) >= 1:
        resolved, src = int(env), "env:BIOFLOW_N_CPUS"
    elif n_features is not None and int(n_features) < 300:
        resolved, src = 1, "data:small_input_single_core"
    else:
        n = available_cpus()
        n = n - 1 if n > 4 else n
        resolved, src = max(1, min(n, int(cap)) if cap else n), "host_cpu_auto"
    if provenance.has_active_step():
        provenance.note_runtime_param("n_cpus", resolved, source=src)
    return resolved


def detect_accelerator() -> str:
    """Return active accelerator kind: 'cuda', 'tpu', 'mps', or 'cpu'."""
    import os
    override = (os.environ.get("BIOFLOW_ACCELERATOR") or "").strip().lower()
    if override in {"cuda", "tpu", "mps", "cpu"}:
        return override
    if (
        os.environ.get("COLAB_TPU_ADDR")
        or os.environ.get("TPU_NAME")
        or (os.environ.get("PJRT_DEVICE") or "").upper() == "TPU"
        or Path("/dev/accel0").exists()
    ):
        return "tpu"
    if importlib.util.find_spec("torch") is not None:
        try:
            import torch
            if torch.cuda.is_available():
                return "cuda"
            if getattr(torch.backends, "mps", None) and torch.backends.mps.is_available():
                return "mps"
        except Exception:
            pass
    if Path("/dev/nvidia0").exists():
        return "cuda"
    return "cpu"


def tpu_xla_ready() -> bool:
    """True when running on a TPU host with PyTorch/XLA (`torch_xla`) importable."""
    return detect_accelerator() == "tpu" and importlib.util.find_spec("torch_xla") is not None


def check_packages(card: dict) -> list[str]:
    """Return missing Python packages declared in card['requires']['packages']."""
    if card.get("language") == "r":
        return check_r(card)
    pkgs = (card.get("requires") or {}).get("packages") or []
    missing = []
    for pkg in pkgs:
        base = str(pkg).split("[", 1)[0].split(">", 1)[0].split("<", 1)[0].split("=", 1)[0].strip()
        if not base or base.startswith("UNVERIFIED"):
            continue
        mod_name = _IMPORT_NAMES.get(base.lower(), base.replace("-", "_"))
        if importlib.util.find_spec(mod_name) is None:
            missing.append(base)
    return [f"missing package(s): {', '.join(missing)}"] if missing else []


# card id -> folder that stands in for methods/<id>/ (a challenger in the arena, bioflow.arena)
_OVERRIDES: dict[str, Path] = {}


def _read_card(d: Path) -> dict:
    c = yaml.safe_load((d / "card.yaml").read_text(encoding="utf-8"))
    c["_dir"] = d
    return c


def load_cards() -> list[dict]:
    cards = []
    for f in sorted(CARDS.glob("*/card.yaml")):
        c = _read_card(f.parent)
        if c.get("id") in _OVERRIDES:
            c = _read_card(_OVERRIDES[c["id"]])
        cards.append(c)
    return cards


@contextmanager
def override(card_id: str, card_dir):
    """Within the block, `get(card_id)` and `run(card_id, ...)` use the card in `card_dir` instead of
    methods/<id>/ (used to run a challenger version through the same benchmark cases)."""
    prev = _OVERRIDES.get(card_id)
    _OVERRIDES[card_id] = Path(card_dir)
    try:
        yield _read_card(Path(card_dir))
    finally:
        if prev is None:
            _OVERRIDES.pop(card_id, None)
        else:
            _OVERRIDES[card_id] = prev


def version(card: dict) -> int:
    """A card's version number (cards without the field are version 1)."""
    try:
        return max(1, int(card.get("version") or 1))
    except (TypeError, ValueError):
        return 1


def parameters(card: dict) -> dict:
    """The card's parameters and defaults: run.py DEFAULTS (or def run keyword defaults), read via AST
    without importing the card, or `defaults` in card.yaml for an R card."""
    import ast
    if card.get("language") == "r":
        return dict(card.get("defaults") or {})
    f = card["_dir"] / "run.py"
    if not f.exists():
        return {}
    tree = ast.parse(f.read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.Assign) and any(getattr(t, "id", None) == "DEFAULTS" for t in node.targets):
            try:
                if isinstance(node.value, ast.Call) and getattr(node.value.func, "id", "") == "dict":
                    return {k.arg: ast.literal_eval(k.value) for k in node.value.keywords if k.arg}
                return dict(ast.literal_eval(node.value))
            except (ValueError, SyntaxError):
                return {}
    for node in tree.body:
        if isinstance(node, ast.FunctionDef) and node.name == "run":
            out = {}
            pos_args = node.args.args
            pos_defs = node.args.defaults
            offset = len(pos_args) - len(pos_defs)
            for idx, default_node in enumerate(pos_defs):
                arg_pos = offset + idx
                arg_name = pos_args[arg_pos].arg
                if arg_pos < 2 and arg_name in ("adata", "project"):
                    continue
                try:
                    out[arg_name] = ast.literal_eval(default_node)
                except (ValueError, SyntaxError):
                    continue
            for kw_arg, default_node in zip(node.args.kwonlyargs, node.args.kw_defaults):
                if default_node is not None and kw_arg.arg not in ("adata", "project"):
                    try:
                        out[kw_arg.arg] = ast.literal_eval(default_node)
                    except (ValueError, SyntaxError):
                        continue
            return out
    return {}


def index_markdown() -> str:
    """methods/INDEX.md: one line per card, so an agent picks a card without opening every card.yaml."""
    lines = ["# Method card index", "",
             "Generated by `python -m bioflow methods --index`; do not edit by hand. `*` = default for its slot.",
             "A slot is a big card (one analysis step); its cards are the small cards. A card with `parts` runs "
             "several analyses that a plan can switch one by one (`parts: {id: false}` in the step's params).",
             "Implementation: " + "; ".join(f"`{k}` {v}" for k, v in IMPLEMENTATIONS.items()) + ".", ""]
    cards = load_cards()
    for slot, desc in SLOTS.items():
        rows = sorted((c for c in cards if c["slot"] == slot), key=lambda c: (not c.get("default"), c["id"]))
        if not rows:
            continue
        lines += [f"## {slot}: {desc}", "", "| card | status | implementation | modalities | title |",
                  "| --- | --- | --- | --- | --- |"]
        for c in rows:
            impl = c.get("implementation") or {}
            kind = impl.get("kind", "?") + (f" ({impl['package']})" if impl.get("package") else "")
            title = c["title"] + (" (parts: " + ", ".join(x["id"] for x in parts(c)) + ")" if parts(c) else "")
            lines.append(f"| {'*' if c.get('default') else ''}`{c['id']}` | {c['status']} | {kind} | "
                         f"{', '.join(c.get('modalities') or [])} | {title} |")
        lines.append("")
    return "\n".join(lines)


# Analysis skills are packed by omics (skills/omics_*.md): each holds its big cards (slots) and their small
# cards. The card list inside each skill is generated from card.yaml between these markers by
# `python -m bioflow methods --index`, so a new or changed card reaches its skill without hand edits.
OMICS_SKILLS = {
    "bulk": {"file": "omics_bulk.md", "modalities": {"bulk", "bulk RNA-seq"}},
    "single-cell": {"file": "omics_single_cell.md", "modalities": {"scRNA-seq", "snRNA-seq"}},
    "spatial": {"file": "omics_spatial.md", "modalities": {"spatial"}},
    "proteomics-metabolomics": {"file": "omics_prot_metab.md", "modalities": {"proteomics", "metabolomics"}},
    "multiomics": {"file": "omics_multiomics.md", "modalities": {"multiomics"}},
}
JOINT_SLOTS = ("23_multiomics", "24_docking")
CARDS_START = "<!-- cards: generated by `python -m bioflow methods --index` from card.yaml; do not edit by hand -->"
CARDS_END = "<!-- /cards -->"


def _first_sentence(text: str, limit: int = 160) -> str:
    t = " ".join(str(text or "").split())
    m = re.search(r"(?<=[.;])\s", t)
    t = t[:m.start()] if m else t
    return t if len(t) <= limit else t[:limit - 1].rstrip() + "…"


def skill_cards_markdown(skill: str) -> str:
    """The big card -> small card list of one omics skill."""
    want = OMICS_SKILLS[skill]["modalities"]
    cards = [c for c in load_cards()
             if (c["slot"] in JOINT_SLOTS) == (skill == "multiomics")
             and (skill == "multiomics" or want & set(c.get("modalities") or []))]
    lines = [CARDS_START, "", "`*` = default card of its big card; status: verified (benchmarked) > contract > draft. "
             "Full card: `python -m bioflow plan cards` or `methods/<id>/card.yaml`.", ""]
    for slot, desc in SLOTS.items():
        rows = sorted((c for c in cards if c["slot"] == slot), key=lambda c: (not c.get("default"), c["id"]))
        if not rows:
            continue
        lines += [f"**{slot}**: {desc}", ""]
        for c in rows:
            kind = (c.get("implementation") or {}).get("kind", "?")
            ps = parts(c)
            lines.append(f"- {'*' if c.get('default') else ''}`{c['id']}` ({c['status']}, {kind}): {c['title']}."
                         + (f" Use when: {_first_sentence(c.get('when_to_use'))}" if c.get("when_to_use") else "")
                         + (" Parts: " + ", ".join(x["id"] + ("" if x["default"] or x["required"] else " (off)")
                                                   for x in ps) + "." if ps else ""))
        lines.append("")
    return "\n".join(lines + [CARDS_END])


def sync_skill_cards(skills_dir: Path | None = None, write: bool = True) -> list[Path]:
    """Refresh the generated card list in every omics skill; returns the files that were (or would be) changed."""
    skills_dir = skills_dir or ROOT / "skills"
    changed = []
    for key, meta in OMICS_SKILLS.items():
        f = skills_dir / meta["file"]
        if not f.exists():
            continue
        text = f.read_text(encoding="utf-8")
        a, b = text.find(CARDS_START), text.find(CARDS_END)
        if a < 0 or b < 0:
            continue
        new = text[:a] + skill_cards_markdown(key) + text[b + len(CARDS_END):]
        if new != text:
            changed.append(f)
            if write:
                f.write_text(new, encoding="utf-8")
    return changed


def parts(card: dict) -> list[dict]:
    """The card's small cards: [{'id', 'title', 'default', 'required'}] (empty when the card has none)."""
    return [{"id": str(x["id"]), "title": x.get("title", x["id"]), "default": bool(x.get("default", True)),
             "required": bool(x.get("required", False)), "r_packages": list(x.get("r_packages") or [])}
            for x in (card.get("parts") or [])]


def parts_enabled(card: dict, chosen=None) -> list[str]:
    """Ids of the parts that run. `chosen` (a step's `parts` parameter in plan.yaml) is either a list of ids
    (exactly those, plus the required ones) or a mapping id -> true/false over the defaults. Unknown ids raise."""
    ps = parts(card)
    known = {x["id"] for x in ps}
    on = {x["id"] for x in ps if x["default"] or x["required"]}
    if chosen is not None:
        ids = set(chosen) if not isinstance(chosen, dict) else set(chosen)
        bad = sorted(ids - known)
        if bad:
            raise ValueError(f"{card['id']}: unknown part(s) {', '.join(bad)}; parts are {', '.join(sorted(known))}")
        if isinstance(chosen, dict):
            on = (on | {k for k, v in chosen.items() if v}) - {k for k, v in chosen.items() if not v}
        else:
            on = set(chosen)
        on |= {x["id"] for x in ps if x["required"]}
    return [x["id"] for x in ps if x["id"] in on]


def get(card_id: str) -> dict:
    if not isinstance(card_id, str) or not re.fullmatch(r"[A-Za-z0-9_][A-Za-z0-9_.-]*", card_id):
        raise KeyError(f"invalid method card {card_id!r}")
    folder = _OVERRIDES.get(card_id, CARDS / card_id)
    if not (folder / "card.yaml").is_file():
        raise KeyError(f"no method card {card_id!r}")
    card = _read_card(folder)
    if card.get("id") != card_id:
        raise ValueError(f"{folder}: expected method card {card_id!r}")
    return card


def validate(card: dict) -> list[str]:
    errs = [f"missing field: {k}" for k in REQUIRED if k not in card]
    if card.get("slot") not in SLOTS:
        errs.append(f"unknown slot: {card.get('slot')}")
    status = card.get("status")
    if status not in STATUSES:
        errs.append(f"unknown status: {status}")
    impl = card.get("implementation") or {}
    if status != "draft" and impl.get("kind") not in IMPLEMENTATIONS:
        errs.append(f"implementation.kind must be one of {', '.join(IMPLEMENTATIONS)}")
    elif impl.get("kind") in ("official", "wrapper", "port", "reimplementation") and not impl.get("package"):
        errs.append(f"implementation.kind {impl['kind']} needs implementation.package")
    seen = set()
    for x in card.get("parts") or []:
        if not isinstance(x, dict) or not x.get("id") or not x.get("title"):
            errs.append("each part needs an id and a title")
            continue
        if x["id"] in seen:
            errs.append(f"duplicate part id: {x['id']}")
        seen.add(x["id"])
        if x.get("required") and x.get("default") is False:
            errs.append(f"part {x['id']} is required, so it cannot be off by default")
    if card.get("tunable"):
        d0 = card.get("_dir")
        code_f = d0 / "run.py" if d0 is not None else None
        if code_f is not None and code_f.exists():
            from .notebook import _read_defaults
            defaults, _ = _read_defaults(code_f.read_text(encoding="utf-8"))
            for t in card["tunable"]:
                if not isinstance(t, dict) or t.get("param") not in defaults:
                    errs.append(f"tunable {t.get('param') if isinstance(t, dict) else t!r} is not a run.py default")
    src = card.get("source") or {}
    if not (src.get("doi") or src.get("pmid") or src.get("repo")):
        errs.append("source needs a doi, pmid or repo")
    d = card.get("_dir")
    if d is not None:
        if d.name != card.get("id"):
            errs.append("folder name must equal id")
        runner = d / ("run.R" if card.get("language") == "r" else "run.py")
        if status in ("contract", "verified") and not runner.exists():
            errs.append(f"status {status} needs {runner.name}")
    if status == "verified" and not (card.get("receipts") or {}).get("test"):
        errs.append("verified cards need receipts.test")
    if card.get("benchmark"):
        from . import bench
        errs += bench.check_card(card)
        if card.get("default") and d is not None and bench.summary(card)["grade"] == "fail":
            errs.append("default card failed its latest benchmark: " + ", ".join(bench.summary(card)["failed"]))
    return errs


def check_all() -> dict[str, list[str]]:
    cards = load_cards()
    problems = {c.get("id", str(c["_dir"])): validate(c) for c in cards}
    ids = [c.get("id") for c in cards]
    for dup in {i for i in ids if ids.count(i) > 1}:
        problems.setdefault(dup, []).append("duplicate id")
    return {k: v for k, v in problems.items() if v}


def search(modality: str | None = None, slot: str | None = None, keyword: str | None = None,
           status: str | None = None) -> list[dict]:
    out = []
    for c in load_cards():
        if modality and modality not in c["modalities"]:
            continue
        if slot and c["slot"] != slot:
            continue
        if status and c["status"] != status:
            continue
        if keyword and keyword.lower() not in yaml.safe_dump({k: v for k, v in c.items()
                                                              if k != "_dir"}).lower():
            continue
        out.append(c)
    return sorted(out, key=lambda c: (c["slot"], not c.get("default", False), c["id"]))


def _sample_values(X, limit: int = 100000) -> np.ndarray:
    data = X.data if hasattr(X, "data") and not isinstance(X, np.ndarray) else np.asarray(X)
    return np.asarray(data, dtype=float).ravel()[:limit]


def _is_integer_counts(X) -> bool:
    sample = _sample_values(X)
    return sample.size > 0 and np.all(np.isfinite(sample)) and np.all(sample >= 0) and np.allclose(sample, np.round(sample))


def check_requires(card: dict, adata, params: dict | None = None, *, check_env: bool = False) -> list[str]:
    """Return unmet requirements of a card for this AnnData (empty list = OK)."""
    r = card.get("requires") or {}
    params = params or {}
    missing = []
    if r.get("raw_counts") and not _is_integer_counts(adata.X):
        missing.append(".X must hold raw integer counts")
    norm = r.get("normalized")
    if norm and hasattr(adata, "X"):
        sample = _sample_values(adata.X)
        if sample.size > 0:
            if not np.isfinite(sample).all():
                missing.append(".X contains non-finite values")
            elif norm == "log1p_1e4":
                uns_logged = isinstance(getattr(adata, "uns", None), dict) and "log1p" in adata.uns
                if np.any(sample < -1e-6):
                    missing.append(".X must hold non-negative log1p_1e4 normalized values")
                elif not uns_logged and (float(sample.max()) > 25.0 or (_is_integer_counts(adata.X) and float(sample.max()) >= 10.0)):
                    missing.append(".X must be log1p_1e4 normalized (got raw integer counts or unnormalized scale)")
    for layer in r.get("layers", []):
        if layer not in adata.layers:
            missing.append(f"layers['{layer}'] missing")
    aliases = {"cell_type": "group_key"}  # cards that group by any label take group_key
    for key in r.get("obs", []):
        col = params.get(f"{key}_key", params.get(aliases.get(key, ""), key))
        if col not in adata.obs:
            missing.append(f"obs['{col}'] missing")
    for key in r.get("obsm", []):
        if key not in adata.obsm:
            missing.append(f"obsm['{key}'] missing")
    n = r.get("min_reps_per_group", 0)
    if n:
        s, c = params.get("sample_key", "sample"), params.get("condition_key", "condition")
        if s in adata.obs and c in adata.obs:
            reps = adata.obs.groupby(c, observed=True)[s].nunique()
            if params.get("treated") is not None and params.get("reference") is not None:
                reps = reps.loc[reps.index.astype(str).isin([str(params["treated"]), str(params["reference"])])]
            low = reps[reps < n]
            if len(low):
                missing.append(f"needs >= {n} biological replicates per group; got {low.to_dict()}")
    if r.get("min_samples") and "sample" in adata.obs and adata.obs["sample"].nunique() < r["min_samples"]:
        missing.append(f"needs >= {r['min_samples']} samples")
    if check_env:
        gpu_req = r.get("gpu")
        accel = detect_accelerator()
        if gpu_req == "cuda" and accel != "cuda":
            missing.append(f"needs a CUDA GPU runtime (detected {accel})")
        elif gpu_req in (True, "cuda_or_tpu"):
            if accel == "tpu" and not tpu_xla_ready():
                missing.append("TPU detected without torch_xla (install scvi-tools[tpu] or use a CUDA GPU)")
            elif accel not in ("cuda", "tpu"):
                missing.append(f"needs a GPU or TPU accelerator (detected {accel})")
        missing.extend(check_packages(card))
    return missing


def plan_install_spec(plan_doc: dict | None, *, accel: str | None = None) -> dict:
    """Compute minimal pyproject extras and standalone packages required by an approved plan.yaml."""
    accel = accel or detect_accelerator()
    if not isinstance(plan_doc, dict) or not plan_doc.get("datasets"):
        return {"extras": ["sc", "spatial", "multiomics", "paper"], "packages": []}
    extras = {"sc", "paper"}
    packages: list[str] = []
    from .execution import resolved_steps
    used_cards: set[str] = set()
    for ds in plan_doc.get("datasets") or []:
        rec = ds.get("recipe") or ""
        if rec == "spatial_condition" or ds.get("modality") == "spatial":
            extras.add("spatial")
        if rec == "omics_condition" or ds.get("modality") in ("proteomics", "metabolomics"):
            extras.add("multiomics")
        used_cards.update(card for _, card, _ in resolved_steps(ds) if card and card != "adhoc")
    for st in ((plan_doc.get("joint") or {}).get("steps") or []):
        if st.get("card"):
            used_cards.add(str(st["card"]))
            extras.add("multiomics")
    extra_group_pkgs = {"liana", "celltypist", "harmonypy", "scvi-tools", "cell2location", "enrichmap"}
    covered_by_groups = {
        "scanpy", "anndata", "igraph", "leidenalg", "scikit-misc", "scikit-image", "decoupler", "pydeseq2",
        "squidpy", "statsmodels", "scikit-learn", "h5py", "pyarrow", "python-docx", "openpyxl",
        "scipy", "pandas", "numpy", "matplotlib", "pyyaml", "requests", "filelock",
    }
    for cid in sorted(used_cards):
        try:
            card = get(cid)
        except KeyError:
            continue
        if card.get("language") == "r":
            continue
        for raw_pkg in ((card.get("requires") or {}).get("packages") or []):
            pkg = str(raw_pkg).strip()
            base = pkg.split("[", 1)[0].split(">", 1)[0].split("<", 1)[0].split("=", 1)[0].strip()
            if not base or base.startswith("UNVERIFIED") or base in covered_by_groups:
                continue
            if base == "banksy":
                packages.append("pybanksy")
            elif base == "scvi-tools" and accel == "tpu":
                packages.append("scvi-tools[tpu]")
            elif base in extra_group_pkgs or base not in covered_by_groups:
                packages.append(pkg)
    if any(ds.get("modality") in ("bulk", "bulk RNA-seq") for ds in (plan_doc.get("datasets") or [])):
        extras.add("multiomics")
    return {"extras": sorted(extras), "packages": list(dict.fromkeys(packages))}


def colab_install_command(repo: str, plan_doc: dict | None = None, *, accel: str | None = None) -> str:
    """Build fast Colab install shell command preferring `uv pip install --system` and plan-scoped extras."""
    import shlex
    spec = plan_install_spec(plan_doc, accel=accel)
    ext = ",".join(spec["extras"])
    target = f"{repo}[{ext}]" if ext else repo
    targets = " ".join(shlex.quote(x) for x in [target, *spec["packages"]])
    return (
        "pip freeze | grep -iE '^(pandas|numpy)==' > /tmp/colab_pins.txt; "
        f"if command -v uv >/dev/null 2>&1; then "
        f"uv pip install --system -q -e {targets} -c /tmp/colab_pins.txt; "
        f"else pip -q install -e {targets} -c /tmp/colab_pins.txt; fi"
    )


def require_contrast(adata, condition_key: str, treated, reference) -> tuple[str, str]:
    """Validate explicit two-group contrast levels against adata.obs[condition_key]."""
    if condition_key not in adata.obs:
        raise ValueError(f"obs['{condition_key}'] missing")
    levels = sorted(adata.obs[condition_key].astype(str).unique())
    if treated is None or reference is None or not str(treated).strip() or not str(reference).strip():
        raise ValueError(
            f"treated and reference are required for contrast on obs['{condition_key}'] "
            f"(available levels: {levels})"
        )
    t, r = str(treated), str(reference)
    if t == r:
        raise ValueError(f"treated and reference must differ (both {t!r})")
    missing = [x for x in (t, r) if x not in levels]
    if missing:
        raise ValueError(
            f"contrast level(s) {missing} not found in obs['{condition_key}'] "
            f"(available levels: {levels})"
        )
    return t, r


def run(card_id: str, adata, project=None, force: bool = False, dataset: str | None = None,
        note: str | None = None, **params):
    """Check requirements, then call methods/<id>/run.py::run.

    With a project, the step is recorded in <project>/progress.md (the project notebook):
    `dataset` names the row (default: adata.uns['dataset'], or the only dataset in
    datasets.yaml); `note` is an optional remark. When `dataset` is given (or set in
    adata.uns), tables and plot data go to results/tables/<dataset>/ and
    results/figures/plot_data/<dataset>/.
    """
    card = get(card_id)
    if dataset is None and hasattr(adata, "uns"):
        dataset = adata.uns.get("dataset")
    if card["status"] == "draft":
        raise RuntimeError(f"{card_id} is a draft card without code")
    from . import notebook, provenance
    from .project import output_group
    raw_params = provenance.unwrap_runtime_values(params)
    missing = check_requires(card, adata, raw_params)
    if missing and not force:
        raise ValueError(f"{card_id} requirements not met: " + "; ".join(missing))
    is_r = card.get("language") == "r"
    if is_r:
        missing_r = check_r(card)
        if missing_r:
            raise RuntimeError(f"{card_id}: " + "; ".join(missing_r))
        mod = None
        base_defaults = dict(card.get("defaults") or {})
    else:
        spec = importlib.util.spec_from_file_location(f"bioflow_method_{card_id}", card["_dir"] / "run.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        mod_defaults = getattr(mod, "DEFAULTS", None)
        base_defaults = dict(mod_defaults) if isinstance(mod_defaults, dict) else parameters(card)
    used_with_runtime = {**base_defaults, **params}  # exact thresholds + runtime wrappers
    used = provenance.unwrap_runtime_values(used_with_runtime)
    sid = provenance.begin_step(project, card, dataset, used_with_runtime) if project is not None else None
    from .verify_official import guard  # paradigm checks + trace of the official calls (methods/<id>/verify.yaml)
    official = guard(card, adata, used)
    try:
        with output_group(dataset), provenance.dataset(dataset), official:
            out = run_r(card, adata, project=project, **used) if is_r else mod.run(adata, project=project, **raw_params)
        official.post(out)
    except Exception as e:
        notebook.record_method_run(
            project, card, dataset, "failed",
            provenance.safe_text(f"{type(e).__name__}: {e}", 160),
        )
        if project is not None:
            provenance.end_step(
                project, sid, "failed",
                provenance.safe_text(f"{type(e).__name__}: {e}", 300),
            )
        raise
    auto = note is None
    if auto and hasattr(out, "n_obs"):
        note = f"{out.n_obs:,} × {out.n_vars:,}"
    notebook.record_method_run(project, card, dataset, "done", note or "", auto_note=auto, params=used_with_runtime)
    if project is not None:  # every table and plot-data file this step wrote, with its checksum
        from .envinspect import describe_step  # what the step returned, for the notebook's 环境 pane
        provenance.end_step(project, sid, "done", note or "",
                            shape=[int(out.n_obs), int(out.n_vars)] if hasattr(out, "n_obs") else None,
                            obj=describe_step(out), official=official.record)
    return out


# ---------------------------------------------------------------- R cards (language: r)
R_RUNNER = Path(__file__).with_name("r_runner.R")


def rscript_bin() -> str | None:
    import os
    import shutil
    return os.environ.get("BIOFLOW_RSCRIPT") or shutil.which("Rscript")


def check_r(card: dict) -> list[str]:
    """Rscript on PATH and the card's R packages (requires.r_packages) plus Matrix and jsonlite."""
    import subprocess
    exe = rscript_bin()
    if not exe:
        return ["Rscript not found: install R (Colab: !apt-get -qq install r-base-core r-cran-matrix r-cran-jsonlite)"]
    if not (card["_dir"] / "run.R").exists():
        return [f"{card['id']} has no run.R"]
    pkgs = ["Matrix", "jsonlite", *((card.get("requires") or {}).get("r_packages") or [])]
    expr = "cat(Filter(function(p) !requireNamespace(p, quietly=TRUE), c(%s)), sep='\\n')" % \
        ",".join(f"'{p}'" for p in pkgs)
    r = subprocess.run([exe, "--vanilla", "-e", expr], capture_output=True, text=True, timeout=120)
    miss = [x for x in r.stdout.split() if x]
    return [f"R packages missing: {', '.join(miss)}"] if miss else []


def run_r(card: dict, adata, project=None, timeout: int = 0, **params):
    """Run a card's run.R through bioflow/r_runner.R: AnnData -> X.mtx/obs.csv/var.csv/params.json -> R ->
    tables (results/tables/[<dataset>/]<name>.csv), new obs columns, uns[<card id>]. Returns the AnnData."""
    import json
    import subprocess
    import tempfile

    import pandas as pd
    import scipy.io
    import scipy.sparse as sp

    from .project import table_path
    layer = params.pop("layer", None) or (card.get("requires") or {}).get("layer")
    X = adata.layers[layer] if layer else adata.X
    with tempfile.TemporaryDirectory(prefix=f"bioflow_r_{card['id']}_") as tmp:
        w = Path(tmp)
        scipy.io.mmwrite(str(w / "X.mtx"), sp.csr_matrix(X))
        adata.obs.to_csv(w / "obs.csv")
        pd.DataFrame(index=adata.var_names).assign(**{c: adata.var[c] for c in adata.var.columns}).to_csv(w / "var.csv")
        (w / "params.json").write_text(json.dumps(params, default=str), encoding="utf-8")
        r = subprocess.run([rscript_bin(), "--vanilla", str(R_RUNNER), str(card["_dir"] / "run.R"), str(w)],
                           capture_output=True, text=True, timeout=timeout or None)
        if r.returncode:
            from . import provenance
            raise RuntimeError(f"{card['id']} run.R failed:\n" + provenance.safe_text(r.stderr or r.stdout)[-1500:])
        out = w / "out"
        if project is not None:
            for f in sorted((out / "tables").glob("*.csv")):
                pd.read_csv(f).to_csv(table_path(project, f.stem), index=False)
        tabs = {f.stem: pd.read_csv(f) for f in sorted((out / "tables").glob("*.csv"))}
        if (out / "obs.csv").exists():
            new = pd.read_csv(out / "obs.csv", index_col=0)
            new.index = new.index.astype(str)
            for c in new.columns:
                adata.obs[c] = new[c].reindex(adata.obs_names.astype(str)).to_numpy()
        uns = json.loads((out / "uns.json").read_text(encoding="utf-8")) if (out / "uns.json").exists() else {}
        keep_obs = uns.pop("_keep_obs", None) if isinstance(uns, dict) else None
        if keep_obs is not None:
            keep_set = set(map(str, keep_obs))
            adata = adata[adata.obs_names.astype(str).isin(keep_set)].copy()
        rv = (out / "r_version.txt").read_text().strip() if (out / "r_version.txt").exists() else ""
    adata.uns[card["id"]] = {**uns, "tables": {k: v for k, v in tabs.items()}, "r_version": rv}
    return adata
