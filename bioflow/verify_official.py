"""bioflow verify-official: does a method card use the official package, the official way?

Three gates, driven by methods/<id>/verify.yaml (a card without one is listed as "not declared"):

1. static     Reads run.py (Python AST) and the R files it calls. Every function the card declares under
              `calls` must be called; hand-rolled statistics (p values from a distribution, BH by hand,
              linear models by hand, scipy tests, in-house helpers such as bioflow.enrich.bh) are errors
              unless listed under `allow` with a reason. Follows bioflow helpers one level deep.
2. paradigm   Runs the card on small toy data (and on every real run, through methods.run) with checks on its
              inputs and outputs: raw integer counts for count models, explicit contrast, replicates, padj
              equal to BH over the tested features, lfcShrink present for ranking, filterByExpr applied ...
              The declared official functions are traced while the card runs (Python wrappers, R trace()),
              so the run record says which official functions were really called, with package versions.
3. reference  Runs the card on the dataset of the package's own vignette (pasilla, airway, fgsea example
              data) and runs the vignette code itself in R on the same input; the two must agree within the
              tolerances in verify.yaml.

CLI: python -m bioflow verify-official [cards] [--gate static,paradigm,reference] [--strict] [--json]
"""
from __future__ import annotations

import ast
import contextlib
import contextvars
import json
import os
import re
from dataclasses import asdict, dataclass, field
from pathlib import Path

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parent.parent
PKG = Path(__file__).resolve().parent
SPEC_FILE = "verify.yaml"


# ---------------------------------------------------------------- results
@dataclass
class Finding:
    gate: str              # static | paradigm | reference
    level: str             # error | warn | ok | allowed | skipped | known (recorded disagreement, see known_issue)
    check: str
    message: str
    where: str = ""

    def line(self) -> str:
        w = f" [{self.where}]" if self.where else ""
        return f"  {self.level.upper():8s} {self.gate}/{self.check}: {self.message}{w}"


@dataclass
class CardReport:
    card: str
    findings: list[Finding] = field(default_factory=list)
    called: dict = field(default_factory=dict)
    versions: dict = field(default_factory=dict)

    def add(self, *f: Finding) -> None:
        self.findings.extend(f)

    @property
    def errors(self) -> list[Finding]:
        return [f for f in self.findings if f.level == "error"]

    @property
    def skipped(self) -> list[Finding]:
        return [f for f in self.findings if f.level == "skipped"]

    def ok(self, strict: bool = False) -> bool:
        return not self.errors and not (strict and self.skipped)


class ParadigmError(ValueError):
    """A card was used against its package's documented paradigm (e.g. DESeq2 on normalized values)."""


# ---------------------------------------------------------------- spec
def spec_path(card_id: str) -> Path:
    return ROOT / "methods" / card_id / SPEC_FILE


def load_spec(card_id: str) -> dict | None:
    p = spec_path(card_id)
    if not p.exists():
        return None
    return yaml.safe_load(p.read_text(encoding="utf-8")) or {}


def declared_cards() -> list[str]:
    return sorted(p.parent.name for p in (ROOT / "methods").glob(f"*/{SPEC_FILE}"))


def coverage() -> dict:
    from . import methods
    cards = [c["id"] for c in methods.load_cards()]
    have = set(declared_cards())
    return {"declared": [c for c in cards if c in have], "not_declared": [c for c in cards if c not in have]}


def _alternatives(item) -> list[str]:
    """'a | b' -> [a, b]. An item may be {call: ..., when: <param>}: required only when that param is true."""
    if isinstance(item, dict):
        item = item.get("call", "")
    return [x.strip() for x in str(item).split("|") if x.strip()]


def _label(item) -> str:
    return str(item.get("call", "")) if isinstance(item, dict) else str(item)


# ---------------------------------------------------------------- static gate: Python
_PY_HANDROLLED = [
    (r"^scipy\.stats\.(ttest_\w+|mannwhitneyu|wilcoxon|ranksums|kruskal|f_oneway|chi2_contingency|"
     r"fisher_exact|binomtest|ks_2samp)$", "statistical test called directly from scipy"),
    (r"^scipy\.stats\.(t|norm|f|chi2|nbinom|poisson|hypergeom|binom|gamma)\.(sf|cdf|logsf|logcdf|pmf|logpmf)$",
     "p value computed by hand from a distribution"),
    (r"^scipy\.special\.(polygamma|digamma|gammaln|betaln|psi)$", "likelihood / empirical-Bayes maths by hand"),
    (r"^(numpy|scipy)\.linalg\.(lstsq|pinv|inv|solve)$", "linear model fitted by hand"),
    (r"^numpy\.(minimum|maximum|fmin|fmax)\.accumulate$", "cumulative min/max (FDR adjustment by hand)"),
    (r"^statsmodels\..*\.(multipletests|fdrcorrection)$", "multiple-testing correction outside the method's package"),
    (r"^statsmodels\..*\.(OLS|GLM|WLS)$", "model fitted with statsmodels instead of the method's package"),
]
_STAT_NAME = re.compile(r"(^|_)(bh|fdr|benjamini|p_?adjust|qvalue|ebayes|moderated|trigamma|wald|"
                        r"dispersion|negbin|nb_fit|glm_fit|lrt)($|_)", re.I)


def _dotted(node) -> str | None:
    parts = []
    while isinstance(node, ast.Attribute):
        parts.append(node.attr)
        node = node.value
    if isinstance(node, ast.Name):
        parts.append(node.id)
        return ".".join(reversed(parts))
    if isinstance(node, ast.Call):  # e.g. DeseqStats(...).summary()
        inner = _dotted(node.func)
        parts.append(f"{inner}()" if inner else "?")
        return ".".join(reversed(parts))
    return None


class _PyFile:
    """Imports and resolved calls of one Python file."""

    def __init__(self, path: Path):
        self.path = path
        self.src = path.read_text(encoding="utf-8")
        self.tree = ast.parse(self.src)
        self.alias: dict[str, str] = {}
        modname = self._module_name()
        for node in ast.walk(self.tree):
            if isinstance(node, ast.Import):
                for a in node.names:
                    self.alias[a.asname or a.name.split(".")[0]] = a.name if a.asname else a.name.split(".")[0]
            elif isinstance(node, ast.ImportFrom):
                mod = node.module or ""
                if node.level and modname:  # relative import inside bioflow/
                    base = modname.split(".")[: -node.level]
                    mod = ".".join([*base, mod] if mod else base)
                for a in node.names:
                    self.alias[a.asname or a.name] = f"{mod}.{a.name}" if mod else a.name
        self.funcs = {n.name: n for n in ast.walk(self.tree) if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}

    def _module_name(self) -> str | None:
        try:
            rel = self.path.resolve().relative_to(PKG.parent)
        except ValueError:
            return None
        return ".".join(rel.with_suffix("").parts) if rel.parts[0] == "bioflow" else None

    def resolve(self, dotted: str) -> str:
        head, _, rest = dotted.partition(".")
        if head in self.alias:
            full = self.alias[head]
            return f"{full}.{rest}" if rest else full
        if head in self.funcs:
            mod = self._module_name()
            return f"{mod}.{dotted}" if mod else f"<local>.{dotted}"
        return f"?.{dotted}" if rest else dotted

    def calls(self, node=None) -> list[tuple[str, int]]:
        out = []
        for n in ast.walk(node or self.tree):
            if isinstance(n, ast.Call):
                d = _dotted(n.func)
                if d:
                    out.append((self.resolve(d), n.lineno))
        return out

    def strings(self, node=None) -> set[str]:
        return {n.value for n in ast.walk(node or self.tree) if isinstance(n, ast.Constant) and isinstance(n.value, str)}


def _bioflow_function(dotted: str):
    """bioflow.mod.func -> (_PyFile, FunctionDef) or None."""
    parts = dotted.split(".")
    if len(parts) < 3 or parts[0] != "bioflow":
        return None
    f = PKG.joinpath(*parts[1:-1]).with_suffix(".py")
    if not f.exists():
        return None
    pf = _PyFile(f)
    fn = pf.funcs.get(parts[-1])
    return (pf, fn) if fn is not None else None


def _match_call(spec_item: str, resolved: str) -> bool:
    if resolved == spec_item or resolved.endswith("." + spec_item):
        return True
    # a method on an object: spec "pkg.mod.Class.method" matches "?.x.method" / "x().method"
    parts = spec_item.split(".")
    if len(parts) >= 2 and parts[-2][:1].isupper():
        return resolved.split(".")[-1] == parts[-1] and (resolved.startswith("?.") or "()" in resolved)
    return False


def _allowed(allow: list[dict], resolved: str, label: str) -> str | None:
    for a in allow or []:
        m = str(a.get("match", ""))
        if m and (re.search(m, resolved) or m == label):
            return str(a.get("reason") or "allowed")
    return None


def _scan_handrolled(pf: _PyFile, node, allow, where_prefix: str, depth: int, seen: set,
                     via=()) -> list[Finding]:
    out = []
    for resolved, line in pf.calls(node):
        where = f"{where_prefix}{pf.path.name}:{line}"
        label = None
        for pat, lab in _PY_HANDROLLED:
            if re.match(pat, resolved):
                label = lab
                break
        if label is None and resolved.startswith("bioflow.") and resolved not in via \
                and _STAT_NAME.search(resolved.split(".")[-1]):
            label = "in-house statistics helper"
        if label:
            why = _allowed(allow, resolved, label)
            out.append(Finding("static", "allowed" if why else "error", "handrolled",
                               f"{resolved}: {label}" + (f" (allowed: {why})" if why else ""), where))
            if why:
                continue
        if depth > 0 and resolved.startswith("bioflow.") and resolved not in seen:
            seen.add(resolved)
            hit = _bioflow_function(resolved)
            if hit:
                sub_pf, fn = hit
                if fn.name in ("call", "run_script", "matrix", "require", "missing"):  # rcall plumbing
                    continue
                out += _scan_handrolled(sub_pf, fn, allow, f"{where_prefix}{resolved} -> ", depth - 1, seen, via)
    return out


# ---------------------------------------------------------------- static gate: R
_R_HANDROLLED = [
    (r"^(pt|pnorm|pchisq|pf|pbinom|phyper|pnbinom|ppois)$", "p value computed by hand from a distribution"),
    (r"^(lm\.fit|qr\.solve|solve|lsfit)$", "linear model fitted by hand"),
    (r"^(cummin|cummax)$", "cumulative min/max (FDR adjustment by hand)"),
]
_R_KEYWORDS = {"if", "for", "while", "function", "return", "switch", "repeat", "c", "list", "names", "setNames",
               "library", "require", "requireNamespace", "suppressPackageStartupMessages", "suppressMessages"}


def _r_clean(src: str) -> str:
    # one left-to-right pass, so an apostrophe in a comment (the authors' package) does not open a string
    pat = r'"(?:\\.|[^"\\])*"' + r"|'(?:\\.|[^'\\])*'" + r"|#[^\n]*"
    return re.sub(pat, lambda m: "" if m.group(0).startswith("#") else '""', src)


def r_calls(src: str) -> dict:
    s = _r_clean(src)
    loaded = set(re.findall(r"\b(?:library|require|requireNamespace)\s*\(\s*([A-Za-z][\w.]*)", s))
    ns = {(m.group(1), m.group(2)) for m in re.finditer(r"([A-Za-z][\w.]*):::?([A-Za-z.][\w.]*)\s*\(", s)}
    bare = {m.group(1) for m in re.finditer(r"(?<![\w.:$@])([A-Za-z.][\w.]*)\s*\(", s)} - _R_KEYWORDS
    # functions handed over as arguments (results(dds, filterFun = ihw), sapply(x, FUN = f)) count as called
    for m in re.finditer(r"\b\w*(?:Fun|FUN)\s*=\s*(?:([A-Za-z][\w.]*)::)?([A-Za-z.][\w.]*)\b(?!\s*\()", s):
        (ns.add((m.group(1), m.group(2))) if m.group(1) else bare.add(m.group(2)))
    loaded |= {p for p, _ in ns}
    return {"loaded": loaded, "ns": ns, "bare": bare}


def _r_has(rc: dict, item: str) -> bool:
    pkg, _, fn = item.partition("::")
    if not fn:
        return item in rc["bare"]
    return (pkg, fn) in rc["ns"] or (fn in rc["bare"] and pkg in rc["loaded"])


# ---------------------------------------------------------------- static gate
def static_check(card_id: str, spec: dict | None = None, card: dict | None = None) -> list[Finding]:
    from . import methods
    spec = spec if spec is not None else load_spec(card_id)
    if spec is None:
        return [Finding("static", "skipped", "declared", f"no {SPEC_FILE}: nothing declared to check")]
    card = card or methods.get(card_id)
    d = card["_dir"]
    out: list[Finding] = []
    calls = spec.get("calls") or {}
    allow = spec.get("allow") or []

    run_py = d / "run.py"
    pf = _PyFile(run_py) if run_py.exists() else None
    py_calls = pf.calls() if pf else []

    # Python calls the card declares
    for item in calls.get("python") or []:
        alts = _alternatives(item)
        hit = [(r, ln) for r, ln in py_calls for a in alts if _match_call(a, r)]
        if not hit and pf:  # also look one level into bioflow helpers the card calls
            for r, _ in py_calls:
                h = _bioflow_function(r) if r.startswith("bioflow.") else None
                if h and any(_match_call(a, rr) for rr, _ in h[0].calls(h[1]) for a in alts):
                    hit = [(r, 0)]
                    break
        out.append(Finding("static", "ok" if hit else "error", "declared_call",
                           f"{_label(item)} " + ("called" if hit else "is declared but run.py never calls it"),
                           f"run.py:{hit[0][1]}" if hit and hit[0][1] else ""))

    # R files: which ones, and does run.py reach them
    r_files = spec.get("r_files")
    if r_files is None:
        r_files = ["official.R"] if (d / "official.R").exists() else []
    r_found: dict = {"loaded": set(), "ns": set(), "bare": set()}
    for rf in r_files:
        p = (d / rf) if not rf.startswith("bioflow/") else ROOT / rf
        if not p.exists():
            out.append(Finding("static", "error", "r_file", f"{rf} declared but missing"))
            continue
        rc = r_calls(p.read_text(encoding="utf-8"))
        for k in r_found:
            r_found[k] |= rc[k]
        reached = False
        if pf:
            if rf == "official.R":
                reached = any(r.endswith("rcall.call") for r, _ in py_calls)
            via = spec.get("via") or []
            for v in via:
                h = _bioflow_function(v)
                if h and Path(rf).name in h[0].strings(h[1]) and any(_match_call(v, r) for r, _ in py_calls):
                    reached = True
        out.append(Finding("static", "ok" if reached else "error", "r_reached",
                           f"{rf} " + ("is run by run.py" if reached else "is never run by run.py")))
        for fn in sorted(rc["bare"] | {f for _, f in rc["ns"]}):
            for pat, lab in _R_HANDROLLED:
                if re.match(pat, fn):
                    why = _allowed(allow, fn, lab)
                    out.append(Finding("static", "allowed" if why else "error", "handrolled",
                                       f"{fn}(): {lab}" + (f" (allowed: {why})" if why else ""), rf))
    for item in calls.get("r") or []:
        alts = _alternatives(item)
        hit = any(_r_has(r_found, a) for a in alts)
        out.append(Finding("static", "ok" if hit else "error", "declared_call",
                           f"{_label(item)} " + ("called" if hit else "is declared but no R file calls it")))
    # R packages the card calls must be in requires.r_packages (so check_r / Colab install them)
    need = {a.partition("::")[0] for item in calls.get("r") or [] for a in _alternatives(item) if "::" in a}
    need -= {"base", "stats", "utils", "methods"}
    have = set((card.get("requires") or {}).get("r_packages") or [])
    have |= {pk for part in card.get("parts") or [] for pk in (part.get("r_packages") or [])}  # optional small cards
    for pkg in sorted(need - have):
        out.append(Finding("static", "error", "requires", f"R package {pkg} is called but not in requires.r_packages"))

    # hand-rolled statistics in run.py and the bioflow helpers it calls
    if pf:
        out += _scan_handrolled(pf, pf.tree, allow, "", depth=2, seen=set(), via=tuple(spec.get("via") or ()))
        for name, fn in pf.funcs.items():
            if _STAT_NAME.search(name):
                why = _allowed(allow, f"<local>.{name}", "in-house statistic defined in run.py")
                out.append(Finding("static", "allowed" if why else "error", "handrolled",
                                   f"run.py defines {name}(): in-house statistic" + (f" (allowed: {why})" if why else ""),
                                   f"run.py:{fn.lineno}"))
    # de-duplicate (same helper reached twice)
    uniq, seen = [], set()
    for f in out:
        k = (f.level, f.check, f.message, f.where)
        if k not in seen:
            seen.add(k)
            uniq.append(f)
    return uniq


# ---------------------------------------------------------------- runtime tracing
_R_TRACE: contextvars.ContextVar = contextvars.ContextVar("bioflow_r_trace", default=None)


def r_trace_names() -> list[str] | None:
    """Names rcall should trace in R (pkg::fn), or None when nothing is being verified."""
    st = _R_TRACE.get()
    return st["names"] if st else None


def r_trace_record(called, versions: dict | None = None) -> None:
    st = _R_TRACE.get()
    if st is not None:
        st["called"].update(called or [])
        st["versions"].update(versions or {})


@contextlib.contextmanager
def trace_calls(spec: dict):
    """Record which declared official functions really run (Python: temporary wrappers; R: trace())."""
    import functools
    import importlib
    calls = (spec or {}).get("calls") or {}
    called: set[str] = set()
    versions: dict = {}
    patched = []
    for item in calls.get("python") or []:
        for name in _alternatives(item):
            parts = name.split(".")
            for i in range(len(parts) - 1, 0, -1):
                try:
                    obj = importlib.import_module(".".join(parts[:i]))
                except Exception:  # noqa: BLE001
                    continue
                try:
                    owner = obj
                    for a in parts[i:-1]:
                        owner = getattr(owner, a)
                    attr = parts[-1]
                    target = getattr(owner, attr)
                except AttributeError:
                    break
                if isinstance(target, type):  # a class: trace its constructor
                    owner, attr, target = target, "__init__", target.__init__
                if not callable(target) or isinstance(owner, type) and isinstance(owner.__dict__.get(attr), (staticmethod, classmethod)):
                    break

                def wrap(f, label=name):
                    @functools.wraps(f)
                    def w(*a, **k):
                        called.add(label)
                        return f(*a, **k)
                    return w
                orig = owner.__dict__.get(attr, target) if isinstance(owner, type) else target
                setattr(owner, attr, wrap(target))
                patched.append((owner, attr, orig))
                try:
                    from importlib import metadata
                    versions[parts[0]] = metadata.version(parts[0])
                except Exception:  # noqa: BLE001
                    pass
                break
    r_names = [a for item in calls.get("r") or [] for a in _alternatives(item) if "::" in a]
    state = {"names": r_names, "called": set(), "versions": {}}
    tok = _R_TRACE.set(state if r_names else None)
    rec = {"called": called, "versions": versions, "r": state}
    try:
        yield rec
    finally:
        _R_TRACE.reset(tok)
        for owner, attr, orig in reversed(patched):
            setattr(owner, attr, orig)
        called |= state["called"]
        versions.update(state["versions"])


def _when(cond: str, params: dict | None, uns=None) -> bool:
    """'shrink_lfc' (truthy), 'deseq2_backend=r' or 'bulk_qc.parts~mito'; several, space-separated, must all hold. Looked up in the
    card's parameters, then in the output's uns (where a card records what it resolved, e.g. its backend)."""
    params = params or {}
    for part in str(cond).split():
        if "~" in part:  # 'bulk_qc.parts~rpca_outlier': value listed under that path of the output's uns
            path, _, val = part.partition("~")
            node = uns
            for k in path.split("."):
                node = node.get(k) if hasattr(node, "get") else None
            if node is None or val not in [str(x) for x in node]:
                return False
            continue
        key, eq, val = part.partition("=")
        have = params.get(key) if key in params else (uns.get(key) if uns is not None and key in uns else None)
        if eq:
            if str(have) != val:
                return False
        elif key in params or (uns is not None and key in uns):
            if not have:
                return False
    return True


def _not_called(spec: dict, called: set[str], params: dict | None = None, uns=None) -> list[str]:
    calls = (spec or {}).get("calls") or {}
    miss = []
    for lang in ("python", "r"):
        for item in calls.get(lang) or []:
            if isinstance(item, dict) and item.get("when") and not _when(item["when"], params, uns):
                continue  # switched off by the card's own parameter (the paradigm checks say so)
            alts = _alternatives(item)
            if lang == "r" and not any("::" in a for a in alts):
                continue  # base R functions are not traced
            if not any(a in called for a in alts):
                miss.append(_label(item))
    return miss


# ---------------------------------------------------------------- paradigm checks
def _matrix(adata, layer=None):
    M = adata.layers[layer] if layer and layer in adata.layers else adata.X
    M = M.toarray() if hasattr(M, "toarray") else np.asarray(M)
    return np.asarray(M, dtype=float)


def _counts_matrix(adata):
    return _matrix(adata, "counts" if "counts" in adata.layers else None)


def _pc_raw_integer_counts(card, adata, p):
    X = _counts_matrix(adata)
    fin = X[np.isfinite(X)]
    if fin.size and (fin.min() < 0 or not np.allclose(fin, np.round(fin))):
        return [("error", "count models (DESeq2/edgeR) need raw integer counts; got negative or non-integer "
                          "values (normalized, TPM/FPKM or log data?)")]
    lib = X.sum(axis=1)
    if X.shape[0] > 2 and lib.min() > 0 and (lib.max() - lib.min()) / lib.mean() < 1e-3:
        return [("error", "every sample has the same library size: the counts look scaled/normalized, not raw")]
    if fin.size and fin.max() < 50:
        return [("warn", f"max count is {fin.max():.0f}: very shallow, or not counts")]
    return []


def _pc_log_scale_values(card, adata, p):
    X = _matrix(adata)
    fin = X[np.isfinite(X)]
    if not fin.size:
        return [("error", "no finite values")]
    if np.allclose(fin, np.round(fin)) and fin.min() >= 0 and fin.max() > 1000:
        return [("error", "values look like raw counts: limma's moderated t needs log-scale values "
                          "(use bulk_deseq2 / bulk_edger_qlf, or voom)")]
    if fin.max() > 100:
        return [("warn", f"max value {fin.max():.0f}: not on a log2 scale?")]
    return []


def _pc_residual_df(card, adata, p):
    """Samples minus model coefficients. With <= 3 residual df, R DESeq2 estimates the dispersion prior variance
    by simulation (estimateDispersionsPriorVar) while PyDESeq2 0.7 always uses the trigamma formula, so standard
    errors differ by ~10 % (airway ~ cell + dex: 4 % of calls differ; bioflow verify-official reference)."""
    ck, sk = p.get("condition_key", "condition"), p.get("sample_key", "sample")
    if ck not in adata.obs or not p.get("treated"):
        return []
    from . import rcall
    if p.get("backend", "auto") == "r" or (p.get("backend", "auto") == "auto" and not rcall.missing(["DESeq2"])):
        return []  # R DESeq2 itself runs
    obs = adata.obs[adata.obs[ck].astype(str).isin([str(p["treated"]), str(p["reference"])])]
    if sk in obs:
        obs = obs.drop_duplicates(sk)
    n_coef = 2 + sum(max(obs[c].astype(str).nunique() - 1, 0) for c in (p.get("covariates") or ()) if c in obs)
    rdf = len(obs) - n_coef
    if rdf <= 3:
        return [("warn", f"{rdf} residual df ({len(obs)} samples, {n_coef} coefficients): PyDESeq2 and R DESeq2 "
                         "shrink dispersions differently here; cross-check with R DESeq2 or edgeR")]
    return []


def _pc_explicit_contrast(card, adata, p):
    if not p.get("treated") or not p.get("reference"):
        return [("error", "no explicit treated/reference contrast")]
    return []


def _pc_replicates(card, adata, p):
    ck, sk = p.get("condition_key", "condition"), p.get("sample_key", "sample")
    if ck not in adata.obs or not p.get("treated"):
        return []
    obs = adata.obs
    if sk in obs:
        obs = obs.drop_duplicates(sk)
    n = obs[ck].astype(str).value_counts()
    out = []
    for g in (p.get("treated"), p.get("reference")):
        k = int(n.get(str(g), 0))
        if k < 2:
            out.append(("error", f"{g}: {k} biological replicate(s); a condition test needs >= 2"))
        elif k < 3:
            out.append(("warn", f"{g}: only {k} biological replicates (exploratory)"))
    return out


def _de_table(adata, key):
    import pandas as pd
    t = adata.uns.get(key)
    return t if isinstance(t, pd.DataFrame) else None


def _pc_de_table(card, out, p, key):
    t = _de_table(out, key)
    if t is None:
        return [("error", f"no DE table in uns['{key}']")]
    res = []
    for c in ("gene", "log2FoldChange", "pvalue", "padj"):
        if c not in t:
            res.append(("error", f"DE table lacks column {c}"))
    if res:
        return res
    pv, pa = t["pvalue"].to_numpy(dtype=float), t["padj"].to_numpy(dtype=float)
    ok = np.isfinite(pv)
    if ((pv[ok] < 0) | (pv[ok] > 1)).any():
        res.append(("error", "p values outside [0, 1]"))
    if (np.isfinite(pa) & ~ok).any():
        res.append(("error", "padj given for features without a p value"))
    both = ok & np.isfinite(pa)
    if (pa[both] < pv[both] - 1e-12).any() and "padj_bh" not in t:  # IHW weights above 1 can push padj under p
        res.append(("error", "padj smaller than the p value"))
    return res


def _pc_padj_bh(card, out, p, key):
    """padj must be Benjamini-Hochberg over the tested features (what DESeq2 results / edgeR topTags /
    limma topTable report). DESeq2's independent filtering sets padj NA for low-count genes: then only the
    genes with a padj are the tested family."""
    from scipy.stats import false_discovery_control
    t = _de_table(out, key)
    if t is None or "padj" not in t:
        return []
    col = "padj_bh" if "padj_bh" in t else "padj"  # IHW (bulk_deseq2 part ihw) keeps plain BH in padj_bh
    pv, pa = t["pvalue"].to_numpy(dtype=float), t[col].to_numpy(dtype=float)
    fam = np.isfinite(pv) & np.isfinite(pa)
    if fam.sum() < 2:
        return []
    exp = false_discovery_control(pv[fam], method="bh")
    if np.max(np.abs(exp - pa[fam])) > 1e-6:
        return [("error", f"padj is not BH over the {int(fam.sum())} tested features "
                          f"(max diff {np.max(np.abs(exp - pa[fam])):.2g})")]
    return []


def _pc_shrunk_lfc(card, out, p, key):
    if not p.get("shrink_lfc", True):
        return [("warn", "lfcShrink switched off: rank and plot genes on shrunken LFC (DESeq2 vignette)")]
    t = _de_table(out, key)
    if t is not None and "log2FC_shrunk" not in t:
        return [("warn", "no shrunken LFC column (log2FC_shrunk): lfcShrink failed; do not rank on raw LFC")]
    return []


def _pc_filter_by_expr(card, out, p, key):
    if p.get("filter") is False:
        return [("warn", "filterByExpr switched off (edgeR guide: filter before estimateDisp)")]
    info = out.uns.get("edger") or out.uns.get("limma_voom") or out.uns.get("wilcoxon") or {}
    if info.get("n_filtered") is None:
        return [("error", "edgeR did not report how many genes filterByExpr removed")]
    return []


def _pc_ranking_input(card, adata, p):
    import pandas as pd
    key = p.get("de_key", "bulk_de")
    obj = adata.uns.get(key)
    tabs = obj.values() if isinstance(obj, dict) else [obj]
    out = []
    stat = str(p.get("stat", "stat"))
    if stat in ("pvalue", "padj"):
        out.append(("error", f"ranking on {stat}: GSEA needs a signed statistic (Wald/t/F with sign)"))
    for t in tabs:
        if not isinstance(t, pd.DataFrame) or stat not in t:
            continue
        s = t[stat].to_numpy(dtype=float)
        s = s[np.isfinite(s)]
        if s.size and (s >= 0).all():
            out.append(("error", f"'{stat}' has no negative values: GSEA needs a signed ranking"))
        if "padj" in t and len(t) > 50 and (t["padj"] < 0.05).mean() > 0.9:
            out.append(("error", "the ranked list holds almost only significant genes: rank ALL tested genes"))
        if 0 < s.size < 5000:
            out.append(("warn", f"{s.size} ranked features (< 5,000): genome-wide gene sets are poorly covered"))
    return out


def _pc_samples_kept(card, out, p, n_in):
    if out.n_obs != n_in:
        return [("error", f"QC dropped samples ({n_in} -> {out.n_obs}); flag them, the user decides")]
    return []


PRE = {"raw_integer_counts": _pc_raw_integer_counts, "log_scale_values": _pc_log_scale_values,
       "explicit_contrast": _pc_explicit_contrast, "replicates": _pc_replicates, "residual_df": _pc_residual_df,
       "signed_full_ranking": _pc_ranking_input}
POST = {"de_table": _pc_de_table, "padj_bh_of_tested": _pc_padj_bh, "shrunk_lfc": _pc_shrunk_lfc,
        "filter_by_expr": _pc_filter_by_expr}


def paradigm_ids() -> list[str]:
    return sorted([*PRE, *POST, "samples_kept", "official_calls_ran"])


class Guard:
    """Wraps one methods.run call: paradigm checks on its input and output, and traces the official calls.

    Error-level violations raise ParadigmError once the card returns (an error the card raises itself wins) (BIOFLOW_PARADIGM=warn downgrades them to warnings,
    BIOFLOW_PARADIGM=off skips the checks; tracing and the record stay)."""

    def __init__(self, card: dict, adata, params: dict):
        self.card, self.adata, self.params = card, adata, params
        self.spec = load_spec(card["id"]) or {}
        self.mode = os.environ.get("BIOFLOW_PARADIGM", "error").lower()
        self.findings: list[Finding] = []
        self._cm = None
        self.rec = None
        self.n_in = getattr(adata, "n_obs", None)

    @property
    def active(self) -> bool:
        return bool(self.spec)

    def _emit(self, check, items, where):
        for level, msg in items:
            self.findings.append(Finding("paradigm", level, check, msg, where))

    def _raise(self):
        errs = [f for f in self.findings if f.level == "error"]
        if errs and self.mode == "error":
            raise ParadigmError(f"{self.card['id']}: " + "; ".join(f"{f.check}: {f.message}" for f in errs)
                                + " (bioflow verify-official; BIOFLOW_PARADIGM=warn to continue anyway)")
        if errs or any(f.level == "warn" for f in self.findings):
            import warnings
            for f in self.findings:
                if f.level in ("error", "warn"):
                    warnings.warn(f"{self.card['id']} paradigm {f.check}: {f.message}", stacklevel=3)

    def __enter__(self):
        if not self.active:
            return self
        if self.mode != "off" and self.adata is not None and hasattr(self.adata, "obs"):
            for pid in self.spec.get("paradigm") or []:
                if pid in PRE:
                    self._emit(pid, PRE[pid](self.card, self.adata, self.params), "input")
            # raised in post(): the card's own input validation (e.g. require_contrast) speaks first
        self._cm = trace_calls(self.spec)
        self.rec = self._cm.__enter__()
        return self

    def __exit__(self, *exc):
        if self._cm is not None:
            self._cm.__exit__(*exc)
            self._cm = None
        return False

    def post(self, out) -> None:
        if not self.active:
            return
        key = self.spec.get("table") or "bulk_de"
        if self.mode != "off" and hasattr(out, "uns"):
            for pid in self.spec.get("paradigm") or []:
                if pid in POST:
                    self._emit(pid, POST[pid](self.card, out, self.params, key), "output")
                elif pid == "samples_kept" and self.n_in is not None:
                    self._emit(pid, _pc_samples_kept(self.card, out, self.params, self.n_in), "output")
            miss = _not_called(self.spec, self.rec["called"] if self.rec else set(), self.params,
                               getattr(out, "uns", None))
            if miss:
                self._emit("official_calls_ran", [("error", "declared official functions did not run: "
                                                   + ", ".join(miss))], "trace")
        self._raise()

    @property
    def record(self) -> dict | None:
        """For the provenance step record: official calls that ran, versions, paradigm findings."""
        if not self.active or self.rec is None:
            return None
        return {"called": sorted(self.rec["called"]), "versions": dict(self.rec["versions"]),
                "paradigm": [{"check": f.check, "level": f.level, "message": f.message} for f in self.findings]}


def guard(card: dict, adata, params: dict) -> Guard:
    return Guard(card, adata, params)


# ---------------------------------------------------------------- toy fixtures for the paradigm gate
def _toy(name: str):
    from . import methods, toydata
    if name == "bulk_counts":
        return toydata.make_bulk(n_per_group=3, n_background=300)
    if name == "bulk_counts4":
        return toydata.make_bulk(n_per_group=4, n_background=300)
    if name == "bulk_filtered":
        return methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=3, n_background=300), None)
    if name == "bulk_logcpm":
        a = methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=3, n_background=300), None)
        a.X = np.asarray(a.layers["log_cpm"], dtype=float)
        return a
    if name == "bulk_de":
        a = methods.run("bulk_qc_filter", toydata.make_bulk(n_per_group=3, n_background=300), None)
        return methods.run("bulk_deseq2", a, None, treated="IR", reference="Sham")
    from . import refdata
    return refdata.toy(name)  # fixtures of the cards added 2026-12-10 (bioflow/refdata.py)


def _toy_params(toy: dict) -> dict:
    from . import toydata
    p = dict(toy.get("params") or {})
    for k, v in list(p.items()):
        if v == "BULK_SETS":
            p[k] = toydata.BULK_SETS
        if v == "TOY_SC_REFERENCE":  # multi-subject annotated single-cell reference (deconvolution cards)
            ref = toydata.make_sc(cells_per_sample=80)
            ref.obs["cell_type"] = ref.obs["true_cell_type"]
            ref.layers["counts"] = ref.X.copy()
            p[k] = ref
    return p


def _missing_env(card: dict) -> str | None:
    from . import methods, rcall
    miss = methods.check_packages(card)
    if miss:
        return "Python packages missing: " + ", ".join(miss)
    rp = (card.get("requires") or {}).get("r_packages") or []
    if rp:
        m = rcall.missing(rp)
        if m:
            return "R packages missing: " + ", ".join(m)
    return None


def paradigm_check(card_id: str, spec: dict | None = None) -> tuple[list[Finding], dict]:
    """Run the card on its toy fixture through methods.run (which applies the Guard)."""
    from . import methods
    spec = spec if spec is not None else load_spec(card_id)
    if not spec:
        return [Finding("paradigm", "skipped", "declared", f"no {SPEC_FILE}")], {}
    toys = spec.get("toy") or {}
    toys = toys if isinstance(toys, list) else [toys]
    if not toys or not all(t.get("data") for t in toys):
        return [Finding("paradigm", "skipped", "toy", "no toy fixture declared")], {}
    card = methods.get(card_id)
    why = _missing_env(card)
    if why:
        return [Finding("paradigm", "skipped", "environment", why)], {}
    out, rec = [], {"called": [], "versions": {}}
    for i, toy in enumerate(toys):
        fs, r = _paradigm_one(card_id, spec, toy)
        tag = f" (toy {i + 1}: {toy.get('params') or {}})" if len(toys) > 1 else ""
        for f in fs:
            f.message += tag
        out += fs
        rec["called"] = sorted(set(rec["called"]) | set(r.get("called", [])))
        rec["versions"].update(r.get("versions", {}))
    return out, rec


def _paradigm_one(card_id: str, spec: dict, toy: dict) -> tuple[list[Finding], dict]:
    from . import methods
    old = os.environ.get("BIOFLOW_PARADIGM")
    os.environ["BIOFLOW_PARADIGM"] = "warn"  # collect every finding instead of stopping at the first
    captured: dict = {}
    orig_post = Guard.post

    def post(self, out):
        orig_post(self, out)
        if self.card["id"] == card_id:
            captured["findings"] = list(self.findings)
            captured["record"] = self.record

    Guard.post = post
    try:
        import warnings
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            a = _toy(toy["data"])
            tp = _toy_params(toy)
            tp = {k: (a.uns[v] if isinstance(v, str) and v.startswith("_ref_") and v in a.uns else v)
                  for k, v in tp.items()}
            methods.run(card_id, a, None, **tp)
    except Exception as e:  # noqa: BLE001
        return [Finding("paradigm", "error", "run", f"{type(e).__name__}: {str(e)[:300]}")], {}
    finally:
        Guard.post = orig_post
        if old is None:
            os.environ.pop("BIOFLOW_PARADIGM", None)
        else:
            os.environ["BIOFLOW_PARADIGM"] = old
    fs = captured.get("findings") or []
    rec = captured.get("record") or {}
    checks = set(spec.get("paradigm") or []) | {"official_calls_ran"}
    bad = {f.check for f in fs if f.level in ("error", "warn")}
    out = list(fs) + [Finding("paradigm", "ok", c, "passed on toy data") for c in sorted(checks - bad)]
    unknown = set(spec.get("paradigm") or []) - set(paradigm_ids())
    out += [Finding("paradigm", "error", "declared", f"unknown paradigm check {u}") for u in sorted(unknown)]
    return out, rec


# ---------------------------------------------------------------- reference gate
PASILLA = "https://raw.githubusercontent.com/bioc/pasilla/87f44574a7dfebb18c02655bb60571bf7334edba/inst/extdata/"
PASILLA_SHA = {"pasilla_gene_counts.tsv": "ea0dafbfcc600559644cfe7dd5cc8de809d631eb64ba3089aaa25c2fa0954dad",
               "pasilla_sample_annotation.csv": "1844f871ca5d750f41685c73b87bd7dda291ec0d52304c1afb46a17ae88db745"}


def _pasilla():
    import anndata as ad
    import pandas as pd

    from .bench_cases import _fetch_public_bench
    f = {n: _fetch_public_bench(n, PASILLA + n, s) for n, s in PASILLA_SHA.items()}
    counts = pd.read_csv(f["pasilla_gene_counts.tsv"], sep="\t", index_col=0)
    meta = pd.read_csv(f["pasilla_sample_annotation.csv"])
    meta["sample"] = meta["file"].str.removesuffix("fb")
    meta["type"] = meta["type"].str.replace("-", "_")
    meta = meta.set_index("sample", drop=False).loc[counts.columns]
    return ad.AnnData(counts.T.astype(float), obs=meta[["sample", "condition", "type"]].astype(str))


def _r_dataset(script: str, packages: tuple):
    from . import rcall
    return rcall.run_script(PKG / "r" / script, {}, {}, packages=packages, tag="refdata")


def _airway():
    import anndata as ad
    res = _r_dataset("ref_data_airway.R", ("airway", "SummarizedExperiment"))
    cnt = res["tables"]["counts"]            # genes x samples
    obs = res["tables"]["samples"].astype(str)
    obs["sample"] = obs.index.astype(str)
    obs = obs.rename(columns={"dex": "condition"})
    a = ad.AnnData(cnt.T.astype(float).loc[obs.index], obs=obs[["sample", "condition", "cell"]])
    genes = res["tables"].get("genes")
    if genes is not None:  # seqnames of each gene from rowRanges(airway)
        a.var["chromosome"] = genes["chromosome"].reindex(a.var_names.astype(str)).astype(str).to_numpy()
    return a


GSE120279 = "https://www.ncbi.nlm.nih.gov/geo/download/?acc=GSE120279&format=file"
GSE120279_SHA = "f1d1b0a4c75b2c5f9a5f9c79a4af29e8d7724bcb0acf2ddae58591c374445bf6"


def _gse120279():
    """Chen et al. 2020's outlier data set: EGL of 6 wild-type and 6 SnoN knockout mice, HTSeq counts from GEO."""
    import gzip
    import io
    import tarfile

    import anndata as ad
    import pandas as pd

    from .bench_cases import _fetch_public_bench
    tar = _fetch_public_bench("GSE120279_RAW.tar", GSE120279, GSE120279_SHA)
    cols = {}
    with tarfile.open(tar) as tf:
        for m in sorted(tf.getmembers(), key=lambda m: m.name):
            name = m.name.split("_")[1]  # GSM..._WT1_ACTTGA_WT_EGL_5.HTseq_out.txt.gz -> WT1
            raw = gzip.decompress(tf.extractfile(m).read()).decode()
            s = pd.read_csv(io.StringIO(raw), sep="\t", header=None, index_col=0)[1]
            cols[name] = s[~s.index.astype(str).str.startswith("__")]
    cnt = pd.DataFrame(cols)
    obs = pd.DataFrame({"sample": cnt.columns, "condition": [c[:2] for c in cnt.columns]}, index=cnt.columns)
    return ad.AnnData(cnt.T.astype(float), obs=obs)


def _fgsea_example():
    import anndata as ad
    import pandas as pd
    res = _r_dataset("ref_data_fgsea.R", ("fgsea",))
    ranks = res["tables"]["ranks"]["stat"]
    pw = res["tables"]["pathways"]
    sets = pw.groupby("pathway")["gene"].apply(lambda s: [str(x) for x in s]).to_dict()
    a = ad.AnnData(np.zeros((1, 1)))
    a.uns["bulk_de"] = pd.DataFrame({"gene": ranks.index.astype(str), "stat": ranks.to_numpy(dtype=float)})
    a.uns["_ref_gene_sets"] = sets
    return a


DATASETS = {"pasilla": _pasilla, "airway": _airway, "fgsea_example": _fgsea_example, "gse120279": _gse120279}
DATASET_R = {"airway": ("airway", "SummarizedExperiment"), "fgsea_example": ("fgsea",)}


def _ref_inputs(ref: dict, a_in, out):
    """What the vignette script gets: exactly what the card got (counts or values, sample sheet)."""
    import pandas as pd

    from . import rcall
    kind = ref.get("input", "counts")
    if kind not in ("counts", "values", "ranks"):  # inputs of the cards added 2026-12-10 (bioflow/refdata.py)
        from . import refdata
        return refdata.ref_inputs(kind, ref, a_in, out)
    if kind == "ranks":
        de = a_in.uns["bulk_de"]
        return {"stats": pd.DataFrame({"stat": de["stat"].to_numpy(dtype=float)}, index=de["gene"].astype(str)),
                "pathways": a_in.uns["_ref_gene_sets"]}
    M = _counts_matrix(a_in) if kind == "counts" else _matrix(a_in)
    samples = a_in.obs.copy()
    samples.index = a_in.obs_names.astype(str)
    res = {kind: rcall.matrix(M.T, a_in.var_names.astype(str), samples.index, dense=True),
           "samples": samples.astype(str)}
    if "chromosome" in a_in.var:  # gene annotation for references that select genes by chromosome
        res["genes"] = pd.DataFrame({"gene": a_in.var_names.astype(str),
                                     "chromosome": a_in.var["chromosome"].astype(str).to_numpy()})
    return res


def _ours_table(ref: dict, out):
    import pandas as pd
    if ref.get("ours"):  # cards whose result is not one uns table (bioflow/refdata.py)
        from . import refdata
        return refdata.ours_table(ref["ours"], out)
    t = out.uns.get(ref.get("table", "bulk_de"))
    if isinstance(t, dict):
        t = next(iter(t.values()))
    if ref.get("table") == "obsm:X_pca":
        return pd.DataFrame(out.obsm["X_pca"][:, :2], index=out.obs_names.astype(str), columns=["PC1", "PC2"])
    if ref.get("table") == "obs":
        return out.obs.set_axis(out.obs_names.astype(str))
    if ref.get("table") == "var_names":
        return pd.DataFrame({"kept": True}, index=out.var_names.astype(str))
    return t.set_index(ref.get("key", "gene")) if ref.get("key", "gene") in t else t


def _compare(ours, refd, checks: list[dict]) -> list[Finding]:
    import pandas as pd
    out = []
    ours.index = ours.index.astype(str)
    refd.index = refd.index.astype(str)
    common = ours.index.intersection(refd.index)
    for c in checks:
        m, tol = c["metric"], float(c["tol"])
        name = f"{c.get('ours', '')}~{c.get('ref', '')}:{m}"
        if m == "same_rows":
            a, b = set(ours.index), set(refd.index)
            v = len(a & b) / max(len(a | b), 1)
            out.append(_judge(name, v, tol, ">=", f"Jaccard of rows {v:.4f}"))
            continue
        x = pd.to_numeric(ours.loc[common, c["ours"]], errors="coerce").to_numpy(dtype=float)
        y = pd.to_numeric(refd.loc[common, c["ref"]], errors="coerce").to_numpy(dtype=float)
        if m == "call_agreement":
            al = float(c.get("alpha", 0.05))
            xs, ys = np.nan_to_num(x, nan=1.0) < al, np.nan_to_num(y, nan=1.0) < al
            either = xs | ys
            v = 1.0 if not either.any() else float((xs == ys)[either].mean())
            out.append(_judge(name, v, tol, ">=", f"{int(xs.sum())} vs {int(ys.sum())} calls at {al}, "
                                                    f"agreement among called {v:.4f}"))
            continue
        ok = np.isfinite(x) & np.isfinite(y)
        if ok.sum() < (1 if m in ("max_abs_diff", "median_abs_diff") else 3):  # a correlation needs 3 points
            out.append(Finding("reference", "error", name, f"only {int(ok.sum())} comparable values"))
            continue
        x, y = x[ok], y[ok]
        if m == "max_abs_diff":
            v = float(np.max(np.abs(x - y)))
            out.append(_judge(name, v, tol, "<=", f"max |diff| {v:.3g} over {ok.sum()} features"))
        elif m == "median_abs_diff":
            v = float(np.median(np.abs(x - y)))
            out.append(_judge(name, v, tol, "<=", f"median |diff| {v:.3g} over {ok.sum()} features"))
        elif m in ("r", "abs_r", "log10_r"):
            if m == "log10_r":
                x, y = np.log10(np.clip(x, 1e-300, 1)), np.log10(np.clip(y, 1e-300, 1))
            v = float(np.corrcoef(x, y)[0, 1])
            v = abs(v) if m == "abs_r" else v
            out.append(_judge(name, v, tol, ">=", f"{m} {v:.5f} over {ok.sum()} features"))
        else:
            out.append(Finding("reference", "error", name, f"unknown metric {m}"))
    return out


def _judge(name, v, tol, op, msg) -> Finding:
    good = v >= tol if op == ">=" else v <= tol
    return Finding("reference", "ok" if good else "error", name, f"{msg} (need {op} {tol:g})")


def reference_check(card_id: str, spec: dict | None = None, only: str | None = None) -> list[Finding]:
    from . import methods, rcall
    spec = spec if spec is not None else load_spec(card_id)
    refs = (spec or {}).get("reference") or []
    if not refs:
        return [Finding("reference", "skipped", "declared", "no reference dataset declared")]
    card = methods.get(card_id)
    why = _missing_env(card)
    if why:
        return [Finding("reference", "skipped", "environment", why)]
    out = []
    for ref in refs:
        rid = ref["id"]
        if only and rid != only:
            continue
        if ref.get("requires_env") and not os.environ.get(ref["requires_env"]):  # e.g. HOMER: too big for CI
            out.append(Finding("reference", "warn", rid, f"not run: set {ref['requires_env']} on a machine that has "
                                                         "the tool (recorded runs: the card's receipts)"))
            continue
        need = tuple(DATASET_R.get(ref["dataset"], ())) + tuple(ref.get("r_packages") or ())
        miss = rcall.missing(list(need)) if need else []
        if miss:
            out.append(Finding("reference", "skipped", rid, "R packages missing: " + ", ".join(miss)))
            continue
        try:
            import warnings
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                a = DATASETS[ref["dataset"]]()
                for step in ref.get("before") or []:
                    a = methods.run(step, a, None)
                if ref.get("input") == "values" and ref.get("values_layer"):
                    a.X = np.asarray(a.layers[ref["values_layer"]], dtype=float)
                params = dict(ref.get("params") or {})
                for k_, v_ in list(params.items()):
                    if isinstance(v_, str) and v_.startswith("_ref_") and v_ in a.uns:  # e.g. _ref_gene_sets
                        params[k_] = a.uns[v_]
                a_in = a.copy()
                res_card = methods.run(card_id, a, None, **params)
                if ref.get("judge"):  # known-answer check in Python (bioflow/refdata.py), no R script
                    from . import refdata
                    fs = [_judge(f"{rid}/{n}", v, float(t), op, m) for n, v, t, op, m in refdata.judge(ref, a_in, res_card)]
                    out.append(Finding("reference", "ok", rid, f"known-answer check {ref['judge']} ran"))
                    out += fs
                    continue
                ours = _ours_table({"table": spec.get("table", "bulk_de"), **ref}, res_card)
                r = rcall.run_script(PKG / "r" / ref["script"], _ref_inputs(ref, a_in, res_card),
                                     ref.get("r_params") or {}, packages=need, tag=f"ref_{rid}")
                refd = r["tables"][ref.get("ref_table", "res")]
        except Exception as e:  # noqa: BLE001
            out.append(Finding("reference", "error", rid, f"{type(e).__name__}: {str(e)[:400]}"))
            continue
        try:
            fs = _compare(ours, refd, ref.get("checks") or [])
        except Exception as e:  # noqa: BLE001
            fs = [Finding("reference", "error", "compare", f"{type(e).__name__}: {str(e)[:300]}")]
        for f in fs:
            f.check = f"{rid}/{f.check}"
        if ref.get("known_issue"):  # a recorded, explained disagreement waiting for a decision: shown, not hidden
            if any(f.level == "error" for f in fs):
                for f in fs:
                    if f.level == "error":
                        f.level = "known"
                fs.append(Finding("reference", "known", rid, "known issue: " + " ".join(str(ref["known_issue"]).split())))
            else:
                fs.append(Finding("reference", "warn", rid, "known_issue no longer reproduces: remove it from verify.yaml"))
        vers = ", ".join(f"{k} {v}" for k, v in (r.get("versions") or {}).items())
        out.append(Finding("reference", "ok", rid, f"vignette code ran in R {r.get('R')} ({vers})"))
        out += fs
    return out


# ---------------------------------------------------------------- driver
GATES = ("static", "paradigm", "reference")


def verify(cards: list[str] | None = None, gates=("static", "paradigm"), reference_only: str | None = None
           ) -> list[CardReport]:
    ids = cards or declared_cards()
    reports = []
    for cid in ids:
        rep = CardReport(cid)
        spec = load_spec(cid)
        if spec is None:
            rep.add(Finding("static", "skipped", "declared", f"no methods/{cid}/{SPEC_FILE}"))
            reports.append(rep)
            continue
        if "static" in gates:
            rep.add(*static_check(cid, spec))
        if "paradigm" in gates:
            fs, rec = paradigm_check(cid, spec)
            rep.add(*fs)
            rep.called = {"official": rec.get("called", [])} if rec else {}
            rep.versions = rec.get("versions", {}) if rec else {}
        if "reference" in gates:
            rep.add(*reference_check(cid, spec, reference_only))
        reports.append(rep)
    return reports


def format_reports(reports: list[CardReport], verbose: bool = False, strict: bool = False) -> str:
    lines = []
    for r in reports:
        n_err, n_skip = len(r.errors), len(r.skipped)
        n_known = sum(f.level == "known" and "/" not in f.check for f in r.findings)
        head = "PASS" if r.ok(strict) else "FAIL"
        lines.append(f"{head} {r.card}: {n_err} error(s), {n_skip} skipped"
                     + (f", {n_known} known issue(s)" if n_known else "")
                     + (f"; official calls that ran: {', '.join(r.called.get('official', []))}" if r.called else ""))
        for f in r.findings:
            if verbose or f.level in ("error", "warn", "skipped", "allowed", "known"):
                lines.append(f.line())
    return "\n".join(lines)


HOOK = """#!/bin/sh
# installed by: python -m bioflow verify-official --install-hook
# fast static gate (declared official calls present, no hand-rolled statistics) on the cards in this commit
cards=$(git diff --cached --name-only | sed -n 's#^methods/\\([^/]*\\)/.*#\\1#p' | sort -u)
[ -z "$cards" ] && exit 0
python -m bioflow verify-official --gate static $cards || {
  echo "bioflow verify-official failed (fix it, or bypass once with git commit --no-verify)"; exit 1; }
"""


def install_hook(repo: Path = ROOT) -> Path:
    h = repo / ".git" / "hooks" / "pre-commit"
    h.parent.mkdir(parents=True, exist_ok=True)
    h.write_text(HOOK, encoding="utf-8")
    h.chmod(0o755)
    return h


def main(args) -> int:
    if getattr(args, "install_hook", False):
        print(f"pre-commit hook written: {install_hook()}")
        return 0
    if getattr(args, "coverage", False):
        cov = coverage()
        print(f"{len(cov['declared'])} card(s) declare their official calls: {', '.join(cov['declared'])}")
        print(f"{len(cov['not_declared'])} not yet: {', '.join(cov['not_declared'])}")
        return 0
    gates = tuple(g.strip() for g in (args.gate or "static,paradigm").split(",") if g.strip())
    bad = [g for g in gates if g not in GATES]
    if bad:
        print(f"unknown gate(s) {bad}; choose from {GATES}")
        return 2
    reports = verify(args.cards or None, gates, getattr(args, "only", None))
    payload = [
        {
            "card": r.card,
            "ok": r.ok(args.strict),
            "called": r.called,
            "versions": r.versions,
            "findings": [asdict(f) for f in r.findings],
        }
        for r in reports
    ]
    json_out = os.environ.get("BIOFLOW_VERIFY_JSON_OUT", "").strip()
    if json_out:
        out_p = Path(json_out)
        out_p.parent.mkdir(parents=True, exist_ok=True)
        out_p.write_text(json.dumps(payload, indent=1, default=str) + "\n", encoding="utf-8")
    if args.json:
        print(json.dumps(payload, indent=1, default=str))
    else:
        print(format_reports(reports, verbose=args.verbose, strict=args.strict))
    return 0 if all(r.ok(args.strict) for r in reports) else 1


# reference data sets of the cards added after the bulk PPT review (bioflow/refdata.py)
from . import refdata as _refdata  # noqa: E402

DATASETS.update(_refdata.DATASETS)
DATASET_R.update(_refdata.DATASET_R)
