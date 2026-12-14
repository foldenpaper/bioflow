"""Reproducibility and provenance: every run is recorded, every result traces back to its inputs.

Each run (``bioflow run``, or any script that calls ``methods.run`` / ``save_plot_data`` /
``save_figure``) gets its own folder, so runs on Colab and on the Mac never overwrite each
other when results are synced back:

    <topic>/results/runs/<run_id>/
        run.json          when, seed, code version (bioflow + git commit), Python, OS, GPU/TPU,
                          thread settings, command, plan checksum, status, runtime,
                          resolved plan steps and their actual call IDs for plan runs
        requirements.txt  pinned analysis packages (pip install -r ... to rebuild the environment)
        freeze.txt        every installed package (pip freeze format)
        plan.yaml         the plan exactly as it ran (+ decisions.yaml when there is one)
        inputs.jsonl      every input file: dataset, url, size, sha256
        steps.jsonl       every method-card step: card, card status and code checksum, parameters,
                          the step it ran after
        outputs.jsonl     every table, plot-data file and figure: sha256, a numeric fingerprint
                          (tables), the step that wrote it, the plot data a figure was drawn from

``trace(project, path)`` follows a figure back to its plot data, the step and parameters that
computed it, the steps before that, the raw input files and the environment. ``compare(project,
a, b)`` checks whether two runs gave the same results; ``env_diff`` compares the environment
now with the one a run used. Recording never raises: the analysis matters more than the log.
"""
from __future__ import annotations

import contextlib
import contextvars
from copy import deepcopy
from dataclasses import dataclass
import hashlib
import json
import os
import platform
import random
import re
import secrets
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from importlib import metadata
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
RUNS = Path("results") / "runs"
# analysis packages pinned in requirements.txt (the full list is in freeze.txt)
CORE = ["scanpy", "anndata", "numpy", "scipy", "pandas", "scikit-learn", "statsmodels", "matplotlib",
        "umap-learn", "pynndescent", "numba", "llvmlite", "igraph", "leidenalg", "scikit-misc", "h5py",
        "decoupler", "pydeseq2", "squidpy", "liana", "celltypist", "harmonypy", "scvi-tools", "torch",
        "jax", "cell2location", "pyyaml", "requests", "python-docx"]
THREAD_VARS = ["OMP_NUM_THREADS", "MKL_NUM_THREADS", "OPENBLAS_NUM_THREADS", "NUMBA_NUM_THREADS",
               "CUBLAS_WORKSPACE_CONFIG", "PYTHONHASHSEED"]
WATCH = ["results/tables", "results/figures", "results/summary"]  # folders swept for outputs

_ACTIVE: dict[str, dict] = {}  # resolved project path -> active run
_DATASET = contextvars.ContextVar("bioflow_prov_dataset", default="")
_STEP = contextvars.ContextVar("bioflow_prov_step", default="")
_PROJECT = contextvars.ContextVar("bioflow_prov_project", default="")
_READS: list[tuple[str, str, str]] = []  # (project, rel path, sha) of plot data read since the last figure

_SENSITIVE_KEY_RE = re.compile(
    r"(?:^|[_.-])("
    r"tokens?|stoken|bduss|cookies?|secrets?|passwords?|passwd|pwd|"
    r"authorization|credentials?|auth[_-]?header|client[_-]?secret|"
    r"(?:api|access|private|secret|auth|ssh)[_-]?keys?"
    r")(?:$|[_.-])",
    re.I,
)
_SENSITIVE_CLI_FLAG_RE = re.compile(
    r"^--(?:token|stoken|bduss|cookies?|credentials?|secret|password|passwd|pwd|api-?key|access-?key|auth)(?:=(.*))?$",
    re.I,
)
_URL_USERINFO_RE = re.compile(r"(https?://)([^/@\s]+:[^/@\s]+)@")
_URL_QUERY_SECRET_RE = re.compile(
    r"([?&](?:token|access_token|refresh_token|api[_-]?key|credentials?|secret|password|passwd|pwd|bduss|stoken|cookies?|auth|sig|signature)=)([^&\s#]+)",
    re.I,
)
_AUTH_HEADER_RE = re.compile(r"\b(Bearer|Basic)\s+[A-Za-z0-9._~+/=-]{8,}", re.I)
_API_TOKEN_RE = re.compile(r"\bsk-[A-Za-z0-9_-]{12,}\b")


@dataclass(frozen=True)
class RuntimeValue:
    """Wrap an in-memory or dynamically computed parameter with its provenance source."""

    value: object
    source: str


def _is_sensitive_key(key) -> bool:
    norm = re.sub(r"([a-z0-9])([A-Z])", r"\1_\2", str(key))
    return bool(_SENSITIVE_KEY_RE.search(norm))


def _redact_string(value: str) -> str:
    out = _URL_USERINFO_RE.sub(r"\1[REDACTED]@", value)
    out = _URL_QUERY_SECRET_RE.sub(r"\1[REDACTED]", out)
    out = _AUTH_HEADER_RE.sub(r"\1 [REDACTED]", out)
    return _API_TOKEN_RE.sub("[REDACTED]", out)


def redact_argv(argv) -> list[str]:
    args = [str(x) for x in (argv or [])]
    out: list[str] = []
    redact_next = False
    for item in args:
        if redact_next:
            out.append("[REDACTED]")
            redact_next = False
            continue
        m = _SENSITIVE_CLI_FLAG_RE.match(item)
        if m:
            if m.group(1) is not None:
                flag = item.split("=", 1)[0]
                out.append(f"{flag}=[REDACTED]")
            else:
                out.append(item)
                redact_next = True
            continue
        out.append(_redact_string(item))
    return out


def redact_secrets(value):
    """Recursively scrub credentials, tokens, cookies, and auth headers before persisting logs."""
    if isinstance(value, RuntimeValue):
        return redact_secrets(summarize_runtime_value(value.value))
    if isinstance(value, dict):
        return {
            k: ("[REDACTED]" if _is_sensitive_key(k) and v is not None else redact_secrets(v))
            for k, v in value.items()
        }
    if isinstance(value, (list, tuple)):
        return [redact_secrets(v) for v in value]
    if isinstance(value, str):
        return _redact_string(value)
    if isinstance(value, Path):
        return _redact_string(str(value))
    return value


def safe_text(value, max_len: int | None = None) -> str:
    """Redact secrets before optional truncation so secrets spanning boundaries never leak."""
    if value is None:
        text = ""
    elif isinstance(value, (dict, list, tuple, RuntimeValue, Path)):
        text = str(redact_secrets(value))
    else:
        text = redact_secrets(str(value))
    return text if max_len is None else text[:max_len]


def find_redacted_paths(obj, prefix: str = "") -> list[str]:
    """Return dotted paths to any exact or substring '[REDACTED]' placeholders."""
    paths: list[str] = []
    if isinstance(obj, RuntimeValue):
        return find_redacted_paths(obj.value, prefix)
    if isinstance(obj, dict):
        for k, v in obj.items():
            key_str = str(k)
            child = f"{prefix}.{key_str}" if prefix else key_str
            paths.extend(find_redacted_paths(v, child))
    elif isinstance(obj, (list, tuple)):
        for idx, item in enumerate(obj):
            child = f"{prefix}[{idx}]" if prefix else f"[{idx}]"
            paths.extend(find_redacted_paths(item, child))
    elif isinstance(obj, (str, Path)):
        s = str(obj)
        if s == "[REDACTED]" or "[REDACTED]" in s:
            paths.append(prefix or "<root>")
    return paths


def _replace_redacted_value(cur: str, value: str) -> str:
    if cur == "[REDACTED]":
        return value
    if "://" in value or value.startswith(("/", "\\")) or (len(value) >= 2 and value[1] == ":"):
        return value
    if cur.count("[REDACTED]") == 1:
        return cur.replace("[REDACTED]", value)
    return cur


def _parse_credential_path(path: str) -> list[str | int]:
    tokens: list[str | int] = []
    pos = 0
    for m in re.finditer(r"([^.\[\]]+)|\[(\d+)\]", path):
        if m.start() != pos and path[pos:m.start()] not in ("", "."):
            return []
        tokens.append(m.group(1) if m.group(1) is not None else int(m.group(2)))
        pos = m.end()
    return tokens if pos == len(path) else []


def _apply_credential_path(root, path: str, value: str) -> bool:
    tokens = _parse_credential_path(path)
    if not tokens:
        return False
    node = root
    for tok in tokens[:-1]:
        if isinstance(tok, int):
            if not isinstance(node, list) or tok < 0 or tok >= len(node):
                return False
            node = node[tok]
        else:
            if not isinstance(node, dict) or tok not in node:
                return False
            node = node[tok]
    last = tokens[-1]
    if isinstance(last, int):
        if not isinstance(node, list) or last < 0 or last >= len(node):
            return False
    elif not isinstance(node, dict) or last not in node:
        return False
    cur = node[last]
    if isinstance(cur, (str, Path)) and "[REDACTED]" in str(cur):
        node[last] = _replace_redacted_value(str(cur), value)
    else:
        node[last] = value
    return True


def _rebind_string_credential(s: str, key: str, value: str) -> str:
    if "[REDACTED]" not in s:
        return s
    out = re.sub(
        rf"([?&]{re.escape(key)}=)\[REDACTED\]",
        lambda m: m.group(1) + value,
        s,
        flags=re.I,
    )
    if key.lower() in ("userinfo", "auth", "authorization", "credential", "credentials", "password", "userpass"):
        out = re.sub(r"(https?://)\[REDACTED\]@", lambda m: f"{m.group(1)}{value}@", out, flags=re.I)
    if key.lower() in ("auth", "authorization", "auth_header", "token", "bearer"):
        if re.match(r"^(?:Bearer|Basic)\s+", value, re.I):
            out = re.sub(r"\b(?:Bearer|Basic)\s+\[REDACTED\]", lambda _m: value, out, flags=re.I)
        else:
            out = re.sub(r"\b(Bearer|Basic)\s+\[REDACTED\]", lambda m: f"{m.group(1)} {value}", out, flags=re.I)
    return out


def _apply_credential_key(node, key: str, value: str) -> None:
    if isinstance(node, dict):
        for k, v in list(node.items()):
            if str(k) == key and isinstance(v, (str, Path)) and "[REDACTED]" in str(v):
                node[k] = _replace_redacted_value(str(v), value)
            elif isinstance(v, str):
                node[k] = _rebind_string_credential(v, key, value)
            elif isinstance(v, Path):
                s = _rebind_string_credential(str(v), key, value)
                if s != str(v):
                    node[k] = s
            elif isinstance(v, tuple):
                items = list(v)
                _apply_credential_key(items, key, value)
                node[k] = items
            else:
                _apply_credential_key(v, key, value)
    elif isinstance(node, list):
        for idx, item in enumerate(node):
            if isinstance(item, str):
                node[idx] = _rebind_string_credential(item, key, value)
            elif isinstance(item, Path):
                s = _rebind_string_credential(str(item), key, value)
                if s != str(item):
                    node[idx] = s
            elif isinstance(item, tuple):
                items = list(item)
                _apply_credential_key(items, key, value)
                node[idx] = items
            else:
                _apply_credential_key(item, key, value)


def rebind_plan_credentials(
    plan,
    creds: list[str] | dict | None = None,
    *,
    plan_path: str | Path | None = None,
    strict: bool = True,
) -> dict:
    """Re-bind redacted placeholders in a plan via KEY=VALUE / dotted paths or a clean plan file."""
    if plan_path is not None:
        import yaml
        loaded = yaml.safe_load(Path(plan_path).read_text(encoding="utf-8"))
        if not isinstance(loaded, dict):
            raise ValueError(f"clean plan must be a mapping: {plan_path}")
        out = deepcopy(loaded)
    else:
        if not isinstance(plan, dict):
            raise ValueError("plan must be a mapping")
        out = deepcopy(plan)

    pairs: list[tuple[str, str]] = []
    if isinstance(creds, dict):
        for k, v in creds.items():
            ks = str(k).strip()
            if not ks:
                raise ValueError("credential key must be non-empty")
            pairs.append((ks, "" if v is None else str(v)))
    elif creds is not None:
        for item in creds:
            raw = str(item)
            if "=" not in raw:
                raise ValueError(f"invalid credential {raw!r}: expected KEY=VALUE")
            k, v = raw.split("=", 1)
            ks = k.strip()
            if not ks:
                raise ValueError(f"invalid credential {raw!r}: empty key")
            pairs.append((ks, v))

    for key, val in pairs:
        if ("." in key or "[" in key) and _apply_credential_path(out, key, val):
            continue
        if "." in key or "[" in key:
            raise ValueError(f"credential path not found in plan: {key}")
        _apply_credential_key(out, key, val)

    if strict:
        remaining = find_redacted_paths(out)
        if remaining:
            raise ValueError(
                "plan still contains redacted credential placeholder(s) at: "
                + ", ".join(remaining)
            )
    return out


def summarize_runtime_value(value):
    """Convert non-JSON runtime objects (AnnData, DataFrame, ndarray) into deterministic metadata."""
    if isinstance(value, RuntimeValue):
        return summarize_runtime_value(value.value)
    if value is None or isinstance(value, (bool, int, float, str)):
        return value
    if isinstance(value, Path):
        return str(value)
    if hasattr(value, "n_obs") and hasattr(value, "n_vars") and hasattr(value, "uns"):
        uns = getattr(value, "uns", None)
        ds = uns.get("dataset") if isinstance(uns, dict) else None
        return {
            "__runtime_object__": type(value).__name__,
            "dataset": str(ds) if ds is not None else None,
            "shape": [int(value.n_obs), int(value.n_vars)],
        }
    if hasattr(value, "columns") and hasattr(value, "shape") and hasattr(value, "dtypes"):
        return {
            "__runtime_object__": type(value).__name__,
            "shape": [int(value.shape[0]), int(value.shape[1])],
            "columns": [str(c) for c in list(value.columns)[:20]],
        }
    if hasattr(value, "shape") and hasattr(value, "dtype") and not isinstance(value, (bytes, dict, list, tuple)):
        return {
            "__runtime_object__": type(value).__name__,
            "shape": [int(x) for x in value.shape],
            "dtype": str(value.dtype),
        }
    if isinstance(value, dict):
        return {str(k): summarize_runtime_value(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [summarize_runtime_value(v) for v in value]
    np_mod = sys.modules.get("numpy")
    if np_mod is not None and isinstance(value, np_mod.generic):  # pragma: no cover
        return value.item()
    return {"__runtime_object__": type(value).__name__}


def _contains_runtime_object(summary) -> bool:
    if isinstance(summary, dict):
        return "__runtime_object__" in summary or any(_contains_runtime_object(v) for v in summary.values())
    if isinstance(summary, list):
        return any(_contains_runtime_object(v) for v in summary)
    return False


def _infer_runtime_source(raw, summary) -> str:
    if isinstance(raw, RuntimeValue):
        return raw.source
    if isinstance(summary, dict) and summary.get("__runtime_object__"):
        ds = summary.get("dataset")
        if ds:
            return f"upstream_dataset:{ds}"
        return f"runtime_object:{summary['__runtime_object__']}"
    if isinstance(summary, dict) and summary and all(isinstance(v, dict) and v.get("__runtime_object__") for v in summary.values()):
        return "upstream_layers:" + ",".join(sorted(summary))
    return "runtime_derived"


def unwrap_runtime_values(params: dict) -> dict:
    return {k: (v.value if isinstance(v, RuntimeValue) else v) for k, v in (params or {}).items()}


def has_active_step() -> bool:
    return bool(_STEP.get())


def note_runtime_param(name: str, value, source: str, project=None) -> None:
    """Record the actual runtime-resolved value and provenance source of a dynamic parameter."""
    sid = _STEP.get()
    if not sid:
        return
    try:
        pkey = _key(project) if project is not None else _PROJECT.get()
        run = _ACTIVE.get(pkey) if pkey else None
        if run is None:
            run = next((r for r in _ACTIVE.values() if sid in (r.get("pending") or {})), None)
        step = (run or {}).get("pending", {}).get(sid)
        if step is None:
            return
        clean_val = redact_secrets(summarize_runtime_value(value))
        if _is_sensitive_key(name) and clean_val is not None:
            clean_val = "[REDACTED]"
        step.setdefault("runtime_params", {})[str(name)] = {
            "value": clean_val,
            "source": str(source or "runtime_derived"),
        }
    except Exception as e:  # noqa: BLE001
        _warn(e)


def now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def _warn(e) -> None:
    print(f"[bioflow.provenance] not recorded: {type(e).__name__}: {safe_text(e)}")


def _key(project) -> str:
    return str(Path(project).resolve())


def _rel(project, path) -> str:
    p, root = Path(path).resolve(), Path(project).resolve()
    try:
        return p.relative_to(root).as_posix()
    except ValueError:
        return str(p)


def _append(f: Path, rec: dict) -> None:
    f.parent.mkdir(parents=True, exist_ok=True)
    with f.open("a", encoding="utf-8") as fh:
        fh.write(json.dumps(rec, ensure_ascii=False, default=str) + "\n")


def _jsonl(f: Path) -> list[dict]:
    if not f.exists():
        return []
    out = []
    for line in f.read_text(encoding="utf-8").splitlines():
        try:
            out.append(json.loads(line))
        except ValueError:
            continue
    return out


# ---------------------------------------------------------------- checksums
_DIGESTS: dict[str, str] = {}


def _cache_file() -> Path:
    return Path(os.environ.get("BIOFLOW_CACHE", Path.home() / ".cache" / "bioflow")) / "digests.json"


def sha256(path) -> str:
    """sha256 of a file; large inputs are cached by path, size and mtime (also across sessions)."""
    p = Path(path)
    st = p.stat()
    k = f"{p.resolve()}|{st.st_size}|{st.st_mtime_ns}"
    if k in _DIGESTS:
        return _DIGESTS[k]
    big = st.st_size > 50_000_000
    if big and not _DIGESTS:
        try:
            _DIGESTS.update(json.loads(_cache_file().read_text(encoding="utf-8")))
        except (OSError, ValueError):
            pass
        if k in _DIGESTS:
            return _DIGESTS[k]
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    _DIGESTS[k] = h.hexdigest()
    if big:
        try:
            f = _cache_file()
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_text(json.dumps(_DIGESTS), encoding="utf-8")
        except OSError:
            pass
    return _DIGESTS[k]


def _canonical_cell(cell: str, float_like) -> str:
    from decimal import Decimal

    if not float_like.fullmatch(cell):
        return cell
    try:
        d = Decimal(cell)
    except ArithmeticError:
        return cell
    if not d.is_finite() or d.adjusted() < -325 or d.adjusted() > 308:
        return cell
    if d == 0:
        return "0"
    d = Decimal(format(d, ".9g")).normalize()
    return format(d, "f") if -6 <= d.adjusted() <= 15 else str(d)


def fingerprint(path) -> dict | None:
    """Hash complete rows, including duplicates. Never infer types of textual IDs."""
    import csv
    import re

    p = Path(path)
    if p.suffix.lower() not in (".csv", ".tsv") or p.stat().st_size > 200_000_000:
        return None
    # Match decimal floats or normalized scientific notation (single leading digit before unsigned e/E,
    # or explicit +/- exponent sign) so hex tokens such as '4829e104' remain untouched text.
    float_like = re.compile(
        r"-?(?:(?:0|[1-9]\d*)\.\d+(?:[Ee][+-]?\d+)?|(?:0|[1-9])[Ee][+-]?\d+|(?:0|[1-9]\d*)[Ee][+-]\d+)"
    )
    try:
        with p.open(encoding="utf-8-sig", newline="") as stream:
            reader = csv.reader(stream, delimiter="\t" if p.suffix.lower() == ".tsv" else ",", strict=True)
            cols = next(reader)
            hashes = []
            for row in reader:
                if len(row) != len(cols):
                    return None
                # Retain integers and textual IDs exactly; canonicalize floats to nine significant digits.
                values = [_canonical_cell(x, float_like) for x in row]
                hashes.append(hashlib.sha256(json.dumps(values).encode()).digest())
    except (OSError, ValueError, ArithmeticError, csv.Error, StopIteration):
        return None
    digest = hashlib.sha256()
    for row_hash in sorted(hashes):
        digest.update(row_hash)
    return {"rows": len(hashes), "cols": cols, "row_digest_v2": digest.hexdigest()}


def same_numbers(a: dict | None, b: dict | None) -> bool:
    """Legacy column sums cannot prove that values belong to the same IDs."""
    return bool(a and b and a.get("row_digest_v2") and a == b)


# ---------------------------------------------------------------- environment
def code_version() -> dict:
    """bioflow version and the git commit it came from: the clone's HEAD (and whether tracked files
    were edited), or on Colab the commit `git archive` wrote into bioflow/_commit.txt."""
    from . import __version__
    out = {"bioflow": __version__, "commit": None, "dirty": None, "source": "unknown"}
    if (ROOT / ".git").exists() and shutil.which("git"):
        try:
            run = lambda *a: subprocess.run(["git", "-C", str(ROOT), *a], capture_output=True,  # noqa: E731
                                            text=True, timeout=10).stdout.strip()
            out["commit"] = run("rev-parse", "HEAD") or None
            out["dirty"] = bool(run("status", "--porcelain", "--untracked-files=no"))
            out["source"] = "git"
            return out
        except (OSError, subprocess.SubprocessError):
            pass
    f = Path(__file__).with_name("_commit.txt")
    if f.exists():
        c = f.read_text(encoding="utf-8").strip()
        if c and not c.startswith("$Format"):
            out.update(commit=c, dirty=False, source="archive")
    return out


def _accelerator() -> dict:
    acc = {}
    if "torch" in sys.modules:
        try:
            t = sys.modules["torch"]
            if t.cuda.is_available():
                acc["gpu"] = t.cuda.get_device_name(0)
                acc["cuda"] = t.version.cuda
        except Exception:  # noqa: BLE001
            pass
    if "gpu" not in acc and shutil.which("nvidia-smi"):
        try:
            r = subprocess.run(["nvidia-smi", "--query-gpu=name,driver_version", "--format=csv,noheader"],
                               capture_output=True, text=True, timeout=10)
            if r.returncode == 0 and r.stdout.strip():
                name, _, drv = r.stdout.strip().splitlines()[0].partition(",")
                acc.update(gpu=name.strip(), driver=drv.strip())
        except (OSError, subprocess.SubprocessError):
            pass
    if os.environ.get("COLAB_TPU_ADDR") or os.environ.get("TPU_NAME") or os.environ.get("TPU_ACCELERATOR_TYPE"):
        acc["tpu"] = os.environ.get("TPU_ACCELERATOR_TYPE") or "TPU"
    return acc


def packages() -> dict[str, str]:
    out = {}
    for d in metadata.distributions():
        name = (d.metadata["Name"] or "").strip()
        if name:
            out[name.lower().replace("_", "-")] = d.version
    return dict(sorted(out.items()))


def environment() -> dict:
    allp = packages()
    return {
        "python": sys.version.split()[0],
        "implementation": platform.python_implementation(),
        "os": platform.platform(),
        "machine": platform.machine(),
        "cpus": os.cpu_count(),
        "colab": os.environ.get("COLAB_RELEASE_TAG") or (True if Path("/content").exists() and
                                                          "google.colab" in allp else None),
        "accelerator": _accelerator(),
        "threads": {k: os.environ[k] for k in THREAD_VARS if k in os.environ},
        "core": {k: allp[k] for k in CORE if k in allp},
        "n_packages": len(allp),
        "code": code_version(),
    }


def set_seeds(seed) -> list[str]:
    """Seed every random generator BioFlow and its cards use; returns what was seeded."""
    if seed is None:
        return []
    seed = int(seed)
    random.seed(seed)
    done = ["random"]
    try:
        import numpy as np
        np.random.seed(seed)
        done.append("numpy")
    except ImportError:
        pass
    if "torch" in sys.modules:  # cards that train models (scVI, cell2location) also pass seed= themselves
        try:
            sys.modules["torch"].manual_seed(seed)
            done.append("torch")
        except Exception:  # noqa: BLE001
            pass
    if "scvi" in sys.modules:
        try:
            sys.modules["scvi"].settings.seed = seed
            done.append("scvi")
        except Exception:  # noqa: BLE001
            pass
    return done


# ---------------------------------------------------------------- runs
def _new_id() -> str:
    # Directories are sorted by name for partial reruns. Order within a second must precede randomness.
    return datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%SZ-%f") + secrets.token_hex(2)


def start_run(project, seed=None, kind: str = "script", plan: dict | None = None, extra: dict | None = None,
              argv=None) -> str:
    """Open a run for this project: seed the generators, write the environment and its lock files.
    Hand-written scripts call this at the top (with their seed) so their results are traceable too;
    without it the first recorded result opens a run marked 'script' with no seed."""
    project = Path(project)
    rid = _new_id()
    d = project / RUNS / rid
    d.mkdir(parents=True, exist_ok=False)
    seeded = set_seeds(seed)
    env = environment()
    allp = packages()
    core = env["core"]
    (d / "requirements.txt").write_text(
        f"# BioFlow run {rid}: Python {env['python']}; pip install -r requirements.txt\n"
        + "".join(f"{k}=={v}\n" for k, v in core.items()), encoding="utf-8")
    (d / "freeze.txt").write_text("".join(f"{k}=={v}\n" for k, v in allp.items()), encoding="utf-8")
    plan_sha = None
    if plan is not None:
        import yaml
        clean_plan = redact_secrets(plan)
        txt = yaml.safe_dump(clean_plan, allow_unicode=True, sort_keys=False)
        (d / "plan.yaml").write_text(txt, encoding="utf-8")
        plan_sha = hashlib.sha256(txt.encode("utf-8")).hexdigest()
    decisions_src = project / "decisions.yaml"
    if decisions_src.exists():
        import yaml
        try:
            raw_decisions = yaml.safe_load(decisions_src.read_text(encoding="utf-8"))
            clean_decisions = redact_secrets(raw_decisions)
            if clean_decisions is None:
                (d / "decisions.yaml").write_text("", encoding="utf-8")
            else:
                (d / "decisions.yaml").write_text(
                    yaml.safe_dump(clean_decisions, allow_unicode=True, sort_keys=False),
                    encoding="utf-8",
                )
        except (OSError, UnicodeError, yaml.YAMLError):
            (d / "decisions.yaml").write_text(
                safe_text(decisions_src.read_text(encoding="utf-8", errors="replace")),
                encoding="utf-8",
            )
    raw_argv = list(argv if argv is not None else sys.argv)
    script = _snapshot_script(d, raw_argv)
    clean_env = {
        k: ("[REDACTED]" if _is_sensitive_key(k) else _redact_string(v))
        for k, v in os.environ.items()
        if k.startswith("BIOFLOW_")
    }
    clean_extra = redact_secrets(extra or {})
    rec = {"id": rid, "kind": kind, "status": "running", "started": now(), "ended": None,
           "seed": seed, "seeded": seeded, "argv": redact_argv(raw_argv),
           "cwd": os.getcwd(), "plan_sha256": plan_sha,
           "bioflow_env": clean_env,
           "env": env, **({"script": script} if script else {}), **clean_extra}
    from .state_files import write_text
    write_text(d / "run.json", json.dumps(rec, indent=2, ensure_ascii=False, default=str))
    _ACTIVE[_key(project)] = {"id": rid, "dir": d, "project": project, "t0": time.time(),
                              "recorded": set(), "last_step": {}, "n": 0,
                              "managed_outputs": kind == "plan" and "execution" in rec}
    return rid


def _snapshot_script(d: Path, argv) -> dict | None:
    """Keep the hand-written script a run started from (the code tab of 出处): scripts change later.
    BioFlow's own entry points are not copied; their code is the recorded commit."""
    try:
        f = Path(list(argv)[0]) if argv else None
        if not f or f.suffix.lower() not in (".py", ".r") or not f.is_file():
            return None
        f = f.resolve()
        if ROOT in f.parents and "bioflow" in f.relative_to(ROOT).parts[:1]:
            return None
        if f.stat().st_size > 2_000_000:
            return {"path": str(f), "copied": False, "sha256": sha256(f)}
        shutil.copy2(f, d / ("script" + f.suffix.lower()))
        return {"path": str(f), "copied": "script" + f.suffix.lower(), "sha256": sha256(f)}
    except Exception as e:  # noqa: BLE001
        _warn(e)
        return None


def note_skip(project, ds: str, step: str, reason: str) -> None:
    """Record a deliberate recipe skip, without creating a script run."""
    run = active(project, start=False)
    if run is not None:
        run.setdefault("skips", {}).setdefault(ds, {})[step] = safe_text(reason)


def _run_parent_of(run_dir: Path) -> dict[str, str]:
    pf = run_dir / "plan.yaml"
    if not pf.exists():
        return {}
    try:
        import yaml
        from . import plan as pl
        plan_doc = yaml.safe_load(pf.read_text(encoding="utf-8"))
        if not isinstance(plan_doc, dict) or not isinstance(plan_doc.get("datasets"), list):
            return {}
        return {
            b["id"]: b["source_dataset"]
            for b in pl.contrast_blocks(plan_doc)
            if b.get("source_dataset")
        }
    except (OSError, UnicodeError, ValueError, TypeError, yaml.YAMLError):
        return {}


def finish_run(project, status: str = "done", extra: dict | None = None) -> str | None:
    from .state_files import write_text
    run = _ACTIVE.pop(_key(project), None)
    if run is None:
        return None
    try:
        f = run["dir"] / "run.json"
        rec = json.loads(f.read_text(encoding="utf-8"))
        clean_extra = redact_secrets(extra or {})
        rec.update(status=status, ended=now(), runtime_min=round((time.time() - run["t0"]) / 60, 2),
                   step_metrics=run.get("step_metrics", []),
                   n_outputs=len(_jsonl(run["dir"] / "outputs.jsonl")), **clean_extra)
        if rec.get("kind") == "plan" and rec.get("execution"):
            from .execution_audit import read_step_log, reconcile
            try:
                calls, checksum = read_step_log(run["dir"] / "steps.jsonl", parse=True)
                parent_of = _run_parent_of(run["dir"])
                rec["execution_audit"] = reconcile(
                    rec["execution"], calls,
                    outcomes=rec.get("dataset_outcomes"), prefix_sources=rec.get("prefix_sources"),
                    skips=redact_secrets(run.get("skips")), parent_of=parent_of,
                )
                rec["execution_audit"]["steps_sha256"] = checksum
            except (KeyError, TypeError, ValueError, AttributeError, OSError) as exc:
                rec["execution_audit"] = {"error": safe_text(exc)}
                _warn(exc)
        write_text(f, json.dumps(rec, indent=2, ensure_ascii=False, default=str))
    except Exception as e:  # noqa: BLE001
        _warn(e)
    return run["id"]


def _finish_all() -> None:
    for k in list(_ACTIVE):
        finish_run(_ACTIVE[k]["project"], "done")


import atexit  # noqa: E402
atexit.register(_finish_all)


def active(project, start: bool = True) -> dict | None:
    """The open run of this project; opens a 'script' run when none is open."""
    k = _key(project)
    if k not in _ACTIVE and start:
        start_run(project, seed=None, kind="script")
    return _ACTIVE.get(k)


def active_id(project) -> str | None:
    r = _ACTIVE.get(_key(project))
    return r["id"] if r else None


@contextlib.contextmanager
def dataset(name: str | None):
    """Attribute the enclosed inputs and outputs to one dataset."""
    tok = _DATASET.set(str(name or ""))
    try:
        yield
    finally:
        _DATASET.reset(tok)


# ---------------------------------------------------------------- recording
def note_input(path, url: str | None = None, project=None, dataset_id: str | None = None, **extra) -> None:
    """An input file (raw counts, a downloaded table). Called by bioflow.io.download for every
    project with an open run, so recipes need no extra code."""
    try:
        targets = [_ACTIVE[_key(project)]] if project is not None and _key(project) in _ACTIVE else \
            ([active(project)] if project is not None else list(_ACTIVE.values()))
        p = Path(path)
        if not targets or not p.exists() or not p.is_file():
            return
        clean_url = _redact_string(str(url)) if url and url != str(path) else None
        rec = {"time": now(), "dataset": dataset_id or _DATASET.get(), "file": p.name, "path": str(p),
               "url": clean_url, "bytes": p.stat().st_size,
               "sha256": sha256(p), **redact_secrets(extra)}
        for run in targets:
            key = ("input", rec["dataset"], rec["sha256"])
            if key in run["recorded"]:
                continue
            run["recorded"].add(key)
            _append(run["dir"] / "inputs.jsonl", rec)
    except Exception as e:  # noqa: BLE001
        _warn(e)


def card_version(card: dict) -> dict:
    """Status, optional version field and a checksum of card.yaml + its code."""
    h = hashlib.sha256()
    d = card.get("_dir")
    from .methods import CARD_CODE
    for name in ("card.yaml", *CARD_CODE):
        f = Path(d) / name if d else None
        if f is not None and f.exists():
            h.update(name.encode() + hashlib.sha256(f.read_bytes()).digest())
    spec = Path(d) / "verify.yaml" if d else None
    return {"status": card.get("status"), "version": card.get("version"), "code": h.hexdigest()[:12],
            "verification": sha256(spec) if spec and spec.is_file() else None}


def _peak_rss_mb() -> float:
    try:
        import resource
        value = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
        return value / (1024**2 if sys.platform == "darwin" else 1024)
    except ImportError:
        try:
            import psutil
            return psutil.Process().memory_info().peak_wset / 1024**2
        except (ImportError, OSError, AttributeError):
            return 0.0


def begin_step(project, card: dict, dataset_id: str | None, params: dict) -> str | None:
    """Called by methods.run before the card runs; returns the step id (also the context step)."""
    try:
        run = active(project)
        run["n"] += 1
        ds = dataset_id or _DATASET.get()
        sid = f"s{run['n']:03d}"
        clean_params = {}
        runtime_params = {}
        for k, raw_val in (params or {}).items():
            summary = summarize_runtime_value(raw_val)
            redacted = "[REDACTED]" if _is_sensitive_key(k) and summary is not None else redact_secrets(summary)
            clean_params[k] = redacted
            if isinstance(raw_val, RuntimeValue) or _contains_runtime_object(summary):
                runtime_params[str(k)] = {
                    "value": redacted,
                    "source": _infer_runtime_source(raw_val, summary),
                }
        run.setdefault("pending", {})[sid] = {
            "id": sid, "dataset": ds, "card": card["id"], "slot": card.get("slot"),
            "card_version": card_version(card), "params": clean_params,
            "runtime_params": runtime_params,
            "after": run["last_step"].get(ds),
            "started": now(), "t0": time.time(), "tick": time.perf_counter()}
        _STEP.set(sid)
        _PROJECT.set(_key(project))
        return sid
    except Exception as e:  # noqa: BLE001
        _warn(e)
        return None


def expect_table(project, path: Path) -> None:
    """A card requested a table path. Only register the file after its writer closes."""
    sid = _STEP.get()
    if not sid:
        return
    run = active(project, start=False)
    step = (run or {}).get("pending", {}).get(sid)
    if step is not None:
        step.setdefault("tables", set()).add(path)


def end_step(project, sid: str | None, status: str, note: str = "", shape=None, obj: dict | None = None,
             official: dict | None = None) -> None:
    """Close a step: sweep the files it wrote, write it to steps.jsonl. `official`: the official functions
    that ran, their package versions and the paradigm checks (bioflow.verify_official.Guard.record)."""
    if not sid:
        return
    try:
        run = active(project, start=False)
        st = run["pending"].pop(sid)
        tables = st.pop("tables", set())
        if not st.get("runtime_params"):
            st.pop("runtime_params", None)
        t0 = st.pop("t0")
        _STEP.set("")
        _PROJECT.set("")
        duration = round(time.perf_counter() - st.pop("tick"), 4)
        metrics = {
            "id": sid,
            "dataset": st["dataset"],
            "card": st["card"],
            "duration_s": duration,
            "peak_rss_mb": round(_peak_rss_mb(), 2),
        }
        run.setdefault("step_metrics", []).append(metrics)
        st.update(duration_s=duration, peak_rss_mb=metrics["peak_rss_mb"])
        st.update(status=status, ended=now(), seconds=round(time.time() - t0, 1), note=safe_text(note), shape=shape)
        if obj:
            st["object"] = obj
        if official:
            st["official"] = official
        _append(run["dir"] / "steps.jsonl", st)
        if status == "done":
            run["last_step"][st["dataset"]] = sid
            for path in sorted(tables):
                if path.is_file() and path.stat().st_mtime >= t0 - 0.05:
                    record_output(project, path, dataset_id=st["dataset"], step=sid)
            # Plan runs reconcile all other files once at the dataset boundary.
            if not tables or not run.get("managed_outputs"):
                sweep(project, since=t0, dataset_id=st["dataset"], step=sid)
    except Exception as e:  # noqa: BLE001
        _warn(e)


def _kind(rel: str) -> str:
    r = rel.lower()
    if "/plot_data/" in r:
        return "plot_data"
    if r.startswith("results/tables/"):
        return "table"
    if r.startswith("results/summary/"):
        return "summary"
    if r.endswith(".caption.md"):
        return "caption"
    if r.startswith("results/figures/") and r.rsplit(".", 1)[-1] in ("png", "pdf", "svg", "tif", "tiff"):
        return "figure"
    return "file"


def record_output(project, path, kind: str | None = None, dataset_id: str | None = None,
                  step: str | None = None, derived_from=None, **extra) -> dict | None:
    """One result file: checksum, fingerprint, the step that wrote it (default: the running
    step, else the dataset's latest step) and, for a figure, the plot data it was drawn from."""
    try:
        run = active(project)
        p = Path(path)
        if not p.exists():
            return None
        rel = _rel(project, p)
        ds = dataset_id if dataset_id is not None else _DATASET.get()
        if not ds and rel.count("/") >= 3 and rel.split("/")[1] in ("tables", "figures"):
            parts = rel.split("/")  # results/tables/<ds>/x.csv, results/figures/plot_data/<ds>/x.csv
            ds = parts[3] if parts[2] == "plot_data" and len(parts) > 4 else parts[2] if parts[1] == "tables" \
                and len(parts) > 3 else ""
        sha = sha256(p)
        if ("out", rel, sha) in run["recorded"]:
            return None
        run["recorded"].add(("out", rel, sha))
        sid = step or _STEP.get() or run["last_step"].get(ds)
        rec = {"time": now(), "path": rel, "kind": kind or _kind(rel), "dataset": ds, "step": sid,
               "bytes": p.stat().st_size, "sha256": sha, "fingerprint": fingerprint(p)}
        if derived_from:
            rec["derived_from"] = derived_from
        rec.update({k: v for k, v in extra.items() if v is not None})
        _append(run["dir"] / "outputs.jsonl", rec)
        return rec
    except Exception as e:  # noqa: BLE001
        _warn(e)
        return None


def sweep(project, since: float, dataset_id: str | None = None, step: str | None = None) -> int:
    """Record every result file written at or after `since` that is not recorded yet."""
    project, n = Path(project), 0
    # file mtimes come from the kernel's coarse clock, up to one tick (~10 ms) behind time.time():
    # a file written right after `since` can carry an earlier mtime (test_compare_runs failed on CI from this)
    since -= 0.05
    for w in WATCH:
        root = project / w
        if not root.exists():
            continue
        for p in sorted(root.rglob("*")):
            if w == "results/figures" and "review" in p.relative_to(root).parts:
                continue
            if not p.is_file() or p.name.endswith(".check.json") or p.stat().st_mtime < since:
                continue
            if record_output(project, p, dataset_id=dataset_id, step=step) is not None:
                n += 1
    return n


def note_read(project, path) -> None:
    """figures.load_plot_data calls this; the next saved figure lists what was read."""
    try:
        p = Path(path)
        _READS.append((_key(project), _rel(project, p), sha256(p)))
    except Exception as e:  # noqa: BLE001
        _warn(e)


def record_figure(files) -> None:
    """figures.save_figure calls this with the files it wrote."""
    global _READS
    try:
        reads, _READS = _READS, []
        files = [Path(f) for f in files]
        if not files:
            return
        by_project: dict[str, list] = {}
        for k, rel, sha in reads:
            by_project.setdefault(k, []).append({"path": rel, "sha256": sha})
        stem = files[0].with_suffix("")
        project = None
        for k in by_project:  # the project whose plot data this figure read
            if str(stem.resolve()).startswith(k + os.sep):
                project = Path(k)
        if project is None:  # results/figures/<name> -> the project is three levels up
            project = stem.parent.parent.parent if stem.parent.name == "figures" else None
        if project is None:
            return
        src = []
        seen = set()
        for r in by_project.get(_key(project), []):
            if (r["path"], r["sha256"]) not in seen:
                seen.add((r["path"], r["sha256"]))
                src.append(r)
        for f in files:
            record_output(project, f, kind="figure", derived_from=src,
                          formats=[x.suffix.lstrip(".") for x in files])
    except Exception as e:  # noqa: BLE001
        _warn(e)


# ---------------------------------------------------------------- shared processed objects
def export_dataset(project, ds: str) -> dict:
    """What shared.store keeps so a topic that reuses the object can still trace its tables."""
    run = _ACTIVE.get(_key(project))
    if not run:
        return {}
    steps = [s for s in _jsonl(run["dir"] / "steps.jsonl") if s.get("dataset") == ds]
    inputs = [i for i in _jsonl(run["dir"] / "inputs.jsonl") if i.get("dataset") == ds]
    outs = {o["path"]: o for o in _jsonl(run["dir"] / "outputs.jsonl") if o.get("dataset") == ds}
    return {"run": run["id"], "steps": steps, "inputs": inputs, "outputs": outs}


def import_dataset(project, ds: str, prov: dict, producer: str, sig: str) -> None:
    """shared.restore: register the producer's steps and inputs in this run, record the copied files."""
    try:
        if not prov:
            return
        run = active(project)
        via = {"producer": producer, "sig": sig, "run": prov.get("run")}
        imp_key = ("import_dataset", ds, producer, sig)
        last = run["last_step"].get(ds)
        idmap = {}
        if imp_key not in run["recorded"]:
            run["recorded"].add(imp_key)
            for s in prov.get("steps", []):
                run["n"] += 1
                sid = f"s{run['n']:03d}"
                idmap[s["id"]] = sid
                _append(run["dir"] / "steps.jsonl", {**s, "id": sid, "after": idmap.get(s.get("after"), last),
                                                     "reused_from": via})
                if s.get("status") == "done":
                    last = sid
            if last:
                run["last_step"][ds] = last
            for i in prov.get("inputs", []):
                key = ("input", ds, i.get("sha256"))
                if key not in run["recorded"]:
                    run["recorded"].add(key)
                    _append(run["dir"] / "inputs.jsonl", {**i, "reused_from": via})
        for rel, o in (prov.get("outputs") or {}).items():
            p = Path(project) / rel
            if p.exists():
                record_output(project, p, kind=o.get("kind"), dataset_id=ds,
                              step=idmap.get(o.get("step"), last), reused_from=via)
    except Exception as e:  # noqa: BLE001
        _warn(e)


# ---------------------------------------------------------------- reading
def list_runs(project, limit: int | None = None) -> list[dict]:
    """Runs of a project, newest first (summary fields only)."""
    root = Path(project) / RUNS
    if not root.exists():
        return []
    out = []
    for f in sorted(root.glob("*/run.json"), reverse=True):
        try:
            r = json.loads(f.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        env = r.get("env") or {}
        out.append({"id": r.get("id", f.parent.name), "kind": r.get("kind"), "status": r.get("status"),
                    "started": r.get("started"), "ended": r.get("ended"), "runtime_min": r.get("runtime_min"),
                    "seed": r.get("seed"), "quick": r.get("quick"), "datasets": r.get("datasets"),
                    "python": env.get("python"), "os": env.get("os"), "colab": env.get("colab"),
                    "accelerator": env.get("accelerator") or {}, "code": env.get("code") or {},
                    "n_outputs": r.get("n_outputs"), "plan_sha256": r.get("plan_sha256")})
        if limit and len(out) >= limit:
            break
    return out


def load_run(project, rid: str) -> dict:
    d = Path(project) / RUNS / Path(rid).name
    if not (d / "run.json").exists():
        raise KeyError(rid)
    r = json.loads((d / "run.json").read_text(encoding="utf-8"))
    r["inputs"] = _jsonl(d / "inputs.jsonl")
    r["steps"] = _jsonl(d / "steps.jsonl")
    r["outputs"] = _jsonl(d / "outputs.jsonl")
    rf = d / "reflection.json"
    if rf.exists():
        try:
            r["reflection"] = json.loads(rf.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            r["reflection"] = None
    else:
        r["reflection"] = None
    r["files"] = sorted(p.name for p in d.iterdir() if p.is_file())
    return r


def _index(project) -> list[tuple[dict, dict]]:
    """(run summary, output record), oldest run first."""
    out = []
    for r in reversed(list_runs(project)):
        for o in _jsonl(Path(project) / RUNS / r["id"] / "outputs.jsonl"):
            out.append((r, o))
    return out


def _steps(project, rid: str) -> dict:
    return {s["id"]: s for s in _jsonl(Path(project) / RUNS / rid / "steps.jsonl")}


def _chain(steps: dict, sid: str | None) -> list[dict]:
    out, seen = [], set()
    while sid and sid in steps and sid not in seen:
        seen.add(sid)
        out.append(steps[sid])
        sid = steps[sid].get("after")
    return out


def _defaults(card_id: str) -> dict:
    try:
        from . import methods, notebook
        c = methods.get(card_id)
        f = c["_dir"] / "run.py"
        return notebook._read_defaults(f.read_text(encoding="utf-8"))[0] if f.exists() else {}
    except Exception:  # noqa: BLE001
        return {}


def trace(project, path, depth: int = 4, _index_cache=None) -> dict:
    """Lineage of one result file (path relative to the project, or absolute)."""
    project = Path(project)
    p = Path(path)
    rel = _rel(project, p if p.is_absolute() else project / p)
    idx = _index_cache if _index_cache is not None else _index(project)
    return _trace(project, rel, None, depth, idx)


def _trace(project: Path, rel: str, want_sha: str | None, depth: int, idx) -> dict:
    f = project / rel
    cur = sha256(f) if f.exists() else None
    hits = [(r, o) for r, o in idx if o["path"] == rel]
    match = [(r, o) for r, o in hits if o["sha256"] == (want_sha or cur)] if (want_sha or cur) else []
    pick = (match or hits)[-1] if (match or hits) else None
    node = {"path": rel, "exists": f.exists(), "sha256": cur, "recorded": pick is not None}
    if pick is None:
        node["note"] = "没有运行记录（这个文件是在开始记录溯源之前生成的，或是手动放进来的）"
        return node
    run, o = pick
    node.update(kind=o.get("kind"), dataset=o.get("dataset"), time=o.get("time"), run=run,
                recorded_sha256=o["sha256"], fingerprint=o.get("fingerprint"),
                reused_from=o.get("reused_from"))
    if want_sha and not match:
        node["note"] = "画这张图时读到的版本和现有记录不一致：数据之后被改写过，图需要重画"
    elif cur and cur != o["sha256"]:
        node["note"] = "文件在记录之后被改动过（例如手动编辑），内容与这次运行的产出不同"
    if o.get("kind") == "figure" or o.get("derived_from"):
        node["from"] = [_trace(project, d["path"], d.get("sha256"), depth - 1, idx) if depth > 0 else d
                        for d in o.get("derived_from") or []]
    steps = _steps(project, run["id"])
    chain = _chain(steps, o.get("step"))
    for s in chain:
        dflt = _defaults(s["card"])
        s["changed"] = {k: v for k, v in (s.get("params") or {}).items()
                        if k in dflt and json.dumps(dflt[k], default=str) != json.dumps(v, default=str)}
    node["steps"] = chain
    ds = o.get("dataset")
    node["inputs"] = [i for i in _jsonl(project / RUNS / run["id"] / "inputs.jsonl")
                      if not ds or i.get("dataset") in (ds, "")]
    return node


def compare(project, a: str, b: str) -> dict:
    """Do two runs give the same results? Tables compare by checksum, then by numbers; figures by
    the plot data they were drawn from (PDF/PNG bytes carry timestamps and renderer details)."""
    def last(rid):
        out = {}
        for o in _jsonl(Path(project) / RUNS / rid / "outputs.jsonl"):
            out[o["path"]] = o
        return out
    A, B = last(a), last(b)
    rows = []
    for path in sorted(set(A) | set(B)):
        x, y = A.get(path), B.get(path)
        if x is None or y is None:
            rows.append({"path": path, "result": "only_" + ("b" if x is None else "a")})
            continue
        if x["sha256"] == y["sha256"]:
            res = "identical"
        elif x.get("kind") == "figure":
            fx = sorted(d.get("sha256", "") for d in x.get("derived_from") or [])
            fy = sorted(d.get("sha256", "") for d in y.get("derived_from") or [])
            res = "same_data" if fx and fx == fy else "differs"
        elif same_numbers(x.get("fingerprint"), y.get("fingerprint")):
            res = "same_numbers"
        elif any(o.get("fingerprint") and "row_digest_v2" not in o["fingerprint"] for o in (x, y)):
            res = "unverified"
        else:
            res = "differs"
        rows.append({"path": path, "kind": x.get("kind"), "result": res})
    count = {}
    for r in rows:
        count[r["result"]] = count.get(r["result"], 0) + 1
    ra, rb = load_run(project, a), load_run(project, b)
    return {"a": a, "b": b, "files": rows, "count": count,
            "reproduced": bool(rows) and all(r["result"] in ("identical", "same_numbers", "same_data") for r in rows),
            "env": env_diff(ra.get("env") or {}, rb.get("env") or {}),
            "seed": [ra.get("seed"), rb.get("seed")],
            "plan_same": ra.get("plan_sha256") == rb.get("plan_sha256")}


def env_diff(old: dict, new: dict) -> dict:
    """Differences that can change results: Python, analysis packages, code version, accelerator."""
    out = {}
    if old.get("python") != new.get("python"):
        out["python"] = [old.get("python"), new.get("python")]
    oc, nc = old.get("core") or {}, new.get("core") or {}
    pk = {k: [oc.get(k), nc.get(k)] for k in sorted(set(oc) | set(nc)) if oc.get(k) != nc.get(k)}
    if pk:
        out["packages"] = pk
    o, n = old.get("code") or {}, new.get("code") or {}
    if (o.get("bioflow"), o.get("commit")) != (n.get("bioflow"), n.get("commit")):
        out["code"] = [f"{o.get('bioflow')} {str(o.get('commit') or '')[:8]}".strip(),
                       f"{n.get('bioflow')} {str(n.get('commit') or '')[:8]}".strip()]
    if (old.get("accelerator") or {}) != (new.get("accelerator") or {}):
        out["accelerator"] = [old.get("accelerator") or {}, new.get("accelerator") or {}]
    return out


def env_check(project, rid: str | None = None) -> dict:
    """Environment now versus the one a run (default: the latest) used."""
    runs = list_runs(project)
    if not runs:
        raise KeyError("no runs recorded")
    rid = rid or runs[0]["id"]
    r = load_run(project, rid)
    return {"run": rid, "diff": env_diff(r.get("env") or {}, environment()),
            "requirements": str(Path(project) / RUNS / rid / "requirements.txt")}


def previous_run(project, rid: str) -> str | None:
    """The run before this one (same kind first), for 'compare with the previous run'."""
    runs = list_runs(project)
    ids = [r["id"] for r in runs]
    if rid not in ids:
        return None
    me = runs[ids.index(rid)]
    older = runs[ids.index(rid) + 1:]
    same = [r for r in older if r.get("kind") == me.get("kind") and r.get("status") == "done"]
    return (same or older or [{}])[0].get("id")


def run_page(project, rid: str) -> dict:
    """Everything the notebook's run page shows: the run, its environment versus now, and the
    comparison with the previous run."""
    r = load_run(project, rid)
    prev = previous_run(project, rid)
    r["previous"] = prev
    r["compare"] = compare(project, prev, rid) if prev else None
    r["env_now"] = env_diff(r.get("env") or {}, environment())
    r["path"] = (RUNS / rid).as_posix()
    return r


def step_outputs(project, dataset: str, slot: str) -> list[dict]:
    """Files the latest run of this step wrote (for the notebook's step page)."""
    for r in list_runs(project):
        d = Path(project) / RUNS / r["id"]
        sids = {s["id"]: s for s in _jsonl(d / "steps.jsonl")
                if s.get("dataset") == dataset and s.get("slot") == slot}
        if sids:
            outs = [{"path": o["path"], "kind": o.get("kind"), "sha256": o["sha256"], "card": sids[o["step"]]["card"]}
                    for o in _jsonl(d / "outputs.jsonl") if o.get("step") in sids]
            return [dict(o, run=r["id"]) for o in outs]
    return []


# ---------------------------------------------------------------- text output for the CLI
def _short(v, n: int = 60) -> str:
    t = v if isinstance(v, str) else json.dumps(v, ensure_ascii=False, default=str)
    t = redact_secrets(t)
    return t if len(t) <= n else t[:n - 1] + "…"


def trace_text(node: dict, indent: int = 0) -> str:
    pad = "  " * indent
    kind = {"figure": "图", "plot_data": "绘图数据", "table": "结果表", "summary": "汇总",
            "caption": "图注"}.get(node.get("kind"), "文件")
    L = [f"{pad}{kind} {node['path']}" + ("" if node.get("exists", True) else "（文件已不存在）")]
    if not node.get("recorded"):
        L.append(f"{pad}  {node.get('note')}")
        return "\n".join(L)
    run = node["run"]
    code = run.get("code") or {}
    L.append(f"{pad}  运行 {run['id']} · 种子 {run.get('seed')} · bioflow {code.get('bioflow')} "
             f"{str(code.get('commit') or '')[:8]}{' (有未提交改动)' if code.get('dirty') else ''} · "
             f"Python {run.get('python')}" + (f" · {run['accelerator'].get('gpu') or run['accelerator'].get('tpu')}"
                                               if run.get("accelerator") else ""))
    L.append(f"{pad}  sha256 {node['recorded_sha256'][:16]}…" + (f"  ⚠ {node['note']}" if node.get("note") else ""))
    if node.get("reused_from"):
        rf = node["reused_from"]
        L.append(f"{pad}  复用共用数据：{rf.get('producer')} · {rf.get('sig')}")
    for s in [] if node.get("from") else node.get("steps") or []:  # a figure: see its plot data
        cv = s.get("card_version") or {}
        ch = ", ".join(f"{k}={_short(v)}" for k, v in (s.get("changed") or {}).items())
        L.append(f"{pad}  ← {s.get('slot', '')[:2]} {s['card']} [{cv.get('status')} · {cv.get('code')}]"
                 + (f" 改过默认值: {ch}" if ch else " 全部默认值"))
    for i in [] if node.get("from") else node.get("inputs") or []:
        L.append(f"{pad}  ⇐ 输入 {i.get('dataset') or ''} {i['file']} sha256 {i['sha256'][:12]}…"
                 + (f" {i['url']}" if i.get("url") else ""))
    for c in node.get("from") or []:
        L.append(trace_text(c, indent + 1))
    return "\n".join(L)
