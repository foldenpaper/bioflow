"""Object inventory of a Python namespace, like RStudio's Environment pane.

This file runs in two places:
- inside the Colab kernel: `envinspect.cell()` sends its source as one cell, it prints one JSON line
  (a few KB) with every user variable's name, type, shape and memory; nothing else leaves the VM;
- locally in `methods.run`: `describe()` records the AnnData each step returns (steps.jsonl).

Standard library only at import time, and nothing from bioflow, so the cell works even when
bioflow is not installed on the VM.
"""
import os
import shutil
import sys
import time
import types

MARK = "@@BIOFLOW_ENV@@"
SKIP = {"In", "Out", "exit", "quit", "get_ipython", "open"}
MAX_KEYS = 60       # obs/var columns, layers, uns keys … listed per AnnData
MAX_VARS = 200
DEADLINE_S = 15.0


def _keys(m, n=MAX_KEYS):
    try:
        k = [str(x) for x in list(m.keys() if hasattr(m, "keys") else m) if x is not None]  # anndata 0.13: layers[None] = X
    except Exception:  # noqa: BLE001
        return []
    return k[:n] + ([f"…+{len(k) - n}"] if len(k) > n else [])


def _matrix_bytes(x):
    """Bytes held by a dense or sparse matrix (0 when on disk or unknown)."""
    if x is None:
        return 0
    try:
        if hasattr(x, "data") and hasattr(x, "indices") and hasattr(x, "indptr"):  # csr / csc
            return int(x.data.nbytes + x.indices.nbytes + x.indptr.nbytes)
        if hasattr(x, "row") and hasattr(x, "col") and hasattr(x, "data"):  # coo
            return int(x.data.nbytes + x.row.nbytes + x.col.nbytes)
        if hasattr(x, "memory_usage") and hasattr(x, "columns"):  # DataFrame in obsm
            return int(x.memory_usage(index=True, deep=False).sum())
        if hasattr(x, "nbytes"):
            return int(x.nbytes)
    except Exception:  # noqa: BLE001
        pass
    return 0


def _frame_bytes(df):
    try:
        return int(df.memory_usage(index=True, deep=False).sum())
    except Exception:  # noqa: BLE001
        return 0


def _mtype(x):
    if x is None:
        return None
    t = type(x).__name__
    dt = getattr(x, "dtype", None)
    return f"{t} {dt}" if dt is not None else t


def _anndata(a):
    def mapping(m):
        try:
            return {str(k): _matrix_bytes(m[k]) for k in m.keys() if k is not None}
        except Exception:  # noqa: BLE001
            return {}
    backed = bool(getattr(a, "isbacked", False))
    x = None if backed else getattr(a, "X", None)
    parts = {"X": _matrix_bytes(x), "obs": _frame_bytes(a.obs), "var": _frame_bytes(a.var)}
    for slot in ("layers", "obsm", "varm", "obsp", "varp"):
        parts[slot] = sum(mapping(getattr(a, slot, {})).values())
    raw = getattr(a, "raw", None)
    if raw is not None:
        parts["raw"] = _matrix_bytes(getattr(raw, "X", None))
    uns = getattr(a, "uns", {}) or {}
    ds = uns.get("dataset") if hasattr(uns, "get") else None
    out = {
        "kind": "anndata", "n_obs": int(a.n_obs), "n_vars": int(a.n_vars),
        "x": _mtype(x) or ("on disk" if backed else None),
        "obs": _keys(a.obs.columns), "var": _keys(a.var.columns),
        "layers": _keys(a.layers), "obsm": _keys(a.obsm), "varm": _keys(a.varm),
        "obsp": _keys(a.obsp), "uns": _keys(uns),
        "is_view": bool(getattr(a, "is_view", False)), "raw": raw is not None,
        "backed": str(getattr(a, "filename", "") or "") if backed else None,
        "dataset": ds if isinstance(ds, str) else None,
        "bytes": int(sum(parts.values())), "parts": parts,
    }
    if hasattr(a, "n_obs") and a.n_obs and isinstance(uns, dict) and "spatial" in uns:
        out["spatial"] = True
    return out


def describe(name, obj):
    """One row of the inventory, or None for things the pane leaves out (modules, functions, …)."""
    if name.startswith("_") or name in SKIP:
        return None
    if isinstance(obj, (types.ModuleType, types.FunctionType, types.BuiltinFunctionType,
                        types.MethodType, type)):
        return None
    t = type(obj)
    row = {"name": name, "type": t.__name__ if t.__module__ == "builtins" else f"{t.__module__.split('.')[0]}.{t.__name__}"}
    try:
        if t.__name__ == "AnnData" and hasattr(obj, "n_obs"):
            row.update(_anndata(obj))
        elif t.__name__ == "MuData" and hasattr(obj, "mod"):
            mods = {str(k): [int(m.n_obs), int(m.n_vars)] for k, m in obj.mod.items()}
            row.update(kind="mudata", n_obs=int(obj.n_obs), n_vars=int(obj.n_vars), mod=mods,
                       obs=_keys(obj.obs.columns),
                       bytes=int(sum(_anndata(m)["bytes"] for m in obj.mod.values())))
        elif hasattr(obj, "columns") and hasattr(obj, "memory_usage") and hasattr(obj, "shape"):
            row.update(kind="frame", shape=[int(s) for s in obj.shape], columns=_keys(obj.columns, 30),
                       bytes=_frame_bytes(obj))
        elif hasattr(obj, "shape") and (hasattr(obj, "nbytes") or hasattr(obj, "indptr")
                                        or hasattr(obj, "element_size")):
            nb = _matrix_bytes(obj)
            if not nb and hasattr(obj, "element_size"):  # torch tensor
                nb = int(obj.element_size() * obj.nelement())
            row.update(kind="array", shape=[int(s) for s in obj.shape],
                       dtype=str(getattr(obj, "dtype", "")), bytes=nb)
            if hasattr(obj, "nnz"):
                row["nnz"] = int(obj.nnz)
        elif hasattr(obj, "dtype") and hasattr(obj, "__len__") and hasattr(obj, "index"):  # Series
            row.update(kind="series", shape=[len(obj)], dtype=str(obj.dtype),
                       bytes=int(obj.memory_usage(index=True, deep=False)))
        elif isinstance(obj, (bool, int, float, complex, str, bytes, type(None))):
            r = repr(obj)
            row.update(kind="value", value=r if len(r) <= 80 else r[:77] + "…", bytes=sys.getsizeof(obj))
        elif isinstance(obj, (list, tuple, set, frozenset, dict)):
            row.update(kind="collection", length=len(obj), bytes=sys.getsizeof(obj))
            if len(obj) <= 12:
                r = repr(obj)
                row["value"] = r if len(r) <= 80 else r[:77] + "…"
        else:
            row.update(kind="object", bytes=sys.getsizeof(obj))
    except Exception as e:  # noqa: BLE001  (a broken object must not break the pane)
        row.update(kind="error", error=f"{type(e).__name__}: {e}"[:120])
    return row


def system():
    out = {"python": sys.version.split()[0]}
    try:
        info = {}
        with open("/proc/meminfo") as fh:
            for line in fh:
                k, v = line.split(":", 1)
                info[k] = int(v.split()[0]) * 1024
        out["mem_total"] = info.get("MemTotal")
        out["mem_available"] = info.get("MemAvailable")
    except (OSError, ValueError):
        pass
    try:
        with open("/proc/self/status") as fh:
            for line in fh:
                if line.startswith("VmRSS:"):
                    out["rss"] = int(line.split()[1]) * 1024
    except (OSError, ValueError):
        pass
    try:
        d = shutil.disk_usage("/content" if os.path.isdir("/content") else "/")
        out["disk_total"], out["disk_free"] = int(d.total), int(d.free)
    except OSError:
        pass
    return out


def snapshot(ns):
    """Inventory of a namespace (the kernel's globals), largest first."""
    t0 = time.time()
    rows, truncated = [], False
    for name, obj in list(ns.items()):
        if time.time() - t0 > DEADLINE_S:
            truncated = True
            break
        r = describe(name, obj)
        if r is not None:
            rows.append(r)
    rows.sort(key=lambda r: -(r.get("bytes") or 0))
    if len(rows) > MAX_VARS:
        rows, truncated = rows[:MAX_VARS], True
    return {"vars": rows, "system": system(), "truncated": truncated,
            "seconds": round(time.time() - t0, 2),
            "project": os.environ.get("BIOFLOW_PROJECT") or None}
