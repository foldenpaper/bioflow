"""Colab runtime monitor for the project notebook (Mac/Windows local side, needs the `colab` CLI).

Sources, all local:
- `colab sessions` / `colab usage`: live runtimes on the account and the compute-unit balance.
- ~/.config/colab-cli/sessions.json + history/<name>.jsonl: which named session owns which
  runtime, when it was created, accelerator, recent cells.
- <projects>/_runs/<session>.json: what an agent is running there (project, script, local log).
  Agents register a run so the page can show it:

    python -m bioflow.colab_monitor start <session> --project P --script notebooks/run_plan.py --log $W/run.log
    python -m bioflow.colab_monitor end <session>          # after `colab stop`
    python -m bioflow.colab_monitor orphans [--release]   # runtimes no named session owns

Connection ledger: `new` asks for a runtime by the user's rule (v5e1 TPU first, optional G4 GPU
fallback) and appends every attempt to <projects>/_runs/allocations.jsonl (accelerator,
seconds waited, ok/timeout/failed). Google publishes no live capacity, so this ledger is the
only way to see how easy each accelerator is to get, and at which hours.

    python -m bioflow.colab_monitor new bf               # exit 3: unavailable, ask the user
    python -m bioflow.colab_monitor run bf notebooks/run_plan.py --project P --quick --log $W/run.log \
        --pull data/processed/GSE1                       # keep VM alive until user decides to stop
    python -m bioflow.colab_monitor drive                # is the rclone route (gdrive remote) ready?

`run` sets the run parameters (BIOFLOW_* environment variables, see PARAMS) in the VM kernel,
registers the run with those parameters, then executes the script with its output in the log.
With --project it also moves the data (bioflow.drive_sync): over rclone straight between the VM
and Google Drive when the local rclone.conf has the `gdrive` remote, else through this computer.

An "orphan" is a runtime that is billed but has no local session name, e.g. after an
interrupted `colab new`; `colab stop` cannot reach it, `orphans --release` can.
"""
from __future__ import annotations

import json
import os
import re
import shutil
import subprocess
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

CFG = Path.home() / ".config" / "colab-cli"
_CACHE: dict = {"t": 0, "data": None}
_LINE = re.compile(r"^\[(?P<name>[^\]]*)\]\s+(?P<endpoint>\S+)\s*\|\s*Hardware:\s*(?P<hw>[^|]+?)\s*\|"
                   r"\s*Shape:\s*(?P<shape>[^|]+?)\s*\|\s*Variant:\s*(?P<variant>\S+)")


# Run parameters the BioFlow scripts read from os.environ (shown as options in the notebook panel).
PARAMS = [
    {"key": "BIOFLOW_PROJECT", "kind": "project", "label": "课题", "help": "run_plan.py 跑哪个课题（课题文件夹名）"},
    {"key": "BIOFLOW_QUICK", "kind": "flag", "label": "轻量试跑", "default": True,
     "help": "抽样细胞、少样本，验证框架用；关掉才是全量"},
    {"key": "BIOFLOW_DATA", "kind": "text", "label": "数据目录", "help": "已下载数据在 VM 上的位置；空着就按 plan 自动下载"},
    {"key": "BIOFLOW_SKIP_INSTALL", "kind": "flag", "label": "跳过安装", "default": False,
     "help": "同一会话第二次跑时不用重装依赖"},
]
GPU_WAIT = 180   # seconds to wait for a G4 before switching to v5e1 (user rule, 2026-11-28)
TPU_WAIT = 900   # v5e1 took 4-8 min on 2026-11-28; cap only so a hung request cannot run forever


def colab_bin() -> str | None:
    cands = [Path.home() / ".local/bin/colab.exe", Path.home() / ".local/bin/colab"] if sys.platform == "win32" else [
        Path.home() / ".local/bin/colab"
    ]
    return shutil.which("colab") or next((str(p) for p in cands if p.exists()), None)


def _run(*args, timeout=40) -> str:
    exe = colab_bin()
    if not exe:
        raise FileNotFoundError("colab CLI not found")
    r = subprocess.run([exe, *args], stdin=subprocess.DEVNULL, capture_output=True, text=True,
                       encoding="utf-8", errors="replace", timeout=timeout)
    return (r.stdout or "") + (r.stderr or "")


def _cli_python() -> str | None:
    """The interpreter the colab CLI was installed with (Unix shebang or Windows .exe launcher)."""
    exe = colab_bin()
    if not exe:
        return None
    data = Path(exe).read_bytes()
    if data.startswith(b"#!"):
        first = data.splitlines()[0].decode("utf-8", "ignore")
        return first[2:].strip() or None
    for m in reversed(list(re.finditer(rb"#!([^\r\n\x00]{1,512})", data))):
        cand = m.group(1).decode("utf-8", "ignore").strip().strip('"')
        if cand and Path(cand).exists():
            return cand
    sib = Path(exe).with_name("python.exe")
    return str(sib) if sib.exists() else None


def _named_sessions() -> dict:
    try:
        return json.loads((CFG / "sessions.json").read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return {}


def _history(name: str, n: int = 6) -> dict:
    f = CFG / "history" / f"{name}.jsonl"
    out = {"created": None, "accelerator": None, "variant": None, "recent": []}
    if not f.exists():
        return out
    events = []
    for line in f.read_text(encoding="utf-8", errors="ignore").splitlines():
        try:
            events.append(json.loads(line))
        except ValueError:
            continue
    created = [e for e in events if e.get("event_type") == "session_created"]
    if created:
        c = created[-1]
        out.update(created=c.get("timestamp"), accelerator=c.get("accelerator"), variant=c.get("variant"))
        events = events[events.index(c):]
    for e in events[-n:][::-1]:
        if e.get("event_type") == "execution":
            code = (e.get("code") or "").strip().splitlines()
            head = next((l for l in code if l and not l.startswith("%%")), code[0] if code else "")
            outs = e.get("outputs") or []
            text = "".join(o.get("text", "") for o in outs if isinstance(o, dict))[-300:]
            out["recent"].append({"t": e["timestamp"], "kind": "exec", "text": head[:120], "out": text})
        elif e.get("event_type") == "file_operation":
            out["recent"].append({"t": e["timestamp"], "kind": e.get("op"), "text": Path(e.get("remote", "")).name})
    return out


def _runs_dir(base) -> Path:
    return Path(base) / "_runs"


def _tail(path, n=12) -> list[str]:
    try:
        data = Path(path).read_bytes()[-12000:].decode("utf-8", "ignore")
    except OSError:
        return []
    lines = [re.sub(r"\x1b\[[0-9;]*m", "", l).rstrip() for l in re.split(r"[\r\n]+", data)]
    lines = [l for l in lines if l.strip() and "UserWarning" not in l and not l.strip().startswith("self.")]
    return lines[-n:]


def _kind(hw: str, variant: str) -> str:
    hw = (hw or "").upper()
    if (variant or "").upper() == "TPU" or hw.startswith("V5") or hw.startswith("V6"):
        return f"TPU {hw.lower()}"
    if hw in ("", "NONE") or (variant or "").upper() == "DEFAULT":
        return "CPU"
    return f"GPU {hw}"


def status(base, max_age: float = 10.0) -> dict:
    """Snapshot of Colab for the notebook page (cached a few seconds; the CLI is slow)."""
    if _CACHE["data"] and time.time() - _CACHE["t"] < max_age:
        return _CACHE["data"]
    data = {"ok": True, "checked": datetime.now(timezone.utc).isoformat(timespec="seconds"),
            "sessions": [], "orphans": [], "balance": None, "rate": None, "error": None}
    try:
        usage = _run("usage")
        m = re.search(r"balance:\s*([\d.]+)", usage)
        data["balance"] = float(m.group(1)) if m else None
        m = re.search(r"rate:\s*([\d.]+)", usage)
        data["rate"] = float(m.group(1)) if m else None
        listed = [m.groupdict() for m in map(_LINE.match, _run("sessions").splitlines()) if m]
    except (OSError, subprocess.SubprocessError) as e:
        data.update(ok=False, error=str(e))
        listed = []
    named = _named_sessions()
    by_endpoint = {v.get("endpoint"): k for k, v in named.items() if isinstance(v, dict)}
    runs = {}
    for f in _runs_dir(base).glob("*.json") if _runs_dir(base).exists() else []:
        try:
            runs[f.stem] = json.loads(f.read_text(encoding="utf-8"))
        except ValueError:
            pass
    for s in listed:
        name = s["name"] if s["name"] not in ("?", "") else by_endpoint.get(s["endpoint"])
        if not name:
            data["orphans"].append({"endpoint": s["endpoint"], "kind": _kind(s["hw"], s["variant"])})
            continue
        h = _history(name)
        run = runs.get(name, {})
        started = h["created"]
        data["sessions"].append({
            "name": name, "endpoint": s["endpoint"], "kind": _kind(s["hw"], s["variant"]),
            "shape": s["shape"], "started": started,
            "minutes": round((datetime.now(timezone.utc) - datetime.fromisoformat(started)).total_seconds() / 60, 1)
            if started else None,
            "project": run.get("project"), "script": run.get("script"), "run_started": run.get("started"),
            "env": run.get("env") or {},
            "log": _tail(run["log"]) if run.get("log") else [], "recent": h["recent"],
        })
    # Runs whose session is gone: show the last one per project as finished.
    live = {s["name"] for s in data["sessions"]}
    data["finished"] = sorted(({"name": k, **{x: v.get(x) for x in ("project", "script", "started", "ended", "env")}}
                               for k, v in runs.items() if k not in live), key=lambda r: r.get("started") or "",
                              reverse=True)[:5]
    data["allocations"] = allocations(base)
    data["params"] = PARAMS
    from . import cloud
    data["cloud_sync"] = cloud.summary(base)
    _CACHE.update(t=time.time(), data=data)
    return data


def stop(name: str) -> str:
    _CACHE["t"] = 0
    return _run("stop", "-s", name, timeout=120)


def orphans(release: bool = False) -> list[str]:
    """List (or release) billed runtimes that no named local session owns."""
    py = _cli_python()
    if not py:
        raise FileNotFoundError("colab CLI not found")
    code = ("import json,os,sys\nfrom colab_cli.common import state\n"
            "p=os.path.expanduser('~/.config/colab-cli/sessions.json')\n"
            "try: known={v.get('endpoint') for v in json.load(open(p, encoding='utf-8')).values()}\n"
            "except Exception: known=set()\n"
            "for a in state.client.list_assignments():\n"
            "    if a.endpoint in known: continue\n"
            "    if sys.argv[1]=='1': state.client.unassign(a.endpoint)\n"
            "    print(a.endpoint)\n")
    r = subprocess.run([py, "-c", code, "1" if release else "0"], capture_output=True, text=True,
                       encoding="utf-8", errors="replace", timeout=120, stdin=subprocess.DEVNULL)
    _CACHE["t"] = 0
    if r.returncode:
        raise RuntimeError(r.stderr.strip()[-300:])
    return [l for l in r.stdout.splitlines() if l.strip()]


def _now() -> str:
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def record_allocation(base, accel: str, seconds: float, result: str, session: str = "",
                      error: str = "") -> dict:
    """Append one runtime request to the connection ledger."""
    d = _runs_dir(base)
    d.mkdir(parents=True, exist_ok=True)
    row = {"t": _now(), "accel": accel, "seconds": round(seconds, 1), "result": result, "session": session}
    if error:
        row["error"] = error[-200:]
    with open(d / "allocations.jsonl", "a", encoding="utf-8") as fh:
        fh.write(json.dumps(row, ensure_ascii=False) + "\n")
    return row


def allocations(base, n: int = 60) -> dict:
    """Ledger summary per accelerator plus the last n attempts (the page buckets them by local hour)."""
    f = _runs_dir(base) / "allocations.jsonl"
    rows = []
    if f.exists():
        for line in f.read_text(encoding="utf-8", errors="ignore").splitlines():
            try:
                rows.append(json.loads(line))
            except ValueError:
                pass
    summary = {}
    for r in rows:
        a = summary.setdefault(r.get("accel", "?"), {"attempts": 0, "ok": 0, "timeout": 0, "failed": 0, "waits": []})
        a["attempts"] += 1
        res = r.get("result") if r.get("result") in ("ok", "timeout") else "failed"
        a[res] += 1
        if res == "ok":
            a["waits"].append(r.get("seconds") or 0)
    for a in summary.values():
        w = sorted(a.pop("waits"))
        a["median_wait"] = (w[len(w) // 2] if len(w) % 2 else (w[len(w) // 2 - 1] + w[len(w) // 2]) / 2) if w else None
        a["max_wait"] = w[-1] if w else None
    return {"summary": summary, "recent": rows[-n:]}


def _request(session: str, flag: str, accel: str, wait: int, base) -> bool:
    t0 = time.time()
    try:
        exe = colab_bin()
        if not exe:
            raise FileNotFoundError("colab CLI not found")
        r = subprocess.run([exe, "new", "-s", session, flag, accel], stdin=subprocess.DEVNULL,
                           capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=wait)
        if r.returncode == 0:
            record_allocation(base, accel, time.time() - t0, "ok", session)
            return True
        record_allocation(base, accel, time.time() - t0, "failed", session, (r.stdout or "") + (r.stderr or ""))
    except subprocess.TimeoutExpired:
        record_allocation(base, accel, time.time() - t0, "timeout", session)
    except subprocess.SubprocessError as e:
        record_allocation(base, accel, time.time() - t0, "failed", session, str(e))
    # A `colab new` killed mid-assignment can leave a billed runtime without a session name.
    for step in (lambda: _run("stop", "-s", session, timeout=120), lambda: orphans(release=True)):
        try:
            step()
        except Exception:  # noqa: BLE001  (best-effort cleanup)
            pass
    return False


def new_runtime(session: str, base, gpu_wait: int = GPU_WAIT, tpu_wait: int = TPU_WAIT) -> str | None:
    """v5e1 TPU first (user rule, 2026-12-03), then G4 GPU if gpu_wait > 0; None means ask the user."""
    _CACHE["t"] = 0
    if _request(session, "--tpu", "v5e1", tpu_wait, base):
        return "v5e1"
    if gpu_wait and _request(session, "--gpu", "G4", gpu_wait, base):
        return "G4"
    return None


def env_cell(env: dict) -> str:
    """Python source that sets the run parameters in the VM kernel (values quoted, never executed)."""
    bad = [k for k in env if not re.fullmatch(r"[A-Z_][A-Z0-9_]*", k)]
    if bad:
        raise ValueError(f"bad parameter name(s): {bad}")
    return "import os\n" + "".join(f"os.environ[{json.dumps(k)}] = {json.dumps(str(v))}\n" for k, v in env.items())


def run_env(project: str | None = None, quick: bool = False, data: str | None = None,
            skip_install: bool = False, extra: list[str] | None = None) -> dict:
    env = {}
    if project:
        env["BIOFLOW_PROJECT"] = project
    env["BIOFLOW_QUICK"] = "1" if quick else "0"
    if data:
        env["BIOFLOW_DATA"] = data
    if skip_install:
        env["BIOFLOW_SKIP_INSTALL"] = "1"
    for kv in extra or []:
        k, sep, v = kv.partition("=")
        if not sep:
            raise ValueError(f"--env needs KEY=VALUE, got {kv!r}")
        env[k.strip()] = v
    return env


def run_script(base, session: str, script: str, env: dict, project: str | None, log: str | None,
               timeout: int = 0, transfer: str = "none", pulls: list[str] | None = None,
               remote: str = "gdrive", stop_after: bool = False) -> int:
    """Set the parameters in the session, register the run, execute the script (output to log).

    transfer (needs a project): 'rclone' copies inputs Drive -> VM and results VM -> Drive inside
    Google's network (bioflow.drive_sync), 'upload' moves them through this computer (tar), 'auto'
    picks rclone when the rclone.conf has the remote, else upload; 'none' moves nothing. Results go
    back even when the script fails; stop_after ends the VM (`colab stop`) whatever happened."""
    exe = colab_bin()
    if not exe:
        raise FileNotFoundError("colab CLI not found")
    from . import drive_sync as ds
    mode, why = ds.transfer_mode(transfer, remote) if project else ("none", "")
    if mode != "none":
        env = {"BIOFLOW_PROJECTS": ds.VM_BASE, **env}
        print(f"transfer: {mode}" + (f" ({why})" if why else ""), flush=True)
    rc = 1
    _LAST_RC.pop(session, None)
    try:
        if project and mode == "rclone" and remote == "gdrive":
            from . import cloud
            with cloud.project_lock(base, project):
                pending = cloud.summary(base)["pending"].get(ds.program_of(project), {})
                if set(pending.get("origins", [])) - {"gdrive"}:
                    raise RuntimeError("百度网盘有待同步或冲突，请先用独立 Colab 同步该课题")
                return _run_script(exe, base, session, script, env, project, log, timeout, mode, pulls, remote, stop_after)
        return _run_script(exe, base, session, script, env, project, log, timeout, mode, pulls, remote, stop_after)
    except Exception as e:  # noqa: BLE001
        rc = f"error: {e}"[:300]
        raise
    finally:
        record_end(base, session, project, script, log, rc if isinstance(rc, str) else _LAST_RC.get(session, 1))


_LAST_RC: dict = {}


def _run_script(exe, base, session, script, env, project, log, timeout, mode, pulls, remote, stop_after) -> int:
    from . import drive_sync as ds
    rc = 1
    try:
        r = subprocess.run([exe, "exec", "-s", session], input=env_cell(env), capture_output=True, text=True,
                           encoding="utf-8", errors="replace", timeout=120)
        if r.returncode:
            raise RuntimeError((r.stdout + r.stderr)[-300:])
        register(base, session, project, script, log, {**env, **({"TRANSFER": mode} if mode != "none" else {})})
        ds.stage_in(session, base, project, mode, pulls, remote)
        cmd = [exe, "exec", "-s", session, "-f", script, "--timeout", str(timeout)]
        if log:
            with open(log, "w", encoding="utf-8") as fh:
                rc = subprocess.run(cmd, stdin=subprocess.DEVNULL, stdout=fh, stderr=subprocess.STDOUT).returncode
        else:
            rc = subprocess.run(cmd, stdin=subprocess.DEVNULL).returncode
        _LAST_RC[session] = rc
        return rc
    finally:
        try:  # the kernel's object inventory for the notebook's 环境 pane (a few KB, also after a failure)
            from . import envinspect
            envinspect.snapshot(base, session, project, source="auto", timeout=90)
        except Exception as e:  # noqa: BLE001
            print(f"environment snapshot skipped: {e}"[:200], flush=True)
        try:
            if mode != "none":
                synced = ds.stage_out(session, base, project, mode, remote, log)
                if project and rc == 0 and mode == "rclone" and remote == "gdrive":
                    from . import cloud
                    cloud.enqueue(base, project, "gdrive")
                print("note sync:", ", ".join(synced) or "nothing", flush=True)
        finally:
            if stop_after:
                try:
                    stop(session)
                finally:
                    finish(base, session)


def register(base, session: str, project: str | None, script: str | None, log: str | None,
             env: dict | None = None) -> Path:
    d = _runs_dir(base)
    d.mkdir(parents=True, exist_ok=True)
    f = d / f"{session}.json"
    f.write_text(json.dumps({"session": session, "project": project, "script": script,
                             "log": str(Path(log).resolve()) if log else None, "env": env or {},
                             "started": datetime.now(timezone.utc).isoformat(timespec="seconds")},
                            ensure_ascii=False, indent=2), encoding="utf-8")
    return f


def record_end(base, session: str, project: str | None, script: str | None, log: str | None, rc) -> dict:
    """A run ended (finished, failed or crashed): note it in _runs/<session>.json and append one line to
    _runs/events.jsonl. The Antigravity plugin's sidecar watches that file and wakes the conversation
    that started the run, so nobody has to keep a chat open while Colab works."""
    d = _runs_dir(base)
    d.mkdir(parents=True, exist_ok=True)
    ended = datetime.now(timezone.utc).isoformat(timespec="seconds")
    f = d / f"{session}.json"
    rec = {}
    if f.exists():
        try:
            rec = json.loads(f.read_text(encoding="utf-8"))
        except ValueError:
            rec = {}
    rec.update(ended=ended, rc=rc)
    f.write_text(json.dumps(rec, ensure_ascii=False, indent=2), encoding="utf-8")
    ev = {"event": "run_end", "session": session, "project": project, "script": script, "rc": rc,
          "ok": rc == 0, "started": rec.get("started"), "ended": ended,
          "log": str(Path(log).resolve()) if log else None, "log_tail": _tail(log, 15) if log else []}
    with open(d / "events.jsonl", "a", encoding="utf-8") as fh:
        fh.write(json.dumps(ev, ensure_ascii=False) + "\n")
    return ev


def detach(argv: list[str], base, session: str) -> Path:
    """Start `colab_monitor run …` in its own process group and return at once (the run goes on after the
    agent's command, and the shell, end). Output goes to _runs/<session>.out."""
    d = _runs_dir(base)
    d.mkdir(parents=True, exist_ok=True)
    out = d / f"{session}.out"
    args = [a for a in argv if a != "--detach"]
    kw = {"start_new_session": True} if os.name != "nt" else {
        "creationflags": getattr(subprocess, "DETACHED_PROCESS", 0) | getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)}
    with open(out, "w", encoding="utf-8") as fh:
        subprocess.Popen([sys.executable, "-m", "bioflow.colab_monitor", *args], stdin=subprocess.DEVNULL,
                         stdout=fh, stderr=subprocess.STDOUT, cwd=str(Path(__file__).resolve().parent.parent), **kw)
    return out


def finish(base, session: str) -> None:
    f = _runs_dir(base) / f"{session}.json"
    if f.exists():
        d = json.loads(f.read_text(encoding="utf-8"))
        d["ended"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
        f.write_text(json.dumps(d, ensure_ascii=False, indent=2), encoding="utf-8")


def main(argv=None, prog="python -m bioflow colab"):
    import argparse
    from .project import default_base
    ap = argparse.ArgumentParser(prog=prog)
    ap.add_argument("--base", default=None)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("start", help="register what runs in a session")
    a.add_argument("session"); a.add_argument("--project"); a.add_argument("--script"); a.add_argument("--log")
    a = sub.add_parser("end"); a.add_argument("session")
    a = sub.add_parser("orphans"); a.add_argument("--release", action="store_true")
    a = sub.add_parser("new", help="v5e1 TPU first (optional G4 fallback), every attempt goes into the ledger")
    a.add_argument("session"); a.add_argument("--gpu-wait", type=int, default=GPU_WAIT)
    a.add_argument("--tpu-wait", type=int, default=TPU_WAIT)
    a = sub.add_parser("run", help="set run parameters in the session, register and execute a script")
    a.add_argument("session"); a.add_argument("script")
    a.add_argument("--project"); a.add_argument("--quick", action="store_true")
    a.add_argument("--data"); a.add_argument("--skip-install", action="store_true")
    a.add_argument("--env", action="append", default=[], metavar="KEY=VALUE")
    a.add_argument("--log"); a.add_argument("--timeout", type=int, default=0)
    a.add_argument("--transfer", choices=["auto", "rclone", "upload", "none"], default="auto",
                   help="how inputs and results move (with --project): rclone = VM <-> Drive directly")
    a.add_argument("--pull", action="append", default=[], metavar="PATH",
                   help="input inside the big project to copy to the VM first, e.g. data/processed/GSE1")
    a.add_argument("--remote", default="gdrive", help="rclone remote for Google Drive")
    a.add_argument("--stop", action="store_true", help="colab stop at the end, also after a failure")
    a.add_argument("--detach", action="store_true",
                   help="start in the background and return at once; the end goes into _runs/events.jsonl, "
                        "which the Antigravity plugin watches to wake the conversation")
    a = sub.add_parser("drive", help="check the rclone route (local rclone.conf with the gdrive remote)")
    a.add_argument("--remote", default="gdrive")
    a = sub.add_parser("env", help="object inventory of the session's kernel for the notebook's 环境 pane")
    a.add_argument("session"); a.add_argument("--project")
    sub.add_parser("allocations", help="connection ledger summary")
    sub.add_parser("status")
    args = ap.parse_args(argv)
    base = args.base or default_base()
    if args.cmd == "start":
        print(register(base, args.session, args.project, args.script, args.log))
    elif args.cmd == "end":
        finish(base, args.session)
    elif args.cmd == "new":
        got = new_runtime(args.session, base, args.gpu_wait, args.tpu_wait)
        print(got or "No G4 or v5e1: ask the user before using CPU")
        sys.exit(0 if got else 3)
    elif args.cmd == "run" and args.detach:
        argv = list(sys.argv[1:] if argv is None else argv)
        if args.base is None:
            argv = ["--base", str(base), *argv]
        out = detach(argv, base, args.session)
        print(f"started in the background; output: {out}\nWhen it ends, a line goes into "
              f"{_runs_dir(base) / 'events.jsonl'} (the BioFlow plugin wakes this conversation).")
    elif args.cmd == "run":
        env = run_env(args.project, args.quick, args.data, args.skip_install, args.env)
        sys.exit(run_script(base, args.session, args.script, env, args.project, args.log, args.timeout,
                            transfer=args.transfer, pulls=args.pull, remote=args.remote, stop_after=args.stop))
    elif args.cmd == "drive":
        from . import drive_sync as ds
        st = ds.check(args.remote)
        print(f"rclone.conf: {st['conf'] or '缺失'} | remotes: {', '.join(st['remotes']) or '无'}")
        print(f"Drive 位置: {st['remote']}:{st['root']}")
        print("状态: 可以直连（VM <-> Drive）" if st["ok"] else f"状态: 退回经本机传输。{st['why']}")
        sys.exit(0 if st["ok"] else 1)
    elif args.cmd == "env":
        from . import envinspect
        snap = envinspect.snapshot(base, args.session, args.project)
        mb = lambda b: f"{(b or 0) / 1e6:,.1f} MB"
        for v in snap["vars"]:
            shape = f"{v['n_obs']:,} × {v['n_vars']:,}" if "n_obs" in v else "×".join(map(str, v.get("shape", [])))
            print(f"{v['name']:<24} {v['type']:<28} {shape:<18} {mb(v.get('bytes'))}")
        print(f"→ {envinspect.env_dir(base) / (args.session + '.json')}")
    elif args.cmd == "allocations":
        print(json.dumps(allocations(base)["summary"], ensure_ascii=False, indent=2))
    elif args.cmd == "orphans":
        print("\n".join(orphans(args.release)) or "none")
    else:
        print(json.dumps(status(base, 0), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main(sys.argv[1:], prog="python -m bioflow.colab_monitor")
