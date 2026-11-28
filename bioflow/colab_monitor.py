"""Colab runtime monitor for the project notebook (Mac side, needs the `colab` CLI).

Sources, all local:
- `colab sessions` / `colab usage`: live runtimes on the account and the compute-unit balance.
- ~/.config/colab-cli/sessions.json + history/<name>.jsonl: which named session owns which
  runtime, when it was created, accelerator, recent cells.
- <projects>/_runs/<session>.json: what an agent is running there (project, script, local log).
  Agents register a run so the page can show it:

    python -m bioflow.colab_monitor start <session> --project P --script notebooks/run_plan.py --log $W/run.log
    python -m bioflow.colab_monitor end <session>          # after `colab stop`
    python -m bioflow.colab_monitor orphans [--release]   # runtimes no named session owns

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


def colab_bin() -> str | None:
    return shutil.which("colab") or next((str(p) for p in [Path.home() / ".local/bin/colab"] if p.exists()), None)


def _run(*args, timeout=40) -> str:
    exe = colab_bin()
    if not exe:
        raise FileNotFoundError("colab CLI not found")
    r = subprocess.run([exe, *args], stdin=subprocess.DEVNULL, capture_output=True, text=True,
                       timeout=timeout)
    return (r.stdout or "") + (r.stderr or "")


def _cli_python() -> str | None:
    """The interpreter the colab CLI was installed with (its shebang)."""
    exe = colab_bin()
    if not exe:
        return None
    first = Path(exe).read_text(errors="ignore").splitlines()[0]
    return first[2:].strip() if first.startswith("#!") else None


def _named_sessions() -> dict:
    try:
        return json.loads((CFG / "sessions.json").read_text())
    except (OSError, ValueError):
        return {}


def _history(name: str, n: int = 6) -> dict:
    f = CFG / "history" / f"{name}.jsonl"
    out = {"created": None, "accelerator": None, "variant": None, "recent": []}
    if not f.exists():
        return out
    events = []
    for line in f.read_text(errors="ignore").splitlines():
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
            runs[f.stem] = json.loads(f.read_text())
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
            "log": _tail(run["log"]) if run.get("log") else [], "recent": h["recent"],
        })
    # Runs whose session is gone: show the last one per project as finished.
    live = {s["name"] for s in data["sessions"]}
    data["finished"] = sorted(({"name": k, **{x: v.get(x) for x in ("project", "script", "started", "ended")}}
                               for k, v in runs.items() if k not in live), key=lambda r: r.get("started") or "",
                              reverse=True)[:5]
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
            "try: known={v.get('endpoint') for v in json.load(open(p)).values()}\n"
            "except Exception: known=set()\n"
            "for a in state.client.list_assignments():\n"
            "    if a.endpoint in known: continue\n"
            "    if sys.argv[1]=='1': state.client.unassign(a.endpoint)\n"
            "    print(a.endpoint)\n")
    r = subprocess.run([py, "-c", code, "1" if release else "0"], capture_output=True, text=True,
                       timeout=120, stdin=subprocess.DEVNULL)
    _CACHE["t"] = 0
    if r.returncode:
        raise RuntimeError(r.stderr.strip()[-300:])
    return [l for l in r.stdout.splitlines() if l.strip()]


def register(base, session: str, project: str | None, script: str | None, log: str | None) -> Path:
    d = _runs_dir(base)
    d.mkdir(parents=True, exist_ok=True)
    f = d / f"{session}.json"
    f.write_text(json.dumps({"session": session, "project": project, "script": script,
                             "log": str(Path(log).resolve()) if log else None,
                             "started": datetime.now(timezone.utc).isoformat(timespec="seconds")},
                            ensure_ascii=False, indent=2), encoding="utf-8")
    return f


def finish(base, session: str) -> None:
    f = _runs_dir(base) / f"{session}.json"
    if f.exists():
        d = json.loads(f.read_text())
        d["ended"] = datetime.now(timezone.utc).isoformat(timespec="seconds")
        f.write_text(json.dumps(d, ensure_ascii=False, indent=2), encoding="utf-8")


def main(argv=None):
    import argparse
    from .project import default_base
    ap = argparse.ArgumentParser(prog="python -m bioflow.colab_monitor")
    ap.add_argument("--base", default=None)
    sub = ap.add_subparsers(dest="cmd", required=True)
    a = sub.add_parser("start", help="register what runs in a session")
    a.add_argument("session"); a.add_argument("--project"); a.add_argument("--script"); a.add_argument("--log")
    a = sub.add_parser("end"); a.add_argument("session")
    a = sub.add_parser("orphans"); a.add_argument("--release", action="store_true")
    sub.add_parser("status")
    args = ap.parse_args(argv)
    base = args.base or default_base()
    if args.cmd == "start":
        print(register(base, args.session, args.project, args.script, args.log))
    elif args.cmd == "end":
        finish(base, args.session)
    elif args.cmd == "orphans":
        print("\n".join(orphans(args.release)) or "none")
    else:
        print(json.dumps(status(base, 0), ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main(sys.argv[1:])
