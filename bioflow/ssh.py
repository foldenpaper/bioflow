"""Launch a single, session-isolated SSH job from a Mac topic query."""
from __future__ import annotations

import argparse
import base64
import datetime
import io
import json
import re
import subprocess
import tempfile
import uuid
from pathlib import Path

from . import cloud, drive_sync, notebook
from .project import default_base
from .transfer.stores import ARCHIVE, LIVE, allowed, note, relative

# The SSH command is constant. Query, filenames, notebook edits and code never enter a shell.
BOOTSTRAP = """import base64,json,sys,tempfile
from pathlib import Path
with tempfile.TemporaryDirectory(dir='/tmp') as d:
    path=Path(d)/'worker.zip'
    path.write_bytes(base64.b64decode(sys.stdin.buffer.readline()))
    sys.path.insert(0,str(path))
    from transfer.ssh_worker import run
    try:
        run(json.loads(sys.stdin.buffer.readline()))
    except (RuntimeError, OSError, ValueError) as exc:
        print(str(exc),file=sys.stderr)
        sys.exit(1)
"""


def ssh(host, task, base):
    import shlex
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", host):
        raise ValueError("请使用 SSH 配置中的主机别名")
    worker = io.BytesIO()
    cloud.worker_zip(worker)
    cmd = ["ssh", "-T", "-o", "BatchMode=yes", "-o", "StrictHostKeyChecking=yes",
           "-o", "ConnectTimeout=15", host, "/zzz/run python -B -u -c " + shlex.quote(BOOTSTRAP)]
    with subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True,
                          encoding="utf-8") as proc:
        try:
            proc.stdin.write(base64.b64encode(worker.getvalue()).decode() + "\n")
            proc.stdin.write(json.dumps(task) + "\n")
            proc.stdin.flush()
            for line in proc.stdout:
                if line.strip() == "__BIOFLOW_PUSH__":
                    cloud.enqueue(base, task["program"], "baidu")
                elif line.startswith("__BIOFLOW_NOTES__"):
                    merge_notes(base, task["program"], json.loads(line[len("__BIOFLOW_NOTES__"):]))
                else:
                    print(line, end="", flush=True)
                    if line.startswith("https://pan.baidu.com/") and task.get("authorize"):
                        input()
                        proc.stdin.write("\n")
                        proc.stdin.flush()
            return proc.wait()
        except BaseException:
            proc.terminate()
            raise


def merge_notes(base, program, records):
    with tempfile.TemporaryDirectory() as tmp:
        for key, content in records.items():
            if not note(relative(key)) or Path(key).name not in drive_sync.RETURN_FILES:
                raise ValueError("意外的笔记本文件")
            dest = Path(tmp)/program/key
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_text(content, encoding="utf-8")
        notebook.sync_projects(tmp, base)


def main(argv):
    ap = argparse.ArgumentParser(prog="bioflow run ssh", description="从百度网盘直拉到 SSH，可接着运行分析脚本")
    ap.add_argument("query", nargs="?", help="课题名、关键词、数据集编号或主课题/子课题")
    ap.add_argument("--host", default="bio-server")
    ap.add_argument("--pull", action="append", default=[], help="主课题下的相对路径，可重复使用")
    ap.add_argument("--script", type=Path, help="本地 Python 或 R 脚本，在服务器课题目录执行")
    ap.add_argument("--find", action="store_true", help="仅查看本地匹配和备份清单")
    ap.add_argument("--check", action="store_true", help="只读核对 SSH 环境")
    ap.add_argument("--authorize", action="store_true", help="发起仅在当前 SSH 隔离会话内有效的官方授权")
    args = ap.parse_args(argv)
    base = default_base()
    if args.check:
        return ssh(args.host, {"check": True}, base)
    if args.find:
        rows = cloud.catalog(base, args.query or "")
        for row in rows:
            tid = row["id"]
            prog = tid.split("/")[0]
            rel = drive_sync.topic_rel(tid)
            location = prog + ("/" + rel if rel else "")
            files = cloud.archive_index(prog)
            n = sum(not rel or k.startswith(rel+"/") for k in files)
            print(f"{tid}  {row['title']}\n  工作目录 {LIVE}/{location}\n  备份清单 {ARCHIVE}/{location} ({n} 文件路径)")
        return 0 if rows else 1
    if not args.query:
        ap.error("请指定课题名或 --find")
    tid = cloud.resolve(base, args.query)
    program, _, topic = tid.partition("/")
    with cloud.project_lock(base, program):
        return start(args, base, tid, program, topic)


def start(args, base, tid, program, topic):
    pending = cloud.summary(base)["pending"].get(program, {})
    pulls = [relative(k.rstrip("/")) for k in args.pull]
    if any(not allowed(k) for k in pulls):
        raise ValueError("禁止传输临时文件或凭据")
    if set(pending.get("origins", [])) - {"baidu"}:
        raise RuntimeError("有待同步或冲突，先执行 bioflow colab sync <独立会话> --project " + program)
    if not args.authorize:
        raise ValueError("新 SSH 隔离会话没有共享登录。请确认本次授权后使用 --authorize")
    task = {"program": program, "project": tid, "topic": topic, "pulls": pulls,
            "archive": cloud.archive_index(program), "script": None, "notes": {},
            "previous": cloud.read(cloud.state_dir(base)/(program+".state.json"), {})
            if not pending else {},
            "job": datetime.datetime.now().strftime("%Y%m%d-%H%M%S-") + uuid.uuid4().hex[:10],
            "authorize": True}
    if args.script:
        if args.script.suffix.lower() not in (".r", ".py"):
            raise ValueError("脚本仅支持 .py 和 .R")
        task.update(script=args.script.name, code=args.script.read_text(encoding="utf-8"))
        for path in drive_sync._notebook_members(base, tid):
            if path.is_symlink() or path.stat().st_size > 2_000_000:
                raise ValueError("笔记本路径或大小异常")
            task["notes"][path.relative_to(drive_sync.program_dir(base, program)).as_posix()] = \
                path.read_text(encoding="utf-8")
    print(f"已匹配 {tid}，服务器 {args.host}，任务 {task['job']}", flush=True)
    return ssh(args.host, task, base)
