"""Mac control plane: topic lookup, a persistent queue and dedicated Colab handoff."""
from __future__ import annotations

import argparse
import collections
import csv
import hashlib
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import unicodedata
import uuid
import zipfile
from pathlib import Path

from filelock import FileLock, Timeout

from . import baidu_sync, drive_sync, notebook
from .project import default_base, read_meta, topic_id
from .transfer.stores import allowed, relative

BACKUP_CSV = Path.home() / ".local/share/bioflow/drive-to-baidu/备份最终复核.csv"


def fold(value):
    return re.sub(r"[\W_]+", "", unicodedata.normalize("NFKC", value).casefold())


def catalog(base, query=""):
    """Match project names, sub-topic slugs, titles, aliases and dataset IDs without fetching data."""
    result = []
    query = query.strip().replace("/topics/", "/")
    tokens = [fold(s) for s in query.split() if fold(s)]
    for path in notebook.all_topics(base):
        tid = topic_id(path)
        meta = read_meta(path)
        aliases = meta.get("aliases") or []
        if isinstance(aliases, str):
            aliases = [aliases]
        fields = [tid, meta.get("topic") or "", *aliases]
        if re.search(r"(?i)(GSE|GSM|PRJ|SRP|PXD|E-MTAB|EGAS|HRA|SRA|DRP|ERP)[- ]?\d", query):
            fields.extend(str(d.get("id", "")) for d in notebook.read_datasets(path))
        if query and query.casefold() == tid.casefold():
            return [{"id": tid, "title": fields[1]}]
        if not query or (tokens and all(any(t in fold(f) for f in fields) for t in tokens)):
            result.append({"id": tid, "title": fields[1]})
    return result


def resolve(base, query):
    matches = catalog(base, query)
    if not query.strip() or len(matches) != 1:
        names = ", ".join(m["id"] for m in matches)
        raise ValueError("请指定唯一课题。候选 " + (names or "无"))
    return relative(matches[0]["id"])


def archive_index(program, path=None):
    """Only plain, unambiguous rows from the existing audited migration. No credentials."""
    path = Path(path or os.environ.get("BIOFLOW_BACKUP_CSV") or BACKUP_CSV)
    if not path.is_file():
        return {}
    prefix = f"bioflow_projects/{relative(program)}/"
    result = {}
    with path.open(encoding="utf-8-sig", newline="") as fh:
        for row in csv.DictReader(fh):
            original = row["原始相对路径"]
            if not original.startswith(prefix):
                continue
            key = original[len(prefix):]
            if not allowed(key):
                continue
            size, md5 = int(row["文件字节数"]), row["MD5"].lower()
            whole = row["保存形式"] == "整文件" and row["百度目录内的相对路径"] == original
            empty = row["保存形式"] == "空文件路径清单" and size == 0
            if (key in result or not (whole or empty) or size < 0
                    or not re.fullmatch(r"[a-f0-9]{32}", md5)):
                result[key] = {"ambiguous": True, "size": size}
            else:
                result[key] = {"size": size, "md5": md5}
    return result


def state_dir(base):
    scope = str(Path(base).resolve()) + "\n" + drive_sync.drive_root()
    root = Path(os.environ.get("BIOFLOW_SYNC_STATE") or Path.home()/".local/state/bioflow")
    return root / hashlib.sha256(scope.encode()).hexdigest()[:20]


def read(path, default):
    return json.loads(path.read_text(encoding="utf-8")) if path.is_file() else default


def save(path, data):
    path.parent.mkdir(mode=0o700, parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile("w", dir=path.parent, delete=False, encoding="utf-8") as fp:
        json.dump(data, fp, ensure_ascii=False)
    os.replace(fp.name, path)


def summary(base):
    root = state_dir(base)
    return {"pending": read(root/"queue.json", {}), "last": read(root/"last.json", None)}


def change_queue(base, program, origin, *, clear=None):
    program = relative(program).split("/")[0]
    root = state_dir(base)
    root.mkdir(mode=0o700, parents=True, exist_ok=True)
    with FileLock(str(root/"queue.lock"), timeout=10):
        queue = read(root/"queue.json", {})
        if clear is not None:
            if queue.get(program) == clear:
                queue.pop(program)
        else:
            origins = set(queue.get(program, {}).get("origins", []))
            queue[program] = {"origins": sorted(origins | {origin}), "time": time.time_ns()}
        save(root/"queue.json", queue)


def enqueue(base, project, origin):
    change_queue(base, project, origin)
    print(f"跨盘待同步 {project} ({origin})", flush=True)


def project_lock(base, program):
    """Exclude the bridge while a compute environment is publishing a project."""
    root = state_dir(base)
    root.mkdir(mode=0o700, parents=True, exist_ok=True)
    return FileLock(str(root / (relative(program).split("/")[0] + ".lock")), timeout=0)


def worker_zip(target):
    with zipfile.ZipFile(target, "w", compression=zipfile.ZIP_DEFLATED) as z:
        for path in (Path(__file__).parent/"transfer").glob("*.py"):
            z.write(path, f"transfer/{path.name}")


def session_setup(session, action):
    """Keep login URLs out of Colab's notebook output and the project's run records."""
    remote = "/tmp/bioflow-setup-" + uuid.uuid4().hex
    with tempfile.TemporaryDirectory() as local:
        helper = Path(__file__).parent / "transfer/setup_colab.py"
        try:
            drive_sync._exec_code(session, f"import os\nos.mkdir({remote!r}, 0o700)", "准备临时目录")
            drive_sync._upload(session, helper, remote + "/setup.py", "上传网盘工具检查程序")
            if action == "prepare":
                bootstrap = drive_sync.RCLONE_BOOTSTRAP + "\nprint(rclone_bin())"
                drive_sync._exec_code(session, bootstrap, "准备 rclone", timeout=600)
            code = ("import subprocess, sys\n"
                    f"subprocess.run([sys.executable, '-c', \"from setup import setup; setup('{action}', '.')\"], "
                    f"cwd={remote!r}, check=True)\n")
            drive_sync._exec_code(session, code, "检查同步环境", timeout=600)
            result = Path(local)/"status.json"
            drive_sync._check(drive_sync._colab("download", "-s", session, remote+"/status.json", str(result)),
                              "读取工具状态")
            status = json.loads(result.read_text())
        finally:
            drive_sync._exec_code(session, f"import shutil\nshutil.rmtree({remote!r}, ignore_errors=True)",
                                  "清理临时文件")
    url = status.pop("url", None)
    if url and action == "authorize":
        print("请在浏览器授权百度网盘，完成后回到终端按回车。", url, flush=True)
        input()
        return session_setup(session, "confirm")
    print(json.dumps(status, ensure_ascii=False))
    return 0 if all(status.values()) else 1


def bridge_job(session, task):
    """Only code, metadata, and one restricted rclone configuration cross the Mac."""
    conf = baidu_sync.find_rclone_conf()
    if not conf:
        raise RuntimeError("未配置 rclone")
    section = baidu_sync.remote_section(conf, task["remote"])
    remote = "/tmp/bioflow-sync-" + uuid.uuid4().hex
    with tempfile.TemporaryDirectory(prefix="bioflow-sync-") as local:
        folder = Path(local)
        worker_zip(folder/"worker.zip")
        save(folder/"task.json", task)
        (folder/"rclone.conf").write_text(section, encoding="utf-8")
        setup = (f"import os, shutil\nos.mkdir({remote!r}, 0o700)\n"
                 "_bf_path = os.path.expanduser('~/.local/bin') + ':' + os.environ['PATH']\n"
                 "assert shutil.which('bdpan', path=_bf_path) and shutil.which('rclone', path=_bf_path), "
                 "'Run colab sync SESSION --prepare first'\n")
        try:
            drive_sync._exec_code(session, setup, "检查独立 Colab 及网盘工具")
            for name in ("worker.zip", "task.json", "rclone.conf"):
                drive_sync._upload(session, folder/name, f"{remote}/{name}", "上传同步程序或配置")
            script = ("import subprocess, sys\n"
                      "subprocess.run([sys.executable, '-c', "
                      "\"import sys; sys.path.insert(0,'worker.zip'); from transfer.bridge import run; run('.')\", "
                      f"], cwd={remote!r}, env=dict(os.environ, PATH=_bf_path), check=True)\n")
            drive_sync._exec_code(session, script, "执行跨盘同步", timeout=86400)
            result = folder/"result.json"
            drive_sync._check(drive_sync._colab("download", "-s", session, f"{remote}/result.json",
                                               str(result), timeout=600), "下载同步清单")
            return json.loads(result.read_text(encoding="utf-8"))
        finally:
            try:
                drive_sync._exec_code(session, f"import shutil\nshutil.rmtree({remote!r}, ignore_errors=True)",
                                      "清理临时同步目录", timeout=60)
            except (RuntimeError, OSError, subprocess.SubprocessError):
                print(f"未能确认临时配置已清理，请检查 {session} 的 {remote}", file=sys.stderr)


def sync_one(base, program, session, apply, limit=None):
    if "/" in relative(program):
        raise ValueError("必须按主课题同步")
    root = state_dir(base)
    root.mkdir(mode=0o700, parents=True, exist_ok=True)
    with FileLock(str(root/"bridge.lock"), timeout=0), project_lock(base, program):
        if apply:
            # A Ctrl-C, CLI disconnect or VM loss must leave a retryable ticket even
            # when this was an explicit first scan, not an already queued project.
            change_queue(base, program, "incomplete")
        queued = summary(base)["pending"].get(program)
        state = root/(program + ".state.json")
        folder = program if program.startswith("_") else drive_sync.drive_rel(base, program)
        task = dict(program=program, folder=folder, apply=apply, root=drive_sync.drive_root(), remote="gdrive",
                    previous=read(state, {}), archive=archive_index(program), limit=limit)
        result = bridge_job(session, task)
        actions = result["actions"]
        counts = collections.Counter(v["action"] for v in actions.values())
        blockers = sum(counts[k] for k in ("missing", "failed", "conflict"))
        report = dict(program=program, applied=apply, counts=dict(counts), total=result["total"],
                      blocked=blockers, time=time.time(), session=session)
        save(root/(program+".report.json"), {**report, "files": actions})
        save(root/"last.json", report)
        if apply:
            save(state, result["state"])
            if blockers:
                change_queue(base, program, "review")
            elif counts["deferred"]:
                change_queue(base, program, "incomplete")
            elif queued:
                change_queue(base, program, "", clear=queued)
        print(json.dumps(report, ensure_ascii=False), root/(program+".report.json"), flush=True)
        return 2 if blockers else 3 if counts["deferred"] else 0


def main(argv):
    ap = argparse.ArgumentParser(prog="bioflow colab sync", description="独立 Colab 双向增量同步，默认只预览")
    ap.add_argument("session", nargs="?", help="独立同步会话名称，需已登录 bdpan 并有 rclone")
    ap.add_argument("--project", action="append", help="优先处理的课题名或 ID，可多次指定")
    ap.add_argument("--all", action="store_true", help="队列和全部本地课题")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--status", action="store_true")
    mode.add_argument("--check", action="store_true", help="检查独立 Colab 上的工具，不登录或读取课题")
    mode.add_argument("--prepare", action="store_true", help="仅在指定 Colab 中准备 bdpan 和 rclone")
    mode.add_argument("--authorize", action="store_true", help="通过百度官方网页为指定 Colab 授权")
    mode.add_argument("--apply", action="store_true", help="执行预览所用同一套规则，默认不写入云端")
    ap.add_argument("--interval-minutes", type=int, help="每隔 N 分钟处理一轮，前台运行，Ctrl-C 退出")
    ap.add_argument("--limit", type=int, help="每个课题每轮最多核对或复制的文件数，余项保留在队列")
    args = ap.parse_args(argv)
    base = default_base()
    if args.status:
        print(json.dumps(summary(base), ensure_ascii=False, indent=2))
        return 0
    if not args.session or not re.fullmatch(r"[\w][\w.-]*", args.session):
        ap.error("请指定已就绪的独立同步会话")
    run = read(base/"_runs"/(args.session+".json"), {})
    if run.get("project") and not run.get("ended"):
        ap.error("请使用单独的会话，不能占用正在执行分析的 Colab")
    for action in ("check", "prepare", "authorize"):
        if getattr(args, action):
            return session_setup(args.session, action)
    if args.interval_minutes is not None and args.interval_minutes < 1:
        ap.error("轮询间隔必须大于零")
    if args.limit is not None and args.limit < 1:
        ap.error("每轮文件数必须大于零")
    priority = [resolve(base, q).split("/")[0] if q != "_library" else q for q in args.project or []]
    while True:
        projects = priority.copy()
        if not priority or args.all:
            projects.extend(summary(base)["pending"])
        if args.all:
            projects.extend(item["id"].split("/")[0] for item in catalog(base))
            if (base/"_library").is_dir():
                projects.append("_library")
        if not projects:
            print("无待同步课题", flush=True)
        rc = 0
        for program in dict.fromkeys(projects):
            try:
                rc = max(rc, sync_one(base, program, args.session, args.apply, args.limit))
            except Timeout:
                print(f"{program} 正在读写或同步，本轮跳过", file=sys.stderr)
                rc = 2
            except (RuntimeError, OSError, subprocess.SubprocessError) as exc:
                if args.apply:
                    change_queue(base, program, "retry")
                print(f"{program} 同步未完成 {exc}", file=sys.stderr)
                rc = 2
        if not args.interval_minutes:
            return rc
        time.sleep(60 * args.interval_minutes)
