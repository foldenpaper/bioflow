"""Run inside /zzz/run. Only notebook records go back through SSH, never datasets."""
from __future__ import annotations

import importlib.util
import json
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from urllib.parse import urlsplit

from .bridge import live, publish
from .stores import Baidu, allowed, bdpan, digest, download, invoke, note, raw, relative

ROOT = Path("/zzz")
LOGIN = ROOT / "百度网盘/工具/bdpan/scripts/login.sh"
RETURN = {"progress.md", "datasets.yaml", "decisions.yaml", "project.json", "todo.md"}


def check():
    print(json.dumps({"home": str(Path.home()), "python": sys.version.split()[0],
                      "bdpan": shutil.which("bdpan"), "aria2c": shutil.which("aria2c"),
                      "BaiduPCS-Go": shutil.which("BaiduPCS-Go"), "login_helper": LOGIN.is_file(),
                      "analysis_packages": {pkg: importlib.util.find_spec(pkg) is not None
                                            for pkg in ("pandas", "yaml", "bioflow")},
                      "free_bytes": shutil.disk_usage(ROOT).free}, ensure_ascii=False))
    if not shutil.which("bdpan") or not LOGIN.is_file():
        raise RuntimeError("缺少官方 bdpan 或登录入口")


def authorize():
    for confirmed in (True, False):
        result = invoke(["bash", str(LOGIN), *(["--confirmed"] if confirmed else [])])
        try:
            data = json.loads(result.stdout).get("data", {})
        except (ValueError, AttributeError):
            break
        if not result.returncode and data.get("status") == "authenticated":
            return
        url = data.get("auth_url", "")
        if confirmed and url.startswith("https://pan.baidu.com/") and urlsplit(url).netloc == "pan.baidu.com":
            print("请在浏览器授权百度网盘，完成后回到此终端按回车。", flush=True)
            print(url, flush=True)
            if sys.stdin.readline() == "\n":
                continue
        break
    raise RuntimeError("未取得本次授权，没有传输数据")


def paths_under(program, topic):
    return [program] + ([program / "topics" / topic] if topic else [])


def fetch(store, dest, files, pulls, topic, notes, previous=None):
    selected = {k: v for k, v in files.items()
                if (any(k == p or k.startswith(p+"/") for p in pulls) if pulls
                    else not topic or k.startswith(f"topics/{topic}/"))}
    for requested in pulls:
        if not any(k == requested or k.startswith(requested+"/") for k in selected):
            raise RuntimeError("百度网盘未找到 " + requested)
    if not selected and (pulls or not notes):
        raise RuntimeError("百度端没有匹配的课题文件")
    for key, old in (previous or {}).items():
        needed = (any(key == p or key.startswith(p+"/") for p in pulls) if pulls
                  else not topic or key.startswith(f"topics/{topic}/"))
        if needed and (key not in selected or selected[key] != old["baidu"]):
            raise RuntimeError("百度端版本有变化，请先跨盘核对 " + key)
    for key, meta in selected.items():
        if meta.get("ambiguous"):
            raise RuntimeError("备份重名或无可靠清单，请指定其他路径或先核对 " + key)
    before = {}
    for key, meta in selected.items():
        if key in notes:
            continue
        path = dest / relative(key)
        path.parent.mkdir(parents=True, exist_ok=True)
        if path.exists() or path.is_symlink():
            raise RuntimeError("目标已存在 " + key)
        tmp = path.with_name(".bioflow-tmp-" + path.name)
        expected = (previous or {}).get(key, {}).get("drive", {}).get("md5")
        before[key] = download(store, key, {**meta, **({"md5": expected} if expected else {})}, tmp)
        if not meta.get("archive") and store.stat(key) != meta:
            raise RuntimeError("下载期间源文件有变化 " + key)
        tmp.rename(path)
    for key, content in notes.items():
        if not note(relative(key)):
            raise ValueError("非法笔记本路径")
        path = dest/key
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content, encoding="utf-8")
    return before


def upload_outputs(store, dest, before, files):
    count = 0
    for path in sorted(dest.rglob("*")):
        key = path.relative_to(dest).as_posix()
        if not path.is_file() or path.is_symlink() or not allowed(key) or note(key):
            continue
        checksum = digest(path)
        if before.get(key) == checksum:
            continue
        if raw(key) and key in files:
            raise RuntimeError("拒绝改动原始数据 " + key)
        if not path.stat().st_size:
            raise RuntimeError("百度网盘不支持空文件 " + key)
        old = live(files.get(key))
        if old and key not in before:
            raise RuntimeError("同名结果未在本次读入，保留服务器副本 " + key)
        with tempfile.TemporaryDirectory() as tmp:
            publish(store, key, path, old, checksum, Path(tmp), before.get(key))
        count += 1
    return count


def run(task):
    if Path.home() != ROOT or Path.cwd() != ROOT or os.access("/root", os.W_OK):
        raise RuntimeError("请从 /zzz/run 的隔离环境启动")
    if task.get("check"):
        check()
        return
    if task["authorize"]:
        authorize()
    bdpan("quota")
    program, topic = task["program"], task["topic"]
    store = Baidu(program, task["archive"])
    job = ROOT/"项目"/program/task["job"]
    base = job/"bioflow_projects"
    dest = base/program
    if job.resolve() != job or not job.is_relative_to(ROOT/"项目"):
        raise RuntimeError("工作目录异常")
    job.mkdir(parents=True, exist_ok=False, mode=0o700)
    print("工作目录", job, flush=True)
    files = store.scan(() if task["script"] else task["pulls"])
    before = fetch(store, dest, files, task["pulls"], topic, task["notes"], task["previous"])
    print("已下载并校验", len(before), "个文件", flush=True)
    if not task["script"]:
        return
    script = job / task["script"]
    script.write_text(task["code"], encoding="utf-8")
    cmd = ["Rscript" if script.suffix.lower() == ".r" else sys.executable, str(script)]
    env = dict(os.environ, BIOFLOW_PROJECTS=str(base), BIOFLOW_PROJECT=task["project"],
               BIOFLOW_RUN_ID=task["job"])
    cwd = paths_under(dest, topic)[-1]
    cwd.mkdir(parents=True, exist_ok=True)
    record = {"job": task["job"], "project": task["project"], "started": time.time(), "inputs": before,
              "script": script.name, "script_md5": digest(script), "python": sys.version.split()[0]}
    log = job/"run.log"
    with log.open("wb") as out:
        code = subprocess.run(cmd, cwd=cwd, env=env, stdin=subprocess.DEVNULL,
                              stdout=out, stderr=subprocess.STDOUT).returncode
    record.update(rc=code, ended=time.time())
    (job/"run.json").write_text(json.dumps(record))
    if code:
        raise RuntimeError(f"分析退出码 {code}，结果保留在服务器。日志 {log}")
    notes = {}
    for directory in paths_under(dest, topic):
        for name in RETURN:
            path = directory/name
            if path.is_file() and path.resolve() == path and path.stat().st_size <= 2_000_000:
                notes[path.relative_to(dest).as_posix()] = path.read_text(encoding="utf-8")
    print("__BIOFLOW_NOTES__" + json.dumps(notes), flush=True)
    print("__BIOFLOW_PUSH__", flush=True)
    print("已上传并校验", upload_outputs(store, dest, before, files), "个文件", flush=True)
