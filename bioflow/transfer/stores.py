"""File operations for the isolated SSH workspace and the dedicated Colab bridge."""
from __future__ import annotations

import hashlib
import json
import re
import shutil
import subprocess
import time
from pathlib import Path, PurePosixPath

ARCHIVE = "Google云盘备份/bioflow_projects"
LIVE = "bioflow_projects"
HISTORY = "bioflow_versions"
NOTES = {"project.json", "progress.md", "todo.md", "datasets.yaml", "decisions.yaml",
         "plan.md", "plan.yaml", "edits.jsonl"}
IGNORED = {".git", ".ipynb_checkpoints", "__pycache__", ".DS_Store", ".licenses",
           ".env", ".ssh", ".config", "rclone.conf", "baidu.json", "_runs", "_gwas_staging",
           "credentials.json", "token.json", "id_rsa", "id_ed25519", ".venv", "edits_read.json"}


def relative(key: str) -> str:
    if (not key or str(PurePosixPath(key)) != key or key.startswith(("/", "-", "~"))
            or any(x in ("", ".", "..") for x in key.split("/"))
            or re.search(r"[\x00-\x1f\\:]", key)):
        raise ValueError(f"非法相对路径 {key!r}")
    return key


def allowed(key: str) -> bool:
    parts = relative(key).split("/")
    return not any(p in IGNORED or p.startswith((".env.", ".~", "~$", ".bioflow-tmp-"))
                   or p.endswith((".part", ".tmp", ".lock", ".aria2", ".pem", ".key",
                                  ".BaiduPCS-Go-downloading", ".crdownload", ".pyc"))
                   for p in parts)


def note(key):
    parts = key.split("/")
    return (len(parts) == 1 or (len(parts) == 3 and parts[0] == "topics")) and parts[-1] in NOTES


def raw(key):
    return "raw" in key.lower().split("/")[:-1]


def digest(path: Path):
    h = hashlib.md5(usedforsecurity=False)
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(4 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def check_file(path, meta):
    if not path.is_file() or path.is_symlink() or path.stat().st_size != meta["size"]:
        raise RuntimeError("文件长度或类型不符合清单")
    md5 = digest(path)
    if meta.get("md5") and md5 != meta["md5"]:
        raise RuntimeError("文件内容校验失败")
    return md5


def invoke(cmd, timeout=300):
    # Never include provider output, account information or signed URLs in raised errors.
    try:
        return subprocess.run(cmd, capture_output=True, stdin=subprocess.DEVNULL, timeout=timeout)
    except (OSError, subprocess.TimeoutExpired) as exc:
        raise RuntimeError(f"{Path(cmd[0]).name} 运行失败 ({type(exc).__name__})") from None


def download(store, key, meta, path):
    for attempt in range(3):
        if shutil.disk_usage(path.parent).free < meta["size"] + (64 << 20):
            raise RuntimeError("临时空间不足")
        try:
            store.get(key, meta, path)
            return check_file(path, meta)
        except RuntimeError:
            path.unlink(missing_ok=True)
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)


def bdpan(*args, timeout=180):
    flags = ["--json", "--no-check-update", "--agentname", "Codex", "--auth-flow", "cli",
             "--skill-name", "baidu-drive", "--skill-version", "v1.7.8"]
    r = invoke(["bdpan", *args, *flags], timeout)
    try:
        obj = json.loads(r.stdout)
    except ValueError:
        raise RuntimeError(f"bdpan {args[0]} 未返回有效 JSON，请检查授权和网络") from None
    if not r.returncode and isinstance(obj, list) and args[0] == "ls":
        return obj
    if isinstance(obj, dict) and not r.returncode and obj.get("code", 0) == 0 and "error" not in obj:
        return obj.get("data", obj)
    raise RuntimeError(f"bdpan {args[0]} 失败，请检查授权、目录和网络")


class Baidu:
    """Write only to the live tree. The migration snapshot is an immutable input."""
    def __init__(self, program, archive=None):
        self.program = relative(program)
        self.root = f"{LIVE}/{self.program}"
        self.archive = archive or {}

    def ls(self, folder):
        prefix = "/apps/bdpan/" + (relative(folder) + "/" if folder else "")
        rows = {}
        for start in range(0, 10_000_000, 500):
            batch = bdpan("ls", *([folder + "/"] if folder else []), "--limit", "500", "--start", str(start))
            if not isinstance(batch, list):
                raise RuntimeError("百度目录返回不完整")
            for row in batch:
                name = row["path"].removeprefix(prefix)
                if "/" in name or name in rows or not name or name in (".", ".."):
                    raise RuntimeError("百度目录返回路径异常或分页重复")
                rows[name] = row
            if len(batch) < 500:
                return rows
        raise RuntimeError("百度分页未结束")

    def root_exists(self):
        return bool(self.ls("").get(LIVE, {}).get("isdir"))

    @staticmethod
    def meta(row):
        # Baidu's remote md5 is not always the MD5 of downloaded bytes.
        return dict(size=int(row["size"]), id=str(row["fsid"]),
                    stamp=str(row.get("server_mtime") or row.get("mtime") or ""),
                    revision=row.get("md5") or "")

    def scan(self, pulls=()):
        def selected(p):
            return not pulls or any(p == x or p.startswith(x+"/") for x in pulls)

        files = {}
        if self.archive and not self.ls(ARCHIVE).get(self.program, {}).get("isdir"):
            raise RuntimeError("当前百度账号或备份目录与复核清单不匹配")
        todo = [""] if self.root_exists() and self.program in self.ls(LIVE) else []
        while todo:
            parent = todo.pop()
            for name, row in self.ls((self.root + "/" + parent).rstrip("/")).items():
                key = parent + name
                if not allowed(key):
                    continue
                if row["isdir"]:
                    if selected(key) or any(x.startswith(key+"/") for x in pulls):
                        todo.append(key + "/")
                elif selected(key):
                    files[key] = self.meta(row)
        for key, meta in self.archive.items():
            if allowed(key) and selected(key) and key not in files:
                files[key] = dict(meta, archive=True)
        return files

    def stat(self, key):
        folder, _, name = (self.root + "/" + relative(key)).rpartition("/")
        # Check parents explicitly: a permissions/network failure must never look like absence.
        if not self.root_exists():
            return None
        current = LIVE
        for component in folder.split("/")[1:]:
            child = self.ls(current).get(component)
            if not child:
                return None
            if not child["isdir"]:
                raise RuntimeError("父路径不是目录")
            current += "/" + component
        row = self.ls(folder).get(name)
        if row and row["isdir"]:
            raise RuntimeError("同名目录冲突")
        return self.meta(row) if row else None

    def get(self, key, meta, path):
        if meta.get("archive"):
            if meta.get("ambiguous"):
                raise RuntimeError("旧备份中存在多个同名文件")
            if not meta["size"]:
                path.touch(exist_ok=False)
                return
            source = f"{ARCHIVE}/{self.program}/{relative(key)}"
        else:
            source = f"{self.root}/{relative(key)}"
        bdpan("download", source, str(path), timeout=300 + meta["size"] // 50000)

    def put(self, key, path, replace=False, version=False):
        target = (HISTORY if version else self.root) + "/" + relative(key)
        result = bdpan("upload", str(path), target, *(["--overwrite"] if replace else []),
                       timeout=300 + path.stat().st_size // 50000)
        if not isinstance(result, dict) or result.get("saved_path") not in (
                "我的应用数据/bdpan/" + target, "/apps/bdpan/" + target):
            raise RuntimeError("百度上传未确认原路径，可能发生同名重命名")
        if version and (not result.get("fsid") or result.get("verification") not in ("metadata", "content")):
            raise RuntimeError("百度历史版本未确认")


class Drive:
    """The project on Google Drive. `folder` is where it sits under root (a group path such as
    'CRLM/crlm_x' once projects are grouped); Baidu keeps the flat bioflow_projects/<id>."""
    def __init__(self, program, remote, root, conf, folder=None):
        if not re.fullmatch(r"[\w.-]+", remote) or remote.startswith("-"):
            raise ValueError("无效的 rclone remote")
        self.program = relative(program)
        self.base = remote + ":"
        self.root = self.base + relative(root) + "/" + relative(folder or self.program)
        self.cmd = ["rclone", "--config", str(conf), "--retries", "3", "--low-level-retries", "5",
                    "--drive-skip-shortcuts"]

    def call(self, *args, listing=False):
        r = invoke([*self.cmd, *args], timeout=1800 if listing else 86400)
        if r.returncode:
            raise RuntimeError(f"rclone {args[0]} 失败 (exit {r.returncode})")
        return json.loads(r.stdout) if listing else None

    def scan(self):
        root, _, name = self.root.rpartition("/")
        matches = [r for r in self.call("lsjson", root, listing=True) if r["Name"] == name]
        if len(matches) != 1 or not matches[0]["IsDir"]:
            raise RuntimeError("Drive 必须有唯一的主课题目录")
        rows = self.call("lsjson", self.root, "--hash-type", "MD5", "--recursive", listing=True)
        files, seen, collisions = {}, set(), set()
        for row in rows:
            key = row["Path"]
            if not allowed(key):
                continue
            if key in seen:
                collisions.add(key)
            seen.add(key)
            if not row["IsDir"]:
                md5 = (row.get("Hashes") or {}).get("md5", "")
                files[key] = dict(size=row["Size"], id=row.get("ID"), md5=md5)
                if not re.fullmatch("[0-9a-f]{32}", md5) or row["Size"] < 0:
                    collisions.add(key)
        for key, meta in files.items():
            if key in collisions or any(str(d) in collisions for d in PurePosixPath(key).parents):
                meta["ambiguous"] = True
        return files

    def stat(self, key):
        # Inspect the whole path so a duplicate ancestor is caught before publication.
        return self.scan().get(relative(key))

    def get(self, key, meta, path):
        self.call("copyto", self.root + "/" + relative(key), str(path))

    def put(self, key, path, replace=False, version=False):
        target = (self.base + HISTORY if version else self.root) + "/" + relative(key)
        self.call("copyto", str(path), target, "--checksum",
                  *([] if replace else ["--immutable"]))
