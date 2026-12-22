"""跨平台（macOS / Linux / Windows）辅助工具，只用 Python 标准库。

解决 Windows 下的常见坑：
- 控制台默认 GBK/CP936 导致 JSON/中文乱码或 UnicodeDecodeError
- BioFlow 仓库默认路径（Windows 常用 ~/.gemini/antigravity/scratch/bioflow，Mac 常用 ~/code/bioflow）
- 虚拟环境路径差异（.venv/Scripts/python.exe vs .venv/bin/python）
- Windows 路径大小写不敏感与正反斜杠混用
- 后台进程启动方式（CREATE_NEW_PROCESS_GROUP | DETACHED_PROCESS | CREATE_NO_WINDOW vs start_new_session）
"""
import json
import os
import string
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))


def ensure_utf8_stdio():
    """在 Windows 下强制 stdin/stdout/stderr 使用 UTF-8，避免 CP936 编解码报错或乱码。"""
    for stream in (sys.stdin, sys.stdout, sys.stderr):
        try:
            if stream is not None and hasattr(stream, "reconfigure"):
                stream.reconfigure(encoding="utf-8", errors="replace")
        except (OSError, ValueError, AttributeError):
            pass


def utf8_env(extra=None):
    """给子进程准备 UTF-8 环境变量。"""
    env = dict(os.environ)
    env["PYTHONUTF8"] = "1"
    env["PYTHONIOENCODING"] = "utf-8"
    if extra:
        env.update(extra)
    return env


def agent_home():
    return os.path.expanduser(os.environ.get("BIOFLOW_AGENT_HOME", "~/.gemini/bioflow"))


def config_path():
    return os.path.join(agent_home(), "config.json")


def load_config():
    try:
        with open(config_path(), encoding="utf-8") as f:
            d = json.load(f)
            return d if isinstance(d, dict) else {}
    except (OSError, ValueError):
        return {}


def save_config_patch(patch):
    if not isinstance(patch, dict) or not patch:
        return
    try:
        cfg = load_config()
        changed = False
        for k, v in patch.items():
            if v and cfg.get(k) != v:
                cfg[k] = v
                changed = True
        if not changed:
            return
        os.makedirs(agent_home(), exist_ok=True)
        p = config_path()
        tmp = f"{p}.{os.getpid()}.tmp"
        with open(tmp, "w", encoding="utf-8") as f:
            json.dump(cfg, f, ensure_ascii=False, indent=2)
        os.replace(tmp, p)
    except OSError:
        pass


def _looks_like_bioflow_repo(path):
    if not path or not os.path.isdir(path):
        return False
    return (
        os.path.exists(os.path.join(path, "bioflow", "__init__.py"))
        or os.path.isdir(os.path.join(path, "skills"))
    )


def resolve_bioflow_dir(plugin_root=None):
    """解析 BioFlow 仓库路径：环境变量 > bioflow_dir.txt > config.json > 常见默认路径 > 兜底。"""
    env = os.environ.get("BIOFLOW_DIR", "").strip()
    if env:
        return os.path.expanduser(env)
    root = plugin_root or os.path.dirname(HERE)
    marker = os.path.join(root, "bioflow_dir.txt")
    try:
        with open(marker, encoding="utf-8") as fh:
            txt = fh.read().strip()
            if txt:
                return os.path.expanduser(txt)
    except OSError:
        pass
    saved = str(load_config().get("bioflow_dir") or "").strip()
    if saved and _looks_like_bioflow_repo(os.path.expanduser(saved)):
        return os.path.expanduser(saved)
    candidates = [
        os.path.expanduser("~/code/bioflow"),
        os.path.expanduser("~/.gemini/antigravity/scratch/bioflow"),
        os.path.expanduser("~/bioflow"),
        os.path.normpath(os.path.join(HERE, "..", "..", "..")),
    ]
    for c in candidates:
        if _looks_like_bioflow_repo(c):
            return c
    return os.path.expanduser("~/code/bioflow")


def _is_usable_python(path):
    if not path or not os.path.isfile(path):
        return False
    try:
        # WindowsApps 下的 python3.exe 占位符文件大小为 0 字节
        if os.name == "nt" and os.path.getsize(path) == 0:
            return False
    except OSError:
        return False
    return True


def python_bin(bioflow_dir=None):
    """优先使用 BioFlow 的 .venv Python（兼容 Windows Scripts/python.exe 和 POSIX bin/python）。"""
    bdir = bioflow_dir or resolve_bioflow_dir()
    candidates = [
        os.path.join(bdir, ".venv", "Scripts", "python.exe"),
        os.path.join(bdir, ".venv", "bin", "python"),
        str(load_config().get("python") or "").strip(),
    ]
    for c in candidates:
        if _is_usable_python(c):
            return c
    return sys.executable


def norm_path(p):
    if not p:
        return ""
    return os.path.normcase(os.path.realpath(os.path.expanduser(str(p))))


def same_path(a, b):
    return bool(a and b) and norm_path(a) == norm_path(b)


def under(path, root):
    p, r = norm_path(path), norm_path(root)
    if not p or not r:
        return False
    r_trim = r.rstrip("\\/")
    return p == r or p == r_trim or p.startswith(r_trim + os.sep)


def guess_projects_bases():
    """快速枚举可能存在的 bioflow_projects 根目录（纯文件系统检查，不启动子进程）。"""
    found, seen = [], set()

    def add(p):
        if not p:
            return
        ep = os.path.expanduser(str(p))
        if os.path.isdir(ep):
            key = norm_path(ep)
            if key not in seen:
                seen.add(key)
                found.append(ep)

    env = os.environ.get("BIOFLOW_PROJECTS", "").strip()
    if env:
        add(env)
    add(load_config().get("projects_base"))
    add("~/bioflow_projects")
    if os.name == "nt":
        for letter in string.ascii_uppercase:
            drive = f"{letter}:\\"
            if not os.path.exists(drive):
                continue
            for rel in ("我的云端硬盘\\bioflow_projects", "My Drive\\bioflow_projects", "MyDrive\\bioflow_projects"):
                add(os.path.join(drive, rel))
    else:
        cloud = os.path.expanduser("~/Library/CloudStorage")
        if os.path.isdir(cloud):
            try:
                for entry in os.listdir(cloud):
                    if entry.startswith("GoogleDrive"):
                        for drive in ("My Drive", "我的云端硬盘"):   # 文件夹名跟随系统语言
                            add(os.path.join(cloud, entry, drive, "bioflow_projects"))
            except OSError:
                pass
    return found


def detached_popen_kwargs():
    """跨平台后台独立进程参数（Windows 下隐藏控制台窗口）。"""
    if os.name == "nt":
        flags = (
            getattr(subprocess, "CREATE_NEW_PROCESS_GROUP", 0)
            | getattr(subprocess, "DETACHED_PROCESS", 0)
            | getattr(subprocess, "CREATE_NO_WINDOW", 0)
        )
        return {"creationflags": flags}
    return {"start_new_session": True}


def no_window_kwargs():
    """Windows 下运行短命令时隐藏控制台闪烁。"""
    if os.name == "nt":
        flag = getattr(subprocess, "CREATE_NO_WINDOW", 0)
        if flag:
            return {"creationflags": flag}
    return {}
