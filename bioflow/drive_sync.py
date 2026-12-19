"""Move project data between Google Drive and a Colab VM with rclone, inside Google's network.

Before (`colab upload`/`download` of tarballs) every byte travelled through the Mac twice. With an
rclone remote for Google Drive (default name `gdrive`, the same one `bioflow baidu` uses) the VM
copies straight from and to Drive:

    stage_in   Mac -> VM : the small notebook files (fresh from the local mirror, as before)
               Drive -> VM: `rclone copy` of the inputs asked for (--pull data/processed/GSE1 …)
               into the VM's local disk (/content/bioflow_projects), never a FUSE mount
    (run)      the analysis reads and writes local SSD only
    stage_out  VM -> Drive: `rclone copy --update` of the whole project, EXCEPT the notebook files
               (todo.md, progress.md, datasets.yaml, decisions.yaml, plan.yaml, plan.md,
               project.json, edits.jsonl): never `sync` (it deletes), never overwrite a newer Drive file
               VM -> Mac : the notebook files the run changes, merged by `note sync` (todo stays local)

Credentials: only the `[gdrive]` section of the local rclone.conf goes to the VM, as
/tmp/.bioflow_rclone.conf (chmod 600), before each copy, and is deleted in that script's `finally`;
it is not on the VM while the analysis runs. `colab stop` ends the VM.

No rclone.conf or no `gdrive` remote: `transfer_mode("auto")` falls back to the tar route
(inputs uploaded from the local Drive mirror, the whole project downloaded and `note sync`ed).
"""
from __future__ import annotations

import base64
import json
import os
import subprocess
import tarfile
import tempfile
import time
from pathlib import Path, PurePosixPath

from . import colab_monitor as cm

VM_BASE = "/content/bioflow_projects"
VM_CONF = "/tmp/.bioflow_rclone.conf"
DEFAULT_REMOTE = "gdrive"
DEFAULT_ROOT = "bioflow_projects"          # gdrive:bioflow_projects = MyDrive/bioflow_projects
ERROR_MARK = "__BIOFLOW_DRIVE_ERROR__"
# Notebook and plan files: edited by the user in the notebook page while a run goes on, so they
# never go VM -> Drive by rclone. They come back through `note sync`, which merges them.
NOTEBOOK_FILES = ("todo.md", "progress.md", "datasets.yaml", "decisions.yaml", "plan.yaml",
                  "plan.md", "project.json", "edits.jsonl")
# The notebook files a run writes, brought back to the Mac for `note sync` (todo.md only fills a
# missing one; plan.yaml/plan.md are never changed by a run, so they are not brought back).
RETURN_FILES = ("progress.md", "datasets.yaml", "decisions.yaml", "project.json", "todo.md")
JUNK = ("__pycache__/**", ".ipynb_checkpoints/**", ".DS_Store")


# ------------------------------------------------------------------ local side: choose the route
def drive_root() -> str:
    return (os.environ.get("BIOFLOW_DRIVE_ROOT") or DEFAULT_ROOT).strip("/")


def check(remote: str = DEFAULT_REMOTE, conf: Path | None = None) -> dict:
    """Is the rclone route usable? Only the local rclone.conf is needed (rclone itself runs on the VM)."""
    from . import baidu_sync as bs
    remote = remote.strip().rstrip(":")
    conf = Path(conf) if conf else bs.find_rclone_conf()
    remotes = bs.rclone_remotes(conf) if conf and conf.is_file() else []
    if not conf or not conf.is_file():
        why = "未找到 rclone.conf：在 Mac 上运行 `rclone config`，新建名为 gdrive 的 Google Drive remote。"
    elif remote not in remotes:
        why = (f"rclone.conf 里没有 remote `{remote}`（已有：{', '.join(remotes) or '无'}）；"
               f"运行 `rclone config` 添加，或用 --remote 指定。")
    else:
        why = ""
    return {"ok": not why, "conf": str(conf) if conf else None, "remote": remote, "remotes": remotes,
            "root": drive_root(), "why": why}


def transfer_mode(requested: str = "auto", remote: str = DEFAULT_REMOTE, conf: Path | None = None) -> tuple[str, str]:
    """'rclone', 'upload' or 'none', plus why. auto = rclone when the remote exists, else upload."""
    if requested in ("upload", "none"):
        return requested, ""
    st = check(remote, conf)
    if st["ok"]:
        return "rclone", ""
    if requested == "rclone":
        raise RuntimeError(st["why"])
    return "upload", st["why"]


def program_of(project: str) -> str:
    """`prog` or `prog/<slug>` or `prog/topics/<slug>` -> the big project folder name."""
    return PurePosixPath(project.replace("\\", "/")).parts[0]


def program_dir(base, project: str) -> Path:
    """The local folder of the big project, wherever it sits under base (group folders included);
    a project not on this computer gives the flat base/<id>, as before."""
    from .locate import locate
    return locate(Path(base), program_of(project), must_exist=False)


def drive_rel(base, project: str) -> str:
    """The big project's folder relative to the projects base on Drive, e.g. 'CRLM/crlm_x'. The VM
    always uses the flat <VM_BASE>/<id>; only the Drive side follows the groups."""
    return program_dir(base, project).relative_to(Path(base)).as_posix()


def topic_rel(project: str) -> str | None:
    parts = PurePosixPath(project.replace("\\", "/")).parts
    if len(parts) == 1:
        return None
    slug = parts[-1]
    return f"topics/{slug}"


def _safe_rel(rel: str) -> str:
    r = rel.replace("\\", "/")
    p = PurePosixPath(r.rstrip("/"))
    if not r.strip("/") or p.is_absolute() or ":" in r or ".." in p.parts:
        raise ValueError(f"--pull 需要课题内的相对路径，收到 {rel!r}")
    return str(p)


def _glob_escape(s: str) -> str:
    return "".join("\\" + c if c in "*?[]{}\\" else c for c in s)


def pull_filters(pulls: list[str]) -> list[str]:
    """rclone --include rules for the asked paths (each a file or a folder inside the project)."""
    out = []
    for rel in pulls:
        r = _glob_escape(_safe_rel(rel))
        out += ["--include", f"/{r}", "--include", f"/{r}/**"]
    return out


def push_filters() -> list[str]:
    """rclone --exclude rules that keep the notebook files (big project and every topic) off Drive."""
    names = "{" + ",".join(NOTEBOOK_FILES) + "}"
    out = ["--exclude", f"/{names}", "--exclude", f"/topics/*/{names}"]
    for j in JUNK:
        out += ["--exclude", j]
    return out


# ------------------------------------------------------------------ VM side script
RCLONE_BOOTSTRAP = r'''
import json, os, shutil, subprocess, sys, urllib.request, zipfile
from pathlib import Path

URLS = ("https://downloads.rclone.org/rclone-current-linux-amd64.zip",
        "https://github.com/rclone/rclone/releases/download/v1.73.0/rclone-v1.73.0-linux-amd64.zip")


def rclone_bin():
    b = shutil.which("rclone") or ("/usr/local/bin/rclone" if os.access("/usr/local/bin/rclone", os.X_OK) else None)
    if b:
        return b
    tmp = Path("/tmp/_install_rclone"); shutil.rmtree(tmp, ignore_errors=True); tmp.mkdir(parents=True)
    errors = []
    try:
        for url in URLS:
            try:
                z = tmp / "rclone.zip"
                if shutil.which("curl"):
                    subprocess.run(["curl", "-fsSL", "--retry", "3", "--max-time", "180", "-o", str(z), url],
                                   check=True, stdin=subprocess.DEVNULL, capture_output=True)
                else:
                    with urllib.request.urlopen(url, timeout=180) as r, open(z, "wb") as fh:
                        shutil.copyfileobj(r, fh)
                with zipfile.ZipFile(z) as zf:
                    zf.extractall(tmp / "x")
                found = next(p for p in (tmp / "x").rglob("rclone") if p.is_file())
                shutil.copy2(found, "/usr/local/bin/rclone"); os.chmod("/usr/local/bin/rclone", 0o755)
                return "/usr/local/bin/rclone"
            except Exception as e:  # noqa: BLE001
                errors.append(f"{url}: {e}")
        raise RuntimeError("rclone install failed: " + "; ".join(errors))
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
'''

_VM_SCRIPT = RCLONE_BOOTSTRAP + r'''
def main():
    conf = P["conf"]
    try:
        if not os.path.exists(conf):
            raise RuntimeError(f"missing {conf}")
        os.chmod(conf, 0o600)
        cmd = [rclone_bin(), "--config", conf, *P["args"],
               "--transfers", "8", "--checkers", "16", "--stats", "30s", "--stats-one-line", "-v"]
        Path(P["local"]).mkdir(parents=True, exist_ok=True)
        print("rclone", P["op"], P["src"], "->", P["dst"], flush=True)
        r = subprocess.run(cmd, stdin=subprocess.DEVNULL)
        if r.returncode:
            raise RuntimeError(f"rclone {P['op']} exit {r.returncode}")
        print("rclone", P["op"], "done", flush=True)
    except BaseException as e:
        print(f"__BIOFLOW_DRIVE_ERROR__: {type(e).__name__}: {e}", flush=True)
        raise
    finally:
        try:
            os.remove(conf)
        except OSError:
            pass


main()
'''


def render_vm_script(op: str, project: str, *, remote: str = DEFAULT_REMOTE, root: str | None = None,
                     pulls: list[str] | None = None, vm_base: str = VM_BASE, rel: str | None = None) -> str:
    """The Python the VM runs for one copy. op='pull' (Drive -> VM, only `pulls`) or 'push'
    (VM -> Drive, everything but the notebook files, never overwriting a newer Drive file).
    `rel` is the project's folder on Drive relative to root (drive_rel(); default: its ID)."""
    prog = program_of(project)
    root = (root or drive_root()).strip("/")
    rel = rel or prog
    if PurePosixPath(rel).is_absolute() or ".." in PurePosixPath(rel).parts or "\\" in rel or ":" in rel:
        raise ValueError(f"bad Drive folder {rel!r}")
    drive = f"{remote.rstrip(':')}:{root}/{rel}"
    local = f"{vm_base.rstrip('/')}/{prog}"
    if op == "pull":
        if not pulls:
            raise ValueError("pull needs at least one path")
        args = ["copy", drive, local, *pull_filters(pulls)]
        src, dst = drive, local
    elif op == "push":
        args = ["copy", local, drive, "--update", *push_filters()]
        src, dst = local, drive
    else:
        raise ValueError(op)
    payload = {"op": op, "args": args, "src": src, "dst": dst, "local": local, "conf": VM_CONF}
    b64 = base64.b64encode(json.dumps(payload, ensure_ascii=False).encode("utf-8")).decode("ascii")
    return f'import base64, json\nP = json.loads(base64.b64decode("{b64}").decode("utf-8"))\n' + _VM_SCRIPT


# ------------------------------------------------------------------ colab calls
def _colab(*args, input: str | None = None, timeout: int = 300) -> subprocess.CompletedProcess:
    exe = cm.colab_bin()
    if not exe:
        raise FileNotFoundError("colab CLI not found")
    return subprocess.run([exe, *args], input=input, stdin=None if input is not None else subprocess.DEVNULL,
                          capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=timeout,
                          env={**os.environ, "PYTHONUTF8": "1", "PYTHONIOENCODING": "utf-8"})


def _check(r: subprocess.CompletedProcess, what: str) -> str:
    out = (r.stdout or "") + (r.stderr or "")
    if r.returncode or ERROR_MARK in out or "Traceback (most recent call last)" in out:
        raise RuntimeError(f"{what} 失败：{out.strip()[-600:]}")
    return out


def _exec_code(session: str, code: str, what: str, timeout: int = 300) -> str:
    return _check(_colab("exec", "-s", session, "--timeout", str(timeout), input=code, timeout=timeout), what)


def _upload(session: str, local: Path, remote: str, what: str) -> None:
    _check(_colab("upload", "-s", session, str(local), remote, timeout=600), what)


# The colab client can lose its connection and then hang for good: it prints the error and leaves main,
# but a non-daemon thread keeps the process alive (seen 2026-12-01: `RuntimeError: Connection was lost.`,
# 11 minutes stuck). So a copy runs under a watchdog that ends the client a little after such an error,
# or after RCLONE_TIMEOUT, and the copy is tried once more (rclone copy is idempotent).
LOST = ("Connection was lost", "Traceback (most recent call last)")
RCLONE_TIMEOUT = int(os.environ.get("BIOFLOW_RCLONE_TIMEOUT", 6 * 3600))
GRACE = 20        # seconds the client may take to exit after printing an error
RETRIES = 1


class Lost(RuntimeError):
    """The colab client lost the VM or hung; the copy may be tried again."""


def _exec_file_watched(session: str, script: Path, timeout: int | None = None, grace: int | None = None) -> str:
    timeout = RCLONE_TIMEOUT if timeout is None else timeout
    grace = GRACE if grace is None else grace
    import queue
    import threading
    exe = cm.colab_bin()
    if not exe:
        raise FileNotFoundError("colab CLI not found")
    proc = subprocess.Popen([exe, "exec", "-s", session, "-f", str(script), "--timeout", "0"],
                            stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True,
                            encoding="utf-8", errors="replace",
                            env={**os.environ, "PYTHONUTF8": "1", "PYTHONIOENCODING": "utf-8"})
    lines: queue.Queue = queue.Queue()

    def pump():
        for line in proc.stdout:
            lines.put(line)
        lines.put(None)

    threading.Thread(target=pump, daemon=True).start()
    out, t0, error_at, eof = [], time.monotonic(), None, False
    try:
        while True:
            try:
                line = lines.get(timeout=1)
            except queue.Empty:
                line = ""
            if line is None:
                eof = True
            elif line:
                out.append(line)
                if error_at is None and any(m in line for m in LOST):
                    error_at = time.monotonic()
            if eof and proc.poll() is not None:
                break
            now = time.monotonic()
            if error_at is not None and now - error_at > grace:
                raise Lost("colab 客户端报错后没有退出：" + "".join(out).strip()[-600:])
            if now - t0 > timeout:
                raise Lost(f"rclone 超过 {timeout} 秒没有结束：" + "".join(out).strip()[-600:])
    finally:
        if proc.poll() is None:
            proc.kill()
            proc.wait()
    text = "".join(out)
    if "Connection was lost" in text:
        raise Lost(text.strip()[-600:])
    if proc.returncode or ERROR_MARK in text or LOST[1] in text:
        raise RuntimeError(text.strip()[-600:])
    return text


def _rclone_on_vm(session: str, op: str, project: str, remote: str, pulls=None, log=None,
                  rel: str | None = None) -> str:
    """Run one copy on the VM; when the colab client loses the VM or hangs, try once more."""
    for attempt in range(RETRIES + 1):
        try:
            out = _rclone_once(session, op, project, remote, pulls, rel=rel)
            break
        except Lost as e:
            if attempt == RETRIES:
                raise RuntimeError(f"rclone {op} 失败（重试 {RETRIES} 次后）：{e}") from None
            print(f"rclone {op}: colab 连接中断，重试一次", flush=True)
        except RuntimeError as e:
            raise RuntimeError(f"rclone {op} 失败：{e}") from None
    if log:
        with open(log, "a", encoding="utf-8") as fh:
            fh.write(out)
    return out


def _rclone_once(session: str, op: str, project: str, remote: str, pulls=None, rel: str | None = None) -> str:
    """Upload only the remote's section of rclone.conf, run one copy on the VM (which deletes the
    conf in its finally), and delete it again from here in case the script never started."""
    from . import baidu_sync as bs
    st = check(remote)
    if not st["ok"]:
        raise RuntimeError(st["why"])
    with tempfile.TemporaryDirectory(prefix="bioflow_drive_") as tmp:
        conf = Path(tmp) / "rclone.conf"
        conf.write_text(bs.remote_section(Path(st["conf"]), st["remote"]), encoding="utf-8")
        os.chmod(conf, 0o600)
        script = Path(tmp) / f"drive_{op}.py"
        script.write_text(render_vm_script(op, project, remote=st["remote"], pulls=pulls, rel=rel), encoding="utf-8")
        try:
            _upload(session, conf, VM_CONF, "上传 rclone 配置")
            out = _exec_file_watched(session, script)
        finally:
            try:
                _colab("exec", "-s", session, input=f"import os\ntry: os.remove({VM_CONF!r})\nexcept OSError: pass\n",
                       timeout=120)
            except Exception:  # noqa: BLE001  (colab stop ends the VM anyway)
                pass
    return out


# ------------------------------------------------------------------ notebook files, tar route
def _notebook_members(base: Path, project: str) -> list[Path]:
    pdir = program_dir(base, project)
    dirs = [pdir] + ([pdir / topic_rel(project)] if topic_rel(project) else [])
    return sorted({d / n for d in dirs for n in ("project.json", "plan.yaml", "datasets.yaml", "progress.md",
                                                "decisions.yaml") if (d / n).is_file()})


def _tar(paths: list[Path], base: Path, out: Path, prefix: str = "", extra=()) -> Path:
    """Tar `paths` as `prefix` + their path relative to `base` (stage_in: the project's folder and
    prefix '<id>/', so a project in a group folder still lands flat on the VM), plus `extra`
    (path, arcname) pairs."""
    with tarfile.open(out, "w:gz") as t:
        for p in paths:
            t.add(p, arcname=prefix + str(p.relative_to(base)).replace("\\", "/"))
        for p, arc in extra:
            t.add(p, arcname=arc)
    return out


def _vm_tar_cell(project: str, names: tuple[str, ...] | None, out: str = "/content/out.tgz",
                 vm_base: str = VM_BASE) -> str:
    """Python cell that tars the project on the VM: only `names` at the big project and topic level,
    or everything when names is None."""
    prog = program_of(project)
    return (
        "import tarfile\nfrom pathlib import Path\n"
        f"base = Path({vm_base!r}); names = {list(names) if names else None!r}\n"
        f"with tarfile.open({out!r}, 'w:gz') as t:\n"
        f"    for f in sorted((base / {prog!r}).rglob('*')):\n"
        "        rel = f.relative_to(base)\n"
        "        top = len(rel.parts) == 2 or (len(rel.parts) == 4 and rel.parts[1] == 'topics')\n"
        "        if f.is_file() and (names is None or (top and f.name in names)):\n"
        "            t.add(f, arcname=str(rel))\n"
        f"print('tar ok', {out!r})\n"
    )


def _safe_extract(tgz: Path, dest: Path) -> None:
    dest = dest.resolve()
    with tarfile.open(tgz) as t:
        members = []
        for m in t.getmembers():
            target = (dest / m.name).resolve()
            if not (m.isfile() or m.isdir()) or not target.is_relative_to(dest):
                continue
            members.append(m)
        kw = {"filter": "data"} if hasattr(tarfile, "data_filter") else {}
        t.extractall(dest, members=members, **kw)


# ------------------------------------------------------------------ the two halves of a run
def stage_in(session: str, base, project: str, mode: str, pulls: list[str] | None = None,
             remote: str = DEFAULT_REMOTE, log: str | None = None) -> None:
    """Before the run: notebook files Mac -> VM; inputs Drive -> VM (rclone) or Mac mirror -> VM (upload)."""
    if mode == "none":
        return
    base = Path(base)
    prog = program_of(project)
    pdir = program_dir(base, project)
    pulls = [_safe_rel(p) for p in pulls or []]
    with tempfile.TemporaryDirectory(prefix="bioflow_drive_") as tmp:
        files = _notebook_members(base, project)
        if mode == "upload":
            for rel in pulls:
                src = pdir / rel
                if not src.exists():
                    raise FileNotFoundError(f"本地镜像里没有 {src}")
                files += [src] if src.is_file() else [f for f in src.rglob("*") if f.is_file()]
        if files:
            links = base / "_data_links.json"  # where moved top-level data folders are now (bioflow.datalinks)
            extra = [(links, "_data_links.json")] if links.is_file() else []
            tgz = _tar(files, pdir, Path(tmp) / "in.tgz", prefix=prog + "/", extra=extra)
            _upload(session, tgz, "/content/in.tgz", "上传笔记本文件")
            _exec_code(session, f"import tarfile, os\nos.makedirs({VM_BASE!r}, exist_ok=True)\n"
                                f"tarfile.open('/content/in.tgz').extractall({VM_BASE!r})\nprint('in ok')\n",
                       "解包笔记本文件")
    if mode == "rclone" and pulls:
        _rclone_on_vm(session, "pull", project, remote, pulls, log, rel=drive_rel(base, project))


def stage_out(session: str, base, project: str, mode: str, remote: str = DEFAULT_REMOTE,
              log: str | None = None) -> list[str]:
    """After the run: results VM -> Drive (rclone copy --update, notebook files excluded), then the
    notebook files VM -> Mac and `note sync`. Upload route: the whole project VM -> Mac, `note sync`."""
    from . import notebook
    if mode == "none":
        return []
    if mode == "rclone":
        _rclone_on_vm(session, "push", project, remote, log=log, rel=drive_rel(base, project))
    names = RETURN_FILES if mode == "rclone" else None
    _exec_code(session, _vm_tar_cell(project, names), "打包结果", timeout=1800)
    with tempfile.TemporaryDirectory(prefix="bioflow_drive_") as tmp:
        tgz = Path(tmp) / "out.tgz"
        _check(_colab("download", "-s", session, "/content/out.tgz", str(tgz), timeout=None), "下载结果")
        out = Path(tmp) / "out"
        out.mkdir()
        _safe_extract(tgz, out)
        return notebook.sync_projects(out, Path(base))
