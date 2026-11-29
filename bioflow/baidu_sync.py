"""Zero-local-traffic Baidu Netdisk -> Google Drive pull via Colab CPU (BaiduPCS-Go + rclone).

Secrets never enter the git repo or Google Drive:
- Baidu credentials live only in ~/.config/bioflow/baidu.json (or BIOFLOW_BAIDU_* env vars).
- Google Drive credentials come from the local rclone.conf.
- The local orchestrator uploads temporary configs to /tmp inside a CPU Colab VM, streams the
  transfer in batches so temporary disk never overflows, wipes /tmp and staging inside the VM's
  finally block, and always runs `colab stop -s <session>` unless --keep is given.
"""
from __future__ import annotations

import base64
import configparser
import fnmatch
import json
import os
import posixpath
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

from . import colab_monitor as cm

BAIDUPCS_VERSION = "v4.0.2"
BAIDUPCS_URL = (
    "https://github.com/qjfoidnh/BaiduPCS-Go/releases/download/"
    "v4.0.2/BaiduPCS-Go-v4.0.2-linux-amd64.zip"
)
RCLONE_URL = "https://downloads.rclone.org/rclone-current-linux-amd64.zip"

CONFIG_DIR = Path.home() / ".config" / "bioflow"
BAIDU_CFG = CONFIG_DIR / "baidu.json"

_SIZE_UNITS = {
    "B": 1,
    "K": 1024, "KB": 1024, "KIB": 1024,
    "M": 1024**2, "MB": 1024**2, "MIB": 1024**2,
    "G": 1024**3, "GB": 1024**3, "GIB": 1024**3,
    "T": 1024**4, "TB": 1024**4, "TIB": 1024**4,
}
_LS_ROW_RE = re.compile(
    r"^\s*\d+\s+(\S+)\s+(\d{4}-\d{2}-\d{2}\s+\d{2}:\d{2}:\d{2})\s+(.+?)\s*$"
)
_SIZE_RE = re.compile(r"^\s*([0-9]+(?:\.[0-9]+)?)\s*([A-Za-z]*)\s*$")


def mask_secret(val: str | None) -> str:
    """Return a redacted preview of a secret token, never the raw secret."""
    if not val:
        return ""
    s = str(val).strip()
    if len(s) <= 10:
        return "***"
    return f"{s[:4]}...{s[-4:]}"


def load_baidu_config(path: Path | None = None) -> dict:
    """Load Baidu config from JSON and overlay BIOFLOW_BAIDU_* env vars."""
    p = Path(path) if path else BAIDU_CFG
    cfg: dict = {}
    if p.exists():
        try:
            cfg = json.loads(p.read_text(encoding="utf-8")) or {}
        except (OSError, ValueError):
            cfg = {}
    for env_key, field in (
        ("BIOFLOW_BAIDU_BDUSS", "bduss"),
        ("BIOFLOW_BAIDU_STOKEN", "stoken"),
        ("BIOFLOW_BAIDU_COOKIES", "cookies"),
    ):
        val = os.environ.get(env_key)
        if val:
            cfg[field] = val.strip()
    return cfg


def save_baidu_config(
    bduss: str | None = None,
    stoken: str | None = None,
    cookies: str | None = None,
    svip: bool | None = None,
    remote: str | None = None,
    dest_root: str | None = None,
    path: Path | None = None,
) -> Path:
    """Save or update Baidu Netdisk config locally (never inside a project or git repo)."""
    p = Path(path) if path else BAIDU_CFG
    cfg = load_baidu_config(p) if p.exists() else {}
    if bduss is not None:
        cfg["bduss"] = bduss.strip()
    if stoken is not None:
        cfg["stoken"] = stoken.strip()
    if cookies is not None:
        cfg["cookies"] = cookies.strip()
    if svip is not None:
        cfg["svip"] = bool(svip)
    if remote is not None:
        cfg["remote"] = remote.strip().rstrip(":")
    if dest_root is not None:
        cfg["dest_root"] = dest_root.strip().strip("/") or "bioflow_baidu"
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps(cfg, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    if sys.platform != "win32":
        try:
            os.chmod(p, 0o600)
        except OSError:
            pass
    return p


def find_rclone_conf() -> Path | None:
    """Locate the local rclone.conf file across Windows, macOS, and Linux."""
    env_conf = os.environ.get("RCLONE_CONFIG")
    if env_conf and Path(env_conf).is_file():
        return Path(env_conf)
    rclone_exe = shutil.which("rclone")
    if rclone_exe:
        try:
            r = subprocess.run(
                [rclone_exe, "config", "file"],
                stdin=subprocess.DEVNULL,
                capture_output=True,
                text=True,
                encoding="utf-8",
                errors="replace",
                timeout=10,
            )
            lines = [l.strip() for l in (r.stdout or "").splitlines() if l.strip()]
            if lines:
                cand = Path(lines[-1])
                if cand.is_file():
                    return cand
        except (OSError, subprocess.SubprocessError):
            pass
    cands = []
    appdata = os.environ.get("APPDATA")
    if appdata:
        cands.append(Path(appdata) / "rclone" / "rclone.conf")
    cands.append(Path.home() / ".config" / "rclone" / "rclone.conf")
    cands.append(Path.home() / ".rclone.conf")
    return next((p for p in cands if p.is_file()), None)


def rclone_remotes(conf: Path) -> list[str]:
    """Parse configured remote names from an rclone.conf file."""
    cp = configparser.ConfigParser(interpolation=None)
    cp.read(conf, encoding="utf-8")
    return cp.sections()


def remote_section(conf: Path, remote: str) -> str:
    """Return an rclone.conf holding only `remote`, so other remotes' tokens never reach the VM."""
    cp = configparser.ConfigParser(interpolation=None)
    cp.read(conf, encoding="utf-8")
    if remote not in cp:
        raise RuntimeError(f"rclone.conf 中未找到 remote `{remote}`")
    lines = [f"[{remote}]"] + [f"{k} = {v}" for k, v in cp[remote].items()]
    return "\n".join(lines) + "\n"


def _new_runtime(session: str) -> None:
    """Start a CPU runtime; on failure, timeout or Ctrl-C release it (a `colab new` killed
    mid-assignment can leave a billed runtime without a session name, see skills/colab.md)."""
    try:
        created = _colab_run("new", "-s", session, timeout=300)
        if created.returncode == 0:
            return
        msg = ((created.stdout or "") + (created.stderr or "")).strip()[-400:]
    except (subprocess.SubprocessError, KeyboardInterrupt) as e:
        msg = f"colab new 未完成：{type(e).__name__}"
        _release(session)
        if isinstance(e, KeyboardInterrupt):
            raise
        raise RuntimeError(msg) from None
    _release(session)
    raise RuntimeError(msg)


def _release(session: str) -> None:
    for step in (lambda: _colab_run("stop", "-s", session, timeout=120),
                 lambda: cm.orphans(release=True)):
        try:
            step()
        except Exception:  # noqa: BLE001  (best-effort cleanup)
            pass


def check_setup(
    remote: str | None = None,
    *,
    baidu_cfg_path: Path | None = None,
    rclone_conf_path: Path | None = None,
) -> dict:
    """Inspect local prerequisites without allocating a Colab VM."""
    colab = cm.colab_bin()
    bpath = Path(baidu_cfg_path) if baidu_cfg_path else BAIDU_CFG
    bcfg = load_baidu_config(bpath)
    has_baidu = bool(bcfg.get("cookies") or bcfg.get("bduss"))
    rbin = shutil.which("rclone")
    rconf = Path(rclone_conf_path) if rclone_conf_path else find_rclone_conf()
    remotes = rclone_remotes(rconf) if (rconf and rconf.is_file()) else []
    want_remote = (remote or bcfg.get("remote") or "gdrive").strip().rstrip(":")
    remote_ok = want_remote in remotes

    missing = []
    if not colab:
        missing.append("未找到 colab CLI：请先安装 google-colab-cli 并执行 `colab sessions` 登录。")
    if not has_baidu:
        missing.append("未配置百度网盘凭证：请先运行 `python -m bioflow baidu setup`。")
    if not rconf or not rconf.is_file():
        missing.append("未找到 rclone.conf：请先运行 `rclone config` 配置名为 gdrive 的 Google Drive remote。")
    elif not remote_ok:
        avail = ", ".join(remotes) if remotes else "无"
        missing.append(
            f"rclone.conf 中未找到 remote `{want_remote}`（当前已有：{avail}）；"
            f"请运行 `rclone config` 添加 `{want_remote}` 或用 `--remote` 指定已有名称。"
        )

    return {
        "ok": not missing,
        "colab_bin": colab,
        "baidu_cfg_path": str(bpath),
        "baidu_cfg": {
            "exists": bpath.exists(),
            "has_auth": has_baidu,
            "bduss_preview": mask_secret(bcfg.get("bduss")),
            "has_stoken": bool(bcfg.get("stoken")),
            "has_cookies": bool(bcfg.get("cookies")),
            "svip": bool(bcfg.get("svip", False)),
            "dest_root": bcfg.get("dest_root") or "bioflow_baidu",
        },
        "rclone_bin": rbin,
        "rclone_conf": str(rconf) if rconf else None,
        "remotes": remotes,
        "remote": want_remote,
        "remote_ok": remote_ok,
        "missing": missing,
    }


def normalize_baidu_path(p: str) -> str:
    """Normalize a Baidu Netdisk POSIX path (e.g. '\\foo\\bar/' -> '/foo/bar')."""
    s = str(p).strip().replace("\\", "/")
    s = re.sub(r"/+", "/", s)
    if not s.startswith("/"):
        s = "/" + s
    if len(s) > 1:
        s = s.rstrip("/")
    return s


def parse_human_size(text: str) -> int:
    """Parse BaiduPCS-Go size strings ('-', '0B', '186.44MB', '1.5GB') into bytes."""
    s = str(text).strip()
    if not s or s == "-":
        return -1
    m = _SIZE_RE.match(s)
    if not m:
        return -1
    num = float(m.group(1))
    unit = m.group(2).upper() or "B"
    mult = _SIZE_UNITS.get(unit)
    if mult is None:
        return -1
    return int(round(num * mult))


def parse_ls_output(output: str) -> list[dict]:
    """Parse `BaiduPCS-Go ls` table output into structured entries."""
    items: list[dict] = []
    for line in (output or "").splitlines():
        m = _LS_ROW_RE.match(line)
        if not m:
            continue
        size_text, mtime, raw_name = m.group(1), m.group(2), m.group(3).strip()
        is_dir = size_text == "-" or raw_name.endswith("/")
        clean_name = raw_name.rstrip("/")
        if not clean_name or clean_name in (".", ".."):
            continue
        items.append({
            "name": clean_name,
            "is_dir": is_dir,
            "size_text": size_text,
            "size_bytes": -1 if is_dir else parse_human_size(size_text),
            "mtime": mtime,
        })
    return items


def match_filters(
    rel_path: str,
    includes: list[str] | None = None,
    excludes: list[str] | None = None,
) -> bool:
    """Filter relative paths by fnmatch patterns (checked against rel_path and basename)."""
    norm = rel_path.replace("\\", "/").lstrip("/")
    base = posixpath.basename(norm)
    if includes:
        if not any(fnmatch.fnmatch(norm, pat) or fnmatch.fnmatch(base, pat) for pat in includes):
            return False
    if excludes:
        if any(fnmatch.fnmatch(norm, pat) or fnmatch.fnmatch(base, pat) for pat in excludes):
            return False
    return True


def should_skip_existing(
    rel_path: str,
    baidu_size_bytes: int,
    gdrive_files: dict[str, int],
    overwrite: bool = False,
) -> bool:
    """Return True when rel_path already exists on Google Drive and --overwrite is off."""
    if overwrite:
        return False
    norm = rel_path.replace("\\", "/").lstrip("/")
    if norm not in gdrive_files:
        return False
    return _same_size(baidu_size_bytes, gdrive_files[norm])


def _same_size(baidu_size: int, gsize: int) -> bool:
    """Baidu shows rounded sizes ('186.44MB'), so sizes within 1 % (or 1 KB) count as the same file."""
    if baidu_size < 0:  # size unknown: trust that the file on Drive is complete
        return gsize > 0
    if baidu_size == 0:
        return gsize == 0
    return abs(gsize - baidu_size) <= max(1024, baidu_size // 100)


def plan_batches(files: list[dict], batch_gb: float = 15.0) -> list[list[dict]]:
    """Group files into staging batches bounded by batch_gb (always >=1 file per batch)."""
    if not files:
        return []
    limit = max(1, int(batch_gb * (1024**3)))
    batches: list[list[dict]] = []
    cur: list[dict] = []
    cur_bytes = 0
    for f in files:
        sz = max(0, int(f.get("size_bytes") or 0))
        if cur and cur_bytes + sz > limit:
            batches.append(cur)
            cur = []
            cur_bytes = 0
        cur.append(f)
        cur_bytes += sz
    if cur:
        batches.append(cur)
    return batches


_COMMON_REMOTE_HELPERS = r'''
import base64
import fnmatch
import json
import os
import posixpath
import re
import shutil
import subprocess
import sys
import urllib.request
import zipfile
from pathlib import Path

BAIDUPCS_URL = "https://github.com/qjfoidnh/BaiduPCS-Go/releases/download/v4.0.2/BaiduPCS-Go-v4.0.2-linux-amd64.zip"
RCLONE_URL = "https://downloads.rclone.org/rclone-current-linux-amd64.zip"
BAIDU_CRED = Path("/tmp/.bioflow_baidu.json")
RCLONE_CRED = Path("/tmp/.bioflow_rclone.conf")
STAGE_DIR = Path("/content/_baidu_stage")

_SIZE_UNITS = {
    "B": 1, "K": 1024, "KB": 1024, "KIB": 1024,
    "M": 1024**2, "MB": 1024**2, "MIB": 1024**2,
    "G": 1024**3, "GB": 1024**3, "GIB": 1024**3,
    "T": 1024**4, "TB": 1024**4, "TIB": 1024**4,
}
_LS_ROW_RE = re.compile(r"^\s*\d+\s+(\S+)\s+(\d{4}-\d{2}-\d{2}\s+\d{2}:\d{2}:\d{2})\s+(.+?)\s*$")
_SIZE_RE = re.compile(r"^\s*([0-9]+(?:\.[0-9]+)?)\s*([A-Za-z]*)\s*$")


def _install_zip_binary(url: str, bin_name: str) -> str:
    dest = Path("/usr/local/bin") / bin_name
    if dest.exists() and os.access(dest, os.X_OK):
        return str(dest)
    tmp_dir = Path(f"/tmp/_install_{bin_name}")
    shutil.rmtree(tmp_dir, ignore_errors=True)
    tmp_dir.mkdir(parents=True, exist_ok=True)
    zip_path = tmp_dir / f"{bin_name}.zip"
    try:
        urllib.request.urlretrieve(url, zip_path)
        with zipfile.ZipFile(zip_path) as zf:
            zf.extractall(tmp_dir / "ext")
        found = next((p for p in (tmp_dir / "ext").rglob(bin_name) if p.is_file()), None)
        if not found:
            raise FileNotFoundError(f"{bin_name} binary not found in archive")
        shutil.copy2(found, dest)
        os.chmod(dest, 0o755)
        return str(dest)
    finally:
        shutil.rmtree(tmp_dir, ignore_errors=True)


def _cleanup_secrets(include_rclone: bool = True):
    for p in ([BAIDU_CRED, RCLONE_CRED] if include_rclone else [BAIDU_CRED]):
        try:
            if p.exists():
                p.unlink()
        except OSError:
            pass
    for d in (
        Path("/root/.config/BaiduPCS-Go"),
        Path.home() / ".config" / "BaiduPCS-Go",
        STAGE_DIR,
    ):
        shutil.rmtree(d, ignore_errors=True)


def _baidu_login(pcs: str):
    if not BAIDU_CRED.exists():
        raise RuntimeError("Missing /tmp/.bioflow_baidu.json inside Colab VM")
    cred = json.loads(BAIDU_CRED.read_text(encoding="utf-8"))
    if cred.get("cookies"):
        args = [pcs, "login", f"-cookies={cred['cookies']}"]
    elif cred.get("bduss"):
        args = [pcs, "login", f"-bduss={cred['bduss']}"]
        if cred.get("stoken"):
            args.append(f"-stoken={cred['stoken']}")
    else:
        raise RuntimeError("Baidu credentials missing bduss/cookies")
    r = subprocess.run(args, stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace")
    if r.returncode != 0:
        raise RuntimeError("BaiduPCS-Go login failed (check BDUSS/STOKEN or cookies)")
    who = subprocess.run([pcs, "who"], stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace")
    out = ((who.stdout or "") + (who.stderr or "")).strip()
    if who.returncode != 0 or not out:
        raise RuntimeError("BaiduPCS-Go `who` verification failed")
    print("Baidu account:", out.splitlines()[-1])
'''


def render_remote_ls_script(baidu_path: str) -> str:
    """Render self-contained Colab VM Python script to list a Baidu Netdisk directory."""
    norm = normalize_baidu_path(baidu_path)
    payload_b64 = base64.b64encode(json.dumps({"path": norm}, ensure_ascii=False).encode("utf-8")).decode("ascii")
    return (
        _COMMON_REMOTE_HELPERS
        + f'\nPAYLOAD = json.loads(base64.b64decode("{payload_b64}").decode("utf-8"))\n'
        + r'''
def main():
    try:
        pcs = _install_zip_binary(BAIDUPCS_URL, "BaiduPCS-Go")
        _baidu_login(pcs)
        r = subprocess.run([pcs, "ls", PAYLOAD["path"]], stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace")
        if r.stdout:
            print(r.stdout.rstrip())
        if r.stderr:
            print(r.stderr.rstrip(), file=sys.stderr)
        if r.returncode != 0:
            sys.exit(r.returncode)
    finally:
        _cleanup_secrets(include_rclone=False)


if __name__ == "__main__":
    main()
'''
    )


def render_remote_pull_script(params: dict) -> str:
    """Render self-contained Colab VM Python script for BaiduPCS-Go -> rclone transfer."""
    clean_params = {
        "src": normalize_baidu_path(params["src"]),
        "dst": str(params["dst"]).strip("/"),
        "remote": str(params["remote"]).strip().rstrip(":"),
        "parallel": int(params.get("parallel", 1)),
        "max_load": int(params.get("max_load", 1)),
        "batch_gb": float(params.get("batch_gb", 15.0)),
        "include": list(params.get("include") or []),
        "exclude": list(params.get("exclude") or []),
        "dry_run": bool(params.get("dry_run", False)),
        "overwrite": bool(params.get("overwrite", False)),
    }
    payload_b64 = base64.b64encode(json.dumps(clean_params, ensure_ascii=False).encode("utf-8")).decode("ascii")
    return (
        _COMMON_REMOTE_HELPERS
        + f'\nPARAMS = json.loads(base64.b64decode("{payload_b64}").decode("utf-8"))\n'
        + r'''
def parse_human_size(text: str) -> int:
    s = str(text).strip()
    if not s or s == "-":
        return -1
    m = _SIZE_RE.match(s)
    if not m:
        return -1
    mult = _SIZE_UNITS.get((m.group(2).upper() or "B"))
    return int(round(float(m.group(1)) * mult)) if mult is not None else -1


def parse_ls_output(output: str) -> list[dict]:
    items = []
    for line in (output or "").splitlines():
        m = _LS_ROW_RE.match(line)
        if not m:
            continue
        size_text, mtime, raw_name = m.group(1), m.group(2), m.group(3).strip()
        is_dir = size_text == "-" or raw_name.endswith("/")
        clean_name = raw_name.rstrip("/")
        if not clean_name or clean_name in (".", ".."):
            continue
        items.append({
            "name": clean_name,
            "is_dir": is_dir,
            "size_text": size_text,
            "size_bytes": -1 if is_dir else parse_human_size(size_text),
            "mtime": mtime,
        })
    return items


def match_filters(rel_path: str, includes: list[str], excludes: list[str]) -> bool:
    norm = rel_path.replace("\\", "/").lstrip("/")
    base = posixpath.basename(norm)
    if includes and not any(fnmatch.fnmatch(norm, p) or fnmatch.fnmatch(base, p) for p in includes):
        return False
    if excludes and any(fnmatch.fnmatch(norm, p) or fnmatch.fnmatch(base, p) for p in excludes):
        return False
    return True


def should_skip_existing(rel_path: str, baidu_size: int, gdrive_files: dict[str, int], overwrite: bool) -> bool:
    if overwrite or rel_path not in gdrive_files:
        return False
    gsize = gdrive_files[rel_path]
    if baidu_size < 0:
        return gsize > 0
    if baidu_size == 0:
        return gsize == 0
    return abs(gsize - baidu_size) <= max(1024, baidu_size // 100)


def plan_batches(files: list[dict], batch_gb: float) -> list[list[dict]]:
    if not files:
        return []
    limit = max(1, int(batch_gb * (1024**3)))
    batches, cur, cur_bytes = [], [], 0
    for f in files:
        sz = max(0, int(f.get("size_bytes") or 0))
        if cur and cur_bytes + sz > limit:
            batches.append(cur)
            cur, cur_bytes = [], 0
        cur.append(f)
        cur_bytes += sz
    if cur:
        batches.append(cur)
    return batches


def _run_checked(cmd: list[str], desc: str) -> str:
    r = subprocess.run(cmd, stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace")
    if r.returncode != 0:
        msg = ((r.stdout or "") + "\n" + (r.stderr or "")).strip()[-500:]
        raise RuntimeError(f"{desc} failed (exit {r.returncode}): {msg}")
    return r.stdout or ""


def _inspect_source(pcs: str, src: str) -> tuple[bool, list[dict]]:
    meta = subprocess.run([pcs, "meta", src], stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace")
    meta_out = (meta.stdout or "") + "\n" + (meta.stderr or "")
    if meta.returncode != 0:
        raise RuntimeError(f"BaiduPCS-Go meta failed for {src}: {meta_out.strip()[-300:]}")
    is_file = bool(re.search(r"类型\s+文件|Type\s+file", meta_out, re.I)) and not bool(re.search(r"类型\s+目录|Type\s+dir", meta_out, re.I))
    if is_file:
        sz_m = re.search(r"(?:大小|Size)\s+([0-9]+(?:\.[0-9]+)?\s*[A-Za-z]*)", meta_out)
        sz = parse_human_size(sz_m.group(1)) if sz_m else -1
        name = posixpath.basename(src)
        return True, [{"remote_path": src, "rel_path": name, "size_bytes": sz}]

    files = []
    queue = [(src, "")]
    while queue:
        cur_remote, cur_rel = queue.pop(0)
        ls_out = _run_checked([pcs, "ls", cur_remote], f"BaiduPCS-Go ls {cur_remote}")
        for entry in parse_ls_output(ls_out):
            child_remote = posixpath.join(cur_remote, entry["name"])
            child_rel = posixpath.join(cur_rel, entry["name"]) if cur_rel else entry["name"]
            if entry["is_dir"]:
                queue.append((child_remote, child_rel))
            else:
                files.append({
                    "remote_path": child_remote,
                    "rel_path": child_rel,
                    "size_bytes": entry["size_bytes"],
                })
    return False, files


def _existing_gdrive_files(rclone: str, remote: str, dst: str, is_single_file: bool, src_name: str) -> dict[str, int]:
    if not RCLONE_CRED.exists():
        raise RuntimeError("Missing /tmp/.bioflow_rclone.conf inside Colab VM")
    _run_checked([rclone, "--config", str(RCLONE_CRED), "lsd", f"{remote}:"], f"rclone remote {remote}")
    target = f"{remote}:{dst}" if dst else f"{remote}:"
    if is_single_file and dst.endswith("/" + src_name):
        r = subprocess.run([rclone, "--config", str(RCLONE_CRED), "lsjson", target],
                           stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace")
        if r.returncode != 0:
            return {}
        rows = json.loads(r.stdout or "[]")
        return {src_name: int(row.get("Size", 0))} if rows else {}
    r = subprocess.run([rclone, "--config", str(RCLONE_CRED), "lsjson", "-R", "--files-only", target],
                       stdin=subprocess.DEVNULL, capture_output=True, text=True, encoding="utf-8", errors="replace")
    if r.returncode != 0:
        return {}
    rows = json.loads(r.stdout or "[]")
    return {row["Path"].replace("\\", "/").lstrip("/"): int(row.get("Size", 0)) for row in rows if not row.get("IsDir")}


def main():
    try:
        pcs = _install_zip_binary(BAIDUPCS_URL, "BaiduPCS-Go")
        rclone = _install_zip_binary(RCLONE_URL, "rclone")
        _baidu_login(pcs)
        _run_checked([
            pcs, "config", "set",
            "-max_parallel", str(PARAMS["parallel"]),
            "-max_download_load", str(PARAMS["max_load"]),
            "-no_check", "true",
        ], "BaiduPCS-Go config")

        is_single, all_files = _inspect_source(pcs, PARAMS["src"])
        src_name = posixpath.basename(PARAMS["src"])
        filtered = [f for f in all_files if match_filters(f["rel_path"], PARAMS["include"], PARAMS["exclude"])]
        gdrive_files = _existing_gdrive_files(rclone, PARAMS["remote"], PARAMS["dst"], is_single, src_name)

        pending = [
            f for f in filtered
            if not should_skip_existing(f["rel_path"], f["size_bytes"], gdrive_files, PARAMS["overwrite"])
        ]
        skipped = len(filtered) - len(pending)
        total_mb = sum(max(0, f["size_bytes"]) for f in pending) / (1024**2)
        print(
            f"Found {len(filtered)} file(s) "
            f"({skipped} skipped already on Drive, {len(pending)} to transfer, ~{total_mb:.1f} MB)"
        )
        if PARAMS["dry_run"]:
            for f in pending[:50]:
                print(f"  [PLAN] {f['rel_path']} ({max(0, f['size_bytes']) / (1024**2):.2f} MB)")
            if len(pending) > 50:
                print(f"  ... and {len(pending) - 50} more")
            return
        if not pending:
            print("Nothing to transfer.")
            return

        batches = plan_batches(pending, PARAMS["batch_gb"])
        dst_spec = f"{PARAMS['remote']}:{PARAMS['dst']}" if PARAMS["dst"] else f"{PARAMS['remote']}:"
        for idx, batch in enumerate(batches, 1):
            shutil.rmtree(STAGE_DIR, ignore_errors=True)
            STAGE_DIR.mkdir(parents=True, exist_ok=True)
            print(f"=== Batch {idx}/{len(batches)} ({len(batch)} file(s)) ===")
            for f in batch:
                parent_rel = posixpath.dirname(f["rel_path"])
                stage_sub = STAGE_DIR / parent_rel if parent_rel else STAGE_DIR
                stage_sub.mkdir(parents=True, exist_ok=True)
                _run_checked(
                    [pcs, "download", "--saveto", str(stage_sub), "--ow", "--retry", "3", f["remote_path"]],
                    f"download {f['rel_path']}",
                )
            if is_single and len(batch) == 1 and PARAMS["dst"].endswith("/" + src_name):
                local_file = STAGE_DIR / batch[0]["rel_path"]
                up_cmd = [
                    rclone, "--config", str(RCLONE_CRED), "copyto",
                    str(local_file), dst_spec, "--stats", "15s", "--stats-one-line", "--stats-log-level", "NOTICE",
                ]
            else:
                up_cmd = [
                    rclone, "--config", str(RCLONE_CRED), "copy",
                    str(STAGE_DIR), dst_spec, "--transfers", "8", "--checkers", "16",
                    "--stats", "15s", "--stats-one-line", "--stats-log-level", "NOTICE",
                ]
            r = subprocess.run(up_cmd, stdin=subprocess.DEVNULL)
            if r.returncode != 0:
                raise RuntimeError(f"rclone upload failed in batch {idx} (exit {r.returncode})")
            shutil.rmtree(STAGE_DIR, ignore_errors=True)
        print("Transfer complete.")
    finally:
        _cleanup_secrets(include_rclone=True)


if __name__ == "__main__":
    main()
'''
    )


def _colab_run(*args, timeout: int = 180) -> subprocess.CompletedProcess:
    exe = cm.colab_bin()
    if not exe:
        raise FileNotFoundError("colab CLI not found")
    return subprocess.run(
        [exe, *args],
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=timeout,
    )


def _exec_streaming(cmd: list[str], log: str | None = None) -> int:
    if not log:
        return subprocess.run(cmd, stdin=subprocess.DEVNULL).returncode
    Path(log).parent.mkdir(parents=True, exist_ok=True)
    with open(log, "w", encoding="utf-8") as fh:
        proc = subprocess.Popen(
            cmd,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            encoding="utf-8",
            errors="replace",
        )
        assert proc.stdout is not None
        for line in proc.stdout:
            sys.stdout.write(line)
            sys.stdout.flush()
            fh.write(line)
            fh.flush()
        return proc.wait()


def ls_baidu(path: str = "/", session: str = "bf_baidu", keep: bool = False) -> int:
    """List files in Baidu Netdisk via a temporary CPU Colab VM (no local traffic)."""
    exe = cm.colab_bin()
    if not exe:
        raise RuntimeError("未找到 colab CLI：请先安装 google-colab-cli 并登录。")
    bcfg = load_baidu_config()
    if not (bcfg.get("cookies") or bcfg.get("bduss")):
        raise RuntimeError("未配置百度网盘凭证：请先运行 `python -m bioflow baidu setup`。")
    sanitized = {k: bcfg[k] for k in ("bduss", "stoken", "cookies") if bcfg.get(k)}

    with tempfile.TemporaryDirectory(prefix="bioflow_baidu_") as tmp:
        tmp_dir = Path(tmp)
        cred_file = tmp_dir / "baidu.json"
        cred_file.write_text(json.dumps(sanitized, ensure_ascii=False), encoding="utf-8")
        script_file = tmp_dir / "ls_baidu.py"
        script_file.write_text(render_remote_ls_script(path), encoding="utf-8")

        _new_runtime(session)
        try:
            up = _colab_run("upload", "-s", session, str(cred_file), "/tmp/.bioflow_baidu.json", timeout=120)
            if up.returncode != 0:
                raise RuntimeError(((up.stdout or "") + (up.stderr or "")).strip()[-400:])
            return subprocess.run(
                [exe, "exec", "-s", session, "-f", str(script_file), "--timeout", "300"],
                stdin=subprocess.DEVNULL,
            ).returncode
        finally:
            if not keep:
                _colab_run("stop", "-s", session, timeout=120)


def pull_to_gdrive(
    src: str,
    dst: str | None = None,
    *,
    remote: str | None = None,
    session: str = "bf_baidu",
    svip: bool | None = None,
    parallel: int | None = None,
    max_load: int | None = None,
    batch_gb: float = 15.0,
    include: list[str] | None = None,
    exclude: list[str] | None = None,
    dry_run: bool = False,
    overwrite: bool = False,
    keep: bool = False,
    base=None,
    log: str | None = None,
) -> int:
    """Pull Baidu Netdisk path to Google Drive through a CPU Colab VM (0 local traffic)."""
    status = check_setup(remote)
    if not status["ok"]:
        raise RuntimeError("\n".join(status["missing"]))
    exe = status["colab_bin"]
    bcfg = load_baidu_config()
    sanitized = {k: bcfg[k] for k in ("bduss", "stoken", "cookies") if bcfg.get(k)}

    norm_src = normalize_baidu_path(src)
    dest_root = status["baidu_cfg"]["dest_root"]
    final_dst = (dst if dst is not None else f"{dest_root}/{norm_src.lstrip('/')}").strip("/")
    use_svip = bool(bcfg.get("svip", False)) if svip is None else bool(svip)
    eff_parallel = parallel if parallel is not None else (10 if use_svip else 1)
    eff_load = max_load if max_load is not None else (2 if use_svip else 1)

    remote_script = render_remote_pull_script({
        "src": norm_src,
        "dst": final_dst,
        "remote": status["remote"],
        "parallel": eff_parallel,
        "max_load": eff_load,
        "batch_gb": batch_gb,
        "include": include or [],
        "exclude": exclude or [],
        "dry_run": dry_run,
        "overwrite": overwrite,
    })

    registered = False
    with tempfile.TemporaryDirectory(prefix="bioflow_baidu_") as tmp:
        tmp_dir = Path(tmp)
        cred_file = tmp_dir / "baidu.json"
        cred_file.write_text(json.dumps(sanitized, ensure_ascii=False), encoding="utf-8")
        script_file = tmp_dir / "pull_baidu.py"
        script_file.write_text(remote_script, encoding="utf-8")
        rclone_file = tmp_dir / "rclone.conf"
        rclone_file.write_text(remote_section(Path(status["rclone_conf"]), status["remote"]), encoding="utf-8")

        _new_runtime(session)
        try:
            if base is not None:
                cm.register(base, session, f"baidu:{norm_src}", "bioflow.baidu_sync", log,
                            {"DST": f"{status['remote']}:{final_dst}", "DRY_RUN": str(dry_run)})
                registered = True
            up1 = _colab_run("upload", "-s", session, str(cred_file), "/tmp/.bioflow_baidu.json", timeout=120)
            if up1.returncode != 0:
                raise RuntimeError(((up1.stdout or "") + (up1.stderr or "")).strip()[-400:])
            up2 = _colab_run("upload", "-s", session, str(rclone_file), "/tmp/.bioflow_rclone.conf", timeout=120)
            if up2.returncode != 0:
                raise RuntimeError(((up2.stdout or "") + (up2.stderr or "")).strip()[-400:])
            return _exec_streaming(
                [exe, "exec", "-s", session, "-f", str(script_file), "--timeout", "0"],
                log=log,
            )
        finally:
            if not keep:
                _colab_run("stop", "-s", session, timeout=120)
            if registered and base is not None:
                cm.finish(base, session)
