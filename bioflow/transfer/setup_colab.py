"""Helpers for an explicitly selected, independent sync VM. No lifecycle management."""
import hashlib
import json
import os
import shutil
import subprocess
import urllib.request
from pathlib import Path
from urllib.parse import urlsplit

HOME = Path.home()
SUPPORT = Path("/tmp/bioflow-bdpan")
URL = "https://raw.githubusercontent.com/baidu-netdisk/bdpan-storage/main/skills/baidu-drive/"
HASHES = {
    "scripts/install.sh": "eb079691c99ce51ab90e646d6a7ad4736b1b7c5339b6120de506a0f55c00b953",
    "scripts/login.sh": "bfacd602eca8cf58ba3396e626e1a60859561e1c69e6d2650114784e0210c32d",
    "VERSION": "2200f2c8855e8ba06b7e7fc92cf27c3dc32389e3987288db643873fd9d759ecb",
}


def helper(name, prepare=False):
    path = SUPPORT/name
    if not path.exists() and prepare:
        with urllib.request.urlopen(URL + name, timeout=40) as response:
            data = response.read()
        if hashlib.sha256(data).hexdigest() != HASHES[name]:
            raise RuntimeError("官方 bdpan 脚本版本有变化，需要复核后更新")
        path.write_bytes(data)
    if hashlib.sha256(path.read_bytes()).hexdigest() != HASHES[name]:
        raise RuntimeError("bdpan 脚本校验失败")
    return path


def setup(action, directory):
    env = dict(os.environ, PATH=str(HOME/".local/bin") + ":" + os.environ["PATH"])
    if action == "prepare":
        SUPPORT.mkdir(exist_ok=True, mode=0o700)
        (SUPPORT/"scripts").mkdir(exist_ok=True)
        for name in HASHES:
            helper(name, True)
        if not shutil.which("bdpan", path=env["PATH"]):
            subprocess.run(["bash", str(helper("scripts/install.sh")), "--yes"], env=env,
                           cwd=SUPPORT, check=True, stdin=subprocess.DEVNULL,
                           stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL, timeout=360)
    status = {key: bool(shutil.which(key, path=env["PATH"])) for key in ("bdpan", "rclone")}
    status["helper"] = (SUPPORT/"scripts/login.sh").is_file()
    if action in ("authorize", "confirm"):
        helper("VERSION")
        cmd = ["bash", str(helper("scripts/login.sh"))]
        if action == "authorize":
            cmd.append("--confirmed")
        r = subprocess.run(cmd, env=env, capture_output=True, stdin=subprocess.DEVNULL, timeout=90)
        data = json.loads(r.stdout).get("data", {})
        url = data.get("auth_url", "")
        if url and urlsplit(url).scheme == "https" and urlsplit(url).netloc == "pan.baidu.com":
            status["url"] = url
        status["authorized"] = not r.returncode and data.get("status") == "authenticated"
    (Path(directory)/"status.json").write_text(json.dumps(status))
