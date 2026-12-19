"""One project, one dedicated Colab session. A missing side never implies deletion."""
from __future__ import annotations

import json
import os
import tempfile
import uuid
from pathlib import Path

from .stores import Baidu, Drive, digest, download, note, raw, relative


def live(meta):
    return None if meta and meta.get("archive") else meta


def classify(key, g, b, old):
    """Return a conservative action based on a common ancestor, never wall-clock time."""
    if (g or {}).get("ambiguous") or (b or {}).get("ambiguous"):
        return "conflict"
    if old and (not g or not b or (b.get("archive") and not old["baidu"].get("archive"))):
        return "missing"
    if not g:
        return "archive-only" if b.get("archive") else "to-drive"
    if b is None:
        return "to-baidu"
    if old and old["drive"] == g and old["baidu"] == b:
        if b.get("archive") or b.get("revision") or b.get("stamp"):
            return "same"
        return "compare"
    if b.get("archive") and g["md5"] != b.get("md5"):
        return "conflict" if raw(key) else "to-baidu"
    if not old or raw(key) or (old["drive"] != g and old["baidu"] != b):
        return "compare" if g["size"] == b["size"] else "conflict"
    if old["drive"] != g:
        return "to-baidu" if b.get("revision") or b.get("stamp") else "compare"
    return "to-drive"


def publish(store, key, path, expected, md5, tmp, old_md5=None):
    """Save the old version and check again before publishing. Never replace a raw input."""
    if store.stat(key) != expected:
        raise RuntimeError("目标在传输期间发生变化")
    if expected:
        if raw(key):
            raise RuntimeError("原始数据禁止覆盖")
        previous = tmp / "previous"
        actual = download(store, key, expected, previous)
        if old_md5 and actual != old_md5:
            raise RuntimeError("目标与上次同步的版本不符")
        version = f"{store.program}/{uuid.uuid4().hex}/{key}"
        store.put(version, previous, version=True)
        if store.stat(key) != expected:
            raise RuntimeError("保存历史版本期间目标发生变化")
    store.put(key, path, replace=bool(expected))
    result = store.stat(key)
    if not result or result.get("ambiguous") or result["size"] != path.stat().st_size:
        raise RuntimeError("上传后未找到唯一且大小一致的目标")
    if (result.get("md5") or download(store, key, result, tmp / "readback")) != md5:
        raise RuntimeError("上传后回读校验失败")
    return result


def transfer(key, action, drive, baidu, g, b, old, tmp):
    data = tmp / "data"
    if action == "compare":
        checksum = download(baidu, key, b, data)
        if checksum == g["md5"]:
            return g, b, "verified"
        if not old or raw(key):
            return g, b, "conflict"
        if old["drive"]["md5"] == checksum:
            action = "to-baidu"
            data.unlink()
        elif g["md5"] == old["drive"]["md5"]:
            action = "to-drive"
        else:
            return g, b, "conflict"
    if action == "to-baidu":
        if g["size"] == 0:
            raise RuntimeError("百度不接受新的空文件，保留在 Drive 并等待处理")
        md5 = download(drive, key, g, data)
        b = publish(baidu, key, data, live(b), md5, tmp, old["drive"]["md5"] if old else None)
    elif action == "to-drive":
        if note(key):
            return g, b, "conflict"
        md5 = digest(data) if data.exists() else download(baidu, key, b, data)
        if baidu.stat(key) != b:
            raise RuntimeError("百度源文件在传输期间发生变化")
        g = publish(drive, key, data, g, md5, tmp)
    return g, b, action


def reconcile(drive, baidu, previous, apply=False, limit=None):
    google = drive.scan()
    pan = baidu.scan()
    state = dict(previous)
    actions = {}
    budget = limit
    keys = set(google) | set(pan) | set(previous)
    # In a limited batch, handle new and changed items before rechecking opaque versions.
    def order(key):
        prior = previous.get(key)
        seen = bool(prior and prior["drive"] == google.get(key) and prior["baidu"] == pan.get(key))
        return seen, key

    for key in sorted(keys, key=order):
        relative(key)
        g, b, old = google.get(key), pan.get(key), previous.get(key)
        baseline = getattr(baidu, "archive", {}).get(key)
        if (not old and g and b and not b.get("archive") and baseline and baseline.get("md5")
                and not g.get("ambiguous") and not raw(key)):
            # A first SSH update can predate the first bridge run. Both sides have the
            # audited migration as their ancestor. Verify the active Baidu copy by reading it.
            old = {"drive": baseline, "baidu": dict(baseline, archive=True)}
            action = "compare"
        else:
            action = classify(key, g, b, old)
        # The notebook is edited on the Mac/Drive. SSH and Colab return edits via note sync.
        if action == "to-drive" and note(key):
            action = "conflict"
        if action == "same":
            continue
        if apply and action in ("to-drive", "to-baidu", "compare"):
            if budget == 0:
                actions[key] = {"action": "deferred"}
                continue
            if budget is not None:
                budget -= 1
            try:
                with tempfile.TemporaryDirectory(prefix="bf-file-") as tmp:
                    g, b, action = transfer(key, action, drive, baidu, g, b, old, Path(tmp))
                if action != "conflict":
                    state[key] = {"drive": g, "baidu": b}
            except (OSError, RuntimeError, ValueError) as exc:
                action = "failed"
                actions[key] = {"action": action, "error": str(exc)[:220]}
                continue
        actions[key] = {"action": action, "bytes": (g if action == "to-baidu" else b or g or {}).get("size", 0)}
    return {"state": state, "actions": actions, "total": len(set(google) | set(pan)), "applied": apply}


def run(directory):
    import fcntl
    directory = Path(directory)
    conf = directory / "rclone.conf"
    try:
        os.chmod(conf, 0o600)
        task = json.loads((directory / "task.json").read_text())
        program = task["program"]
        drive = Drive(program, task["remote"], task["root"], conf, task.get("folder"))
        baidu = Baidu(program, task["archive"])
        with open("/tmp/bioflow-bridge.lock", "a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            result = reconcile(drive, baidu, task["previous"], task["apply"], task.get("limit"))
            (directory / "result.json").write_text(json.dumps(result, ensure_ascii=False))
    finally:
        conf.unlink(missing_ok=True)
