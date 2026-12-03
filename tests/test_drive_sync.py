"""bioflow.drive_sync: rclone route between Colab VM and Google Drive (mocked colab CLI; a real
rclone, when installed, checks the filter rules on local folders)."""
import base64
import io
import json
import os
import shutil
import subprocess
import tarfile
import threading
import time
from pathlib import Path

import pytest

from bioflow import colab_monitor as cm, drive_sync as ds

CONF = "[gdrive]\ntype = drive\ntoken = {\"refresh_token\":\"SECRET_G\"}\n\n[baidu_other]\ntype = s3\nsecret = OTHER\n"


def _payload(script: str) -> dict:
    return json.loads(base64.b64decode(script.split('"')[1]).decode("utf-8"))


def test_paths_and_filters():
    assert ds.program_of("prog") == "prog"
    assert ds.program_of("prog/topics/t1") == ds.program_of("prog/t1") == "prog"
    assert ds.topic_rel("prog/t1") == ds.topic_rel("prog/topics/t1") == "topics/t1"
    assert ds.topic_rel("prog") is None
    for bad in ("../x", "/etc", "", "a/../../b"):
        with pytest.raises(ValueError):
            ds._safe_rel(bad)
    assert ds.pull_filters(["data/processed/GSE[1]"]) == [
        "--include", "/data/processed/GSE\\[1\\]", "--include", "/data/processed/GSE\\[1\\]/**"]
    f = ds.push_filters()
    assert "--update" not in f and "/topics/*/{" in " ".join(f)
    assert all(n in f[1] for n in ("todo.md", "progress.md", "datasets.yaml", "decisions.yaml", "plan.yaml"))


def test_vm_script_push_never_syncs_and_removes_conf():
    push = ds.render_vm_script("push", "prog/topics/t1")
    compile(push, "push", "exec")
    p = _payload(push)
    assert p["args"][:3] == ["copy", "/content/bioflow_projects/prog", "gdrive:bioflow_projects/prog"]
    assert "--update" in p["args"] and "sync" not in p["args"]
    assert p["conf"] == "/tmp/.bioflow_rclone.conf" and "os.remove(conf)" in push
    pull = _payload(ds.render_vm_script("pull", "prog", pulls=["data/processed/GSE1"], root="x/y"))
    assert pull["args"][1:3] == ["gdrive:x/y/prog", "/content/bioflow_projects/prog"]
    with pytest.raises(ValueError):
        ds.render_vm_script("pull", "prog")
    with pytest.raises(ValueError):
        ds.render_vm_script("sync", "prog")


def test_transfer_mode_falls_back_without_remote(tmp_path):
    conf = tmp_path / "rclone.conf"
    conf.write_text(CONF, encoding="utf-8")
    assert ds.transfer_mode("auto", "gdrive", conf) == ("rclone", "")
    mode, why = ds.transfer_mode("auto", "nope", conf)
    assert mode == "upload" and "nope" in why
    with pytest.raises(RuntimeError):
        ds.transfer_mode("rclone", "nope", conf)
    assert ds.transfer_mode("none", "nope", conf) == ("none", "")
    assert ds.transfer_mode("auto", "gdrive", tmp_path / "missing.conf")[0] in ("upload", "rclone")


class FakeColab:
    """Records colab CLI calls; `download` returns a tar of notebook files as the VM would."""

    def __init__(self, tmp_path, fail_script=False):
        self.calls, self.uploaded, self.tmp, self.fail_script = [], {}, tmp_path, fail_script

    def __call__(self, cmd, **kw):
        self.calls.append(list(cmd))
        sub = cmd[1]
        out, rc = "", 0
        if sub == "upload":
            self.uploaded[cmd[-1]] = Path(cmd[-2]).read_bytes()
        elif sub == "exec" and "-f" in cmd:
            f = Path(cmd[cmd.index("-f") + 1])
            if f.name.startswith("drive_"):
                out = "rclone done"
            elif self.fail_script:
                rc = 1
        elif sub == "download":
            buf = io.BytesIO()
            with tarfile.open(fileobj=buf, mode="w:gz") as t:
                for name, text in (("prog/progress.md", "# progress\n"), ("prog/topics/t1/decisions.yaml", "[]\n")):
                    data = text.encode()
                    info = tarfile.TarInfo(name)
                    info.size = len(data)
                    t.addfile(info, io.BytesIO(data))
            Path(cmd[-1]).write_bytes(buf.getvalue())
        stdout = kw.get("stdout")
        if hasattr(stdout, "write"):
            stdout.write(out)
        return subprocess.CompletedProcess(cmd, rc, stdout=out, stderr="")

    def kinds(self):
        out = []
        for c in self.calls:
            if c[1] == "exec" and "-f" in c:
                out.append("exec:" + Path(c[c.index("-f") + 1]).name)
            else:
                out.append(c[1] + (":" + c[-1] if c[1] == "upload" else ""))
        return out


class FakePopen:
    """colab exec -f through Popen (the watched rclone copy). `hang` scripts: print the lost-connection
    error, then never exit until killed, like the real client did on 2026-12-01."""
    hang_left = 0

    def __init__(self, fake, cmd, **kw):
        fake.calls.append(list(cmd))
        self._dead = threading.Event()
        self.returncode = None
        self.killed = False
        if FakePopen.hang_left:
            FakePopen.hang_left -= 1
            self._lines, self._hang, self._rc = ["Traceback (most recent call last):\n",
                                                  "RuntimeError: Connection was lost.\n"], True, 1
        else:
            self._lines, self._hang, self._rc = ["rclone done\n"], False, 0
        self.stdout = self._gen()

    def _gen(self):
        yield from self._lines
        if self._hang:
            self._dead.wait()

    def poll(self):
        if self._hang and not self._dead.is_set():
            return None
        self.returncode = -9 if self.killed else self._rc
        return self.returncode

    def kill(self):
        self.killed = True
        self._dead.set()

    def wait(self, timeout=None):
        return self.poll()


def _setup(tmp_path, monkeypatch, fail_script=False):
    base = tmp_path / "projects"
    (base / "prog" / "topics" / "t1").mkdir(parents=True)
    (base / "prog" / "datasets.yaml").write_text("datasets: []\n", encoding="utf-8")
    (base / "prog" / "todo.md").write_text("- [ ] mine\n", encoding="utf-8")
    (base / "prog" / "topics" / "t1" / "plan.yaml").write_text("datasets: []\n", encoding="utf-8")
    (base / "prog" / "data" / "processed" / "GSE1").mkdir(parents=True)
    (base / "prog" / "data" / "processed" / "GSE1" / "a.h5ad").write_text("A", encoding="utf-8")
    conf = tmp_path / "rclone.conf"
    conf.write_text(CONF, encoding="utf-8")
    monkeypatch.setenv("RCLONE_CONFIG", str(conf))
    monkeypatch.setattr(cm, "colab_bin", lambda: "colab")
    fake = FakeColab(tmp_path, fail_script)
    monkeypatch.setattr(subprocess, "run", fake)
    monkeypatch.setattr(subprocess, "Popen", lambda cmd, **kw: FakePopen(fake, cmd, **kw))
    FakePopen.hang_left = 0
    script = tmp_path / "run_plan.py"
    script.write_text("print(1)\n", encoding="utf-8")
    return base, fake, script


def test_run_rclone_route_order_secrets_and_note_sync(tmp_path, monkeypatch):
    base, fake, script = _setup(tmp_path, monkeypatch)
    rc = cm.run_script(base, "bf", str(script), {"BIOFLOW_QUICK": "1"}, "prog/t1", None, transfer="auto",
                       pulls=["data/processed/GSE1"], stop_after=True)
    assert rc == 0
    k = fake.kinds()
    assert k[0] == "exec"                                         # env cell
    i_in, i_pull, i_run = k.index("upload:/content/in.tgz"), k.index("exec:drive_pull.py"), k.index("exec:run_plan.py")
    i_push, i_dl, i_stop = k.index("exec:drive_push.py"), k.index("download"), k.index("stop")
    assert i_in < i_pull < i_run < i_push < i_dl < i_stop
    assert k.count("upload:/tmp/.bioflow_rclone.conf") == 2      # once per copy, not during the run
    # the conf is deleted again right after each copy, before the analysis starts
    conf_rm = [n for n, c in enumerate(fake.calls) if c[1] == "exec" and "-f" not in c][1:]
    assert any(i_pull < n < i_run for n in conf_rm)
    sent = fake.uploaded["/tmp/.bioflow_rclone.conf"].decode()
    assert "SECRET_G" in sent and "OTHER" not in sent and "[baidu_other]" not in sent
    # notebook files go Mac -> VM by tar, the big data does not (it comes from Drive)
    with tarfile.open(fileobj=io.BytesIO(fake.uploaded["/content/in.tgz"])) as t:
        names = t.getnames()
    assert "prog/datasets.yaml" in names and "prog/topics/t1/plan.yaml" in names
    assert not any("h5ad" in n for n in names) and "prog/todo.md" not in names
    # note sync merged what came back; the local todo stays
    assert (base / "prog" / "progress.md").exists() and (base / "prog" / "topics" / "t1" / "decisions.yaml").exists()
    assert (base / "prog" / "todo.md").read_text(encoding="utf-8") == "- [ ] mine\n"
    env_cell = next(c for c in fake.calls if c[1] == "exec")
    reg = json.loads((base / "_runs" / "bf.json").read_text(encoding="utf-8"))
    assert reg["env"]["BIOFLOW_PROJECTS"] == "/content/bioflow_projects" and reg["env"]["TRANSFER"] == "rclone"
    assert reg.get("ended")


def test_failed_script_still_pushes_and_stops(tmp_path, monkeypatch):
    base, fake, script = _setup(tmp_path, monkeypatch, fail_script=True)
    rc = cm.run_script(base, "bf", str(script), {}, "prog", None, transfer="rclone", stop_after=True)
    k = fake.kinds()
    assert rc == 1 and "exec:drive_push.py" in k and k[-1] == "stop"
    assert "exec:drive_pull.py" not in k                           # nothing asked, nothing pulled


def test_upload_route_without_remote(tmp_path, monkeypatch):
    base, fake, script = _setup(tmp_path, monkeypatch)
    rc = cm.run_script(base, "bf", str(script), {}, "prog", None, transfer="auto", pulls=["data/processed/GSE1"],
                       remote="missing")
    k = fake.kinds()
    assert rc == 0 and not any("drive_" in x or "rclone.conf" in x for x in k) and "stop" not in k
    with tarfile.open(fileobj=io.BytesIO(fake.uploaded["/content/in.tgz"])) as t:
        assert "prog/data/processed/GSE1/a.h5ad" in t.getnames()
    tar_cell = [c for c in fake.calls if c[1] == "exec" and "-f" not in c][-1]
    assert "--timeout" in tar_cell and tar_cell[tar_cell.index("--timeout") + 1] == "1800"
    assert (base / "prog" / "progress.md").exists()


def test_vm_tar_cell_selects_notebook_files(tmp_path):
    vm = tmp_path / "vm"
    for p in ("prog/progress.md", "prog/topics/t1/decisions.yaml", "prog/results/runs/r/progress.md",
              "prog/results/tables/x.csv", "prog/plan.yaml"):
        (vm / p).parent.mkdir(parents=True, exist_ok=True)
        (vm / p).write_text("x", encoding="utf-8")
    out = tmp_path / "o.tgz"
    exec(ds._vm_tar_cell("prog", ds.RETURN_FILES, str(out), str(vm)), {})
    with tarfile.open(out) as t:
        assert sorted(t.getnames()) == ["prog/progress.md", "prog/topics/t1/decisions.yaml"]
    exec(ds._vm_tar_cell("prog", None, str(out), str(vm)), {})
    with tarfile.open(out) as t:
        assert len(t.getnames()) == 5


@pytest.mark.skipif(not shutil.which("rclone"), reason="rclone not installed")
def test_real_rclone_filters(tmp_path):
    drive, vm = tmp_path / "drive" / "bioflow_projects" / "prog", tmp_path / "vm"
    for p, t in {"todo.md": "user", "data/processed/GSE1/a.h5ad": "A", "data/processed/GSE2/b.h5ad": "B",
                 "results/tables/old.csv": "newer-on-drive"}.items():
        (drive / p).parent.mkdir(parents=True, exist_ok=True)
        (drive / p).write_text(t)
    conf = tmp_path / "rc.conf"
    conf.write_text(f"[gdrive]\ntype = alias\nremote = {tmp_path / 'drive'}\n")

    def go(op, **kw):
        args = _payload(ds.render_vm_script(op, "prog", vm_base=str(vm), **kw))["args"]
        subprocess.run(["rclone", "--config", str(conf), *args], check=True, capture_output=True)

    go("pull", pulls=["data/processed/GSE1"])
    assert [p.name for p in vm.rglob("*") if p.is_file()] == ["a.h5ad"]
    for p, t in {"todo.md": "vm", "results/tables/new.csv": "n", "results/tables/old.csv": "older"}.items():
        (vm / "prog" / p).parent.mkdir(parents=True, exist_ok=True)
        (vm / "prog" / p).write_text(t)
    os.utime(vm / "prog/results/tables/old.csv", (time.time() - 3600,) * 2)
    go("push")
    assert (drive / "todo.md").read_text() == "user"
    assert (drive / "results/tables/new.csv").read_text() == "n"
    assert (drive / "results/tables/old.csv").read_text() == "newer-on-drive"
    assert (drive / "data/processed/GSE2/b.h5ad").exists()


def test_lost_connection_hang_is_killed_and_retried(tmp_path, monkeypatch):
    base, fake, script = _setup(tmp_path, monkeypatch)
    monkeypatch.setattr(ds, "GRACE", 0)
    FakePopen.hang_left = 1                                      # the pull hangs once, then works
    rc = cm.run_script(base, "bf", str(script), {}, "prog", None, transfer="rclone",
                       pulls=["data/processed/GSE1"], stop_after=True)
    k = fake.kinds()
    assert rc == 0 and k.count("exec:drive_pull.py") == 2 and "exec:run_plan.py" in k
    assert k.count("upload:/tmp/.bioflow_rclone.conf") == 3       # pull, pull again, push
    assert k[-1] == "stop"


def test_lost_connection_twice_fails_but_still_stops(tmp_path, monkeypatch):
    base, fake, script = _setup(tmp_path, monkeypatch)
    monkeypatch.setattr(ds, "GRACE", 0)
    FakePopen.hang_left = 2
    with pytest.raises(RuntimeError, match="重试"):
        cm.run_script(base, "bf", str(script), {}, "prog", None, transfer="rclone",
                      pulls=["data/processed/GSE1"], stop_after=True)
    k = fake.kinds()
    assert "exec:run_plan.py" not in k and k[-1] == "stop"
