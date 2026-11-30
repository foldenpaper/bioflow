"""Tests for bioflow.baidu_sync (pure parsers, batching, credential checks, mocked Colab orchestration)."""
import json
import subprocess
from pathlib import Path

import pytest

from bioflow import baidu_sync as bs, cli


def test_normalize_and_size_and_ls_parsing():
    assert bs.normalize_baidu_path(r"\小鼠肝损伤bulk\result_全样本/") == "/小鼠肝损伤bulk/result_全样本"
    assert bs.normalize_baidu_path("data/raw//") == "/data/raw"
    assert bs.normalize_baidu_path("/") == "/"

    assert bs.parse_human_size("-") == -1
    assert bs.parse_human_size("0B") == 0
    assert bs.parse_human_size("512B") == 512
    assert bs.parse_human_size("186.44MB") == int(round(186.44 * 1024**2))
    assert bs.parse_human_size("1.5GB") == int(round(1.5 * 1024**3))

    sample_ls = """
当前目录: /小鼠肝损伤bulk/result_全样本
----
  #       文件大小             修改日期           文件(目录)
  0              -   2026-11-28 14:20:01   01_质量控制与样本可视化/
  1       186.44MB   2026-11-28 14:20:05   绘图对象.rds
  2             0B   2026-11-28 14:20:06   empty note.txt
  3        12.50KB   2026-11-28 14:20:07   README.md
----
          总: 186.45MB    文件总数: 3    目录总数: 1
"""
    rows = bs.parse_ls_output(sample_ls)
    assert len(rows) == 4
    assert rows[0]["name"] == "01_质量控制与样本可视化" and rows[0]["is_dir"] is True and rows[0]["size_bytes"] == -1
    assert rows[1]["name"] == "绘图对象.rds" and rows[1]["is_dir"] is False
    assert rows[2]["name"] == "empty note.txt" and rows[2]["size_bytes"] == 0
    assert rows[3]["name"] == "README.md" and rows[3]["size_bytes"] == 12800


def test_filters_skip_existing_and_batches():
    assert bs.match_filters("sub/绘图对象.rds", includes=["*.rds"]) is True
    assert bs.match_filters("sub/README.md", includes=["*.rds"]) is False
    assert bs.match_filters("sub/绘图对象.rds", excludes=["*.rds"]) is False
    assert bs.match_filters("sub/README.md", excludes=["*.rds"]) is True

    gdrive = {"sub/a.csv": 100, "sub/empty.txt": 0}
    assert bs.should_skip_existing("sub/a.csv", 100, gdrive, overwrite=False) is True
    assert bs.should_skip_existing("sub/a.csv", 100, gdrive, overwrite=True) is False
    assert bs.should_skip_existing("sub/empty.txt", 0, gdrive, overwrite=False) is True
    assert bs.should_skip_existing("sub/new.csv", 50, gdrive, overwrite=False) is False

    gb = 1024**3
    files = [
        {"rel_path": "a", "size_bytes": 10 * gb},
        {"rel_path": "b", "size_bytes": 8 * gb},
        {"rel_path": "huge", "size_bytes": 20 * gb},
        {"rel_path": "c", "size_bytes": 2 * gb},
    ]
    batches = bs.plan_batches(files, batch_gb=15.0)
    assert [[f["rel_path"] for f in b] for b in batches] == [["a"], ["b"], ["huge"], ["c"]]
    small_files = [{"rel_path": f"f{i}", "size_bytes": 100} for i in range(5)]
    capped_batches = bs.plan_batches(small_files, batch_gb=15.0, max_files=2)
    assert [[f["rel_path"] for f in b] for b in capped_batches] == [["f0", "f1"], ["f2", "f3"], ["f4"]]


def test_config_masking_and_check_setup(tmp_path, monkeypatch):
    assert bs.mask_secret("abcd12345678wxyz") == "abcd...wxyz"
    assert bs.mask_secret("short") == "***"
    assert bs.mask_secret("") == ""

    cfg = tmp_path / "baidu.json"
    bs.save_baidu_config(bduss="my_super_secret_bduss_1234", stoken="MY_STOKEN", svip=True, path=cfg)
    loaded = bs.load_baidu_config(cfg)
    assert loaded["bduss"] == "my_super_secret_bduss_1234"
    assert loaded["svip"] is True

    monkeypatch.setenv("BIOFLOW_BAIDU_BDUSS", "env_override_bduss_9999")
    assert bs.load_baidu_config(cfg)["bduss"] == "env_override_bduss_9999"
    monkeypatch.delenv("BIOFLOW_BAIDU_BDUSS")

    rconf = tmp_path / "rclone.conf"
    rconf.write_text("[gdrive]\ntype = drive\ntoken = {\"access_token\":\"abc\"}\n", encoding="utf-8")
    assert bs.rclone_remotes(rconf) == ["gdrive"]

    monkeypatch.setattr(bs.cm, "colab_bin", lambda: "/usr/bin/colab")
    st = bs.check_setup("gdrive", baidu_cfg_path=cfg, rclone_conf_path=rconf)
    assert st["ok"] is True and st["remote_ok"] is True
    assert st["baidu_cfg"]["bduss_preview"] == "my_s...1234"

    st_missing = bs.check_setup("other", baidu_cfg_path=tmp_path / "missing.json", rclone_conf_path=rconf)
    assert st_missing["ok"] is False and len(st_missing["missing"]) == 2


def test_remote_script_compiles_without_leaking_secrets():
    src = bs.render_remote_pull_script({
        "src": "/小鼠肝损伤bulk/result_全样本",
        "dst": "bioflow_baidu/小鼠肝损伤bulk/result_全样本",
        "remote": "gdrive",
        "parallel": 1,
        "max_load": 1,
        "batch_gb": 15.0,
        "include": ["*.csv"],
        "exclude": ["*.rds"],
        "dry_run": True,
        "overwrite": False,
    })
    compile(src, "<remote_pull>", "exec")
    ls_src = bs.render_remote_ls_script("/小鼠肝损伤bulk")
    compile(ls_src, "<remote_ls>", "exec")
    assert "/tmp/.bioflow_baidu.json" in src and "/tmp/.bioflow_rclone.conf" in src
    assert bs.RCLONE_FALLBACK_URL in src and "__BIOFLOW_BAIDU_ERROR__" in src
    assert "Downloaded file(s) missing from staging" in src
    assert "-no_check" not in src
    assert all(tok in src for tok in ("--nocheck", "--fullpath", '"-l"', '"-p"', "_count_staged_files", "_locate_upload_root"))


class _FakePopen:
    def __init__(self, lines, returncode=0):
        self.stdout = iter(lines)
        self._rc = returncode

    def wait(self):
        return self._rc


def test_pull_orchestrator_preflight_and_cleanup(tmp_path, monkeypatch):
    monkeypatch.setattr(bs, "BAIDU_CFG", tmp_path / "baidu.json")
    rconf = tmp_path / "rclone.conf"
    rconf.write_text("[gdrive]\ntype = drive\n", encoding="utf-8")
    monkeypatch.setattr(bs, "find_rclone_conf", lambda: rconf)
    monkeypatch.setattr(bs.cm, "colab_bin", lambda: "colab")

    # Fails before allocating a VM when Baidu credentials are missing
    calls = []
    monkeypatch.setattr(bs.subprocess, "run", lambda cmd, **kw: calls.append(cmd) or subprocess.CompletedProcess(cmd, 0, "", ""))
    with pytest.raises(RuntimeError, match="baidu setup"):
        bs.pull_to_gdrive("/小鼠肝损伤bulk")
    assert calls == []

    # Happy path: CPU VM (`colab new -s bf_baidu` without --gpu/--tpu), uploads, exec, stop
    popen_calls = []
    monkeypatch.setattr(
        bs.subprocess,
        "Popen",
        lambda cmd, **kw: popen_calls.append(cmd) or _FakePopen(["Transfer complete.\n"], 0),
    )
    bs.save_baidu_config(bduss="my_bduss_secret_12345", stoken="STOKEN_ABC", path=tmp_path / "baidu.json")
    rc = bs.pull_to_gdrive("/小鼠肝损伤bulk", dry_run=True)
    assert rc == 0
    assert calls[0][:3] == ["colab", "new", "-s"]
    assert "--gpu" not in calls[0] and "--tpu" not in calls[0]
    assert calls[1][:2] == ["colab", "upload"] and calls[1][-1] == "/tmp/.bioflow_baidu.json"
    assert calls[2][:2] == ["colab", "upload"] and calls[2][-1] == "/tmp/.bioflow_rclone.conf"
    assert popen_calls[0][:2] == ["colab", "exec"] and "--timeout" in popen_calls[0]
    assert calls[3][:3] == ["colab", "stop", "-s"]

    # Always stops VM even if `colab exec` fails
    calls.clear()
    popen_calls.clear()
    monkeypatch.setattr(
        bs.subprocess,
        "Popen",
        lambda cmd, **kw: popen_calls.append(cmd) or _FakePopen(["boom\n"], 2),
    )
    assert bs.pull_to_gdrive("/小鼠肝损伤bulk") == 2
    assert calls[-1][:3] == ["colab", "stop", "-s"]

    # Remote exception marker forces non-zero exit code even when `colab exec` exits 0
    calls.clear()
    popen_calls.clear()
    monkeypatch.setattr(
        bs.subprocess,
        "Popen",
        lambda cmd, **kw: popen_calls.append(cmd) or _FakePopen(["__BIOFLOW_BAIDU_ERROR__: HTTPError: 403\n"], 0),
    )
    assert bs.pull_to_gdrive("/小鼠肝损伤bulk") == 1
    assert calls[-1][:3] == ["colab", "stop", "-s"]

    # SVIP defaults to parallel=10, max_load=5
    captured_params = []
    orig_render = bs.render_remote_pull_script

    def spy_render(params):
        captured_params.append(params)
        return orig_render(params)

    monkeypatch.setattr(bs, "render_remote_pull_script", spy_render)
    monkeypatch.setattr(
        bs.subprocess,
        "Popen",
        lambda cmd, **kw: _FakePopen(["Transfer complete.\n"], 0),
    )
    assert bs.pull_to_gdrive("/小鼠肝损伤bulk", svip=True, dry_run=True) == 0
    assert captured_params[-1]["parallel"] == 10 and captured_params[-1]["max_load"] == 5


def test_cli_baidu_setup_and_check(tmp_path, monkeypatch, capsys):
    cfg = tmp_path / "baidu.json"
    rconf = tmp_path / "rclone.conf"
    rconf.write_text("[gdrive]\ntype = drive\n", encoding="utf-8")
    monkeypatch.setattr(bs, "BAIDU_CFG", cfg)
    monkeypatch.setattr(bs, "find_rclone_conf", lambda: rconf)
    monkeypatch.setattr(bs.cm, "colab_bin", lambda: "colab")

    cli.main(["baidu", "setup", "--bduss", "secret_bduss_value_12345", "--stoken", "STOKEN1"])
    out = capsys.readouterr().out
    assert "secret_bduss_value_12345" not in out
    assert "secr...2345" in out

    cli.main(["baidu", "setup", "--svip"])
    out_svip = capsys.readouterr().out
    assert "svip=True" in out_svip and bs.load_baidu_config(cfg)["bduss"] == "secret_bduss_value_12345"

    cli.main(["baidu", "check"])
    chk = capsys.readouterr().out
    assert "就绪" in chk and "gdrive" in chk and "svip=True" in chk


def test_size_tolerance_and_remote_section(tmp_path):
    mb = 1024**2
    shown = bs.parse_human_size("186.44MB")
    gdrive = {"a.rds": 195_495_000, "b.rds": 50 * mb}
    assert bs.should_skip_existing("a.rds", shown, gdrive) is True      # rounded size, same file
    assert bs.should_skip_existing("b.rds", 186 * mb, gdrive) is False  # changed on Baidu: re-pull
    assert bs.should_skip_existing("b.rds", -1, gdrive) is True         # size unknown
    src = bs.render_remote_pull_script({"src": "/x", "dst": "d", "remote": "gdrive"})
    ns = {}
    exec(compile(src.split("\nif __name__")[0], "<remote>", "exec"), ns)
    assert ns["should_skip_existing"]("b.rds", 186 * mb, gdrive, False) is False
    assert ns["should_skip_existing"]("a.rds", shown, gdrive, False) is True

    conf = tmp_path / "rclone.conf"
    conf.write_text("[other]\ntype = s3\nsecret = S3SECRET\n\n[gdrive]\ntype = drive\ntoken = {\"a\":1}\n",
                    encoding="utf-8")
    one = bs.remote_section(conf, "gdrive")
    assert "[gdrive]" in one and "token" in one and "S3SECRET" not in one and "[other]" not in one


def test_new_timeout_releases_runtime(tmp_path, monkeypatch):
    monkeypatch.setattr(bs, "BAIDU_CFG", tmp_path / "baidu.json")
    bs.save_baidu_config(bduss="my_bduss_secret_12345", path=tmp_path / "baidu.json")
    monkeypatch.setattr(bs.cm, "colab_bin", lambda: "colab")
    released = []
    monkeypatch.setattr(bs.cm, "orphans", lambda release=False: released.append(release) or [])
    calls = []

    def run(cmd, **kw):
        calls.append(cmd)
        if cmd[1] == "new":
            raise subprocess.TimeoutExpired(cmd, kw.get("timeout"))
        return subprocess.CompletedProcess(cmd, 0, "", "")

    monkeypatch.setattr(bs.subprocess, "run", run)
    with pytest.raises(RuntimeError, match="colab new"):
        bs.ls_baidu("/")
    assert calls[-1][:3] == ["colab", "stop", "-s"] and released == [True]


def test_remote_locate_root_config_stderr_single_check_and_stream_cleanup(tmp_path, monkeypatch):
    # 1. _locate_upload_root handles root src="/" (src_name == "") without rglob("") error
    src = bs.render_remote_pull_script({"src": "/", "dst": "d", "remote": "gdrive"})
    ns = {}
    exec(compile(src.split("\nif __name__")[0], "<remote>", "exec"), ns)
    stage = tmp_path / "stage"
    stage.mkdir()
    (stage / "top.csv").write_text("a,b\n", encoding="utf-8")
    root = ns["_locate_upload_root"](stage, "/", "", [{"rel_path": "top.csv"}])
    assert root == stage

    # 2. _run_pcs_config catches "Incorrect Usage" in stderr as well as stdout
    def fake_stderr_cfg(cmd, **kw):
        return subprocess.CompletedProcess(cmd, 0, "", "Incorrect Usage: flag provided but not defined: -foo\n")

    monkeypatch.setattr(ns["subprocess"], "run", fake_stderr_cfg)
    with pytest.raises(RuntimeError, match="BaiduPCS-Go config set error"):
        ns["_run_pcs_config"]("BaiduPCS-Go", "-foo", "1")

    # 3. Single-file verification present in rendered remote script
    assert "Downloaded file missing from staging:" in src

    # 4. _exec_streaming terminates live subprocess if reading stdout raises
    events = []

    class _InterruptPopen:
        def __init__(self):
            def _gen():
                yield "line1\n"
                raise OSError("stream broken")

            self.stdout = _gen()

        def poll(self):
            return None

        def terminate(self):
            events.append("terminate")

        def wait(self, timeout=None):
            events.append(("wait", timeout))
            return 0

        def kill(self):
            events.append("kill")

    monkeypatch.setattr(bs.subprocess, "Popen", lambda *a, **kw: _InterruptPopen())
    with pytest.raises(OSError, match="stream broken"):
        bs._exec_streaming(["colab", "exec"])
    assert events == ["terminate", ("wait", 5)]
