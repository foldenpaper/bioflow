"""Cross-platform Windows compatibility checks (Drive detection, colab.exe shim, port errors)."""
import sys

import pytest

from bioflow import colab_monitor as cm, notebook_server, project


def test_windows_drive_projects_detection(tmp_path):
    d_drive = tmp_path / "D"
    g_drive = tmp_path / "G"
    h_drive = tmp_path / "H"
    (d_drive / "work").mkdir(parents=True)
    (g_drive / "My Drive" / "bioflow_projects").mkdir(parents=True)
    (h_drive / "我的云端硬盘" / "bioflow_projects").mkdir(parents=True)

    # Prefers My Drive / 我的云端硬盘 in drive order
    assert project._windows_drive_projects([str(d_drive), str(g_drive)]) == g_drive / "My Drive" / "bioflow_projects"
    assert project._windows_drive_projects([str(d_drive), str(h_drive)]) == h_drive / "我的云端硬盘" / "bioflow_projects"

    # Other localized Drive names on any letter
    k_drive = tmp_path / "K"
    (k_drive / "Mon Drive" / "bioflow_projects").mkdir(parents=True)
    assert project._windows_drive_projects([str(d_drive), str(k_drive)]) == k_drive / "Mon Drive" / "bioflow_projects"
    assert project._windows_drive_projects([str(d_drive)]) is None

    # An unrelated bioflow_projects (old copy, backup) is never picked
    (d_drive / "backup" / "bioflow_projects").mkdir(parents=True)
    assert project._windows_drive_projects([str(d_drive)]) is None

    # Mirror mode: C:\\Users\\<me>\\My Drive\\bioflow_projects
    home = tmp_path / "Users" / "me"
    (home / "My Drive" / "bioflow_projects").mkdir(parents=True)
    assert project._windows_drive_projects([str(d_drive)], home=home) == home / "My Drive" / "bioflow_projects"


def test_default_base_uses_windows_drive_when_no_env(tmp_path, monkeypatch):
    monkeypatch.delenv("BIOFLOW_PROJECTS", raising=False)
    want = tmp_path / "H" / "我的云端硬盘" / "bioflow_projects"
    monkeypatch.setattr(project, "_windows_drive_projects", lambda: want)
    monkeypatch.setattr(project.Path, "exists", lambda self: False if "content" in str(self) else True)
    monkeypatch.setattr(project.Path, "glob", lambda self, pat: [])
    assert project.default_base() == want

    monkeypatch.setenv("BIOFLOW_PROJECTS", str(tmp_path / "custom"))
    assert project.default_base() == tmp_path / "custom"


def test_cli_python_parses_shebang_and_windows_exe(tmp_path, monkeypatch):
    unix_cli = tmp_path / "colab"
    unix_cli.write_bytes(b"#!/usr/bin/env python3\nprint('hi')\n")
    monkeypatch.setattr(cm, "colab_bin", lambda: str(unix_cli))
    assert cm._cli_python() == "/usr/bin/env python3"

    real_py = tmp_path / "python.exe"
    real_py.write_bytes(b"MZ")
    win_cli = tmp_path / "colab.exe"
    win_cli.write_bytes(b"MZ\x90\x00\x03\x00binarystub#!C:\\nonexistent\\python.exe\nmorebin#!" +
                        str(real_py).encode("utf-8") + b"\r\nPK\x03\x04")
    monkeypatch.setattr(cm, "colab_bin", lambda: str(win_cli))
    assert cm._cli_python() == str(real_py)


def test_notebook_server_port_in_use_message(tmp_path, monkeypatch):
    def boom(*args, **kwargs):
        raise OSError(10048, "Address already in use")

    monkeypatch.setattr(notebook_server, "ThreadingHTTPServer", boom)
    monkeypatch.setattr(sys, "platform", "win32")
    with pytest.raises(SystemExit) as exc:
        notebook_server.serve(tmp_path, port=8765, open_browser=False)
    msg = str(exc.value)
    assert "8765" in msg and "Get-NetTCPConnection" in msg

    def boom_mac(*args, **kwargs):
        raise OSError(48, "Address already in use")

    monkeypatch.setattr(notebook_server, "ThreadingHTTPServer", boom_mac)
    monkeypatch.setattr(sys, "platform", "darwin")
    with pytest.raises(SystemExit) as exc_mac:
        notebook_server.serve(tmp_path, port=8765, open_browser=False)
    assert "lsof -ti tcp:8765" in str(exc_mac.value)
