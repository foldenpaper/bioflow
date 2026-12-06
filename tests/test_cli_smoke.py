import re
import subprocess
import sys


def test_cli_help_and_offline_commands(tmp_path):
    def run(*args):
        return subprocess.run(
            [sys.executable, "-m", "bioflow", *args], capture_output=True, text=True, check=True
        ).stdout

    choices = re.search(r"\{([\w,-]+)\}", run("--help")).group(1).split(",")
    for name in choices:
        assert "usage:" in run(name, "--help")
    assert "ok" in run("methods", "--check")
    assert "qc_mad_filtering" in run("bench", "--list")


def test_moved_commands_still_work_and_say_so(capsys):
    from bioflow import cli

    assert cli._legacy(["draft", "p", "--title", "T"]) == ["report", "draft", "p", "--title", "T"]
    assert cli._legacy(["report", "p", "--check"]) == ["report", "check", "p"]
    assert cli._legacy(["report", "p"]) == ["report", "new", "p"]
    assert cli._legacy(["report", "check", "p"]) == ["report", "check", "p"]
    assert cli._legacy(["conclude", "p", "--json"]) == ["report", "conclude", "p", "--json"]
    assert cli._legacy(["export", "p", "--to", "pdf"]) == ["report", "export", "p", "--to", "pdf"]
    assert cli._legacy(["memory", "brief", "x"]) == ["learn", "brief", "x"]
    assert cli._legacy(["archive", "list", "p"]) == ["fig", "archive", "list", "p"]
    assert cli._legacy(["paper", "draft", "p"]) == ["paper", "draft", "p"]
    assert "is now `bioflow learn brief" in capsys.readouterr().err
    cli.main(["learn", "status"])
    assert "memory.sqlite" in capsys.readouterr().out
