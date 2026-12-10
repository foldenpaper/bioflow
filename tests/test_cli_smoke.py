import re
import subprocess
import sys


def test_cli_help_and_offline_commands(tmp_path):
    def run(*args):
        return subprocess.run(
            [sys.executable, "-m", "bioflow", *args], capture_output=True, text=True, check=True
        ).stdout

    from bioflow import cli
    top = run()
    for verb in cli.VERBS:  # the agent's surface: nine verbs, each with its own help
        assert f"  {verb} " in top
        assert "usage:" in run(verb, "--help")
    choices = re.search(r"\{([\w,-]+)\}", run("help", "all")).group(1).split(",")
    for name in choices:  # every command still answers under its own name
        assert "usage:" in run(name, "--help")
    for name in cli.DEV:
        assert name in run("dev")
    assert "ok" in run("dev", "methods", "--check")
    assert "qc_mad_filtering" in run("dev", "bench", "--list")


def test_verbs_route_to_the_commands():
    from bioflow import cli
    assert cli._route(["decide", "p", "--resolve", "K", "a"]) == ["decisions", "p", "--resolve", "K", "a"]
    assert cli._route(["status", "edits", "p"]) == ["edits", "p"]
    assert cli._route(["status", "note", "todo", "p", "x"]) == ["note", "todo", "p", "x"]
    assert cli._route(["status", "p"]) == ["status", "p"]
    assert cli._route(["plan", "cards", "--modality", "bulk"]) == ["methods", "--modality", "bulk"]
    assert cli._route(["plan", "check", "p"]) == ["plan", "p", "--check"]
    assert cli._route(["plan", "p", "--gse", "GSE1"]) == ["plan", "p", "--gse", "GSE1"]
    assert cli._route(["run", "adhoc", "list", "p"]) == ["adhoc", "list", "p"]
    assert cli._route(["review", "gate", "p"]) == ["gate", "p"]
    assert cli._route(["report", "paper", "draft", "p"]) == ["paper", "draft", "p"]
    assert cli._route(["report", "draft", "p"]) == ["report", "draft", "p"]
    assert cli._route(["origin", "trace", "p", "f.png"]) == ["trace", "p", "f.png"]
    assert cli._route(["origin", "runs", "p"]) == ["repro", "runs", "p"]
    assert cli._route(["colab", "baidu", "ls"]) == ["baidu", "ls"]
    assert cli._route(["dev", "bench", "--list"]) == ["bench", "--list"]
    assert cli._legacy(cli._route(["report", "paper", "draft", "p"])) == ["paper", "draft", "p"]


def test_moved_commands_still_work_and_say_so(capsys):
    from bioflow import cli

    assert cli._legacy(["draft", "p", "--title", "T"]) == ["report", "draft", "p", "--title", "T"]
    assert cli._legacy(["report", "p", "--check"]) == ["report", "check", "p"]
    assert cli._legacy(["report", "p"]) == ["report", "new", "p"]
    assert cli._legacy(["report", "check", "p"]) == ["report", "check", "p"]
    assert cli._legacy(["conclude", "p", "--json"]) == ["report", "conclude", "p", "--json"]
    assert cli._legacy(["export", "p", "--to", "pdf"]) == ["report", "export", "p", "--to", "pdf"]
    assert cli._legacy(["archive", "list", "p"]) == ["fig", "archive", "list", "p"]
    assert cli._legacy(["paper", "draft", "p"]) == ["paper", "draft", "p"]
    assert "is now `bioflow report draft" in capsys.readouterr().err
