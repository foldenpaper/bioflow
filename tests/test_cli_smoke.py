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
