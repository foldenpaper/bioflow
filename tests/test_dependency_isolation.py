"""Regression tests for optional dependency boundaries (E1a-E1e)."""
from __future__ import annotations

import ast
import importlib
from pathlib import Path
import types

import pytest
from _pytest.outcomes import Skipped

from bioflow.testing import missing_optional_module, preflight_imports, require_optional


def test_batch2_module_has_no_top_level_skip():
    """Module-level importorskip/skip would hide unrelated tests in partial environments."""
    src = (Path(__file__).resolve().parent / "test_wechat_batch2.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    for stmt in tree.body:
        for node in ast.walk(stmt):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and node is not stmt:
                continue
        if isinstance(stmt, ast.Expr) and isinstance(stmt.value, ast.Call):
            call_src = ast.unparse(stmt.value)
            assert "skip" not in call_src.lower(), f"Top-level skip found: {call_src}"


def test_require_optional_skips_with_exact_missing_name():
    missing_pkg = "_bioflow_definitely_not_installed_pkg_e1d"
    assert missing_optional_module(missing_pkg) == missing_pkg
    with pytest.raises(Skipped) as exc_info:
        require_optional(missing_pkg)
    assert f"missing optional dependency: {missing_pkg}" in str(exc_info.value)


@pytest.mark.parametrize(
    ("pkg_name", "body", "expected_exc", "expected_msg"),
    [
        (
            "_bf_broken_abi",
            "raise ImportError('DLL load failed: ABI mismatch')\n",
            ImportError,
            "ABI mismatch",
        ),
        (
            "_bf_broken_subdep",
            "import _bf_nonexistent_transitive_dep\n",
            ModuleNotFoundError,
            "_bf_nonexistent_transitive_dep",
        ),
        (
            "_bf_broken_np2",
            "raise AttributeError(\"`np.Inf` was removed in the NumPy 2.0 release\")\n",
            AttributeError,
            "np.Inf",
        ),
    ],
)
def test_installed_package_import_failure_is_not_masked_as_skip(
    tmp_path, monkeypatch, pkg_name, body, expected_exc, expected_msg
):
    """E1e: an installed package that fails during import must fail loudly, never skip."""
    pkg_dir = tmp_path / pkg_name
    pkg_dir.mkdir()
    (pkg_dir / "__init__.py").write_text(body, encoding="utf-8")
    monkeypatch.syspath_prepend(str(tmp_path))
    importlib.invalidate_caches()

    assert missing_optional_module(pkg_name) is None
    with pytest.raises(expected_exc, match=expected_msg):
        require_optional(pkg_name)


def test_card_runtime_failure_is_not_masked_as_skip(tmp_path, monkeypatch):
    """E1e: runtime exceptions inside a card output test must fail loudly, never skip or xfail."""
    import tests.test_wechat_batch2 as batch2

    require_optional("anndata")
    fake_rdkit = types.ModuleType("rdkit")
    monkeypatch.setitem(__import__("sys").modules, "rdkit", fake_rdkit)
    monkeypatch.setattr(batch2, "require_optional", lambda *mods: None)

    def _boom(*args, **kwargs):
        raise RuntimeError("simulated admet runtime failure")

    monkeypatch.setattr(batch2.methods, "run", _boom)
    with pytest.raises(RuntimeError, match="simulated admet runtime failure"):
        batch2.test_batch2_admet_project_outputs_written(tmp_path)


def test_preflight_imports_reports_missing_and_broken_packages(tmp_path, monkeypatch):
    """E1d: CI jobs that declare mandatory coverage fail preflight if a package is absent or broken."""
    broken = tmp_path / "_bf_preflight_broken"
    broken.mkdir()
    (broken / "__init__.py").write_text("raise RuntimeError('broken wheel init')\n", encoding="utf-8")
    monkeypatch.syspath_prepend(str(tmp_path))
    importlib.invalidate_caches()

    failures = preflight_imports(["json", "_bf_preflight_missing", "_bf_preflight_broken"])
    assert len(failures) == 2
    assert any("_bf_preflight_missing: missing required dependency" in f for f in failures)
    assert any("_bf_preflight_broken: RuntimeError: broken wheel init" in f for f in failures)
