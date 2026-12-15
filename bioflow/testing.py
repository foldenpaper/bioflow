"""Test dependency boundary helpers: skip only when absent, fail loudly when broken."""
from __future__ import annotations

import importlib
import importlib.util
from collections.abc import Iterable


def missing_optional_module(module: str) -> str | None:
    """Return ``module`` only when it is genuinely not installed on ``sys.path``.

    If a parent package is installed on ``sys.path`` and raises during import (ABI mismatch,
    broken wheel, missing transitive dependency, or module-level runtime exception), that
    exception propagates instead of being masked as a missing optional package.
    """
    name = str(module).strip()
    if not name:
        raise ValueError("module name must be non-empty")
    root = name.split(".", 1)[0]
    if importlib.util.find_spec(root) is None:
        return name
    if root != name:
        parent = name.rsplit(".", 1)[0]
        importlib.import_module(parent)
        if importlib.util.find_spec(name) is None:
            return name
    return None


def require_optional(*modules: str) -> None:
    """Skip a pytest test only if an optional module is absent; fail if installed but broken."""
    import pytest

    for mod in modules:
        miss = missing_optional_module(mod)
        if miss is not None:
            pytest.skip(f"missing optional dependency: {miss}")
        importlib.import_module(mod)


def preflight_imports(modules: Iterable[str]) -> list[str]:
    """Verify that every required module for a CI profile is installed and imports cleanly."""
    failures: list[str] = []
    for raw in modules:
        mod = str(raw).strip()
        if not mod:
            continue
        try:
            miss = missing_optional_module(mod)
        except Exception as exc:  # noqa: BLE001
            failures.append(f"{mod}: {type(exc).__name__}: {exc}")
            continue
        if miss is not None:
            failures.append(f"{mod}: missing required dependency")
            continue
        try:
            importlib.import_module(mod)
        except Exception as exc:  # noqa: BLE001
            failures.append(f"{mod}: {type(exc).__name__}: {exc}")
    return failures
