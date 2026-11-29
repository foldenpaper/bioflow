import pytest


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    """No test reaches PubMed or Crossref: refs lookups fail fast and fall back to offline behaviour."""
    monkeypatch.setenv("BIOFLOW_OFFLINE", "1")
