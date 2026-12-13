import pytest


@pytest.fixture(autouse=True)
def _offline(monkeypatch):
    """No test reaches PubMed or Crossref: refs lookups fail fast and fall back to offline behaviour."""
    monkeypatch.setenv("BIOFLOW_OFFLINE", "1")


@pytest.fixture
def make_symlink():
    """Create a real link. Only Windows' missing symlink privilege prevents this check."""
    def create(link, target):
        try:
            link.symlink_to(target, target_is_directory=target.is_dir())
        except OSError as exc:
            if getattr(exc, "winerror", None) != 1314:
                raise
            pytest.skip("Windows did not grant this session permission to create symbolic links")

    return create
