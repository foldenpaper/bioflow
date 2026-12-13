"""Publish state files and resource directories by same-filesystem replacement."""
import os
import time
from pathlib import Path
from tempfile import NamedTemporaryFile


def replace(source: Path, target: Path) -> None:
    """Retry a briefly locked Windows path without falling back to a non-atomic copy."""
    for delay in (0.02, 0.05, 0.1, 0.2):
        try:
            os.replace(source, target)
            return
        except PermissionError as exc:
            if getattr(exc, "winerror", None) not in (5, 32):
                raise
            time.sleep(delay)
    os.replace(source, target)


def write_text(path: Path, text: str) -> None:
    tmp = NamedTemporaryFile("w", dir=path.parent, encoding="utf-8", delete=False)
    try:
        with tmp:
            tmp.write(text)
        replace(Path(tmp.name), path)
    finally:
        Path(tmp.name).unlink(missing_ok=True)
