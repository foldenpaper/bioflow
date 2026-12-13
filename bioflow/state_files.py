"""Publish state files and resource directories by same-filesystem replacement."""
import os
import shutil
import time
import uuid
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


def publish_directory(staged: Path, target: Path, *, archive: Path | None = None) -> None:
    """Keep the previous directory until both the staged directory and optional ZIP are in place."""
    if target.is_symlink() or (target.exists() and not target.is_dir()):
        raise ValueError(f"expected a plain directory at {target}")
    backup = None
    if target.exists():
        # A rollback failure must not strand the original inside a temporary directory.
        backup = target.with_name(f".backup-{target.name}-{uuid.uuid4().hex[:8]}")
        replace(target, backup)
    published = False
    try:
        replace(staged, target)
        published = True
        if archive is not None:
            replace(archive, target.with_suffix(".zip"))
    except OSError:
        try:
            if published:
                replace(target, staged)
            if backup is not None:
                replace(backup, target)
        except OSError as exc:
            detail = f", original directory saved at {backup}" if backup is not None else ""
            raise OSError(f"could not roll back {target}{detail}") from exc
        raise
    if backup is not None:
        shutil.rmtree(backup, ignore_errors=True)


def write_text(path: Path, text: str) -> None:
    tmp = NamedTemporaryFile("w", dir=path.parent, encoding="utf-8", delete=False)
    try:
        with tmp:
            tmp.write(text)
        replace(Path(tmp.name), path)
    finally:
        Path(tmp.name).unlink(missing_ok=True)
