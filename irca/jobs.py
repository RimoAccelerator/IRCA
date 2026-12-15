"""JOBS directory policy."""

from __future__ import annotations

from pathlib import Path

from .errors import SetupError

EXISTING_JOBS_MESSAGE = (
    "I don't know whether I should overwrite the existing JOBS, therefore I quit."
)


def prepare_jobs_dir(path: Path) -> Path:
    """Create ``JOBS`` only if it does not already contain anything."""
    if path.exists():
        if not path.is_dir():
            raise SetupError(f"'{path}' exists but is not a directory.")
        if any(path.iterdir()):
            raise SetupError(EXISTING_JOBS_MESSAGE)
        return path
    try:
        path.mkdir(parents=True)
    except OSError as exc:
        raise SetupError(f"Cannot create JOBS directory '{path}': {exc}") from exc
    return path
