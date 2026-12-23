"""Central resource resolution; never change the process working directory."""
from __future__ import annotations

import json
import os
from pathlib import Path

BASELINE_ENV = "HEPTAPOD_BASELINE_DIR"


def checkout_root() -> Path | None:
    """Locate a source checkout from the installed module, not from cwd."""
    for parent in Path(__file__).resolve().parents:
        if (parent / "pyproject.toml").is_file() and (parent / "versions" / "v50").is_dir():
            return parent
    return None


def baseline_path(directory: str | Path | None = None) -> Path:
    """Resolve explicit path > environment > editable checkout.

    A wheel contains the reusable code, not the bulky historical assets.
    """
    if directory is None:
        directory = os.environ.get(BASELINE_ENV)
    if directory is None:
        root = checkout_root()
        if root is None:
            raise FileNotFoundError(
                f"V50 data not bundled; provide baseline_dir or set {BASELINE_ENV}."
            )
        directory = root / "versions" / "v50"
    path = Path(directory).expanduser().resolve()
    if not path.is_dir():
        raise FileNotFoundError(f"V50 resource directory not found: {path}")
    return path


def baseline_file(name: str, directory: str | Path | None = None) -> Path:
    if not name or Path(name).name != name or name in (".", ".."):
        raise ValueError(f"Expected a baseline filename, got {name!r}")
    path = baseline_path(directory) / name
    if not path.is_file():
        raise FileNotFoundError(f"Required V50 resource not found: {path}")
    return path


def read_baseline_json(name: str, directory: str | Path | None = None):
    return json.loads(baseline_file(name, directory).read_text(encoding="utf-8"))


def output_path(stage: str, directory: str | Path | None = None) -> Path:
    """Resolve output location without creating it or writing into version folders."""
    if directory is not None:
        return Path(directory).expanduser().resolve()
    if not stage or Path(stage).name != stage or stage in (".", ".."):
        raise ValueError(f"Invalid output stage: {stage!r}")
    return (checkout_root() or Path.cwd()) / "outputs" / stage
