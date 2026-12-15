"""Locations shared by the data and analysis commands."""

import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
REFERENCE = ROOT / "results" / "reference"
DSAR = REFERENCE / "dsar"
ALIGNMENT = os.environ.get("RECOVERY_ALIGNMENT", "utc")
if ALIGNMENT not in {"legacy", "utc"}:
    raise ValueError(f"Unsupported alignment {ALIGNMENT!r}")

COMMON = ROOT / "data" / "reproduced" / "common"
PROCESSED = ROOT / "data" / "reproduced" / ALIGNMENT
RESULTS = ROOT / "results" / "reproduced" / ALIGNMENT
MECHANISMS = RESULTS / "mechanisms"


def local_path(path):
    """Resolve a command-line path and reject paths outside the repository."""
    resolved = Path(path).resolve()
    if not resolved.is_relative_to(ROOT):
        raise ValueError(f"Path must be inside the repository: {path}")
    return resolved


def output_dir(path):
    resolved = local_path(path)
    if not resolved.is_relative_to(ROOT / "results" / "reproduced"):
        raise ValueError(f"Output must be under results/reproduced: {path}")
    return resolved


def relative(path):
    return local_path(path).relative_to(ROOT).as_posix()


def require_cached(path):
    if os.environ.get("RECOVERY_DOWNLOAD_MISSING") != "1":
        raise FileNotFoundError(f"Missing {relative(path)}. See data/SOURCES.md.")
