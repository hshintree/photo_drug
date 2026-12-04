"""Run manifests. Every stage writes one beside its outputs; no manifest, no reported result."""

from __future__ import annotations

import json
import platform
import subprocess
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import rdkit


def git_sha(root: Path) -> str | None:
    """HEAD commit of the repo at ``root``, or None if there is none yet."""
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=root, capture_output=True, text=True, check=True
        )
    except (subprocess.CalledProcessError, FileNotFoundError):
        return None
    return out.stdout.strip()


def write_manifest(
    out_dir: Path,
    *,
    root: Path,
    stage: str,
    seed: int | None,
    wall_time_s: float,
    **extra: Any,
) -> dict[str, Any]:
    """Write ``manifest.json`` into ``out_dir`` and return its contents.

    ``seed`` is None only for stages with no stochastic step.
    """
    manifest: dict[str, Any] = {
        "stage": stage,
        "timestamp_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "git_sha": git_sha(root),
        "seed": seed,
        "wall_time_s": round(wall_time_s, 3),
        "python": platform.python_version(),
        "rdkit": rdkit.__version__,
        "numpy": np.__version__,
        "pandas": pd.__version__,
        **extra,
    }
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    return manifest
