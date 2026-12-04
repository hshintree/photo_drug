"""Stage 1: classify which pyrazolone drugs can be turned into a C4-ylidene DASA directly.

Writes results/dasa_filter/{dasa_compatibility.csv, dasa_compatibility.md, manifest.json}.
The filter is deterministic (no stochastic steps), so there is no seed.

    .venv/bin/python scripts/run_dasa_filter.py
"""

from __future__ import annotations

import json
import platform
import subprocess
import sys
import time
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd
import rdkit

from photodrug.chem import PYRAZOLONE_DRUGS, classify_drugs

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "results" / "dasa_filter"


def git_sha() -> str | None:
    try:
        out = subprocess.run(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, capture_output=True, text=True, check=True
        )
    except (subprocess.CalledProcessError, FileNotFoundError):
        return None  # no commits yet
    return out.stdout.strip()


def markdown_table(df: pd.DataFrame) -> str:
    cols = ["drug", "c4_h_as_drawn", "c4_non_ring_substituents", "c4_max_sp3_h", "route", "reason"]
    lines = ["| " + " | ".join(cols) + " |", "|" + "---|" * len(cols)]
    for row in df[cols].itertuples(index=False):
        lines.append("| " + " | ".join(str(v) for v in row) + " |")
    return "\n".join(lines) + "\n"


def main() -> None:
    start = time.perf_counter()
    results = classify_drugs(PYRAZOLONE_DRUGS)
    df = pd.DataFrame(
        {
            "drug": r.name,
            "neutral_smiles": r.neutral_smiles,
            "c4_h_as_drawn": r.c4_h_as_drawn,
            "c4_non_ring_substituents": r.c4_non_ring_substituents,
            "c4_max_sp3_h": r.c4_max_sp3_h,
            "route": r.route.value,
            "reason": r.reason,
        }
        for r in results
    )

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_DIR / "dasa_compatibility.csv", index=False)
    (OUT_DIR / "dasa_compatibility.md").write_text(markdown_table(df))

    manifest = {
        "stage": "dasa_filter",
        "timestamp_utc": datetime.now(UTC).isoformat(timespec="seconds"),
        "git_sha": git_sha(),
        "seed": None,  # deterministic, no stochastic steps
        "wall_time_s": round(time.perf_counter() - start, 3),
        "python": platform.python_version(),
        "rdkit": rdkit.__version__,
        "pandas": pd.__version__,
        "n_drugs": len(df),
        "route_counts": df["route"].value_counts().to_dict(),
    }
    (OUT_DIR / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")

    print(markdown_table(df))
    print(f"wrote {OUT_DIR.relative_to(ROOT)}/", file=sys.stderr)


if __name__ == "__main__":
    main()
