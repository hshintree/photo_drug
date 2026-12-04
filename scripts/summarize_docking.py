"""Summarise a docking run into tables, including a run that is only partly finished.

Writes results/docking/<run>/scores.csv (one row per species and site) and compare.csv (open vs
closed vs reference, for every drug/donor/site where both forms have finished).

    .venv/bin/python -I scripts/summarize_docking.py [--run stage5]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from photodrug.chem import DONORS, PYRAZOLONE_DRUGS, build_panel
from photodrug.docking.jobs import format_status, status
from photodrug.docking.summary import IN_SITE_OVERLAP, collect, compare

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", default="stage5")
    args = parser.parse_args()
    run_dir = ROOT / "results" / "docking" / args.run

    print(format_status(status(run_dir)), "\n")
    panel = build_panel(PYRAZOLONE_DRUGS, DONORS.values())
    scores = collect(run_dir, panel)
    scores.to_csv(run_dir / "scores.csv", index=False)
    table = compare(scores)
    table.to_csv(run_dir / "compare.csv", index=False)
    print(f"{len(scores)} species-site scores, {len(table)} open/closed comparisons")
    print(
        f"'site' = best pose overlapping the native ligand's footprint (>= {IN_SITE_OVERLAP:.0%})\n"
    )
    if len(table):
        cols = ["drug", "donor", "target", "open_top1_score", "closed_top1_score",
                "delta_top1_score", "open_site_overlap", "closed_site_overlap"]  # fmt: skip
        with pd.option_context("display.width", 200, "display.max_rows", 200):
            print(table[cols].round(2).to_string(index=False))


if __name__ == "__main__":
    main()
