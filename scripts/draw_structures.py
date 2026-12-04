"""Draw before/after structure figures for the pyrazolone drugs and their DASA photoswitches.

Writes results/figures/before_after_<donor>.png, one per donor amine.

    .venv/bin/python scripts/draw_structures.py
"""

from __future__ import annotations

import sys
from pathlib import Path

from photodrug.chem import DONORS, PYRAZOLONE_DRUGS, build_panel
from photodrug.viz import draw_overview

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "results" / "figures"


def main() -> None:
    panel = build_panel(PYRAZOLONE_DRUGS, DONORS.values())
    for donor in DONORS:
        path = OUT_DIR / f"before_after_{donor}.png"
        draw_overview(panel, donor, path)
        print(f"wrote {path.relative_to(ROOT)}", file=sys.stderr)


if __name__ == "__main__":
    main()
