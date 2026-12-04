"""Draw the results figures from a docking run (a partly finished run is fine).

Writes results/figures/results_*.png, each with a CSV of the plotted data beside it.
``--basis brief`` uses only the brief's targets; ``--basis all`` adds the literature-guess sites
for edaravone and eltrombopag.

    .venv/bin/python -I scripts/make_results_figures.py [--run stage5] [--basis brief]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from photodrug.chem import DONORS, PYRAZOLONE_DRUGS, build_panel
from photodrug.docking.plans import load_drug_sites
from photodrug.targets.config import load_targets
from photodrug.viz.results import load_results, make_all

ROOT = Path(__file__).resolve().parents[1]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", default="stage5")
    parser.add_argument("--basis", choices=("brief", "all"), default="brief")
    parser.add_argument("--out", default=str(ROOT / "results" / "figures"))
    args = parser.parse_args()

    targets = {t.pdb_id: t for t in load_targets(ROOT / "configs" / "targets.yaml")}
    redock = pd.read_csv(ROOT / "results" / "redocking" / "redocking.csv")
    res = load_results(
        ROOT / "results" / "docking" / args.run,
        build_panel(PYRAZOLONE_DRUGS, DONORS.values()),
        load_drug_sites(ROOT / "configs" / "drug_targets.yaml"),
        redock,
        labels={pid: t.label for pid, t in targets.items()},
        natives={r.pdb_id: (r.ligand, r.crystal_pose_vina_minimized) for r in redock.itertuples()},
        basis=args.basis,
    )
    paths = make_all(res, Path(args.out))
    for name, path in paths.items():
        print(f"{name:10s} {path.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
