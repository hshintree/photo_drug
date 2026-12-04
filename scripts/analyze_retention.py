"""Retention and release from a docking run: do DASAs still bind the drug's proteins?

Reads the finished jobs of a run (a partial run is fine), writes
results/docking/<run>/retention.csv, and prints a report per protein: each drug's parent, the open
and closed DASA forms, and a one-line verdict. Scores are Vina scores in kcal/mol, more negative =
predicted tighter. The thresholds are heuristics (see photodrug.docking.analysis.Criteria); there is
no seed-noise estimate or decoy baseline yet, so a verdict means "worth following up", not "binds".

    .venv/bin/python -I scripts/analyze_retention.py [--run stage5]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from photodrug.chem import DONORS, PYRAZOLONE_DRUGS, build_panel
from photodrug.docking.analysis import Criteria, add_core_rmsd, retention, verdict
from photodrug.docking.jobs import DEFAULT_TARGET_ORDER, format_status, status
from photodrug.docking.plans import load_drug_sites
from photodrug.docking.summary import IN_SITE_OVERLAP, collect
from photodrug.targets.config import load_targets

ROOT = Path(__file__).resolve().parents[1]


def fmt(value: float, width: int = 6) -> str:
    return f"{value:{width}.2f}" if pd.notna(value) else " " * (width - 3) + "n/a"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", default="stage5")
    args = parser.parse_args()
    run_dir = ROOT / "results" / "docking" / args.run
    criteria = Criteria()

    print(format_status(status(run_dir)), "\n")
    panel = build_panel(PYRAZOLONE_DRUGS, DONORS.values())
    drug_sites = load_drug_sites(ROOT / "configs" / "drug_targets.yaml")
    table = retention(collect(run_dir, panel), drug_sites, criteria)
    if table.empty:
        print("nothing to analyse yet")
        return
    table = add_core_rmsd(table, run_dir)
    table["verdict"] = table.apply(lambda r: verdict(r, criteria), axis=1)
    table.to_csv(run_dir / "retention.csv", index=False)

    labels = {t.pdb_id: t for t in load_targets(ROOT / "configs" / "targets.yaml")}
    redock = pd.read_csv(ROOT / "results" / "redocking" / "redocking.csv").set_index("pdb_id")
    print(f"'in site' = a pose covering >= {IN_SITE_OVERLAP:.0%} of the native ligand's footprint.")
    print(
        f"open is 'competitive' if in site and within {criteria.competitive_margin} kcal/mol "
        "of a parent that is itself in the site."
    )
    print(
        f"'released' = closed form has no in-site pose, or is >= {criteria.release_margin} "
        "kcal/mol weaker than open."
    )
    print(
        f"core = distance of the ring core from the parent's "
        f"(same mode if <= {criteria.core_rmsd} A).\n"
    )

    for target in [t for t in DEFAULT_TARGET_ORDER if t in set(table["target"])]:
        info, rows = labels[target], table[table["target"] == target]
        native = redock.loc[target]
        print(
            f"=== {info.label} ({target}, {info.species}) - native {info.pocket_ligand.resname}: "
            f"crystal pose {native['crystal_pose_vina_minimized']:.2f}, "
            f"redocked best {native['best_docked_vina']:.2f}"
        )
        print(
            f"{'drug':16s}{'donor':13s}{'basis':17s}{'parent':>7s}{'LE':>5s} | "
            f"{'open':>6s}{'pose':>5s}{'core':>6s}{'LE':>5s} | {'closed':>6s}{'pose':>5s} | verdict"
        )
        for r in rows.sort_values(["basis", "drug", "donor"]).itertuples():
            parent = f"{fmt(r.parent_best_site_score, 7)}{fmt(r.le_parent, 5)}"
            opened = f"{fmt(r.open_best_site_score)}{r.open_n_site_poses:5d}"
            opened += f"{fmt(r.open_core_rmsd)}{fmt(r.le_open, 5)}"
            closed = f"{fmt(r.closed_best_site_score)}{r.closed_n_site_poses:5d}"
            head = f"{r.drug:16s}{r.donor:13s}{r.basis:17s}"
            print(f"{head}{parent} | {opened} | {closed} | {r.verdict}")
        print()
    print("pose = number of the 9 docked poses that sit in the site; n/a = no such pose.")


if __name__ == "__main__":
    main()
