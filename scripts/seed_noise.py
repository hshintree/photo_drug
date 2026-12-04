"""How much do the docking results move when only the seed changes?

Reads the base run and its seed replicates (see configs/seed_replicates.yaml and
`dock_panel.py --replicates`), and reports, for the dockings found under every seed:

* the spread of each score over the seeds, and the pooled spread;
* whether any "no pose in the site" result changes with the seed;
* whether each lead's retention verdict is the same under every seed, and whether its
  open-minus-parent gap is bigger than the noise (a gap under twice the pooled spread is a tie).

Writes results/docking/seed_noise_scores.csv and seed_noise_verdicts.csv. This is search noise only;
it does not test the scoring function.

    .venv/bin/python -I scripts/seed_noise.py [--run stage5] [--replicates FILE]
"""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from photodrug.chem import DONORS, PYRAZOLONE_DRUGS, build_panel
from photodrug.docking.analysis import Criteria, add_core_rmsd, retention, verdict
from photodrug.docking.jobs import read_json, status
from photodrug.docking.plans import load_drug_sites, load_replicates, replicate_run_dir
from photodrug.docking.seed_noise import (
    TIE_FACTOR,
    pooled_sd,
    score_spread,
    verdict_stability,
)
from photodrug.docking.summary import collect

ROOT = Path(__file__).resolve().parents[1]


def retention_table(run_dir: Path, panel, drug_sites, criteria: Criteria) -> pd.DataFrame:
    table = retention(collect(run_dir, panel), drug_sites, criteria)
    if table.empty:
        return table
    table = add_core_rmsd(table, run_dir)
    table["verdict"] = table.apply(lambda r: verdict(r, criteria), axis=1)
    return table


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", default="stage5", help="the base run")
    parser.add_argument(
        "--replicates", type=Path, default=ROOT / "configs" / "seed_replicates.yaml"
    )
    args = parser.parse_args()
    base_dir = ROOT / "results" / "docking" / args.run
    base_seed = read_json(base_dir / "config.json")["config"]["seed"]
    replicates = load_replicates(args.replicates, base_seed)
    dirs = {base_seed: base_dir} | {s: replicate_run_dir(base_dir, s) for s in replicates.seeds}

    for seed, path in dirs.items():
        st = status(path)
        flag = "" if st["pending"] == 0 and st["failed"] == 0 else "  <-- NOT FINISHED"
        print(f"seed {seed}: {st['done']}/{st['total']} done in {path.name}{flag}")

    panel = build_panel(PYRAZOLONE_DRUGS, DONORS.values())
    drug_sites = load_drug_sites(ROOT / "configs" / "drug_targets.yaml")
    criteria = Criteria()
    role = {s.species_id: s.role.value for s in panel}

    scores = {seed: collect(path, panel) for seed, path in dirs.items()}
    spread = score_spread(scores)
    spread["role"] = spread["molecule"].map(role)
    spread["is_dasa"] = spread["role"].isin(["open", "closed"])
    out = ROOT / "results" / "docking"
    spread.to_csv(out / "seed_noise_scores.csv", index=False)

    pooled_top1, pooled_site = pooled_sd(spread["top1_sd"]), pooled_sd(spread["site_sd"])
    print(f"\n{len(spread)} dockings compared across {len(dirs)} seeds {sorted(dirs)}")
    print(f"pooled spread (SD) of the best score anywhere in the box: {pooled_top1:.2f} kcal/mol")
    print(f"pooled spread (SD) of the best in-site score:             {pooled_site:.2f} kcal/mol")
    for label, group in (
        ("DASAs", spread[spread.is_dasa]),
        ("parents/analogs", spread[~spread.is_dasa]),
    ):
        if len(group):
            print(
                f"  {label:16s} n={len(group):2d}  "
                f"in-site SD pooled {pooled_sd(group['site_sd']):.2f}"
                f", largest {group['site_sd'].max():.2f}; box-wide SD pooled "
                f"{pooled_sd(group['top1_sd']):.2f}, largest {group['top1_sd'].max():.2f}"
            )
    print(
        f"gaps under {TIE_FACTOR:g} x the in-site spread "
        f"({TIE_FACTOR * pooled_site:.2f} kcal/mol) are ties."
    )

    flips = spread[spread["in_site_flips"]]
    print(f"\ndockings whose 'any pose in the site' answer changes with the seed: {len(flips)}")
    for r in flips.itertuples():
        counts = [getattr(r, f"n_site_{s}") for s in sorted(dirs)]
        print(f"  {r.target} {r.molecule}: in-site poses by seed {counts}")

    tables = {s: retention_table(p, panel, drug_sites, criteria) for s, p in dirs.items()}
    stability = verdict_stability(tables, pooled_site)
    if stability.empty:
        print("\nno retention rows are complete under every seed yet")
        return
    stability.to_csv(out / "seed_noise_verdicts.csv", index=False)
    seeds = sorted(dirs)
    stable = int(stability["stable"].sum())
    print(f"\nretention verdicts that are identical under every seed: {stable} of {len(stability)}")
    header = f"{'drug':16s}{'donor':13s}{'site':6s}{'gap by seed':>26s}  {'sd':>5s}  call / verdict"
    print(header)
    for r in stability.sort_values(["target", "drug", "donor"]).itertuples():
        gaps = " ".join(f"{getattr(r, f'gap_{s}'):6.2f}" for s in seeds)
        flag = (
            ""
            if r.stable
            else "  UNSTABLE: " + " | ".join(sorted({getattr(r, f"verdict_{s}") for s in seeds}))
        )
        print(
            f"{r.drug:16s}{r.donor:13s}{r.target:6s}{gaps:>26s}  "
            f"{r.gap_sd:5.2f}  {r.gap_call}{flag}"
        )
    print("\ngap = open minus parent in the site (negative: the DASA scores better).")


if __name__ == "__main__":
    main()
