"""Stage 5: dock each ligand molecule into its drug's own protein targets, resumably.

    .venv/bin/python -I scripts/dock_panel.py --dry-run   # show the plan; needs no engine
    .venv/bin/python -I scripts/dock_panel.py             # run, or resume where it stopped
    .venv/bin/python -I scripts/dock_panel.py --status    # progress; safe while a run is going
    .venv/bin/python -I scripts/dock_panel.py --limit 5   # do at most 5 new jobs, then stop
    .venv/bin/python -I scripts/dock_panel.py --donors diethylamine   # only one donor amine
    .venv/bin/python -I scripts/dock_panel.py --plan all              # every molecule, every site
    .venv/bin/python -I scripts/dock_panel.py --replicates configs/seed_replicates.yaml --dry-run
                                      # a small sample re-docked with other seeds, one folder each

Each finished job is saved on its own (results/docking/<run>/jobs/), so stopping at any point
loses at most the job in flight. A re-run skips every job whose saved result still matches its
inputs and settings, and only redoes what changed.
"""

from __future__ import annotations

import argparse
import signal
import sys
from collections import Counter
from pathlib import Path

from photodrug.chem import DONORS, PYRAZOLONE_DRUGS, Role, build_panel
from photodrug.docking.jobs import (
    DEFAULT_TARGET_ORDER,
    RunConfig,
    RunLocked,
    distinct_molecules,
    format_status,
    load_sites,
    run_jobs,
    status,
)
from photodrug.docking.plans import (
    PLANS,
    check_run_seed,
    estimate_hours,
    load_drug_sites,
    load_replicates,
    measured_seconds,
    plan_for,
    replicate_run_dir,
    select_jobs,
)

ROOT = Path(__file__).resolve().parents[1]
CONFORMERS = ROOT / "results" / "ligands" / "conformers"


def category(species_roles: set[Role]) -> str:
    if Role.OPEN in species_roles:
        return "DASA, open"
    if Role.CLOSED in species_roles:
        return "DASA, closed enantiomer"
    if Role.PARENT in species_roles:
        return "parent drug"
    return "reduced / nor analog"


def print_plans(run_dir: Path, panel, molecules, drug_sites, targets) -> None:
    by_smiles: dict[str, set[Role]] = {}
    for sp in panel:
        by_smiles.setdefault(sp.smiles, set()).add(sp.role)
    counts = Counter(category(roles) for roles in by_smiles.values())
    print(f"{len(panel)} species in the panel = {len(molecules)} distinct molecules:")
    for name, n in counts.items():
        print(f"  {n:3d}  {name}")
    species_by_id = {s.species_id: s for s in panel}
    for plan in PLANS:
        jobs = plan_for(plan, molecules, panel, drug_sites, targets)
        done = sum(1 for j in jobs if (run_dir / "jobs" / f"{j.job_id}.json").exists())
        hours, notes = estimate_hours(jobs, run_dir, species_by_id)
        how = "; ".join(f"{k}: {v}" for k, v in notes.items())
        print(f"\n--- plan '{plan}': {len(jobs)} dockings, {done} already finished ---")
        for t in targets:
            n = sum(1 for j in jobs if j.target == t)
            if n:
                print(f"  {t}: {n} dockings")
        print(f"  about {hours:.1f} h still to do  ({how})")


def print_replicates(run_dir: Path, jobs, seeds: tuple[int, ...], base_seed: int) -> None:
    seconds, missing = measured_seconds(jobs, run_dir)
    print(
        f"{len(jobs)} dockings per seed, repeated with seeds {list(seeds)} (base run: {base_seed})"
    )
    for t in sorted({j.target for j in jobs}):
        print(f"  {t}: {', '.join(j.molecule.name for j in jobs if j.target == t)}")
    note = f" ({missing} have no timing in the base run)" if missing else ""
    print(f"\nabout {seconds / 60:.0f} min per seed, {seconds * len(seeds) / 3600:.1f} h in all,")
    print(f"timed from the base run{note}. Folders:")
    for seed in seeds:
        print(f"  {replicate_run_dir(run_dir, seed)}")


def main() -> None:
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter
    )
    parser.add_argument(
        "--run", default="stage5", help="run name (a folder under results/docking/)"
    )
    parser.add_argument(
        "--plan", choices=PLANS, default="targeted",
        help="targeted: each molecule only in its drug's own protein targets "
        "(configs/drug_targets.yaml); all: every molecule in every site",
    )  # fmt: skip
    parser.add_argument(
        "--targets", nargs="+", default=list(DEFAULT_TARGET_ORDER),
        help="restrict to these sites (combines with --plan)",
    )  # fmt: skip
    parser.add_argument(
        "--donors", nargs="+", default=list(DONORS), choices=list(DONORS),
        help="donor amines to include; one donor halves the DASA molecules",
    )  # fmt: skip
    parser.add_argument(
        "--replicates", type=Path, default=None,
        help="re-dock the sample in this file with each of its seeds, one folder per seed "
        "(<run>_seed<seed>); --run and --seed name the base run, which is never touched",
    )  # fmt: skip
    parser.add_argument("--seed", type=int, default=1234)
    parser.add_argument("--exhaustiveness", type=int, default=32)
    parser.add_argument("--n-poses", type=int, default=9)
    parser.add_argument("--cpu", type=int, default=4)
    parser.add_argument("--limit", type=int, default=None, help="max new jobs to run this call")
    parser.add_argument("--retry-failed", action="store_true")
    parser.add_argument("--dry-run", action="store_true")
    parser.add_argument("--status", action="store_true")
    args = parser.parse_args()
    run_dir = ROOT / "results" / "docking" / args.run
    replicates = None
    if args.replicates:
        try:
            replicates = load_replicates(args.replicates, args.seed)
        except ValueError as error:
            sys.exit(str(error))
    # (folder, seed) for each run this call covers: the one run, or one per replicate seed
    runs = (
        [(replicate_run_dir(run_dir, s), s) for s in replicates.seeds]
        if replicates
        else [(run_dir, args.seed)]
    )

    if args.status:
        for path, _ in runs:
            try:
                print(format_status(status(path)))
            except FileNotFoundError:
                message = f"no run named {path.name!r} yet; start one with scripts/dock_panel.py"
                if not replicates:
                    sys.exit(message)
                print(message)
        return

    panel = [
        sp
        for sp in build_panel(PYRAZOLONE_DRUGS, DONORS.values())
        if sp.donor is None or sp.donor in args.donors  # parents and analogs have no donor
    ]
    molecules = distinct_molecules(panel, CONFORMERS)
    drug_sites = load_drug_sites(ROOT / "configs" / "drug_targets.yaml")
    if args.dry_run and not replicates:
        print_plans(run_dir, panel, molecules, drug_sites, args.targets)
        return
    jobs = plan_for(args.plan, molecules, panel, drug_sites, args.targets)
    if replicates:
        try:
            jobs = select_jobs(jobs, replicates.selection)
        except ValueError as error:
            sys.exit(str(error))
        if args.dry_run:
            print_replicates(run_dir, jobs, replicates.seeds, args.seed)
            return
    for path, seed in runs:  # check every folder before docking anything
        try:
            check_run_seed(path, seed)
        except ValueError as error:
            sys.exit(str(error))

    signal.signal(signal.SIGTERM, lambda *_: sys.exit(143))  # let the lock be released
    sites = load_sites(ROOT, sorted({j.target for j in jobs}, key=args.targets.index))
    for path, seed in runs:
        cfg = RunConfig(seed, args.exhaustiveness, args.n_poses, args.cpu)
        try:
            counts = run_jobs(
                path, jobs, sites, cfg, retry_failed=args.retry_failed, limit=args.limit
            )
        except RunLocked as error:
            sys.exit(str(error))
        except KeyboardInterrupt:
            print("\ninterrupted: finished jobs are saved; run again to resume", file=sys.stderr)
            sys.exit(130)
        print(
            f"\n{path.name}, this call: {counts['executed']} run, "
            f"{counts['cached']} reused from cache, {counts['failed']} failed"
        )
        print(format_status(status(path)))


if __name__ == "__main__":
    main()
