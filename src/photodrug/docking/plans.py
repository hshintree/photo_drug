"""Which molecules are docked into which sites.

* ``targeted``  each molecule into the sites of the drugs it stands for: that drug's own protein
                targets from the project brief, plus, for the two drugs the brief gives nothing
                usable for, best guesses from the literature (``configs/drug_targets.yaml``).
                The test flow: the original drug binds these proteins, the DASA candidates made
                from it are docked into the same ones.
* ``all``       every molecule into every site given; a wider, more expensive scan.

Both use the same job ids as ``jobs.plan_jobs``, so a result cached under one plan is reused by
the other.
"""

from __future__ import annotations

from collections.abc import Mapping, Sequence
from dataclasses import dataclass, field
from pathlib import Path

import yaml

from photodrug.chem.panel import Role, Species
from photodrug.docking.jobs import Job, Molecule, read_json

PLANS = ("targeted", "all")
FALLBACK_SECONDS = {"dasa": 27.0, "reference": 7.0}  # from the 3-job probe in COX-2


@dataclass(frozen=True)
class DrugSites:
    own_targets: Mapping[str, tuple[str, ...]]  # the drug's proteins, from the project brief
    # Best guesses from the literature, only for drugs the brief gives no usable protein for:
    # {drug: {site: evidence}}. Weaker evidence, kept separate so it is never reported as a target.
    literature_targets: Mapping[str, Mapping[str, str]] = field(default_factory=dict)

    def sites(self, drug: str) -> set[str]:
        return set(self.own_targets[drug]) | set(self.literature_targets.get(drug, {}))


def load_drug_sites(path: Path) -> DrugSites:
    config = yaml.safe_load(path.read_text())
    literature = {
        drug: {str(e["site"]): " ".join(str(e["evidence"]).split()) for e in entries}
        for drug, entries in (config.get("literature_targets") or {}).items()
    }
    return DrugSites({d: tuple(s) for d, s in config["own_targets"].items()}, literature)


def sites_for(
    molecule: Molecule, species_by_id: Mapping[str, Species], drug_sites: DrugSites
) -> set[str]:
    """Sites a molecule is docked into under the targeted plan (empty if its drugs have none)."""
    sites: set[str] = set()
    for sid in molecule.species_ids:
        drug = species_by_id[sid].drug
        if drug not in drug_sites.own_targets:
            raise KeyError(f"drug {drug!r} has no entry in configs/drug_targets.yaml")
        sites.update(drug_sites.sites(drug))
    return sites


def plan_for(
    plan: str,
    molecules: Sequence[Molecule],
    species: Sequence[Species],
    drug_sites: DrugSites,
    targets: Sequence[str],
) -> list[Job]:
    """Jobs for a plan, in target-major order, restricted to ``targets``."""
    if plan not in PLANS:
        raise ValueError(f"unknown plan {plan!r}; choose from {PLANS}")
    species_by_id = {s.species_id: s for s in species}
    wanted = {m.key: sites_for(m, species_by_id, drug_sites) for m in molecules}
    return [
        Job(f"{t}__{m.key}", t, m)
        for t in targets
        for m in molecules
        if plan == "all" or t in wanted[m.key]
    ]


@dataclass(frozen=True)
class Replicates:
    """Dockings to repeat with other seeds, to see how far a score moves by chance alone."""

    seeds: tuple[int, ...]
    selection: Mapping[str, tuple[str, ...]]  # {site: molecule names}


def load_replicates(path: Path, base_seed: int | None = None) -> Replicates:
    config = yaml.safe_load(path.read_text())
    seeds = tuple(int(s) for s in config["seeds"])
    if len(set(seeds)) != len(seeds):
        raise ValueError(f"{path}: a seed is listed twice")
    if base_seed in seeds:
        raise ValueError(f"{path}: seed {base_seed} is the base run's; replicates need other seeds")
    selection = {str(site): tuple(names) for site, names in config["sites"].items()}
    for site, names in selection.items():
        if len(set(names)) != len(names):
            raise ValueError(f"{path}: a molecule is listed twice under {site}")
    return Replicates(seeds, selection)


def select_jobs(jobs: Sequence[Job], selection: Mapping[str, Sequence[str]]) -> list[Job]:
    """The jobs named in ``selection`` ({site: molecule names}), in plan order.

    Every named pair must be among ``jobs``: a typo, or a molecule the plan never docks into that
    site, raises instead of quietly shrinking the sample.
    """
    wanted = {(site, name) for site, names in selection.items() for name in names}
    chosen = [j for j in jobs if (j.target, j.molecule.name) in wanted]
    missing = wanted - {(j.target, j.molecule.name) for j in chosen}
    if missing:
        raise ValueError("not in the plan: " + ", ".join(f"{s}:{n}" for s, n in sorted(missing)))
    return chosen


def replicate_run_dir(base: Path, seed: int) -> Path:
    """Folder for a replicate run: its own, never the base run's."""
    return base.with_name(f"{base.name}_seed{seed}")


def check_run_seed(run_dir: Path, seed: int) -> None:
    """Refuse to reuse a run folder that holds results made with another seed.

    A different seed changes every job's fingerprint, so docking into that folder would redo and
    overwrite what it already holds.
    """
    plan = read_json(run_dir / "config.json")
    if plan and plan["config"]["seed"] != seed:
        raise ValueError(
            f"{run_dir.name} holds results made with seed {plan['config']['seed']}, not {seed}; "
            "use a different --run name (or --replicates, which makes one per seed)"
        )


def measured_seconds(jobs: Sequence[Job], run_dir: Path) -> tuple[float, int]:
    """Seconds the jobs took in a finished run, and how many of them that run has no result for."""
    seconds, missing = 0.0, 0
    for job in jobs:
        result = read_json(run_dir / "jobs" / f"{job.job_id}.json")
        if result and result["status"] == "done":
            seconds += result["seconds"]
        else:
            missing += 1
    return seconds, missing


def _is_dasa(species_ids: Sequence[str], species_by_id: Mapping[str, Species]) -> bool:
    return any(species_by_id[sid].role in (Role.OPEN, Role.CLOSED) for sid in species_ids)


def estimate_hours(
    jobs: Sequence[Job], run_dir: Path, species_by_id: Mapping[str, Species]
) -> tuple[float, dict[str, str]]:
    """Rough hours for the jobs not yet finished, from speeds measured in this run.

    Mean seconds per class (DASA or reference molecule) come from finished jobs; before any exist
    the 3-job probe's numbers are used. Returns (hours, how each class was timed).
    """
    measured: dict[str, list[float]] = {"dasa": [], "reference": []}
    for path in (run_dir / "jobs").glob("*.json"):
        result = read_json(path)
        if result and result["status"] == "done":
            cls = "dasa" if _is_dasa(result["species_ids"], species_by_id) else "reference"
            measured[cls].append(result["seconds"])

    notes, seconds = {}, 0.0
    for job in jobs:
        if (run_dir / "jobs" / f"{job.job_id}.json").exists():
            continue  # already finished (or failed): nothing left to do
        cls = "dasa" if _is_dasa(job.molecule.species_ids, species_by_id) else "reference"
        values = measured[cls]
        seconds += sum(values) / len(values) if values else FALLBACK_SECONDS[cls]
        notes[cls] = "measured in this run" if values else "probe numbers, not yet measured"
    return seconds / 3600, notes
