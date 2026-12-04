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
