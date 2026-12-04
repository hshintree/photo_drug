"""Clean a receptor and define its docking box from the co-crystal ligand.

Scope: what can be decided from the experimental coordinates alone. Hydrogens, charges and the
engine's file format (PDBQT) are added later, by the docking stage, because they depend on the
engine.
"""

from __future__ import annotations

from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import numpy as np

from photodrug.targets.config import LigandRef, Target
from photodrug.targets.pdb import WATER, Atom

DEFAULT_PADDING = 8.0  # A added on each side of the ligand's extent
# Longest open DASA conformer is 18.4 A (results/ligands); 26 A leaves room around it.
DEFAULT_MIN_SIZE = 26.0
CONTACT_CUTOFF = 5.0  # A; a residue "contacts" the ligand if any atom is this close
NEAR_HETERO_CUTOFF = 8.0  # A; dropped hetero groups this close to the ligand are reported


@dataclass(frozen=True)
class Pocket:
    center: tuple[float, float, float]
    size: tuple[float, float, float]
    n_ligand_atoms: int
    contact_residues: tuple[tuple[str, str, int], ...]  # (chain, resname, resseq)
    min_ligand_receptor_distance: float
    ligand_fraction_in_box: float


def _first_altloc(atoms: list[Atom]) -> list[Atom]:
    """Keep atoms with no altloc, or with the first altloc label (A before B) of their residue."""
    labels: dict[tuple[str, int, str], set[str]] = defaultdict(set)
    for atom in atoms:
        if atom.altloc != " ":
            labels[atom.residue_key].add(atom.altloc)
    chosen = {key: min(found) for key, found in labels.items()}
    return [a for a in atoms if a.altloc == " " or a.altloc == chosen[a.residue_key]]


def select_ligand(atoms: list[Atom], ref: LigandRef) -> list[Atom]:
    """Heavy atoms of the named co-crystal ligand copy. Raises ValueError if it is absent."""
    found = [
        a
        for a in atoms
        if a.record == "HETATM"
        and a.resname == ref.resname
        and a.chain == ref.chain
        and a.resseq == ref.resseq
        and not a.is_hydrogen
    ]
    if not found:
        raise ValueError(f"ligand {ref} not found in structure")
    return _first_altloc(found)


def clean_receptor(atoms: list[Atom], target: Target) -> list[Atom]:
    """Protein atoms of the receptor chains plus the configured cofactors.

    Drops waters, hydrogens, every other hetero group (including the pocket ligand and symmetric
    copies of it), other chains, and all but the first alternate location of each residue.
    """
    chains = set(target.receptor_chains)
    kept = [
        a
        for a in atoms
        if a.chain in chains
        and not a.is_hydrogen
        and a.resname not in WATER
        and (a.record == "ATOM" or a.resname in target.keep_hetero)
    ]
    return _first_altloc(kept)


def omitted_hetero_near(
    atoms: list[Atom], target: Target, ligand: list[Atom], cutoff: float = NEAR_HETERO_CUTOFF
) -> list[tuple[str, str, int, float]]:
    """Hetero groups dropped from the receptor that lie within ``cutoff`` of the ligand.

    Returns (resname, chain, resseq, min distance), nearest first. Copies of the pocket ligand
    itself are not reported.
    """
    lig_xyz = np.array([a.xyz for a in ligand])
    nearest: dict[tuple[str, str, int], float] = {}
    for atom in atoms:
        if atom.record != "HETATM" or atom.resname in WATER:
            continue
        if atom.resname == target.pocket_ligand.resname or atom.resname in target.keep_hetero:
            continue
        dist = float(np.linalg.norm(lig_xyz - np.array(atom.xyz), axis=1).min())
        key = (atom.resname, atom.chain, atom.resseq)
        nearest[key] = min(nearest.get(key, np.inf), dist)
    near = [(res, chain, seq, d) for (res, chain, seq), d in nearest.items() if d <= cutoff]
    return sorted(near, key=lambda item: item[3])


def define_pocket(
    ligand: list[Atom],
    receptor: list[Atom],
    *,
    padding: float = DEFAULT_PADDING,
    min_size: float = DEFAULT_MIN_SIZE,
    contact_cutoff: float = CONTACT_CUTOFF,
) -> Pocket:
    """Docking box centred on the ligand's bounding box, plus the pocket's contact residues."""
    lig = np.array([a.xyz for a in ligand])
    rec = np.array([a.xyz for a in receptor])
    low, high = lig.min(axis=0), lig.max(axis=0)
    center = (low + high) / 2
    size = np.maximum(high - low + 2 * padding, min_size)

    dist = np.linalg.norm(rec[:, None, :] - lig[None, :, :], axis=-1)  # receptor x ligand
    contact = sorted(
        {
            (a.chain, a.resname, a.resseq)
            for a, d in zip(receptor, dist.min(axis=1), strict=True)
            if d <= contact_cutoff
        }
    )
    inside = np.all(np.abs(lig - center) <= size / 2, axis=1)
    return Pocket(
        center=tuple(round(float(c), 3) for c in center),
        size=tuple(round(float(s), 3) for s in size),
        n_ligand_atoms=len(ligand),
        contact_residues=tuple(contact),
        min_ligand_receptor_distance=round(float(dist.min()), 3),
        ligand_fraction_in_box=float(inside.mean()),
    )


def write_pdb(atoms: list[Atom], path: Path) -> None:
    """Write atoms back out unchanged except that the altloc column is blanked."""
    path.parent.mkdir(parents=True, exist_ok=True)
    lines = [a.line[:16] + " " + a.line[17:] for a in atoms]
    path.write_text("\n".join(lines) + "\nEND\n")
