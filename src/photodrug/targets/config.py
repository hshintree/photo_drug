"""Target configuration: which structure, which site, which chains and cofactors to keep."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import yaml


@dataclass(frozen=True)
class LigandRef:
    resname: str
    chain: str
    resseq: int
    smiles: str | None = None  # reference chemistry for redocking


@dataclass(frozen=True)
class Target:
    pdb_id: str
    label: str
    species: str
    pocket_ligand: LigandRef
    receptor_chains: tuple[str, ...]
    keep_hetero: tuple[str, ...]
    notes: str = ""

    def __post_init__(self) -> None:
        if self.pocket_ligand.chain not in self.receptor_chains:
            raise ValueError(f"{self.pdb_id}: the pocket ligand's chain is not a receptor chain")
        if self.pocket_ligand.resname in self.keep_hetero:
            raise ValueError(f"{self.pdb_id}: the pocket ligand cannot also be a kept cofactor")


def _target(entry: dict) -> Target:
    for key in ("pdb_id", "label", "species", "pocket_ligand", "receptor_chains"):
        if key not in entry:
            raise ValueError(f"target entry is missing {key!r}: {entry}")
    ligand = entry["pocket_ligand"]
    return Target(
        pdb_id=str(entry["pdb_id"]).upper(),
        label=entry["label"],
        species=entry["species"],
        pocket_ligand=LigandRef(
            ligand["resname"], str(ligand["chain"]), int(ligand["resseq"]), ligand.get("smiles")
        ),
        receptor_chains=tuple(str(c) for c in entry["receptor_chains"]),
        keep_hetero=tuple(entry.get("keep_hetero") or ()),
        notes=" ".join(str(entry.get("notes", "")).split()),
    )


def load_targets(path: Path) -> list[Target]:
    config = yaml.safe_load(path.read_text())
    targets = [_target(e) for e in config["targets"]]
    ids = [t.pdb_id for t in targets]
    if len(ids) != len(set(ids)):
        raise ValueError("duplicate pdb_id in targets config")
    return targets
