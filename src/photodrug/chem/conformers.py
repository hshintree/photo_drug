"""Seeded 3D conformer generation for docking.

Everything is single-threaded and takes an explicit seed, so the same ``(smiles, n_confs, seed)``
reproduces the same coordinates.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem


@dataclass(frozen=True, eq=False)
class ConformerSet:
    mol: Chem.Mol  # explicit hydrogens, one conformer per kept embedding
    force_field: str  # "MMFF94" or "UFF" (UFF is the fallback when MMFF lacks parameters)
    energies: tuple[float, ...]  # kcal/mol, per conformer, in conformer-id order
    n_converged: int

    @property
    def n_conformers(self) -> int:
        return self.mol.GetNumConformers()


def embed_conformers(
    mol: Chem.Mol, n_confs: int, seed: int, prune_rms: float = 0.5
) -> ConformerSet:
    """Embed up to ``n_confs`` conformers (ETKDGv3), prune near-duplicates, then relax them.

    Raises RuntimeError if no conformer can be embedded.
    """
    mh = Chem.AddHs(mol)
    params = AllChem.ETKDGv3()
    params.randomSeed = seed
    params.numThreads = 1
    params.pruneRmsThresh = prune_rms
    cids = list(AllChem.EmbedMultipleConfs(mh, n_confs, params))
    if not cids:
        params.useRandomCoords = True  # retry for awkward ring systems
        cids = list(AllChem.EmbedMultipleConfs(mh, n_confs, params))
    if not cids:
        raise RuntimeError(f"could not embed any conformer for {Chem.MolToSmiles(mol)}")

    if AllChem.MMFFHasAllMoleculeParams(mh):
        force_field = "MMFF94"
        results = AllChem.MMFFOptimizeMoleculeConfs(mh, numThreads=1, maxIters=2000)
    else:
        force_field = "UFF"
        results = AllChem.UFFOptimizeMoleculeConfs(mh, numThreads=1, maxIters=2000)
    return ConformerSet(
        mol=mh,
        force_field=force_field,
        energies=tuple(float(energy) for _, energy in results),
        n_converged=sum(1 for flag, _ in results if flag == 0),
    )


def write_sdf(conformers: ConformerSet, name: str, path: Path) -> None:
    """Write all conformers of one species to a single SDF, lowest energy first."""
    path.parent.mkdir(parents=True, exist_ok=True)
    order = sorted(range(conformers.n_conformers), key=lambda i: conformers.energies[i])
    with Chem.SDWriter(str(path)) as writer:
        for rank, i in enumerate(order):
            conformers.mol.SetProp("_Name", name)
            conformers.mol.SetProp("force_field", conformers.force_field)
            conformers.mol.SetDoubleProp("energy_kcal_mol", conformers.energies[i])
            conformers.mol.SetIntProp("conformer_rank", rank)
            writer.write(conformers.mol, confId=conformers.mol.GetConformer(i).GetId())
