"""Native-ligand redocking helpers (project side, uses the project's RDKit).

Redocking asks whether the pipeline can put a known ligand back where the crystal has it. The
docking input is a fresh conformer built from the reference SMILES, never the crystal pose, so the
search cannot start from the answer.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign

from photodrug.chem.conformers import embed_conformers, write_sdf

SUCCESS_RMSD = 2.0  # A; the usual redocking success threshold


def crystal_ligand(ligand_pdb: Path, reference_smiles: str) -> Chem.Mol:
    """Heavy-atom crystal ligand with correct bond orders and stereochemistry.

    PDB coordinates carry no bond orders, so they are assigned from the reference SMILES. Raises
    ValueError if the graph does not match the reference or the stereochemistry read from the
    coordinates differs from the reference (for example the wrong warfarin enantiomer).
    """
    template = Chem.MolFromSmiles(reference_smiles)
    if template is None:
        raise ValueError(f"cannot parse reference SMILES {reference_smiles!r}")
    raw = Chem.MolFromPDBFile(str(ligand_pdb), sanitize=False, removeHs=False)
    if raw is None:
        raise ValueError(f"cannot read {ligand_pdb}")
    mol = AllChem.AssignBondOrdersFromTemplate(template, raw)
    Chem.SanitizeMol(mol)
    Chem.AssignStereochemistryFrom3D(mol)
    if Chem.MolToSmiles(mol) != Chem.MolToSmiles(template):
        raise ValueError(
            f"crystal ligand {Chem.MolToSmiles(mol)} does not match reference "
            f"{Chem.MolToSmiles(template)}"
        )
    return mol


def write_crystal_pose_sdf(crystal: Chem.Mol, path: Path) -> None:
    """Crystal ligand with hydrogens added in place, as one SDF record (for rescoring)."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with Chem.SDWriter(str(path)) as writer:
        writer.write(Chem.AddHs(crystal, addCoords=True))


def write_fresh_conformer_sdf(reference_smiles: str, name: str, path: Path, *, seed: int) -> None:
    """Seeded ETKDG + MMFF conformers from SMILES, lowest energy first (the docking start)."""
    conformers = embed_conformers(Chem.MolFromSmiles(reference_smiles), n_confs=10, seed=seed)
    write_sdf(conformers, name, path)


def pose_rmsds(poses_sdf: Path, crystal: Chem.Mol) -> list[float]:
    """Symmetry-aware heavy-atom RMSD of every docked pose to the crystal ligand, no alignment."""
    reference = Chem.RemoveHs(crystal)
    values = []
    for pose in Chem.SDMolSupplier(str(poses_sdf), removeHs=True):
        if pose is None:
            raise ValueError(f"unreadable pose in {poses_sdf}")
        values.append(float(rdMolAlign.CalcRMS(pose, reference)))
    return values


def site_overlaps(poses_sdf: Path, crystal: Chem.Mol, radius: float = 2.5) -> list[float]:
    """Per pose: share of the crystal ligand's heavy atoms with a pose atom within ``radius``.

    A pose of a larger molecule that covers the native ligand's footprint scores near 1; a pose
    elsewhere in the box scores near 0. Used to ask whether a pose occupies the intended site, which
    the docking score alone does not say.
    """
    reference = Chem.RemoveHs(crystal).GetConformer().GetPositions()
    values = []
    for pose in Chem.SDMolSupplier(str(poses_sdf), removeHs=True):
        if pose is None:
            raise ValueError(f"unreadable pose in {poses_sdf}")
        xyz = pose.GetConformer().GetPositions()
        nearest = np.linalg.norm(reference[:, None, :] - xyz[None, :, :], axis=-1).min(axis=1)
        values.append(float((nearest <= radius).mean()))
    return values
