"""Is the drug's core where the parent's core is?

A DASA can reach the right pocket and still sit in it differently from the parent. The pyrazolone
and pyrazolidinone drugs and their DASAs share a core (the carbonyl, the five-membered ring and the
aryl on the ring nitrogen next to it), so the position of that core in a docked DASA can be compared
directly with its position in the parent's docked pose. Both poses live in the same receptor frame,
so nothing is aligned: the RMSD is how far the core is from where the parent's core is.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
from rdkit import Chem

CORE = Chem.MolFromSmarts("[#8]=[#6]1~[#6]~[#6]~[#7]~[#7]1-[c]")
CORE_RMSD_SAME_MODE = 2.0  # A; the usual pose-similarity threshold


def read_poses(sdf: Path) -> list[Chem.Mol]:
    """Heavy-atom poses from a docking SDF, best first."""
    poses = [m for m in Chem.SDMolSupplier(str(sdf), removeHs=True)]
    if any(p is None for p in poses):
        raise ValueError(f"unreadable pose in {sdf}")
    return poses


def core_rmsd(probe: Chem.Mol, ref: Chem.Mol, core: Chem.Mol = CORE) -> float:
    """Smallest RMSD of the shared core between two molecules in one frame; NaN if one lacks it.

    The core has symmetry (for example both carbonyls of a pyrazolidinedione), so every way of
    matching the two cores is tried and the best is kept.
    """
    probe_matches = probe.GetSubstructMatches(core, uniquify=False)
    ref_matches = ref.GetSubstructMatches(core, uniquify=False)
    if not probe_matches or not ref_matches:
        return float("nan")
    p, r = probe.GetConformer().GetPositions(), ref.GetConformer().GetPositions()
    return float(
        min(
            np.sqrt(((p[list(a)] - r[list(b)]) ** 2).sum(axis=1).mean())
            for a in probe_matches
            for b in ref_matches
        )
    )
