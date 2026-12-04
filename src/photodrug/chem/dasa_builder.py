"""Build the DASA photoswitch species from a pyrazolone with a free C4 methylene.

Chemistry (pyrazolone acceptor, unsubstituted furfural, secondary-amine donor)
------------------------------------------------------------------------------
    parent C4H2  +  furfural  ->  furanylmethylene pyrazolone  (-H2O)
                 +  R2NH      ->  open DASA (ring-opened triene)

Open form (colored, dark-adapted)::

    Acc(C4)=CHa-C2(OH)=C3H-C4'H=C5'H-NR2

Closed form (colorless): the 4-pi electrocyclization joins CHa to C5', giving a cyclopentenone.
The enol OH becomes the ketone, its proton moves to the donor N (ammonium), and the acceptor is
left as an anion attached to CHa::

    ring: CHa - C2(=O) - C3H=C4'H - C5'H(N+HR2) - back to CHa;  CHa carries Acc(-)

The two forms are isomers: same atoms, same net charge (zero). tests/test_dasa_builder.py checks
that and the geometry below.

Geometry (a stated choice, not a derived fact)
----------------------------------------------
* CHa=C4: the chain (C2) is cis to the ring carbonyl carbon C5, so the enol OH can hydrogen-bond
  to the acceptor C=O. For an unsymmetric pyrazolidinedione (oxyphenbutazone nor analog) which
  carbonyl is arbitrary (first SMARTS match). For a symmetric one (phenylbutazone nor analog)
  the bond has no E/Z isomers and no geometry is set.
* C2=C3: CHa and C4' trans (extended triene, the dark-adapted open form).
* C4'=C5': C3 and N trans.
* Closed form: the two ring stereocentres are built trans, as both enantiomers, because the
  racemate forms under light and each enantiomer can bind differently.

# VERIFY: the open-form geometry and the trans closed-form relationship are my reading of the
# DASA literature (conrotatory 4-pi closure) and are not checked against a crystal structure.
# VERIFY: acceptors here are drawn as the C5-oxido pyrazolide; the actual charge delocalisation
# between C3/C5 oxygens is a resonance question, not a different species.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

from photodrug.chem.dasa_filter import locate_c4, neutral_parent, tautomer_with_c4_h

# Embedding is used only to tell cis from trans ring isomers, never for sampling.
_GEOMETRY_SEED = 0xDA5A

_SINGLE, _DOUBLE = Chem.BondType.SINGLE, Chem.BondType.DOUBLE
_AMINE_N = Chem.MolFromSmarts("[NX3;H1]([#6])[#6]")


@dataclass(frozen=True)
class Donor:
    name: str
    smiles: str  # a secondary amine R2NH


DONORS: dict[str, Donor] = {
    d.name: d
    for d in (
        Donor("diethylamine", "CCNCC"),  # aliphatic donor
        Donor("indoline", "C1Cc2ccccc2N1"),  # cyclic aniline-type donor
    )
}


@dataclass(frozen=True, eq=False)
class Built:
    """A built species. Scaffold (parent or nor-analog) atoms come first in ``mol``."""

    mol: Chem.Mol
    c4: int  # index of the pyrazolone C4 (the acceptor carbon)
    n_scaffold: int  # atoms 0..n_scaffold-1 are the scaffold; the rest are the switch arm


def c4_reduce_double_bond(smiles: str) -> str:
    """SMILES with the double bond on C4 changed to a single bond.

    For BLOCKED pyrazolones where C4 is sp2, reduces its one double bond (either the in-ring
    C3=C4 of the aromatic blocked drugs, or the exocyclic C4=N of eltrombopag) to a single bond
    so that C4 becomes sp3. The two atoms that shared the double bond each gain an implicit H as
    needed to satisfy valence.

    * antipyrine: C3=C4 → C3–C4, giving C4 as CH2 → DIRECT route after reduction.
    * aminophenazone / propyphenazone / metamizole / eltrombopag: C4 still has one substituent
      after reduction → C4(H)(R) → SINGLE_H route after reduction.

    Raises ValueError if no pyrazolone core is found or C4 has no double bond to reduce.
    """
    mol = neutral_parent(smiles)
    # Kekulize so that in-ring aromatic bonds become explicit single/double bonds, letting us
    # identify the C3=C4 double bond in BLOCKED pyrazolones whose ring was flagged as aromatic.
    Chem.Kekulize(mol, clearAromaticFlags=True)
    c4_idx = locate_c4(mol)
    if c4_idx is None:
        raise ValueError(f"no pyrazolone core in {smiles!r}")
    c4_atom = mol.GetAtomWithIdx(c4_idx)
    double_bond = next(
        (b for b in c4_atom.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE),
        None,
    )
    if double_bond is None:
        raise ValueError(f"C4 in {smiles!r} has no double bond to reduce")

    rw = Chem.RWMol(mol)
    rw.GetBondWithIdx(double_bond.GetIdx()).SetBondType(Chem.BondType.SINGLE)
    for atom_idx in (double_bond.GetBeginAtomIdx(), double_bond.GetEndAtomIdx()):
        atom = rw.GetAtomWithIdx(atom_idx)
        atom.SetNoImplicit(False)
        atom.SetNumExplicitHs(0)
    Chem.SanitizeMol(rw)
    return Chem.MolToSmiles(rw.GetMol())


def c4_nor_analog(smiles: str) -> str:
    """Canonical SMILES of the molecule with its single C4 substituent replaced by H.

    For drugs whose C4 can carry only one H (phenylbutazone, oxyphenbutazone): the DASA arm will
    take the substituent's place. Raises ValueError if C4 has no single acyclic substituent.
    """
    mol, match = tautomer_with_c4_h(smiles, 1)
    c4 = match[-1]
    ring = set(match[1:])
    subs = [nb.GetIdx() for nb in mol.GetAtomWithIdx(c4).GetNeighbors() if nb.GetIdx() not in ring]
    if len(subs) != 1:
        raise ValueError(f"C4 of {smiles!r} has {len(subs)} non-ring substituents, expected 1")
    sub = subs[0]
    if mol.GetBondBetweenAtoms(c4, sub).IsInRing():
        raise ValueError(f"C4 substituent of {smiles!r} is part of a ring")

    rw = Chem.RWMol(mol)
    rw.RemoveBond(c4, sub)
    fragment = next(f for f in Chem.GetMolFrags(rw) if sub in f)
    for idx in sorted(fragment, reverse=True):
        rw.RemoveAtom(idx)
    c4_new = c4 - sum(1 for idx in fragment if idx < c4)
    atom = rw.GetAtomWithIdx(c4_new)
    atom.SetNoImplicit(False)  # let RDKit recompute H on C4 now that a bond is gone
    atom.SetNumExplicitHs(0)
    out = rw.GetMol()
    Chem.SanitizeMol(out)
    return Chem.MolToSmiles(out)


@dataclass
class _Arm:
    cha: int
    c2: int
    o: int
    c3: int
    c4p: int
    c5p: int
    n: int


def _prepare(smiles: str, donor: Donor) -> tuple[Chem.RWMol, _Arm, tuple[int, ...], int]:
    """Scaffold + donor + the five new chain carbons and the enol oxygen, still unbonded."""
    scaffold, core = tautomer_with_c4_h(smiles, 2)
    c4 = core[-1]
    donor_mol = Chem.MolFromSmiles(donor.smiles)
    n_matches = donor_mol.GetSubstructMatches(_AMINE_N) if donor_mol is not None else ()
    if len(n_matches) != 1:
        raise ValueError(f"donor {donor.name!r} must have exactly one secondary-amine N-H")
    n_scaffold = scaffold.GetNumAtoms()

    rw = Chem.RWMol(Chem.CombineMols(scaffold, donor_mol))
    c4_atom = rw.GetAtomWithIdx(c4)
    c4_atom.SetNoImplicit(False)  # the CH2 becomes a ylidene carbon
    c4_atom.SetNumExplicitHs(0)
    ids = [rw.AddAtom(Chem.Atom(z)) for z in (6, 6, 8, 6, 6, 6)]
    arm = _Arm(*ids, n=n_scaffold + n_matches[0][0])
    return rw, arm, core, n_scaffold


def _set_geometry(mol: Chem.Mol, i: int, j: int, ref_i: int, ref_j: int, *, cis: bool) -> None:
    bond = mol.GetBondBetweenAtoms(i, j)
    bond.SetStereoAtoms(ref_i, ref_j)
    bond.SetStereo(Chem.BondStereo.STEREOCIS if cis else Chem.BondStereo.STEREOTRANS)


def build_open_form(smiles: str, donor: Donor) -> Built:
    """Open (linear triene) DASA from a pyrazolone with a reachable C4H2 tautomer."""
    rw, a, core, n_scaffold = _prepare(smiles, donor)
    _, c5, _, _, c3, c4 = core
    for i, j, kind in (
        (c4, a.cha, _DOUBLE),
        (a.cha, a.c2, _SINGLE),
        (a.c2, a.o, _SINGLE),
        (a.c2, a.c3, _DOUBLE),
        (a.c3, a.c4p, _SINGLE),
        (a.c4p, a.c5p, _DOUBLE),
        (a.c5p, a.n, _SINGLE),
    ):
        rw.AddBond(i, j, kind)
    mol = rw.GetMol()
    Chem.SanitizeMol(mol)
    # C4=CHa only has E/Z isomers if C3 and C5 are different. For a symmetric dione (e.g. the
    # phenylbutazone nor analog) they are equivalent, so there is nothing to choose.
    ranks = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    if ranks[c3] != ranks[c5]:
        _set_geometry(mol, c4, a.cha, c5, a.c2, cis=True)
    _set_geometry(mol, a.c2, a.c3, a.cha, a.c4p, cis=False)
    _set_geometry(mol, a.c4p, a.c5p, a.c3, a.n, cis=False)
    # Without this, MolToSmiles drops the cis/trans markers and downstream tools would see an
    # unspecified (randomly embedded) geometry.
    Chem.AssignStereochemistry(mol, cleanIt=False, force=True)
    return Built(mol=mol, c4=c4, n_scaffold=n_scaffold)


def build_closed_forms(smiles: str, donor: Donor) -> list[Built]:
    """The two trans enantiomers of the closed (cyclopentenone zwitterion) DASA, by SMILES."""
    rw, a, core, n_scaffold = _prepare(smiles, donor)
    o_acc, c5, _, _, _, c4 = core
    # Acceptor becomes the C5-oxido pyrazolide: C5-O(-), C5=C4.
    rw.GetBondBetweenAtoms(c5, o_acc).SetBondType(_SINGLE)
    rw.GetAtomWithIdx(o_acc).SetFormalCharge(-1)
    rw.GetBondBetweenAtoms(c5, c4).SetBondType(_DOUBLE)
    for i, j, kind in (
        (c4, a.cha, _SINGLE),
        (a.cha, a.c2, _SINGLE),
        (a.c2, a.o, _DOUBLE),
        (a.c2, a.c3, _SINGLE),
        (a.c3, a.c4p, _DOUBLE),
        (a.c4p, a.c5p, _SINGLE),
        (a.c5p, a.cha, _SINGLE),
        (a.c5p, a.n, _SINGLE),
    ):
        rw.AddBond(i, j, kind)
    rw.GetAtomWithIdx(a.n).SetFormalCharge(1)  # ammonium: the enol proton ends up here
    base = rw.GetMol()
    Chem.SanitizeMol(base)

    # Set the two ring stereocentres in all four ways, keep the trans pair. The ammonium N is
    # deliberately left unspecified: it is not a real stereocentre (fast proton exchange).
    tags = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
    trans: dict[str, Chem.Mol] = {}
    for tag_c5p in tags:
        for tag_cha in tags:
            mol = Chem.Mol(base)
            mol.GetAtomWithIdx(a.c5p).SetChiralTag(tag_c5p)
            mol.GetAtomWithIdx(a.cha).SetChiralTag(tag_cha)
            Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
            if _is_trans(mol, a.n, a.c5p, a.cha, c4, (a.cha, a.c2, a.c3, a.c4p, a.c5p)):
                trans[Chem.MolToSmiles(mol)] = mol
    if len(trans) != 2:
        raise RuntimeError(f"expected 2 trans enantiomers, found {len(trans)}")
    return [Built(mol=trans[s], c4=c4, n_scaffold=n_scaffold) for s in sorted(trans)]


def _is_trans(mol: Chem.Mol, n: int, c5p: int, cha: int, c4: int, ring: tuple[int, ...]) -> bool:
    """True if N (on C5') and the acceptor C4 (on CHa) sit on opposite faces of the ring.

    Uses the sign of each substituent's displacement along the ring-plane normal in relaxed
    conformers. A single dihedral from a raw embedding is not reliable for this, so several
    embeddings must agree.
    """
    mh = Chem.AddHs(mol)
    cids = list(AllChem.EmbedMultipleConfs(mh, 3, randomSeed=_GEOMETRY_SEED, useRandomCoords=True))
    if not cids:
        raise RuntimeError("could not embed a ring stereoisomer to measure its geometry")
    AllChem.UFFOptimizeMoleculeConfs(mh, maxIters=1000, numThreads=1)

    votes = set()
    for cid in cids:
        xyz = mh.GetConformer(cid).GetPositions()
        ring_xyz = xyz[list(ring)]
        normal = np.linalg.svd(ring_xyz - ring_xyz.mean(axis=0))[2][-1]
        side_n = float(np.dot(xyz[n] - xyz[c5p], normal))
        side_c4 = float(np.dot(xyz[c4] - xyz[cha], normal))
        votes.add(side_n * side_c4 < 0.0)
    if len(votes) != 1:
        raise RuntimeError("cis/trans assignment of the closed-form ring was ambiguous")
    return votes.pop()
