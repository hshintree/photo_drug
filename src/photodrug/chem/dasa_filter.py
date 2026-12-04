"""DASA-compatibility filter for pyrazolone-type drugs.

Chemistry
---------
A pyrazolone-based DASA acceptor is made by Knoevenagel condensation of the ring's active
methylene (C4) with an activated furfural. C4 ends up as the sp2 carbon of an exocyclic
``C4=CH-`` ylidene, so in the product it has exactly three sigma bonds: C3, C5 and the exocyclic
CH. The drug therefore needs a C4 that can carry TWO hydrogens (a CH2) in some accessible
tautomer:

* ``DIRECT``      C4 can be CH2. Edaravone is the textbook case.
* ``SINGLE_H``    best case is C4(H)(R). The aldol can form but cannot dehydrate to a neutral
                  ylidene (C4 would need five valences). Only a C4-nor analog, with the DASA arm
                  taking the place of R, is reachable.
* ``BLOCKED``     no sp3 C4-H in any accessible tautomer: C4 is fully substituted, or the ring is
                  locked in a form with an sp2 C4-H (antipyrine: N1 and N2 are both substituted,
                  so there is no CH2 tautomer).

"Accessible" is deliberately narrow. RDKit's default tautomer enumeration will move hydrogens
from exocyclic atoms onto C4 (for example the hydrazone N-H of eltrombopag, giving a negligible
azo tautomer). We only accept tautomers whose H-count changes are confined to the five
pyrazolone ring atoms and the oxygens on ring carbons C3 and C5, which is the annular
CH / NH / OH tautomerism that real pyrazolones show.

This is a structural filter, not a reactivity prediction: it says whether the C4 chemistry is
possible at all, not whether the condensation will give a good yield or a stable DASA in water.
"""

from __future__ import annotations

from collections.abc import Iterable, Iterator
from dataclasses import dataclass
from enum import StrEnum

from rdkit import Chem
from rdkit.Chem.MolStandardize import rdMolStandardize

from photodrug.chem.drugs import Drug

# Match tuple order: (O, C5, N1, N2, C3, C4).
# O is a carbonyl, hydroxyl or oxido oxygen exocyclic to the 5-ring. Pyrazolidine-3,5-diones
# match twice (one per carbonyl) with the same C4, which is deduplicated below.
_CORE = Chem.MolFromSmarts("[#8;!R;$([OX1]),$([OX2H1])]~[#6;R]1~[#7]~[#7]~[#6]~[#6;R]~1")
_UNCHARGER = rdMolStandardize.Uncharger()
_LARGEST_FRAGMENT = rdMolStandardize.LargestFragmentChooser()
_TAUTOMERS = rdMolStandardize.TautomerEnumerator()


class DasaRoute(StrEnum):
    DIRECT = "direct"
    SINGLE_H = "c4_single_h"
    BLOCKED = "blocked"
    NOT_PYRAZOLONE = "not_pyrazolone"


@dataclass(frozen=True)
class DasaCompatibility:
    name: str
    neutral_smiles: str
    route: DasaRoute
    reason: str
    # None when no pyrazolone core was found.
    c4_h_as_drawn: int | None
    c4_non_ring_substituents: int | None
    c4_max_sp3_h: int | None  # max H on an sp3 C4 over the accepted tautomers (0 if none)


def neutral_parent(smiles: str) -> Chem.Mol:
    """Parse SMILES, keep the largest fragment (drops counter-ions) and neutralise charges."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"cannot parse SMILES: {smiles!r}")
    return _UNCHARGER.uncharge(_LARGEST_FRAGMENT.choose(mol))


def _h_changes(reference: Chem.Mol, tautomer: Chem.Mol) -> set[int]:
    """Indices of atoms whose total H count differs. Enumeration preserves atom order."""
    return {
        a.GetIdx()
        for a, b in zip(reference.GetAtoms(), tautomer.GetAtoms(), strict=True)
        if a.GetTotalNumHs() != b.GetTotalNumHs()
    }


def _core_matches(mol: Chem.Mol) -> dict[int, tuple[int, ...]]:
    """Map each pyrazolone C4 index to its (O, C5, N1, N2, C3, C4) match (first match wins)."""
    matches: dict[int, tuple[int, ...]] = {}
    for match in mol.GetSubstructMatches(_CORE):
        matches.setdefault(match[-1], match)
    return matches


def _ring_and_allowed(mol: Chem.Mol, match: tuple[int, ...]) -> tuple[set[int], set[int]]:
    """The five ring atoms, and the atoms whose H count may change in an accepted tautomer."""
    _, c5, n1, n2, c3, c4 = match
    ring = {c5, n1, n2, c3, c4}
    allowed = set(ring)
    for carbon in (c3, c5):
        for nb in mol.GetAtomWithIdx(carbon).GetNeighbors():
            if nb.GetAtomicNum() == 8 and nb.GetIdx() not in ring:
                allowed.add(nb.GetIdx())
    return ring, allowed


def _accepted_tautomers(mol: Chem.Mol, allowed: set[int]) -> Iterator[Chem.Mol]:
    """Yield mol and those enumerated tautomers that only move H among the allowed atoms."""
    for tautomer in (mol, *_TAUTOMERS.Enumerate(mol)):
        if not _h_changes(mol, tautomer) - allowed:
            yield tautomer


def _is_sp3(atom: Chem.Atom) -> bool:
    return all(b.GetBondType() == Chem.BondType.SINGLE for b in atom.GetBonds())


def _analyse_c4(mol: Chem.Mol, match: tuple[int, ...]) -> tuple[int, int, int]:
    """Return (H on C4 as drawn, non-ring substituent count, max H on sp3 C4 over tautomers)."""
    c4 = match[-1]
    ring, allowed = _ring_and_allowed(mol, match)
    c4_atom = mol.GetAtomWithIdx(c4)
    h_drawn = c4_atom.GetTotalNumHs()
    n_subst = sum(1 for nb in c4_atom.GetNeighbors() if nb.GetIdx() not in ring)

    best = 0
    for tautomer in _accepted_tautomers(mol, allowed):
        atom = tautomer.GetAtomWithIdx(c4)
        if _is_sp3(atom):
            best = max(best, atom.GetTotalNumHs())
    return h_drawn, n_subst, best


def locate_c4(mol: Chem.Mol) -> int | None:
    """Index of the pyrazolone C4 in ``mol`` (the most DASA-favourable one if there are several).

    Returns None if the molecule has no pyrazolone / pyrazolidinedione ring.
    """
    matches = _core_matches(mol)
    if not matches:
        return None
    return max(matches, key=lambda c4: _analyse_c4(mol, matches[c4])[2])


def tautomer_with_c4_h(smiles: str, n_h: int) -> tuple[Chem.Mol, tuple[int, ...]]:
    """Neutral parent tautomer whose pyrazolone C4 is sp3 with exactly ``n_h`` hydrogens.

    Returns the tautomer and its core match ``(O, C5, N1, N2, C3, C4)``. Atom order is that of
    ``neutral_parent(smiles)``. ``n_h=2`` is the CH2 form a DASA is built from; ``n_h=1`` is the
    C4(H)(R) form that the C4-nor analog is derived from. Raises ValueError if no accepted
    tautomer has that C4.
    """
    mol = neutral_parent(smiles)
    for c4, match in _core_matches(mol).items():
        _, allowed = _ring_and_allowed(mol, match)
        for tautomer in _accepted_tautomers(mol, allowed):
            atom = tautomer.GetAtomWithIdx(c4)
            if _is_sp3(atom) and atom.GetTotalNumHs() == n_h:
                for tm in tautomer.GetSubstructMatches(_CORE):
                    if tm[-1] == c4:
                        return tautomer, tm
    raise ValueError(f"no accepted tautomer of {smiles!r} has an sp3 C4 with {n_h} H")


def _reason(route: DasaRoute, h_drawn: int, n_subst: int) -> str:
    if route is DasaRoute.DIRECT:
        return (
            "C4 can be CH2 in an accessible tautomer: active methylene for Knoevenagel "
            "condensation with an activated furfural."
        )
    if route is DasaRoute.SINGLE_H:
        return (
            "C4 can carry at most one H (it keeps a non-ring substituent): the aldol cannot "
            "dehydrate to a neutral C4=CH ylidene. Needs a C4-nor analog."
        )
    if h_drawn == 0 and n_subst > 0:
        return "C4 is fully substituted and has no H: no acidic C4-H to condense."
    return (
        "C4-H is sp2 and the ring has no CH2 tautomer (both ring N are substituted): C4 is "
        "nucleophilic, not an active methylene."
    )


def classify_dasa_compatibility(name: str, smiles: str) -> DasaCompatibility:
    """Classify whether a pyrazolone-type molecule can form a C4-ylidene DASA acceptor.

    Salts are reduced to their largest fragment and neutralised first, so any representation
    (CH, NH or OH tautomer, free acid or sodium salt) gives the same answer.
    """
    mol = neutral_parent(smiles)
    neutral = Chem.MolToSmiles(mol)

    c4_matches = _core_matches(mol)
    if not c4_matches:
        return DasaCompatibility(
            name=name,
            neutral_smiles=neutral,
            route=DasaRoute.NOT_PYRAZOLONE,
            reason="No pyrazolone / pyrazolidinedione ring (N-N-C(=O)-C-C) found.",
            c4_h_as_drawn=None,
            c4_non_ring_substituents=None,
            c4_max_sp3_h=None,
        )

    # If a molecule has several cores, report the most favourable one.
    analyses = [_analyse_c4(mol, m) for m in c4_matches.values()]
    h_drawn, n_subst, best = max(analyses, key=lambda a: a[2])
    route = {2: DasaRoute.DIRECT, 1: DasaRoute.SINGLE_H}.get(best, DasaRoute.BLOCKED)
    return DasaCompatibility(
        name=name,
        neutral_smiles=neutral,
        route=route,
        reason=_reason(route, h_drawn, n_subst),
        c4_h_as_drawn=h_drawn,
        c4_non_ring_substituents=n_subst,
        c4_max_sp3_h=best,
    )


def classify_drugs(drugs: Iterable[Drug]) -> list[DasaCompatibility]:
    return [classify_dasa_compatibility(d.name, d.smiles) for d in drugs]
