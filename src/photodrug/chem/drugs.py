"""Curated pyrazolone / pyrazolidinedione drug set.

Targets are copied from the project brief (free text, not PDB IDs); an empty tuple means the drug
has no defined protein target, which matters for the retention-vs-discovery track split in
docs/RESEARCH_DESIGN.md. Phenylbutazone and oxyphenbutazone are pyrazolidine-3,5-diones rather
than pyrazol-5-ones, but they share the C4 ring position and are grouped with the pyrazolones in
the brief.

SMILES are written by hand, so tests/test_drugs.py pins each molecular formula as a typo guard.
Metamizole is stored as the sulfonate anion (the sodium counter-ion is dropped).
"""

from __future__ import annotations

from dataclasses import dataclass


@dataclass(frozen=True)
class Drug:
    name: str
    smiles: str
    indication: str
    targets: tuple[str, ...]


PYRAZOLONE_DRUGS: tuple[Drug, ...] = (
    Drug(
        name="edaravone",
        smiles="CC1=NN(C(=O)C1)c1ccccc1",
        indication="ALS, acute ischemic stroke (free-radical scavenger)",
        targets=(),
    ),
    Drug(
        name="antipyrine",
        smiles="CC1=CC(=O)N(N1C)c1ccccc1",
        indication="analgesic, antipyretic",
        targets=("COX-1/COX-2",),
    ),
    Drug(
        name="aminophenazone",
        smiles="CC1=C(N(C)C)C(=O)N(N1C)c1ccccc1",
        indication="liver CYP450 breath-test substrate",
        targets=("CYP450 (substrate)",),
    ),
    Drug(
        name="propyphenazone",
        smiles="CC1=C(C(C)C)C(=O)N(N1C)c1ccccc1",
        indication="analgesic, antipyretic",
        targets=("COX-1/COX-2",),
    ),
    Drug(
        name="metamizole",
        smiles="CC1=C(N(C)CS(=O)(=O)[O-])C(=O)N(N1C)c1ccccc1",
        indication="analgesic, antipyretic (dipyrone)",
        targets=("COX-1/COX-2",),
    ),
    Drug(
        name="phenylbutazone",
        smiles="CCCCC1C(=O)N(c2ccccc2)N(c2ccccc2)C1=O",
        indication="NSAID (now mostly veterinary)",
        targets=("COX (PGHS)", "prostacyclin synthase"),
    ),
    Drug(
        name="oxyphenbutazone",
        smiles="CCCCC1C(=O)N(c2ccccc2)N(c2ccc(O)cc2)C1=O",
        indication="NSAID (phenylbutazone metabolite)",
        targets=("COX (PGHS)",),
    ),
    Drug(
        name="eltrombopag",
        smiles="Cc1ccc(cc1C)N1N=C(C)C(=NNc2cccc(c2O)-c2cccc(c2)C(=O)O)C1=O",
        indication="immune thrombocytopenia, aplastic anemia (TPO-R agonist)",
        targets=("TPO-R / c-Mpl transmembrane domain",),
    ),
)


def get_drug(name: str) -> Drug:
    """Look up a drug by name (case-insensitive). Raises KeyError if it is not in the set."""
    for drug in PYRAZOLONE_DRUGS:
        if drug.name == name.lower():
            return drug
    raise KeyError(f"unknown drug {name!r}; known: {[d.name for d in PYRAZOLONE_DRUGS]}")
