"""The ligand panel: every species that will be docked, with how it was derived.

Per drug, depending on the DASA route found by the filter:

* DIRECT      parent, then open and closed DASA for each donor.
* SINGLE_H    parent, its C4-nor analog (the C4 substituent replaced by H), then open and closed
              DASA built on the nor analog. The nor analog is its own row so that "lost the C4
              substituent" can be separated from "added the switch".
* BLOCKED     parent only. Kept as a docking control; it has no photoswitch.

Closed forms come as two trans enantiomers (``a``/``b``). Downstream, score the closed form as the
better of the two, so that a predicted release is not an artefact of docking the wrong enantiomer.

Protonation: every species is built in the charge state drawn here (parents neutral, closed form
a net-neutral zwitterion). Phenylbutazone-type diones and edaravone are acidic enough to be
partly anionic at pH 7.4; anionic variants are not generated yet.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import dataclass, field
from enum import StrEnum

from rdkit import Chem
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors

from photodrug.chem.dasa_builder import (
    Built,
    Donor,
    build_closed_forms,
    build_open_form,
    c4_nor_analog,
    c4_reduce_double_bond,
)
from photodrug.chem.dasa_filter import DasaRoute, classify_dasa_compatibility, locate_c4
from photodrug.chem.drugs import Drug


class Role(StrEnum):
    PARENT = "parent"
    REDUCED = "reduced_parent"  # blocked drug with its C4 double bond saturated
    NOR_ANALOG = "nor_analog"
    OPEN = "open"
    CLOSED = "closed"


@dataclass(frozen=True, eq=False)
class Species:
    species_id: str
    drug: str
    role: Role
    route: DasaRoute  # the parent drug's DASA route
    scaffold: str  # "parent" or "nor_analog": the molecule the switch is built on
    donor: str | None
    enantiomer: str | None
    smiles: str  # canonical isomeric SMILES
    mol: Chem.Mol = field(repr=False)
    c4: int | None  # index of the pyrazolone C4 in ``mol``
    switch_atoms: tuple[int, ...]  # indices of the DASA arm (empty for parent / nor analog)


def _plain(drug: Drug, role: Role, route: DasaRoute, smiles: str, scaffold: str) -> Species:
    mol = Chem.MolFromSmiles(smiles)
    suffix = {"parent": "parent", "nor_analog": "nor", "reduced_parent": "reduced"}[role.value]
    return Species(
        species_id=f"{drug.name}__{suffix}",
        drug=drug.name,
        role=role,
        route=route,
        scaffold=scaffold,
        donor=None,
        enantiomer=None,
        smiles=Chem.MolToSmiles(mol),
        mol=mol,
        c4=locate_c4(mol),
        switch_atoms=(),
    )


def _switch(
    drug: Drug,
    role: Role,
    route: DasaRoute,
    scaffold: str,
    donor: Donor,
    built: Built,
    enantiomer: str | None = None,
) -> Species:
    mol = built.mol
    tail = f"__{enantiomer}" if enantiomer else ""
    return Species(
        species_id=f"{drug.name}__{role.value}__{donor.name}{tail}",
        drug=drug.name,
        role=role,
        route=route,
        scaffold=scaffold,
        donor=donor.name,
        enantiomer=enantiomer,
        smiles=Chem.MolToSmiles(mol),
        mol=mol,
        c4=built.c4,
        switch_atoms=tuple(range(built.n_scaffold, mol.GetNumAtoms())),
    )


def build_panel(drugs: Iterable[Drug], donors: Iterable[Donor]) -> list[Species]:
    donors = list(donors)
    panel: list[Species] = []
    for drug in drugs:
        route = classify_dasa_compatibility(drug.name, drug.smiles).route
        panel.append(_plain(drug, Role.PARENT, route, drug.smiles, "parent"))

        if route is DasaRoute.DIRECT:
            scaffold_smiles, scaffold = drug.smiles, "parent"
        elif route is DasaRoute.SINGLE_H:
            scaffold_smiles, scaffold = c4_nor_analog(drug.smiles), "nor_analog"
            panel.append(_plain(drug, Role.NOR_ANALOG, route, scaffold_smiles, scaffold))
        elif route is DasaRoute.BLOCKED:
            # Try saturating the C4 double bond to get a dasafiable analog.
            try:
                reduced_smiles = c4_reduce_double_bond(drug.smiles)
            except ValueError:
                continue
            reduced_route = classify_dasa_compatibility(drug.name, reduced_smiles).route
            if reduced_route is DasaRoute.DIRECT:
                panel.append(_plain(drug, Role.REDUCED, reduced_route, reduced_smiles, "reduced"))
                scaffold_smiles, scaffold = reduced_smiles, "reduced"
            elif reduced_route is DasaRoute.SINGLE_H:
                panel.append(_plain(drug, Role.REDUCED, reduced_route, reduced_smiles, "reduced"))
                nor_smiles = c4_nor_analog(reduced_smiles)
                scaffold_smiles, scaffold = nor_smiles, "nor_analog"
                panel.append(_plain(drug, Role.NOR_ANALOG, reduced_route, nor_smiles, scaffold))
            else:
                continue  # still blocked even after reduction
            route = reduced_route  # use for open/closed species
        else:
            continue

        for donor in donors:
            panel.append(
                _switch(
                    drug, Role.OPEN, route, scaffold, donor, build_open_form(scaffold_smiles, donor)
                )
            )
            for label, built in zip("ab", build_closed_forms(scaffold_smiles, donor), strict=True):
                panel.append(_switch(drug, Role.CLOSED, route, scaffold, donor, built, label))
    return panel


def properties(mol: Chem.Mol) -> dict[str, float | int | str]:
    """Descriptors for the ligand table. Crippen logP is crude for the zwitterionic closed form."""
    return {
        "formula": rdMolDescriptors.CalcMolFormula(mol),
        "net_charge": Chem.GetFormalCharge(mol),
        "heavy_atoms": mol.GetNumHeavyAtoms(),
        "mol_wt": round(Descriptors.MolWt(mol), 2),
        "logp_crippen": round(Crippen.MolLogP(mol), 2),
        "tpsa": round(rdMolDescriptors.CalcTPSA(mol), 1),
        "hbd": rdMolDescriptors.CalcNumHBD(mol),
        "hba": rdMolDescriptors.CalcNumHBA(mol),
        "rotatable_bonds": rdMolDescriptors.CalcNumRotatableBonds(mol),
    }
