from collections import Counter

import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from photodrug.chem import (
    DONORS,
    DasaRoute,
    Donor,
    build_closed_forms,
    build_open_form,
    c4_nor_analog,
    c4_reduce_double_bond,
    classify_dasa_compatibility,
    get_drug,
)
from photodrug.chem.dasa_builder import _is_trans

SCAFFOLDS = {
    "edaravone": get_drug("edaravone").smiles,
    "phenylbutazone_nor": c4_nor_analog(get_drug("phenylbutazone").smiles),
    "oxyphenbutazone_nor": c4_nor_analog(get_drug("oxyphenbutazone").smiles),
}
CASES = [(s, d) for s in SCAFFOLDS for d in DONORS]
CASE_IDS = [f"{s}-{d}" for s, d in CASES]


def counts(mol: Chem.Mol) -> Counter:
    return Counter(a.GetSymbol() for a in Chem.AddHs(mol).GetAtoms())


def formula_counts(smiles: str) -> Counter:
    return counts(Chem.MolFromSmiles(smiles))


@pytest.mark.parametrize(("scaffold", "donor"), CASES, ids=CASE_IDS)
def test_open_form_follows_reaction_stoichiometry(scaffold, donor):
    # scaffold + furfural + R2NH - H2O
    expected = (
        formula_counts(SCAFFOLDS[scaffold])
        + formula_counts("O=Cc1ccco1")
        + formula_counts(DONORS[donor].smiles)
        - formula_counts("O")
    )
    built = build_open_form(SCAFFOLDS[scaffold], DONORS[donor])
    assert counts(built.mol) == expected


@pytest.mark.parametrize(("scaffold", "donor"), CASES, ids=CASE_IDS)
def test_open_and_closed_are_neutral_isomers(scaffold, donor):
    open_form = build_open_form(SCAFFOLDS[scaffold], DONORS[donor])
    closed = build_closed_forms(SCAFFOLDS[scaffold], DONORS[donor])
    assert Chem.GetFormalCharge(open_form.mol) == 0
    assert not any(a.GetFormalCharge() for a in open_form.mol.GetAtoms())
    for form in closed:
        assert counts(form.mol) == counts(open_form.mol)
        assert Chem.GetFormalCharge(form.mol) == 0
        charges = sorted(a.GetFormalCharge() for a in form.mol.GetAtoms() if a.GetFormalCharge())
        assert charges == [-1, 1]


@pytest.mark.parametrize(("scaffold", "donor"), CASES, ids=CASE_IDS)
def test_open_form_has_the_donor_acceptor_triene(scaffold, donor):
    mol = build_open_form(SCAFFOLDS[scaffold], DONORS[donor]).mol
    triene = Chem.MolFromSmarts("O=C~C(=CC([OH])=CC=C[NX3])~[#6,#7]")
    assert mol.HasSubstructMatch(triene)


@pytest.mark.parametrize(("scaffold", "donor"), CASES, ids=CASE_IDS)
def test_closed_form_is_a_cyclopentenone_zwitterion(scaffold, donor):
    for form in build_closed_forms(SCAFFOLDS[scaffold], DONORS[donor]):
        assert form.mol.HasSubstructMatch(Chem.MolFromSmarts("O=C1C=CC([NX4+;H1])C1"))
        assert form.mol.HasSubstructMatch(Chem.MolFromSmarts("[O-]c"))


@pytest.mark.parametrize(("scaffold", "donor"), CASES, ids=CASE_IDS)
def test_closed_form_is_two_trans_enantiomers(scaffold, donor):
    a, b = build_closed_forms(SCAFFOLDS[scaffold], DONORS[donor])
    smiles_a, smiles_b = Chem.MolToSmiles(a.mol), Chem.MolToSmiles(b.mol)
    assert smiles_a != smiles_b

    # Mirror images: inverting every tetrahedral tag of one gives the other.
    mirror = Chem.Mol(a.mol)
    for atom in mirror.GetAtoms():
        if atom.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CW:
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        elif atom.GetChiralTag() == Chem.ChiralType.CHI_TETRAHEDRAL_CCW:
            atom.SetChiralTag(Chem.ChiralType.CHI_TETRAHEDRAL_CW)
    assert Chem.MolToSmiles(mirror) == smiles_b

    # Both really are trans, judged independently from relaxed 3D geometry.
    # Pattern atoms: 1=C2(=O), 2=C3', 3=C4', 4=C5', 5=N, 6=CHa, 7=C4(acceptor).
    pattern = Chem.MolFromSmarts("O=C1C=CC([N])C1[c]")
    for form in (a, b):
        m = form.mol.GetSubstructMatch(pattern)
        assert m
        ring = (m[1], m[2], m[3], m[4], m[6])
        assert _is_trans(form.mol, m[5], m[4], m[6], m[7], ring)


def test_open_form_geometry_survives_a_smiles_round_trip():
    # The cis/trans markers must be in the SMILES: downstream tools read SMILES, not our Mol.
    mol = build_open_form(SCAFFOLDS["edaravone"], DONORS["diethylamine"]).mol
    reparsed = Chem.MolFromSmiles(Chem.MolToSmiles(mol))
    stereo_bonds = [
        b
        for b in reparsed.GetBonds()
        if b.GetBondType() == Chem.BondType.DOUBLE
        and b.GetStereo() in (Chem.BondStereo.STEREOZ, Chem.BondStereo.STEREOE)
    ]
    assert len(stereo_bonds) == 3


def test_open_form_mol_has_stereo_on_all_three_chain_double_bonds():
    mol = build_open_form(SCAFFOLDS["edaravone"], DONORS["diethylamine"]).mol
    # Pattern atoms: 0=C4(acceptor), 1=CHa, 2=C2, 3=O, 4=C3', 5=C4', 6=C5', 7=N.
    m = mol.GetSubstructMatch(Chem.MolFromSmarts("[#6]=[#6;!R]-[#6](-[OH])=[#6]-[#6]=[#6]-[N]"))
    assert m
    for i, j in ((m[0], m[1]), (m[2], m[4]), (m[5], m[6])):
        assert mol.GetBondBetweenAtoms(i, j).GetStereo() != Chem.BondStereo.STEREONONE


def test_nor_analog_of_phenylbutazone_and_oxyphenbutazone():
    nor_pbz = c4_nor_analog(get_drug("phenylbutazone").smiles)
    nor_oxy = c4_nor_analog(get_drug("oxyphenbutazone").smiles)
    assert rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(nor_pbz)) == "C15H12N2O2"
    assert rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(nor_oxy)) == "C15H12N2O3"
    for smiles in (nor_pbz, nor_oxy):
        assert classify_dasa_compatibility("nor", smiles).route is DasaRoute.DIRECT


@pytest.mark.parametrize("name", ["edaravone", "antipyrine", "propyphenazone", "eltrombopag"])
def test_nor_analog_rejects_drugs_without_a_single_c4_substituent(name):
    with pytest.raises(ValueError):
        c4_nor_analog(get_drug(name).smiles)


@pytest.mark.parametrize("name", ["phenylbutazone", "antipyrine", "metamizole", "eltrombopag"])
def test_builders_reject_drugs_without_a_c4_methylene(name):
    with pytest.raises(ValueError):
        build_open_form(get_drug(name).smiles, DONORS["diethylamine"])
    with pytest.raises(ValueError):
        build_closed_forms(get_drug(name).smiles, DONORS["diethylamine"])


@pytest.mark.parametrize("smiles", ["CCCC", "CN(C)C", "not a smiles"])
def test_donor_must_be_a_secondary_amine(smiles):
    with pytest.raises(ValueError):
        build_open_form(SCAFFOLDS["edaravone"], Donor("bad", smiles))


def test_switch_arm_atoms_come_after_the_scaffold():
    built = build_open_form(SCAFFOLDS["edaravone"], DONORS["diethylamine"])
    assert built.n_scaffold == Chem.MolFromSmiles(SCAFFOLDS["edaravone"]).GetNumAtoms()
    assert built.mol.GetAtomWithIdx(built.c4).GetSymbol() == "C"
    assert built.c4 < built.n_scaffold


@pytest.mark.parametrize(
    ("name", "reduced", "route"),
    [
        ("antipyrine", "CC1CC(=O)N(c2ccccc2)N1C", DasaRoute.DIRECT),
        ("aminophenazone", "CC1C(N(C)C)C(=O)N(c2ccccc2)N1C", DasaRoute.SINGLE_H),
        ("propyphenazone", "CC(C)C1C(=O)N(c2ccccc2)N(C)C1C", DasaRoute.SINGLE_H),
    ],
)
def test_c4_reduce_double_bond_makes_blocked_drugs_reachable(name, reduced, route):
    result = c4_reduce_double_bond(get_drug(name).smiles)
    assert result == reduced
    assert classify_dasa_compatibility(name, result).route is route


def test_c4_reduce_double_bond_handles_eltrombopags_exocyclic_bond():
    result = c4_reduce_double_bond(get_drug("eltrombopag").smiles)
    assert "C=N" not in result.replace("C1=NN", "")  # the hydrazone C4=N is now a single bond
    assert classify_dasa_compatibility("eltrombopag", result).route is DasaRoute.SINGLE_H


def test_c4_reduce_double_bond_rejects_molecules_with_nothing_to_reduce():
    with pytest.raises(ValueError):
        c4_reduce_double_bond(get_drug("edaravone").smiles)  # C4 is already sp3
    with pytest.raises(ValueError):
        c4_reduce_double_bond("CC(=O)Oc1ccccc1C(=O)O")  # not a pyrazolone
