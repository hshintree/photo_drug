import pytest
from rdkit import Chem

from photodrug.chem import (
    PYRAZOLONE_DRUGS,
    DasaRoute,
    classify_dasa_compatibility,
    classify_drugs,
    get_drug,
)

EXPECTED_ROUTE = {
    "edaravone": DasaRoute.DIRECT,
    "antipyrine": DasaRoute.BLOCKED,  # N1/N2 both substituted: no CH2 tautomer
    "aminophenazone": DasaRoute.BLOCKED,  # C4 carries NMe2
    "propyphenazone": DasaRoute.BLOCKED,  # C4 carries isopropyl
    "metamizole": DasaRoute.BLOCKED,  # C4 carries N(Me)CH2SO3-
    "phenylbutazone": DasaRoute.SINGLE_H,  # C4(H)(butyl)
    "oxyphenbutazone": DasaRoute.SINGLE_H,
    "eltrombopag": DasaRoute.BLOCKED,  # C4 is a hydrazone ylidene
}


@pytest.mark.parametrize("drug", PYRAZOLONE_DRUGS, ids=lambda d: d.name)
def test_drug_set_routes(drug):
    result = classify_dasa_compatibility(drug.name, drug.smiles)
    assert result.route is EXPECTED_ROUTE[drug.name], result.reason


def test_every_drug_has_a_pyrazolone_core():
    assert all(r.route is not DasaRoute.NOT_PYRAZOLONE for r in classify_drugs(PYRAZOLONE_DRUGS))


def test_only_edaravone_is_directly_dasa_able():
    direct = [r.name for r in classify_drugs(PYRAZOLONE_DRUGS) if r.route is DasaRoute.DIRECT]
    assert direct == ["edaravone"]


@pytest.mark.parametrize(
    "smiles, h_drawn",
    [
        ("CC1=NN(C(=O)C1)c1ccccc1", 2),  # CH2 form
        ("Cc1cc(O)n(-c2ccccc2)n1", 1),  # OH (hydroxypyrazole) form
        ("CC1=CC(=O)N(c2ccccc2)N1", 1),  # NH form
    ],
)
def test_edaravone_is_tautomer_invariant(smiles, h_drawn):
    result = classify_dasa_compatibility("edaravone", smiles)
    assert result.route is DasaRoute.DIRECT
    assert result.c4_h_as_drawn == h_drawn
    assert result.c4_max_sp3_h == 2


def test_eltrombopag_azo_tautomer_is_rejected():
    # Unrestricted RDKit enumeration gives an azo tautomer with sp3 C4-H by moving the
    # exocyclic hydrazone N-H onto C4. The filter must not count it.
    result = classify_dasa_compatibility("eltrombopag", get_drug("eltrombopag").smiles)
    assert result.c4_max_sp3_h == 0
    assert result.route is DasaRoute.BLOCKED


def test_antipyrine_is_blocked_because_it_is_locked_not_because_c4_is_substituted():
    result = classify_dasa_compatibility("antipyrine", get_drug("antipyrine").smiles)
    assert result.c4_h_as_drawn == 1
    assert result.c4_non_ring_substituents == 0
    assert result.route is DasaRoute.BLOCKED


def test_sodium_salt_matches_free_anion_and_is_neutralised():
    anion = classify_dasa_compatibility("metamizole", get_drug("metamizole").smiles)
    salt = classify_dasa_compatibility(
        "metamizole sodium", "[Na+].CC1=C(N(C)CS(=O)(=O)[O-])C(=O)N(N1C)c1ccccc1"
    )
    assert salt.route is anion.route
    assert salt.neutral_smiles == anion.neutral_smiles
    mol = Chem.MolFromSmiles(salt.neutral_smiles)
    assert all(a.GetFormalCharge() == 0 for a in mol.GetAtoms())


@pytest.mark.parametrize(
    "smiles, route",
    [
        ("O=C1CC(C(F)(F)F)=NN1c1ccccc1", DasaRoute.DIRECT),  # 3-CF3-1-phenylpyrazolone
        ("CC1=NN(C(=O)C1C)c1ccccc1", DasaRoute.SINGLE_H),  # 4-methyl edaravone
        ("CC1=NN(C(=O)C1(C)C)c1ccccc1", DasaRoute.BLOCKED),  # 4,4-dimethyl
        ("O=C1CC(=O)N(c2ccccc2)N1c1ccccc1", DasaRoute.DIRECT),  # des-butyl phenylbutazone
    ],
)
def test_controls(smiles, route):
    assert classify_dasa_compatibility("control", smiles).route is route


def test_non_pyrazolone_is_flagged():
    result = classify_dasa_compatibility("aspirin", "CC(=O)Oc1ccccc1C(=O)O")
    assert result.route is DasaRoute.NOT_PYRAZOLONE
    assert result.c4_max_sp3_h is None


def test_invalid_smiles_raises():
    with pytest.raises(ValueError):
        classify_dasa_compatibility("bad", "not a smiles")
