import pytest
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

from photodrug.chem import PYRAZOLONE_DRUGS, get_drug

# Formulas written from the drugs' known compositions; they guard against SMILES typos.
EXPECTED_FORMULA = {
    "edaravone": "C10H10N2O",
    "antipyrine": "C11H12N2O",
    "aminophenazone": "C13H17N3O",
    "propyphenazone": "C14H18N2O",
    "metamizole": "C13H16N3O4S-",  # sulfonate anion; sodium counter-ion dropped
    "phenylbutazone": "C19H20N2O2",
    "oxyphenbutazone": "C19H20N2O3",
    "eltrombopag": "C25H22N4O4",
}


def test_names_are_unique_and_cover_expected_set():
    names = [d.name for d in PYRAZOLONE_DRUGS]
    assert len(names) == len(set(names))
    assert set(names) == set(EXPECTED_FORMULA)


@pytest.mark.parametrize("drug", PYRAZOLONE_DRUGS, ids=lambda d: d.name)
def test_smiles_parse_and_formula_matches(drug):
    mol = Chem.MolFromSmiles(drug.smiles)
    assert mol is not None
    assert rdMolDescriptors.CalcMolFormula(mol) == EXPECTED_FORMULA[drug.name]


def test_get_drug_is_case_insensitive_and_raises_on_unknown():
    assert get_drug("Edaravone").name == "edaravone"
    with pytest.raises(KeyError):
        get_drug("aspirin")


def test_edaravone_has_no_defined_protein_target():
    # Drives the retention-vs-discovery track split: edaravone is the discovery-only case.
    assert get_drug("edaravone").targets == ()
    assert all(d.targets for d in PYRAZOLONE_DRUGS if d.name != "edaravone")
