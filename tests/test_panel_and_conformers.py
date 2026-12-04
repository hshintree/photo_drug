import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import rdMolTransforms

from photodrug.chem import (
    DONORS,
    PYRAZOLONE_DRUGS,
    DasaRoute,
    Role,
    build_open_form,
    build_panel,
    embed_conformers,
    get_drug,
    properties,
    write_sdf,
)

SEED = 1234


@pytest.fixture(scope="module")
def panel():
    return build_panel(PYRAZOLONE_DRUGS, DONORS.values())


def by_drug(panel, name):
    return [s for s in panel if s.drug == name]


def test_species_ids_are_unique(panel):
    ids = [s.species_id for s in panel]
    assert len(ids) == len(set(ids))


def test_panel_size_per_route(panel):
    # Every drug now gets a switch. Per donor: 1 open + 2 closed enantiomers = 3 species.
    # direct (edaravone): parent + 2 donors x 3
    assert len(by_drug(panel, "edaravone")) == 1 + 2 * 3
    # single-H (phenylbutazone, oxyphenbutazone): parent + nor analog + 2 x 3
    assert len(by_drug(panel, "phenylbutazone")) == 1 + 1 + 2 * 3
    assert len(by_drug(panel, "oxyphenbutazone")) == 1 + 1 + 2 * 3
    # blocked, then C3=C4 saturation: antipyrine goes straight to a switch
    # (parent + reduced + 2 x 3)
    assert len(by_drug(panel, "antipyrine")) == 1 + 1 + 2 * 3
    # the other four also need a nor analog of the saturated form
    # (parent + reduced + nor + 2 x 3)
    for name in ("aminophenazone", "propyphenazone", "metamizole", "eltrombopag"):
        assert len(by_drug(panel, name)) == 1 + 1 + 1 + 2 * 3
    assert len(panel) == 67


def test_roles_follow_the_route(panel):
    for s in panel:
        if s.role is Role.NOR_ANALOG:
            assert s.route is DasaRoute.SINGLE_H
        if s.role is Role.REDUCED:
            assert s.route in (DasaRoute.DIRECT, DasaRoute.SINGLE_H)  # the route after reduction
    for name in {s.drug for s in panel}:
        members = by_drug(panel, name)
        roles = {s.role for s in members}
        expected = (
            "nor_analog"
            if Role.NOR_ANALOG in roles
            else "reduced"
            if Role.REDUCED in roles
            else "parent"
        )
        for s in members:
            if s.role in (Role.OPEN, Role.CLOSED):
                assert s.route in (DasaRoute.DIRECT, DasaRoute.SINGLE_H)
                assert s.scaffold == expected, s.species_id


def test_four_blocked_drugs_converge_on_one_scaffold(panel):
    """Documents a known limitation, not desired behaviour.

    After C3=C4 saturation (and removal of the C4 substituent) antipyrine, aminophenazone,
    propyphenazone and metamizole all become the same molecule, so their open and closed DASAs are
    identical. They are distinct species ids but not distinct molecules: docking them separately is
    redundant, and a "drug" label on those DASAs says nothing about the parent drug.
    """
    names = ("antipyrine", "aminophenazone", "propyphenazone", "metamizole")
    for kind in ("open__diethylamine", "closed__diethylamine__a", "open__indoline"):
        smiles = {s.smiles for s in panel if s.drug in names and s.species_id.endswith(kind)}
        assert len(smiles) == 1, kind
    assert len({s.smiles for s in panel}) == 46  # 67 species, 46 distinct molecules


def test_stored_smiles_matches_stored_mol(panel):
    for s in panel:
        assert Chem.MolToSmiles(s.mol) == s.smiles
        assert Chem.MolFromSmiles(s.smiles) is not None


def test_switch_arm_size_is_chain_plus_donor(panel):
    heavy_donor = {"diethylamine": 5, "indoline": 9}
    for s in panel:
        if s.role in (Role.OPEN, Role.CLOSED):
            assert len(s.switch_atoms) == 6 + heavy_donor[s.donor]
        else:
            assert s.switch_atoms == ()


def test_c4_index_points_at_carbon(panel):
    for s in panel:
        assert s.c4 is not None
        assert s.mol.GetAtomWithIdx(s.c4).GetSymbol() == "C"


def test_open_and_closed_share_formula_and_mass(panel):
    by_id = {s.species_id: s for s in panel}
    for donor in DONORS:
        open_p = properties(by_id[f"edaravone__open__{donor}"].mol)
        for label in "ab":
            closed_p = properties(by_id[f"edaravone__closed__{donor}__{label}"].mol)
            assert closed_p["formula"] == open_p["formula"]
            assert closed_p["mol_wt"] == open_p["mol_wt"]
            assert closed_p["net_charge"] == open_p["net_charge"] == 0


# --- conformers -------------------------------------------------------------------------------


def _xyz(cs) -> np.ndarray:
    return np.array([cs.mol.GetConformer(i).GetPositions() for i in range(cs.n_conformers)])


def test_same_seed_reproduces_coordinates_and_different_seed_does_not():
    mol = build_open_form(get_drug("edaravone").smiles, DONORS["diethylamine"]).mol
    a = embed_conformers(mol, 5, seed=SEED)
    b = embed_conformers(mol, 5, seed=SEED)
    c = embed_conformers(mol, 5, seed=SEED + 1)
    assert a.n_conformers == b.n_conformers
    assert np.array_equal(_xyz(a), _xyz(b))
    assert a.energies == b.energies
    assert c.n_conformers != a.n_conformers or not np.array_equal(_xyz(a), _xyz(c))


@pytest.mark.parametrize(
    "species_id",
    [
        "edaravone__open__diethylamine",
        "edaravone__closed__diethylamine__a",
        "edaravone__closed__diethylamine__b",
        "edaravone__open__indoline",
        "phenylbutazone__open__diethylamine",  # symmetric dione: C4=CHa has no E/Z
        "oxyphenbutazone__open__diethylamine",  # unsymmetric dione: E/Z chosen, see builder
    ],
)
def test_embedded_conformers_keep_the_specified_stereochemistry(panel, species_id):
    species = next(s for s in panel if s.species_id == species_id)
    cs = embed_conformers(species.mol, 8, seed=SEED)
    assert cs.n_conformers >= 1
    for conf in cs.mol.GetConformers():
        probe = Chem.Mol(cs.mol)
        Chem.AssignStereochemistryFrom3D(probe, confId=conf.GetId())
        assert Chem.MolToSmiles(Chem.RemoveHs(probe)) == species.smiles


def test_open_form_embeds_with_the_intended_cis_trans_geometry():
    mol = build_open_form(get_drug("edaravone").smiles, DONORS["diethylamine"]).mol
    cs = embed_conformers(mol, 20, seed=SEED)
    # C5(=O)-C4=CHa-C2: cis.  CHa-C2=C3-C4': trans.  C3-C4'=C5'-N: trans.
    pattern = Chem.MolFromSmarts("O=[C:1][C:2]=[C:3][C:4]([OH:9])=[C:5][C:6]=[C:7][N:8]")
    match = cs.mol.GetSubstructMatch(pattern)
    assert match
    c5, c4, cha, c2, o_h, c3, c4p, c5p, n = (match[i] for i in (1, 2, 3, 4, 5, 6, 7, 8, 9))
    dist_oh = []
    for conf in cs.mol.GetConformers():
        d_cis = abs(rdMolTransforms.GetDihedralDeg(conf, c5, c4, cha, c2))
        d_mid = abs(rdMolTransforms.GetDihedralDeg(conf, cha, c2, c3, c4p))
        d_end = abs(rdMolTransforms.GetDihedralDeg(conf, c3, c4p, c5p, n))
        assert d_cis < 40.0
        assert d_mid > 140.0
        assert d_end > 140.0
        carbonyl_o = next(
            nb.GetIdx() for nb in cs.mol.GetAtomWithIdx(c5).GetNeighbors() if nb.GetSymbol() == "O"
        )
        pos = conf.GetPositions()
        dist_oh.append(float(np.linalg.norm(pos[o_h] - pos[carbonyl_o])))
    # cis arrangement lets the enol OH reach the acceptor C=O (intramolecular H-bond range).
    assert min(dist_oh) < 3.0


def test_write_sdf_orders_conformers_by_energy(tmp_path):
    mol = build_open_form(get_drug("edaravone").smiles, DONORS["diethylamine"]).mol
    cs = embed_conformers(mol, 6, seed=SEED)
    path = tmp_path / "x.sdf"
    write_sdf(cs, "x", path)
    mols = [m for m in Chem.SDMolSupplier(str(path), removeHs=False) if m is not None]
    assert len(mols) == cs.n_conformers
    energies = [float(m.GetProp("energy_kcal_mol")) for m in mols]
    assert energies == sorted(energies)
    assert mols[0].GetProp("_Name") == "x"
