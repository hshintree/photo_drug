"""Checks against the real downloaded structures. Skipped if data/pdb has not been fetched."""

import hashlib
import json

import pytest

from photodrug.targets.config import load_targets
from photodrug.targets.fetch import pdb_path
from photodrug.targets.pdb import parse_atoms
from photodrug.targets.prep import clean_receptor, define_pocket, select_ligand
from tests.paths import PDB_DIR, ROOT

TARGETS = {t.pdb_id: t for t in load_targets(ROOT / "configs" / "targets.yaml")}

# Heavy-atom counts of the pocket ligands, read from the files (scripts/inspect_pdb.py).
LIGAND_ATOMS = {"1EQG": 15, "3LN1": 26, "1OG5": 23, "2BXD": 23, "1SA0": 30}
# Protein residues per receptor chain in the raw files.
EXPECTED_RESIDUES = {"1EQG": 551, "3LN1": 552, "1OG5": 461, "2BXD": 578, "1SA0": 427 + 419}
KEPT_HETERO = {"1EQG": set(), "3LN1": set(), "1OG5": {"HEC"}, "2BXD": set(), "1SA0": set()}

pytestmark = pytest.mark.skipif(
    not all(pdb_path(PDB_DIR, i).exists() for i in TARGETS), reason="PDB files not fetched"
)


@pytest.fixture(scope="module", params=sorted(TARGETS))
def prepared(request):
    target = TARGETS[request.param]
    atoms = parse_atoms(pdb_path(PDB_DIR, target.pdb_id).read_text())
    ligand = select_ligand(atoms, target.pocket_ligand)
    receptor = clean_receptor(atoms, target)
    return target, atoms, ligand, receptor, define_pocket(ligand, receptor)


def test_raw_files_match_the_recorded_checksums():
    records = json.loads((ROOT / "results" / "targets" / "fetch_manifest.json").read_text())
    for record in records:
        data = pdb_path(PDB_DIR, record["pdb_id"]).read_bytes()
        assert hashlib.sha256(data).hexdigest() == record["sha256"], record["pdb_id"]


def test_ligand_is_the_expected_molecule(prepared):
    target, _, ligand, _, _ = prepared
    assert len(ligand) == LIGAND_ATOMS[target.pdb_id]
    assert {a.resname for a in ligand} == {target.pocket_ligand.resname}


def test_receptor_has_the_expected_chains_residues_and_cofactors(prepared):
    target, _, _, receptor, _ = prepared
    assert {a.chain for a in receptor} == set(target.receptor_chains)
    protein = {a.residue_key for a in receptor if a.record == "ATOM"}
    assert len(protein) == EXPECTED_RESIDUES[target.pdb_id]
    assert {a.resname for a in receptor if a.record == "HETATM"} == KEPT_HETERO[target.pdb_id]
    assert not any(a.resname in {"HOH", target.pocket_ligand.resname} for a in receptor)


def test_pocket_is_sane(prepared):
    target, _, _, _, pocket = prepared
    assert pocket.ligand_fraction_in_box == 1.0
    assert all(s >= 26.0 for s in pocket.size)
    # A real co-crystal ligand touches its pocket but does not overlap it.
    assert 2.0 <= pocket.min_ligand_receptor_distance <= 4.5, target.pdb_id
    assert len(pocket.contact_residues) >= 10


def test_tubulin_pocket_spans_both_chains_of_the_interface(prepared):
    target, _, _, _, pocket = prepared
    if target.pdb_id != "1SA0":
        pytest.skip("tubulin only")
    assert {chain for chain, _, _ in pocket.contact_residues} == {"A", "B"}


def test_other_pockets_come_from_a_single_chain(prepared):
    target, _, _, _, pocket = prepared
    if target.pdb_id == "1SA0":
        pytest.skip("tubulin spans two chains")
    assert {chain for chain, _, _ in pocket.contact_residues} == {target.pocket_ligand.chain}
