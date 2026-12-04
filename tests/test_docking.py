import json
import re

import numpy as np
import pandas as pd
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from photodrug.chem import DONORS, build_panel, embed_conformers, get_drug, write_sdf
from photodrug.docking import (
    Box,
    EngineError,
    dock,
    engine_available,
    engine_versions,
    prepare_ligand,
    prepare_receptor,
)
from photodrug.docking.engine import ENV_VAR, docking_python
from photodrug.docking.engine_runner import rejected_residues, truncate_to_alanine
from photodrug.docking.redock import (
    SUCCESS_RMSD,
    crystal_ligand,
    pose_rmsds,
    write_crystal_pose_sdf,
    write_fresh_conformer_sdf,
)
from photodrug.targets.config import load_targets
from photodrug.targets.pdb import parse_atoms
from tests.paths import RECEPTOR_DIR, ROOT
from tests.test_targets import atom_line

SEED = 1234
needs_engine = pytest.mark.skipif(not engine_available(), reason="docking env not installed")


def have(*names):
    return all((RECEPTOR_DIR / n).exists() for n in names)


# --- residue repair (pure Python) -------------------------------------------------------------

LYS = [
    atom_line(i + 1, name, "LYS", "A", 12, (float(i), 0.0, 0.0))
    for i, name in enumerate(["N", "CA", "C", "O", "CB", "CG", "CD", "CE", "NZ"])
]
GLY_NEIGHBOUR = [
    atom_line(10 + i, name, "GLY", "A", 13, (float(i), 5.0, 0.0))
    for i, name in enumerate(["N", "CA", "C", "O"])
]
PDB = "\n".join(LYS + GLY_NEIGHBOUR) + "\n"


def residue(text, number):
    return [a for a in parse_atoms(text) if a.resseq == number]


def test_truncate_cuts_a_lysine_back_to_alanine():
    text, report = truncate_to_alanine(PDB, ["A:12"])
    kept = residue(text, 12)
    assert {a.name for a in kept} == {"N", "CA", "C", "O", "CB"}
    assert {a.resname for a in kept} == {"ALA"}
    assert report == [
        {"residue": "A:12", "resname": "LYS", "new_resname": "ALA", "atoms_removed": 4}
    ]


def test_truncate_leaves_other_residues_untouched_and_in_order():
    text, _ = truncate_to_alanine(PDB, ["A:12"])
    assert [a.resseq for a in parse_atoms(text)][-4:] == [13] * 4
    assert [line for line in text.splitlines() if line[22:26].strip() == "13"] == GLY_NEIGHBOUR


def test_truncate_makes_glycine_when_there_is_no_cb():
    ser = [
        atom_line(i + 1, name, "SER", "A", 5, (float(i), 0.0, 0.0))
        for i, name in enumerate(["N", "CA", "C", "O", "OG"])
    ]
    text, report = truncate_to_alanine("\n".join(ser) + "\n", ["A:5"])
    assert {a.resname for a in parse_atoms(text)} == {"GLY"}
    assert report[0]["atoms_removed"] == 1 and report[0]["new_resname"] == "GLY"


def test_truncate_refuses_what_it_cannot_repair(capsys):
    no_backbone = [atom_line(1, "CA", "LYS", "A", 7, (0.0, 0.0, 0.0))]
    for text, keys in ((PDB, ["A:99"]), ("\n".join(no_backbone) + "\n", ["A:7"]), (PDB, ["bad"])):
        with pytest.raises(SystemExit):
            truncate_to_alanine(text, keys)
        assert "error" in json.loads(capsys.readouterr().out.splitlines()[-1])


def test_rejected_residues_are_read_from_the_meeko_log():
    log = "noise\nError: x\n- Template matching failed for: ['A:12', 'B:7',\n 'A:30B']\nmore"
    assert rejected_residues(log) == ["A:12", "B:7", "A:30B"]
    assert rejected_residues("all fine") == []


# --- redocking helpers ------------------------------------------------------------------------


def toluene_pair(tmp_path, transform):
    mol = Chem.AddHs(Chem.MolFromSmiles("Cc1ccccc1"))
    AllChem.EmbedMolecule(mol, randomSeed=SEED)
    crystal = Chem.RemoveHs(mol)
    pose = Chem.Mol(crystal)
    xyz = transform(pose.GetConformer().GetPositions().copy())
    for i, row in enumerate(xyz):
        pose.GetConformer().SetAtomPosition(i, row.tolist())
    path = tmp_path / "poses.sdf"
    with Chem.SDWriter(str(path)) as writer:
        writer.write(pose)
    return crystal, path, xyz


def test_pose_rmsd_is_in_place_not_aligned(tmp_path):
    crystal, path, _ = toluene_pair(tmp_path, lambda xyz: xyz)
    assert pose_rmsds(path, crystal)[0] == pytest.approx(0.0, abs=1e-4)
    crystal, path, _ = toluene_pair(tmp_path, lambda xyz: xyz + [3.0, 0.0, 0.0])
    assert pose_rmsds(path, crystal)[0] == pytest.approx(3.0, abs=1e-3)


def test_pose_rmsd_is_symmetry_aware(tmp_path):
    def flip_ring(xyz):  # rotate the ring 180 degrees about the C-CH3 axis: o/m carbons swap
        xyz[[2, 6]], xyz[[3, 5]] = xyz[[6, 2]].copy(), xyz[[5, 3]].copy()
        return xyz

    crystal, path, flipped = toluene_pair(tmp_path, flip_ring)
    by_index = float(
        np.sqrt(((crystal.GetConformer().GetPositions() - flipped) ** 2).sum(1).mean())
    )
    assert by_index > 0.5  # atom-by-atom comparison would call this a bad pose
    assert pose_rmsds(path, crystal)[0] < 0.05


@pytest.mark.skipif(not have("1OG5_ligand.pdb", "1EQG_ligand.pdb"), reason="targets not prepared")
def test_crystal_ligand_checks_stereochemistry_against_the_reference():
    targets = {t.pdb_id: t for t in load_targets(ROOT / "configs" / "targets.yaml")}
    swf = targets["1OG5"].pocket_ligand.smiles  # S-warfarin
    assert crystal_ligand(RECEPTOR_DIR / "1OG5_ligand.pdb", swf).GetNumAtoms() == 23
    r_warfarin = targets["2BXD"].pocket_ligand.smiles
    with pytest.raises(ValueError, match="does not match"):
        crystal_ligand(RECEPTOR_DIR / "1OG5_ligand.pdb", r_warfarin)
    ibp = targets["1EQG"].pocket_ligand.smiles
    assert crystal_ligand(RECEPTOR_DIR / "1EQG_ligand.pdb", ibp).GetNumAtoms() == 15


# --- engine interface -------------------------------------------------------------------------


def test_missing_docking_env_is_reported_clearly(monkeypatch, tmp_path):
    monkeypatch.setenv(ENV_VAR, str(tmp_path / "nope" / "python"))
    assert not engine_available()
    with pytest.raises(EngineError, match="envs/docking.yml"):
        docking_python()


@needs_engine
def test_engine_versions_are_pinned():
    versions = engine_versions()
    assert versions["vina"] == "1.2.7"
    assert versions["meeko"].startswith("0.8")


@needs_engine
@pytest.mark.parametrize(
    "species_id",
    [
        "edaravone__parent",
        "edaravone__open__diethylamine",
        "edaravone__closed__indoline__a",
        "oxyphenbutazone__open__indoline",
        "phenylbutazone__nor",
    ],
)
def test_panel_species_prepare_as_ligands(species_id, tmp_path):
    panel = {
        s.species_id: s for s in build_panel([get_drug(species_id.split("__")[0])], DONORS.values())
    }
    confs = embed_conformers(panel[species_id].mol, 3, seed=SEED)
    write_sdf(confs, species_id, tmp_path / "x.sdf")
    prep = prepare_ligand(tmp_path / "x.sdf", tmp_path / "x.pdbqt")
    assert 1 <= prep.n_torsions <= 32
    lines = prep.pdbqt.read_text().splitlines()
    assert lines.count("ROOT") == 1 and lines.count("ENDROOT") == 1
    assert any(line.startswith("TORSDOF") for line in lines)


# --- the whole chain on ibuprofen / COX-1 -----------------------------------------------------


@pytest.fixture(scope="module")
def cox1(tmp_path_factory):
    work = tmp_path_factory.mktemp("cox1")
    targets = {t.pdb_id: t for t in load_targets(ROOT / "configs" / "targets.yaml")}
    smiles = targets["1EQG"].pocket_ligand.smiles
    pocket = (
        pd.read_csv(ROOT / "results" / "targets" / "pockets.csv").set_index("pdb_id").loc["1EQG"]
    )
    box = Box(
        (pocket.center_x, pocket.center_y, pocket.center_z),
        (pocket.size_x, pocket.size_y, pocket.size_z),
    )
    crystal = crystal_ligand(RECEPTOR_DIR / "1EQG_ligand.pdb", smiles)
    write_fresh_conformer_sdf(smiles, "IBP", work / "start.sdf", seed=SEED)
    write_crystal_pose_sdf(crystal, work / "crystal.sdf")
    receptor = prepare_receptor(RECEPTOR_DIR / "1EQG_receptor.pdb", work / "rec")
    ligand = prepare_ligand(work / "start.sdf", work / "start.pdbqt")
    return work, box, crystal, receptor, ligand


@needs_engine
@pytest.mark.skipif(not have("1EQG_receptor.pdb", "1EQG_ligand.pdb"), reason="targets not prepared")
class TestIbuprofenRedock:
    def test_receptor_needed_no_repair(self, cox1):
        assert cox1[3].truncated == ()

    def test_native_pose_is_recovered(self, cox1):
        work, box, crystal, receptor, ligand = cox1
        result = dock(receptor.pdbqt, ligand.pdbqt, box, seed=SEED, exhaustiveness=8,
                      n_poses=5, cpu=1, out_prefix=work / "d")  # fmt: skip
        rmsds = pose_rmsds(result.poses_sdf, crystal)
        assert rmsds[0] <= SUCCESS_RMSD
        assert result.best_score < -6.0

    def test_same_seed_gives_identical_energies(self, cox1):
        work, box, _, receptor, ligand = cox1
        runs = [
            dock(receptor.pdbqt, ligand.pdbqt, box, seed=SEED, exhaustiveness=4,
                 n_poses=3, cpu=cpu, out_prefix=work / f"r{cpu}").energies
            for cpu in (1, 1, 4)
        ]  # fmt: skip
        assert runs[0] == runs[1] == runs[2]


@needs_engine
@pytest.mark.skipif(not have("1OG5_receptor.pdb"), reason="targets not prepared")
def test_heme_iron_is_typed_as_a_metal(tmp_path):
    receptor = prepare_receptor(RECEPTOR_DIR / "1OG5_receptor.pdb", tmp_path / "cyp")
    iron = [ln for ln in receptor.pdbqt.read_text().splitlines() if re.search(r" FE .*Fe\s*$", ln)]
    assert len(iron) == 1


@needs_engine
@pytest.mark.skipif(not have("2BXD_receptor.pdb"), reason="targets not prepared")
def test_truncated_residues_are_repaired_and_reported_for_hsa(tmp_path):
    receptor = prepare_receptor(RECEPTOR_DIR / "2BXD_receptor.pdb", tmp_path / "hsa")
    assert len(receptor.truncated) > 0
    assert {t.new_resname for t in receptor.truncated} <= {"ALA", "GLY"}
    pockets = pd.read_csv(ROOT / "results" / "targets" / "pockets.csv").set_index("pdb_id")
    contacts = {
        f"{c}:{n}"
        for c, n in re.findall(r"(\w):[A-Z0-9]{3}(-?\d+)", pockets.loc["2BXD"].contact_residues)
    }
    # None of the repaired residues may be a residue in contact with the ligand.
    assert not contacts & {t.residue for t in receptor.truncated}
