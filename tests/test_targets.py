import hashlib
import urllib.request

import pytest

from photodrug.targets.config import LigandRef, Target, load_targets
from photodrug.targets.fetch import fetch_pdb, pdb_path
from photodrug.targets.pdb import hetero_inventory, parse_atoms, parse_header
from photodrug.targets.prep import (
    clean_receptor,
    define_pocket,
    omitted_hetero_near,
    select_ligand,
    write_pdb,
)


def atom_line(
    serial, name, resname, chain, resseq, xyz, *, record="ATOM", altloc=" ", element="C", occ=1.0
):
    x, y, z = xyz
    return (
        f"{record:<6}{serial:>5} {name:<4}{altloc}{resname:>3} {chain}{resseq:>4}    "
        f"{x:>8.3f}{y:>8.3f}{z:>8.3f}{occ:>6.2f}{0.0:>6.2f}          {element:>2}"
    )


# A tiny structure: chain A protein (one residue by the ligand, one far away, one with altlocs,
# one hydrogen), chain B protein, water, a ligand, a cofactor beside it and a detergent beyond.
LINES = [
    atom_line(1, "N", "ALA", "A", 1, (0.0, 0.0, 3.0), element="N"),
    atom_line(2, "CA", "ALA", "A", 1, (1.0, 0.0, 3.0)),
    atom_line(3, "HA", "ALA", "A", 1, (1.5, 0.5, 3.0), element="H"),
    atom_line(4, "CA", "GLY", "A", 2, (40.0, 40.0, 40.0)),
    atom_line(5, "CB", "SER", "A", 3, (30.0, 0.0, 0.0), altloc="B", occ=0.4),
    atom_line(6, "CB", "SER", "A", 3, (30.2, 0.0, 0.0), altloc="A", occ=0.6),
    atom_line(7, "CA", "SER", "A", 3, (31.0, 0.0, 0.0)),
    atom_line(8, "CA", "LYS", "B", 1, (2.0, 0.0, 3.0)),
    atom_line(9, "O", "HOH", "A", 100, (0.0, 0.0, 5.0), record="HETATM", element="O"),
    atom_line(10, "C1", "LIG", "A", 200, (0.0, 0.0, 0.0), record="HETATM"),
    atom_line(11, "C2", "LIG", "A", 200, (2.0, 0.0, 0.0), record="HETATM"),
    atom_line(12, "C3", "LIG", "A", 200, (2.0, 2.0, 0.0), record="HETATM"),
    atom_line(13, "FE", "COF", "A", 300, (0.0, 6.0, 0.0), record="HETATM", element="FE"),
    atom_line(14, "C1", "DET", "A", 400, (0.0, 0.0, 7.5), record="HETATM"),
    atom_line(15, "C1", "DET", "A", 401, (0.0, 0.0, 60.0), record="HETATM"),
]
TEXT = "\n".join(LINES) + "\nEND\n"


def target(**overrides) -> Target:
    fields = {
        "pdb_id": "TEST",
        "label": "x",
        "species": "x",
        "pocket_ligand": LigandRef("LIG", "A", 200),
        "receptor_chains": ("A",),
        "keep_hetero": ("COF",),
    }
    return Target(**{**fields, **overrides})


# --- parsing ----------------------------------------------------------------------------------


def test_parse_atoms_reads_fixed_columns():
    atoms = parse_atoms(TEXT)
    assert len(atoms) == len(LINES)
    first = atoms[0]
    assert (first.record, first.name, first.resname, first.chain, first.resseq) == (
        "ATOM",
        "N",
        "ALA",
        "A",
        1,
    )
    assert first.xyz == (0.0, 0.0, 3.0) and first.element == "N"
    assert atoms[2].is_hydrogen
    assert atoms[4].altloc == "B" and atoms[4].occupancy == pytest.approx(0.4)


def test_parse_atoms_stops_at_the_first_model():
    text = "\n".join([LINES[0], "ENDMDL", LINES[1]])
    assert [a.name for a in parse_atoms(text)] == ["N"]


def test_parse_header_reads_title_resolution_and_molecules():
    header = parse_header(
        "TITLE     A TEST COMPLEX\n"
        "TITLE    2 WITH A SECOND LINE\n"
        "COMPND    MOL_ID: 1;\n"
        "COMPND   2 MOLECULE: ALPHA THING;\n"
        "COMPND   3 CHAIN: A, C;\n"
        "COMPND   4 MOL_ID: 2;\n"
        "COMPND   5 MOLECULE: BETA THING;\n"
        "COMPND   6 CHAIN: B;\n"
        "SOURCE    MOL_ID: 1;\n"
        "SOURCE   2 ORGANISM_SCIENTIFIC: BOS TAURUS;\n"
        "SOURCE   3 MOL_ID: 2;\n"
        "SOURCE   4 ORGANISM_SCIENTIFIC: RATTUS NORVEGICUS;\n"
        "REMARK   2 RESOLUTION.    2.40 ANGSTROMS.\n"
    )
    assert header.title == "A TEST COMPLEX WITH A SECOND LINE"
    assert header.resolution == 2.4
    assert header.molecules == (
        ("ALPHA THING", ("A", "C"), "BOS TAURUS"),
        ("BETA THING", ("B",), "RATTUS NORVEGICUS"),
    )


def test_hetero_inventory_skips_water_and_counts_atoms():
    assert hetero_inventory(parse_atoms(TEXT)) == [
        ("LIG", "A", 200, 3),
        ("COF", "A", 300, 1),
        ("DET", "A", 400, 1),
        ("DET", "A", 401, 1),
    ]


# --- cleaning ---------------------------------------------------------------------------------


def test_clean_receptor_keeps_only_protein_of_receptor_chains_and_listed_cofactors():
    receptor = clean_receptor(parse_atoms(TEXT), target())
    assert {a.chain for a in receptor} == {"A"}
    assert all(not a.is_hydrogen for a in receptor)
    assert {a.resname for a in receptor if a.record == "HETATM"} == {"COF"}
    names = {a.resname for a in receptor}
    assert names.isdisjoint({"HOH", "LIG", "DET", "LYS"})


def test_clean_receptor_keeps_one_altloc_per_residue():
    receptor = clean_receptor(parse_atoms(TEXT), target())
    ser_cb = [a for a in receptor if a.resname == "SER" and a.name == "CB"]
    assert len(ser_cb) == 1 and ser_cb[0].altloc == "A"
    assert any(a.resname == "SER" and a.name == "CA" for a in receptor)


def test_write_pdb_blanks_altloc_and_terminates(tmp_path):
    receptor = clean_receptor(parse_atoms(TEXT), target())
    path = tmp_path / "r.pdb"
    write_pdb(receptor, path)
    lines = path.read_text().splitlines()
    assert lines[-1] == "END"
    assert all(line[16] == " " for line in lines[:-1])
    assert len(parse_atoms(path.read_text())) == len(receptor)


def test_select_ligand_finds_the_named_copy_and_rejects_a_missing_one():
    ligand = select_ligand(parse_atoms(TEXT), LigandRef("LIG", "A", 200))
    assert [a.name for a in ligand] == ["C1", "C2", "C3"]
    with pytest.raises(ValueError):
        select_ligand(parse_atoms(TEXT), LigandRef("LIG", "A", 999))


def test_omitted_hetero_near_reports_dropped_groups_only():
    atoms = parse_atoms(TEXT)
    ligand = select_ligand(atoms, LigandRef("LIG", "A", 200))
    near = omitted_hetero_near(atoms, target(), ligand, cutoff=8.0)
    # DET 400 is 7.5 A away and dropped; the cofactor is kept and DET 401 is far.
    assert [(res, seq) for res, _, seq, _ in near] == [("DET", 400)]


# --- pocket -----------------------------------------------------------------------------------


def test_define_pocket_box_covers_ligand_and_respects_the_minimum_size():
    atoms = parse_atoms(TEXT)
    ligand = select_ligand(atoms, LigandRef("LIG", "A", 200))
    pocket = define_pocket(ligand, clean_receptor(atoms, target()))
    assert pocket.center == (1.0, 1.0, 0.0)  # midpoint of the ligand's bounding box
    assert pocket.size == (26.0, 26.0, 26.0)  # extent + 16 is below the 26 A minimum
    assert pocket.ligand_fraction_in_box == 1.0
    assert pocket.n_ligand_atoms == 3


def test_define_pocket_grows_with_a_long_ligand():
    long_ligand = parse_atoms(
        "\n".join(
            [
                atom_line(1, "C1", "LIG", "A", 1, (0.0, 0.0, 0.0), record="HETATM"),
                atom_line(2, "C2", "LIG", "A", 1, (30.0, 0.0, 0.0), record="HETATM"),
            ]
        )
    )
    receptor = clean_receptor(parse_atoms(TEXT), target())
    pocket = define_pocket(long_ligand, receptor, padding=8.0, min_size=26.0)
    assert pocket.size == (46.0, 26.0, 26.0)
    assert pocket.ligand_fraction_in_box == 1.0


def test_contact_residues_use_the_cutoff_and_ignore_far_residues():
    atoms = parse_atoms(TEXT)
    ligand = select_ligand(atoms, LigandRef("LIG", "A", 200))
    receptor = clean_receptor(atoms, target())
    near = define_pocket(ligand, receptor, contact_cutoff=5.0)
    # ALA 1 is 3.0 A from the ligand; the kept cofactor atom is 4.5 A from ligand atom C3.
    assert set(near.contact_residues) == {("A", "ALA", 1), ("A", "COF", 300)}
    assert near.min_ligand_receptor_distance == pytest.approx(3.0)
    wide = define_pocket(ligand, receptor, contact_cutoff=50.0)
    assert ("A", "SER", 3) in wide.contact_residues


# --- config -----------------------------------------------------------------------------------


def test_target_rejects_inconsistent_chain_or_cofactor():
    with pytest.raises(ValueError):
        target(receptor_chains=("B",))
    with pytest.raises(ValueError):
        target(keep_hetero=("LIG",))


def test_load_targets_validates_entries(tmp_path):
    base = (
        "targets:\n  - pdb_id: 1ABC\n    label: x\n    species: y\n"
        "    pocket_ligand: {resname: LIG, chain: A, resseq: 1}\n    receptor_chains: [A]\n"
    )
    ok = tmp_path / "ok.yaml"
    ok.write_text(base)
    (loaded,) = load_targets(ok)
    assert loaded.pdb_id == "1ABC" and loaded.keep_hetero == ()

    missing = tmp_path / "missing.yaml"
    missing.write_text("targets:\n  - pdb_id: 1ABC\n    label: x\n")
    with pytest.raises(ValueError):
        load_targets(missing)

    dup = tmp_path / "dup.yaml"
    dup.write_text(base + base.split("targets:\n")[1])
    with pytest.raises(ValueError):
        load_targets(dup)


def test_repo_targets_config_loads():
    from tests.paths import ROOT

    targets = load_targets(ROOT / "configs" / "targets.yaml")
    assert [t.pdb_id for t in targets] == ["1EQG", "3LN1", "1OG5", "2BXD", "7ZUB", "2VN0"]
    assert {t.label for t in targets} == {"COX-1", "COX-2", "CYP2C9", "HSA", "AHR", "CYP2C8"}


# --- fetch (no network) -----------------------------------------------------------------------


@pytest.mark.parametrize("bad", ["../x", "12", "ABCDE", "", "1/AB"])
def test_pdb_path_rejects_malformed_ids(bad, tmp_path):
    with pytest.raises(ValueError):
        pdb_path(tmp_path, bad)


def test_pdb_path_uses_one_directory_per_entry(tmp_path):
    assert pdb_path(tmp_path, "1eqg") == tmp_path / "1EQG" / "1EQG.pdb"


def test_fetch_uses_the_cached_file_without_touching_the_network(tmp_path, monkeypatch):
    def no_network(*args, **kwargs):
        raise AssertionError("network used although the file is on disk")

    monkeypatch.setattr(urllib.request, "urlopen", no_network)
    path = pdb_path(tmp_path, "1ABC")
    path.parent.mkdir()
    path.write_bytes(TEXT.encode())
    record = fetch_pdb("1ABC", tmp_path)
    assert record.retrieved_utc is None
    assert record.n_bytes == len(TEXT.encode())
    assert record.sha256 == hashlib.sha256(TEXT.encode()).hexdigest()
    assert record.path == "1ABC/1ABC.pdb"
