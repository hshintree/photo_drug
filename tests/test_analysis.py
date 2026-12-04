import numpy as np
import pandas as pd
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from photodrug.docking.analysis import Criteria, retention, verdict
from photodrug.docking.binding_mode import CORE, core_rmsd, read_poses
from photodrug.docking.plans import DrugSites

# --- core RMSD --------------------------------------------------------------------------------

# Phenylbutazone-like core with N-aryl groups on both ring nitrogens: the core has symmetry.
PYRAZOLIDINEDIONE = "O=C1CC(=O)N(c2ccccc2)N1c1ccccc1"


def embedded(smiles, seed=7):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(mol, randomSeed=seed)
    return Chem.RemoveHs(mol)


def moved(mol, shift):
    out = Chem.Mol(mol)
    for i, row in enumerate(out.GetConformer().GetPositions() + np.array(shift)):
        out.GetConformer().SetAtomPosition(i, row.tolist())
    return out


def test_core_rmsd_is_zero_for_the_same_pose_and_the_shift_when_translated():
    mol = embedded(PYRAZOLIDINEDIONE)
    assert core_rmsd(mol, mol) == pytest.approx(0.0, abs=1e-6)
    assert core_rmsd(moved(mol, [3.0, 0, 0]), mol) == pytest.approx(3.0, abs=1e-6)  # not aligned


def test_core_rmsd_finds_the_best_of_the_symmetric_matchings():
    mol = embedded(PYRAZOLIDINEDIONE)
    # The same molecule written with its atoms in a different order is the same pose.
    order = list(range(mol.GetNumAtoms()))[::-1]
    assert core_rmsd(Chem.RenumberAtoms(mol, order), mol) == pytest.approx(0.0, abs=1e-6)


def test_core_rmsd_works_across_different_molecules_that_share_the_core():
    parent = embedded(PYRAZOLIDINEDIONE)
    bigger = embedded("O=C1C(=CC(O)=CC=CN(CC)CC)C(=O)N(c2ccccc2)N1c1ccccc1")  # a DASA-like arm
    assert bigger.HasSubstructMatch(CORE)
    assert np.isfinite(core_rmsd(bigger, parent))


def test_core_rmsd_is_nan_when_a_molecule_lacks_the_core():
    assert np.isnan(core_rmsd(embedded("CCO"), embedded(PYRAZOLIDINEDIONE)))


def test_read_poses_rejects_unreadable_records(tmp_path):
    bad = tmp_path / "bad.sdf"
    bad.write_text("not an sdf\n$$$$\n")
    with pytest.raises(ValueError):
        read_poses(bad)


# --- retention table and verdicts -------------------------------------------------------------

DRUG_SITES = DrugSites(
    {"phenylbutazone": ("3LN1",), "edaravone": ()}, {"edaravone": {"2BXD": "x" * 50}}
)


def scores_for(drug, target, parent, open_, closed_a, closed_b, *, parent_site=True):
    """Hand-made score rows for one drug, donor and site."""

    def row(role, species, donor, enantiomer, score, n_site, heavy):
        return {
            "species_id": species, "drug": drug, "role": role, "scaffold": "nor_analog",
            "donor": donor, "enantiomer": enantiomer, "molecule_key": species, "target": target,
            "top1_score": score if score is not None else -6.0,
            "top1_site_overlap": 0.9 if n_site else 0.0,
            "best_site_score": score if n_site else np.nan, "n_site_poses": n_site,
            "heavy_atoms": heavy, "n_torsions": 3, "seconds": 1.0,
        }  # fmt: skip

    return [
        row("parent", f"{drug}__parent", None, None, parent, 5 if parent_site else 0, 20),
        row("nor_analog", f"{drug}__nor", None, None, parent + 1, 5, 16),
        row("open", f"{drug}__open", "dea", None, open_[0], open_[1], 30),
        row("closed", f"{drug}__closed_a", "dea", "a", closed_a[0], closed_a[1], 30),
        row("closed", f"{drug}__closed_b", "dea", "b", closed_b[0], closed_b[1], 30),
    ]


def table_for(rows, drug_sites=DRUG_SITES):
    return retention(pd.DataFrame(rows), drug_sites)


def with_core(row, rmsd):
    """The row with its open-form core RMSD set (that column comes from the pose files)."""
    row = row.copy()
    row["open_core_rmsd"] = rmsd
    return row


def test_open_that_matches_the_parent_and_a_closed_form_that_leaves_is_flagged():
    rows = scores_for("phenylbutazone", "3LN1", -9.0, (-9.5, 3), (None, 0), (None, 0))
    row = table_for(rows).iloc[0]
    assert row.open_competitive and row.released and row.basis == "brief target"
    assert row.open_vs_parent == pytest.approx(-0.5)  # negative: the DASA scores better
    assert verdict(with_core(row, 0.8)) == "open form binds like the parent, closed form leaves"
    assert "different mode" in verdict(with_core(row, 3.5))


def test_closed_form_that_stays_is_not_called_released():
    rows = scores_for("phenylbutazone", "3LN1", -9.0, (-9.5, 3), (-9.0, 2), (-8.0, 1))
    row = table_for(rows).iloc[0]
    assert not row.released  # closed in site and within the margin of open
    assert "closed form stays" in verdict(with_core(row, 0.5))


def test_closed_form_much_weaker_in_site_counts_as_released():
    rows = scores_for("phenylbutazone", "3LN1", -9.0, (-9.5, 3), (-7.0, 1), (-7.2, 1))
    assert table_for(rows).iloc[0].released  # -7.0 is 2.5 kcal/mol weaker than open


def test_open_form_much_weaker_than_the_parent_is_not_competitive():
    row = table_for(
        scores_for("phenylbutazone", "3LN1", -9.8, (-7.8, 3), (None, 0), (None, 0))
    ).iloc[0]
    assert not row.open_competitive
    assert verdict(row) == "open form is +2.0 kcal/mol weaker than the parent"


def test_open_form_that_never_reaches_the_site():
    row = table_for(
        scores_for("phenylbutazone", "3LN1", -9.0, (-8.0, 0), (None, 0), (None, 0))
    ).iloc[0]
    assert not row.open_in_site and not row.open_competitive
    assert verdict(row) == "open form never reaches the site"


def test_a_parent_that_is_not_in_the_site_means_no_baseline_not_a_nan_verdict():
    rows = scores_for(
        "phenylbutazone", "3LN1", -6.6, (-7.5, 5), (None, 0), (None, 0), parent_site=False
    )
    row = table_for(rows).iloc[0]
    assert not row.parent_in_site and not row.open_competitive
    text = verdict(row)
    assert "no baseline" in text and "nan" not in text.lower()
    assert "open form does reach it" in text


def test_pairs_the_plan_did_not_ask_for_are_dropped():
    # phenylbutazone is only planned for 3LN1; a result in 1EQG is an extra and is ignored.
    rows = scores_for("phenylbutazone", "1EQG", -9.0, (-9.5, 3), (None, 0), (None, 0))
    assert table_for(rows).empty


def test_literature_guess_rows_are_labelled_as_such():
    rows = scores_for("edaravone", "2BXD", -7.0, (-7.5, 3), (None, 0), (None, 0))
    assert table_for(rows).iloc[0].basis == "literature guess"


def test_criteria_thresholds_are_applied():
    rows = scores_for("phenylbutazone", "3LN1", -9.0, (-8.4, 3), (None, 0), (None, 0))
    assert table_for(rows).iloc[0].open_competitive  # 0.6 weaker, within the default 1.0
    strict = retention(pd.DataFrame(rows), DRUG_SITES, Criteria(competitive_margin=0.3))
    assert not strict.iloc[0].open_competitive


# --- core RMSD against the parent's in-site pose ----------------------------------------------


def write_job(run, name, species_ids, target, poses, overlaps):
    """A finished job whose poses are real molecules, so core RMSDs can be measured."""
    from rdkit import Chem

    from photodrug.docking.jobs import write_json_atomic

    sdf = run / "poses" / f"{name}.sdf"
    sdf.parent.mkdir(parents=True, exist_ok=True)
    with Chem.SDWriter(str(sdf)) as writer:
        for pose in poses:
            writer.write(pose)
    write_json_atomic(
        run / "jobs" / f"{name}.json",
        {"status": "done", "species_ids": species_ids, "target": target,
         "poses_sdf": f"poses/{name}.sdf", "pose_site_overlap": overlaps},
    )  # fmt: skip


def one_row_table():
    return pd.DataFrame([{"drug": "phenylbutazone", "donor": "dea", "target": "3LN1"}])


def test_core_rmsd_is_measured_from_the_parents_best_in_site_pose(tmp_path):
    from photodrug.docking.analysis import add_core_rmsd

    parent = embedded(PYRAZOLIDINEDIONE)
    far = moved(parent, [15.0, 0, 0])  # the parent's top pose, but it is not in the site
    write_job(tmp_path, "parent", ["phenylbutazone__parent"], "3LN1", [far, parent], [0.0, 0.9])
    open_pose = moved(
        parent, [0.5, 0, 0]
    )  # 0.5 A from the parent's in-site pose, 14.5 from its top
    write_job(tmp_path, "open", ["phenylbutazone__open__dea"], "3LN1", [open_pose], [0.9])
    table = add_core_rmsd(one_row_table(), tmp_path)
    assert table["open_core_rmsd"].iloc[0] == pytest.approx(0.5, abs=1e-3)
    assert np.isnan(table["closed_core_rmsd"].iloc[0])  # no closed jobs: nothing to measure


def test_core_rmsd_is_blank_when_the_parent_has_no_pose_in_the_site(tmp_path):
    from photodrug.docking.analysis import add_core_rmsd

    parent = embedded(PYRAZOLIDINEDIONE)
    write_job(
        tmp_path, "parent", ["phenylbutazone__parent"], "3LN1", [moved(parent, [15, 0, 0])], [0.0]
    )
    write_job(tmp_path, "open", ["phenylbutazone__open__dea"], "3LN1", [parent], [0.9])
    assert np.isnan(add_core_rmsd(one_row_table(), tmp_path)["open_core_rmsd"].iloc[0])
