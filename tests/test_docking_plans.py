import json
from collections import Counter

import pytest

from photodrug.chem import DONORS, PYRAZOLONE_DRUGS, build_panel
from photodrug.docking.jobs import distinct_molecules, plan_jobs
from photodrug.docking.plans import (
    FALLBACK_SECONDS,
    DrugSites,
    check_run_seed,
    estimate_hours,
    load_drug_sites,
    load_replicates,
    measured_seconds,
    plan_for,
    replicate_run_dir,
    select_jobs,
    sites_for,
)
from photodrug.targets.config import load_targets
from tests.paths import ROOT

CONFORMERS = ROOT / "results" / "ligands" / "conformers"
SITES = ["3LN1", "1EQG", "1OG5", "2BXD", "7ZUB", "2VN0"]  # COX-2, COX-1, CYP2C9, HSA, AHR, CYP2C8
needs_ligands = pytest.mark.skipif(not CONFORMERS.exists(), reason="ligands not built")


@pytest.fixture(scope="module")
def panel():
    return build_panel(PYRAZOLONE_DRUGS, DONORS.values())


@pytest.fixture(scope="module")
def drug_sites():
    return load_drug_sites(ROOT / "configs" / "drug_targets.yaml")


@pytest.fixture(scope="module")
def molecules(panel):
    return distinct_molecules(panel, CONFORMERS)


def by_name(molecules, name):
    return next(m for m in molecules if m.name == name)


def test_every_drug_has_a_mapping_and_every_site_exists(drug_sites):
    assert {d.name for d in PYRAZOLONE_DRUGS} == set(drug_sites.own_targets)
    known = {t.pdb_id for t in load_targets(ROOT / "configs" / "targets.yaml")}
    assert {s for sites in drug_sites.own_targets.values() for s in sites} <= known
    assert {s for lit in drug_sites.literature_targets.values() for s in lit} <= known


def test_mapping_is_each_drugs_own_targets_from_the_brief(drug_sites):
    for drug in ("antipyrine", "propyphenazone", "metamizole", "phenylbutazone", "oxyphenbutazone"):
        assert set(drug_sites.own_targets[drug]) == {"3LN1", "1EQG"}  # COX-2 and COX-1
    assert drug_sites.own_targets["aminophenazone"] == ("1OG5",)  # CYP2C9
    assert drug_sites.own_targets["edaravone"] == ()  # no defined protein target
    assert drug_sites.own_targets["eltrombopag"] == ()  # TPO-R: no structure
    assert "2BXD" not in {
        s for v in drug_sites.own_targets.values() for s in v
    }  # albumin: not a target of any drug in the brief


def test_literature_guesses_are_separate_from_the_brief_and_carry_their_evidence(drug_sites):
    # Only the two drugs the brief gives nothing usable for have guesses, and each says why.
    expected = {
        "edaravone": {"2BXD", "7ZUB"},
        "eltrombopag": {"2BXD", "2VN0"},
    }  # albumin + AHR / CYP2C8
    assert {d: set(g) for d, g in drug_sites.literature_targets.items()} == expected
    for drug, guesses in drug_sites.literature_targets.items():
        assert all(len(evidence) > 40 for evidence in guesses.values()), drug
    # a guess must never leak into the brief's own targets
    assert drug_sites.own_targets["edaravone"] == () and drug_sites.own_targets["eltrombopag"] == ()
    assert drug_sites.sites("edaravone") == {"2BXD", "7ZUB"}
    assert drug_sites.sites("eltrombopag") == {"2BXD", "2VN0"}
    assert drug_sites.sites("aminophenazone") == {"1OG5"}  # untouched: brief targets only
    # the weaker CYP2C8 control is called out where the guess is recorded
    assert "rank 3" in drug_sites.literature_targets["eltrombopag"]["2VN0"]


@needs_ligands
def test_plan_sizes(molecules, panel, drug_sites):
    targeted = plan_for("targeted", molecules, panel, drug_sites, SITES)
    assert len(targeted) == 65 + 16 + 7 + 9  # brief targets, albumin sweep, AHR, CYP2C8
    assert Counter(j.target for j in targeted) == {
        "3LN1": 28, "1EQG": 28, "1OG5": 9, "2BXD": 16, "7ZUB": 7, "2VN0": 9,
    }  # fmt: skip
    assert len(plan_for("all", molecules, panel, drug_sites, SITES)) == 46 * len(SITES)


@needs_ligands
def test_targeted_is_a_subset_with_identical_job_ids_so_the_cache_is_shared(
    molecules, panel, drug_sites
):
    everything = {j.job_id for j in plan_for("all", molecules, panel, drug_sites, SITES)}
    targeted = [j.job_id for j in plan_for("targeted", molecules, panel, drug_sites, SITES)]
    assert set(targeted) <= everything
    assert {j.job_id for j in plan_jobs(molecules, SITES)} == everything
    sites = [j.split("__")[0] for j in targeted]
    assert sites == sorted(sites, key=SITES.index)  # still target-major


@needs_ligands
def test_site_sets_per_molecule(molecules, panel, drug_sites):
    by_id = {s.species_id: s for s in panel}

    def sites(name):
        return sites_for(by_name(molecules, name), by_id, drug_sites)

    assert sites("aminophenazone__parent") == {"1OG5"}
    assert sites("phenylbutazone__open__indoline") == {"3LN1", "1EQG"}
    assert sites("propyphenazone__reduced") == {"3LN1", "1EQG"}
    # the saturated-antipyrine DASA stands for four drugs (three COX, one CYP): all three sites
    assert sites("antipyrine__open__indoline") == {"3LN1", "1EQG", "1OG5"}
    # no protein from the brief among our structures: only the literature guesses
    assert sites("edaravone__open__diethylamine") == {"2BXD", "7ZUB"}
    assert sites("edaravone__parent") == {"2BXD", "7ZUB"}
    assert sites("eltrombopag__closed__indoline__a") == {"2BXD", "2VN0"}


@needs_ligands
def test_the_literature_sweep_stays_with_its_two_drugs(molecules, panel, drug_sites):
    by_id = {s.species_id: s for s in panel}
    jobs = plan_for("targeted", molecules, panel, drug_sites, SITES)

    def drugs(job):
        return {by_id[sid].drug for sid in job.molecule.species_ids}

    sweep_only = {"edaravone", "eltrombopag"}
    # edaravone: parent + 6 DASAs; eltrombopag: those plus 2 analogs
    assert len([j for j in jobs if j.target == "2BXD" and drugs(j) <= sweep_only]) == 7 + 9
    ahr = [j for j in jobs if j.target == "7ZUB"]
    cyp2c8 = [j for j in jobs if j.target == "2VN0"]
    assert len(ahr) == 7 and all(drugs(j) == {"edaravone"} for j in ahr)
    assert len(cyp2c8) == 9 and all(drugs(j) == {"eltrombopag"} for j in cyp2c8)
    # and the sweep drugs never appear in the brief's own sites
    assert not [j for j in jobs if j.target in {"3LN1", "1EQG", "1OG5"} and drugs(j) & sweep_only]


@needs_ligands
def test_restricting_sites_combines_with_the_plan(molecules, panel, drug_sites):
    assert len(plan_for("targeted", molecules, panel, drug_sites, ["3LN1", "1OG5"])) == 28 + 9
    assert len(plan_for("targeted", molecules, panel, drug_sites, ["2BXD"])) == 16  # albumin sweep


def test_unknown_plan_and_unmapped_drug_are_errors(panel, drug_sites):
    with pytest.raises(ValueError, match="unknown plan"):
        plan_for("everything", [], panel, drug_sites, SITES)
    mol = type("M", (), {"species_ids": ("edaravone__parent",)})()
    with pytest.raises(KeyError, match="edaravone"):
        sites_for(mol, {s.species_id: s for s in panel}, DrugSites({}))


# --- time estimate ----------------------------------------------------------------------------


@needs_ligands
def test_estimate_uses_probe_numbers_then_measured_ones_and_skips_finished_jobs(
    tmp_path, molecules, panel
):
    by_id = {s.species_id: s for s in panel}
    dasa = by_name(molecules, "edaravone__open__diethylamine")
    other_dasa = by_name(molecules, "edaravone__open__indoline")
    reference = by_name(molecules, "edaravone__parent")

    hours, notes = estimate_hours(plan_jobs([dasa, reference], ["3LN1"]), tmp_path, by_id)
    assert hours == pytest.approx((FALLBACK_SECONDS["dasa"] + FALLBACK_SECONDS["reference"]) / 3600)
    assert notes["dasa"] == "probe numbers, not yet measured"

    (tmp_path / "jobs").mkdir()
    done = {
        "status": "done",
        "target": "3LN1",
        "seconds": 10.0,
        "species_ids": list(dasa.species_ids),
    }
    (tmp_path / "jobs" / f"3LN1__{dasa.key}.json").write_text(json.dumps(done))
    hours, notes = estimate_hours(plan_jobs([other_dasa], ["3LN1"]), tmp_path, by_id)
    assert hours == pytest.approx(10.0 / 3600)
    assert notes["dasa"] == "measured in this run"
    assert estimate_hours(plan_jobs([dasa], ["3LN1"]), tmp_path, by_id)[0] == 0.0  # already done


# --- seed replicates ----------------------------------------------------------------------------


@needs_ligands
def test_select_jobs_keeps_the_named_pairs_in_plan_order(panel, drug_sites, molecules):
    jobs = plan_for("targeted", molecules, panel, drug_sites, SITES)
    selection = {
        "1EQG": ["oxyphenbutazone__parent", "phenylbutazone__parent"],
        "3LN1": ["phenylbutazone__parent"],
    }
    chosen = select_jobs(jobs, selection)
    assert [(j.target, j.molecule.name) for j in chosen] == [
        (
            "3LN1",
            "phenylbutazone__parent",
        ),  # plan order: target-major, then the plan's molecule order
        ("1EQG", "phenylbutazone__parent"),
        ("1EQG", "oxyphenbutazone__parent"),
    ]


@needs_ligands
def test_select_jobs_refuses_a_typo_or_a_pair_the_plan_does_not_dock(panel, drug_sites, molecules):
    jobs = plan_for("targeted", molecules, panel, drug_sites, SITES)
    with pytest.raises(ValueError, match="2BXD:phenylbutazone__parent"):
        select_jobs(jobs, {"2BXD": ["phenylbutazone__parent"]})  # albumin is not its target
    with pytest.raises(ValueError, match="3LN1:phenylbutazone__prent"):
        select_jobs(jobs, {"3LN1": ["phenylbutazone__prent", "phenylbutazone__parent"]})


@needs_ligands
def test_the_committed_replicate_list_resolves_against_the_real_plan(panel, drug_sites, molecules):
    replicates = load_replicates(ROOT / "configs" / "seed_replicates.yaml", base_seed=1234)
    jobs = plan_for("targeted", molecules, panel, drug_sites, SITES)
    chosen = select_jobs(jobs, replicates.selection)
    assert len(chosen) == sum(len(v) for v in replicates.selection.values()) == 29
    assert len(replicates.seeds) >= 2  # one extra seed cannot give a spread


def write_replicates(tmp_path, text):
    path = tmp_path / "replicates.yaml"
    path.write_text(text)
    return path


def test_load_replicates_checks_seeds_and_molecules(tmp_path):
    good = write_replicates(tmp_path, "seeds: [1, 2]\nsites:\n  3LN1: [a, b]\n")
    assert load_replicates(good, base_seed=1234).seeds == (1, 2)
    assert load_replicates(good).selection == {"3LN1": ("a", "b")}
    with pytest.raises(ValueError, match="listed twice"):
        load_replicates(write_replicates(tmp_path, "seeds: [1, 1]\nsites: {3LN1: [a]}\n"))
    with pytest.raises(ValueError, match="base run"):
        load_replicates(write_replicates(tmp_path, "seeds: [1234, 2]\nsites: {3LN1: [a]}\n"), 1234)
    with pytest.raises(ValueError, match="listed twice under 3LN1"):
        load_replicates(write_replicates(tmp_path, "seeds: [1]\nsites: {3LN1: [a, a]}\n"))


def test_each_replicate_seed_gets_its_own_folder_next_to_the_base_run(tmp_path):
    base = tmp_path / "docking" / "stage5"
    assert replicate_run_dir(base, 2718) == tmp_path / "docking" / "stage5_seed2718"
    assert replicate_run_dir(base, 3141) != replicate_run_dir(base, 2718)


def test_a_folder_made_with_another_seed_is_refused_but_a_new_or_matching_one_is_not(tmp_path):
    run = tmp_path / "stage5"
    check_run_seed(run, 1234)  # nothing there yet
    (run).mkdir()
    (run / "config.json").write_text(json.dumps({"config": {"seed": 1234}}))
    check_run_seed(run, 1234)  # resuming the same run is fine
    with pytest.raises(ValueError, match="made with seed 1234, not 2718"):
        check_run_seed(run, 2718)  # would overwrite the base run's results


def test_measured_seconds_adds_finished_jobs_and_counts_the_rest(tmp_path, panel, drug_sites):
    molecules = [
        m for m in distinct_molecules(panel, CONFORMERS) if m.name.startswith("phenylbutazone")
    ][:3]
    jobs = plan_jobs(molecules, ["3LN1"])
    (tmp_path / "jobs").mkdir()
    for job, seconds, state in zip(
        jobs, (10.0, 5.5, 99.0), ("done", "done", "failed"), strict=True
    ):
        record = {"status": state, "seconds": seconds}
        (tmp_path / "jobs" / f"{job.job_id}.json").write_text(json.dumps(record))
    assert measured_seconds(jobs[:2], tmp_path) == (15.5, 0)
    assert measured_seconds(jobs, tmp_path) == (15.5, 1)  # a failed job is not timing to rely on
    assert measured_seconds(jobs, tmp_path / "nothing") == (0.0, 3)
