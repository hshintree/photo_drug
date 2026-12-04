import hashlib
import json
import subprocess

import numpy as np
import pytest
from rdkit import Chem
from rdkit.Chem import AllChem

from photodrug.chem import DONORS, PYRAZOLONE_DRUGS, build_panel
from photodrug.docking import Box, DockResult, EngineError, engine_available
from photodrug.docking import jobs as jobs_mod
from photodrug.docking.jobs import (
    Molecule,
    RunConfig,
    RunLocked,
    TargetSite,
    acquire_lock,
    distinct_molecules,
    fingerprint,
    format_status,
    molecule_key,
    plan_jobs,
    read_json,
    run_jobs,
    status,
    write_json_atomic,
)
from photodrug.docking.redock import site_overlaps
from photodrug.docking.summary import collect, compare
from tests.paths import RECEPTOR_DIR, ROOT

CONFORMERS = ROOT / "results" / "ligands" / "conformers"
CFG = RunConfig(seed=1, exhaustiveness=8, n_poses=3, cpu=2)


# --- a fake engine, so the caching logic is tested without running Vina ------------------------


class FakeEngine:
    def __init__(self, tmp_path, monkeypatch):
        self.tmp, self.calls, self.fail = tmp_path, [], {}  # fail: call number -> exception
        monkeypatch.setattr(jobs_mod, "dock", self.dock)
        monkeypatch.setattr(jobs_mod, "prepare_ligand", self.prepare_ligand)
        monkeypatch.setattr(
            jobs_mod, "engine_versions", lambda: {"vina": "1.2.7", "meeko": "0.8.0"}
        )
        monkeypatch.setattr(jobs_mod, "site_overlaps", lambda *a, **k: [0.9, 0.1, 0.0])

    def prepare_ligand(self, sdf, out):
        out.parent.mkdir(parents=True, exist_ok=True)
        out.write_text(f"ATOM\nTORSDOF 3\n# from {sdf.name}\n")

    def dock(self, receptor, ligand, box, *, seed, exhaustiveness, n_poses, cpu, out_prefix):
        self.calls.append(out_prefix.name)
        if len(self.calls) in self.fail:
            raise self.fail[len(self.calls)]
        out_prefix.parent.mkdir(parents=True, exist_ok=True)
        sdf = out_prefix.with_name(out_prefix.name + "_poses.sdf")
        sdf.write_text("fake")
        energies = tuple((-8.0 + 0.5 * i, -9.0, 0.0, 1.0, 0.0) for i in range(3))
        return DockResult(sdf.with_suffix(".pdbqt"), sdf, energies, seed, exhaustiveness)


def make_molecules(tmp_path, n=2):
    out = []
    for i in range(n):
        sdf = tmp_path / f"mol{i}.sdf"
        sdf.write_text(f"molecule {i}")
        smiles = "C" * (i + 1)
        out.append(Molecule(molecule_key(smiles), f"mol{i}", smiles, (f"sp{i}",), sdf))
    return out


def make_sites(tmp_path, targets=("T1", "T2")):
    receptor = tmp_path / "rec.pdbqt"
    receptor.write_text("receptor")
    crystal = Chem.AddHs(Chem.MolFromSmiles("CC"))
    AllChem.EmbedMolecule(crystal, randomSeed=1)
    sha = hashlib.sha256(b"receptor").hexdigest()
    return {
        t: TargetSite(t, t, receptor, sha, Box((0, 0, 0), (26, 26, 26)), crystal, 0)
        for t in targets
    }


@pytest.fixture
def fake(tmp_path, monkeypatch):
    return FakeEngine(tmp_path, monkeypatch)


@pytest.fixture
def plan(tmp_path):
    molecules = make_molecules(tmp_path, 2)
    sites = make_sites(tmp_path, ("T1", "T2"))
    return plan_jobs(molecules, ["T1", "T2"]), sites  # 4 jobs


# --- planning ---------------------------------------------------------------------------------


def test_plan_is_target_major_with_unique_ids(tmp_path):
    jobs = plan_jobs(make_molecules(tmp_path, 3), ["T1", "T2"])
    assert [j.target for j in jobs] == ["T1"] * 3 + ["T2"] * 3
    assert len({j.job_id for j in jobs}) == 6


@pytest.mark.skipif(not CONFORMERS.exists(), reason="ligands not built")
def test_distinct_molecules_cover_every_species_exactly_once():
    panel = build_panel(PYRAZOLONE_DRUGS, DONORS.values())
    molecules = distinct_molecules(panel, CONFORMERS)
    assert len(molecules) == 46
    ids = [sid for m in molecules for sid in m.species_ids]
    assert sorted(ids) == sorted(s.species_id for s in panel)
    assert len({m.key for m in molecules}) == 46


def test_distinct_molecules_reports_missing_conformers(tmp_path):
    panel = build_panel(PYRAZOLONE_DRUGS[:1], DONORS.values())
    with pytest.raises(FileNotFoundError, match="build_ligands"):
        distinct_molecules(panel, tmp_path)


# --- cache key --------------------------------------------------------------------------------


def test_fingerprint_changes_with_science_but_not_cpu(tmp_path):
    site = make_sites(tmp_path)["T1"]
    versions = {"vina": "1.2.7", "meeko": "0.8.0"}
    base = fingerprint("lig", site, CFG, versions)
    assert base == fingerprint("lig", site, RunConfig(1, 8, 3, cpu=16), versions)
    assert base != fingerprint("lig2", site, CFG, versions)
    assert base != fingerprint("lig", site, RunConfig(2, 8, 3, 2), versions)
    assert base != fingerprint("lig", site, RunConfig(1, 16, 3, 2), versions)
    assert base != fingerprint("lig", site, RunConfig(1, 8, 9, 2), versions)
    assert base != fingerprint("lig", site, CFG, {"vina": "1.2.8", "meeko": "0.8.0"})
    moved = TargetSite(
        "T1",
        "T1",
        site.receptor_pdbqt,
        site.receptor_sha,
        Box((1, 0, 0), (26, 26, 26)),
        site.crystal,
        0,
    )
    assert base != fingerprint("lig", moved, CFG, versions)
    changed = TargetSite("T1", "T1", site.receptor_pdbqt, "other", site.box, site.crystal, 0)
    assert base != fingerprint("lig", changed, CFG, versions)


# --- files and lock ---------------------------------------------------------------------------


def test_atomic_write_leaves_no_temp_file_and_reads_back(tmp_path):
    path = tmp_path / "a" / "x.json"
    write_json_atomic(path, {"b": 2, "a": 1})
    assert json.loads(path.read_text()) == {"a": 1, "b": 2}
    assert [p.name for p in path.parent.iterdir()] == ["x.json"]


def test_read_json_tolerates_missing_and_partial_files(tmp_path):
    assert read_json(tmp_path / "nope.json") is None
    (tmp_path / "half.json").write_text('{"status": "do')
    assert read_json(tmp_path / "half.json") is None


def test_lock_blocks_a_second_run_and_a_dead_lock_is_taken_over(tmp_path):
    lock = acquire_lock(tmp_path)
    with pytest.raises(RunLocked):
        acquire_lock(tmp_path)
    lock.unlink()
    dead = subprocess.Popen(["true"])
    dead.wait()
    (tmp_path / "run.lock").write_text(str(dead.pid))
    assert acquire_lock(tmp_path).read_text() == str(__import__("os").getpid())


# --- resume, invalidation, failure ------------------------------------------------------------


def test_run_resumes_from_where_it_stopped(tmp_path, fake, plan):
    jobs, sites = plan
    run = tmp_path / "run"
    assert run_jobs(run, jobs, sites, CFG, limit=2, log=lambda _: None) == {
        "executed": 2, "cached": 0, "failed": 0,
    }  # fmt: skip
    assert run_jobs(run, jobs, sites, CFG, log=lambda _: None) == {
        "executed": 2, "cached": 2, "failed": 0,
    }  # fmt: skip
    assert run_jobs(run, jobs, sites, CFG, log=lambda _: None)["executed"] == 0
    assert len(fake.calls) == 4  # each job was docked exactly once


def test_interruption_loses_only_the_job_in_flight(tmp_path, fake, plan):
    jobs, sites = plan
    run = tmp_path / "run"
    fake.fail[3] = KeyboardInterrupt()
    with pytest.raises(KeyboardInterrupt):
        run_jobs(run, jobs, sites, CFG, log=lambda _: None)
    saved = sorted(p.stem for p in (run / "jobs").glob("*.json"))
    assert saved == sorted(j.job_id for j in jobs[:2])  # the first two survived
    assert not (run / "run.lock").exists() and not (run / "current.json").exists()
    counts = run_jobs(run, jobs, sites, CFG, log=lambda _: None)
    assert counts == {"executed": 2, "cached": 2, "failed": 0}


def test_changing_the_science_redoes_jobs_but_changing_cpu_does_not(tmp_path, fake, plan):
    jobs, sites = plan
    run = tmp_path / "run"
    run_jobs(run, jobs, sites, CFG, log=lambda _: None)
    assert (
        run_jobs(run, jobs, sites, RunConfig(1, 8, 3, cpu=8), log=lambda _: None)["executed"] == 0
    )
    assert run_jobs(run, jobs, sites, RunConfig(1, 16, 3, 2), log=lambda _: None)["executed"] == 4


def test_a_changed_receptor_invalidates_only_that_targets_jobs(tmp_path, fake, plan):
    jobs, sites = plan
    run = tmp_path / "run"
    run_jobs(run, jobs, sites, CFG, log=lambda _: None)
    t1 = sites["T1"]
    sites["T1"] = TargetSite("T1", "T1", t1.receptor_pdbqt, "new-receptor", t1.box, t1.crystal, 0)
    assert run_jobs(run, jobs, sites, CFG, log=lambda _: None) == {
        "executed": 2, "cached": 2, "failed": 0,
    }  # fmt: skip


def test_failures_are_recorded_and_only_retried_on_request(tmp_path, fake, plan):
    jobs, sites = plan
    run = tmp_path / "run"
    fake.fail[2] = EngineError("boom")
    counts = run_jobs(run, jobs, sites, CFG, log=lambda _: None)
    assert counts == {"executed": 3, "cached": 0, "failed": 1}
    assert read_json(run / "jobs" / f"{jobs[1].job_id}.json")["status"] == "failed"
    assert run_jobs(run, jobs, sites, CFG, log=lambda _: None) == {
        "executed": 0, "cached": 4, "failed": 0,
    }  # fmt: skip
    assert run_jobs(run, jobs, sites, CFG, retry_failed=True, log=lambda _: None)["executed"] == 1
    assert read_json(run / "jobs" / f"{jobs[1].job_id}.json")["status"] == "done"


def test_a_locked_run_is_refused(tmp_path, fake, plan):
    jobs, sites = plan
    run = tmp_path / "run"
    acquire_lock(run)
    with pytest.raises(RunLocked):
        run_jobs(run, jobs, sites, CFG, log=lambda _: None)


# --- progress ---------------------------------------------------------------------------------


def test_status_reports_counts_per_target_and_an_estimate(tmp_path, fake, plan):
    jobs, sites = plan
    run = tmp_path / "run"
    run_jobs(run, jobs, sites, CFG, limit=3, log=lambda _: None)
    st = status(run)
    assert (st["total"], st["done"], st["failed"], st["pending"]) == (4, 3, 0, 1)
    assert st["per_target"]["T1"] == {"total": 2, "done": 2, "failed": 0}
    assert st["per_target"]["T2"] == {"total": 2, "done": 1, "failed": 0}
    assert st["eta_seconds"] == pytest.approx(st["mean_seconds_per_job"] * 1)
    assert not st["running"]
    text = format_status(st)
    assert "3/4 done" in text and "T2: 1/2 done" in text
    assert read_json(run / "progress.json")["done"] == 3  # also kept on disk for a quick look
    assert len((run / "events.log").read_text().splitlines()) == 3


def test_status_without_a_run_says_so(tmp_path):
    with pytest.raises(FileNotFoundError):
        status(tmp_path / "none")


# --- site overlap -----------------------------------------------------------------------------


def toluene_sdf(tmp_path, shift):
    mol = Chem.AddHs(Chem.MolFromSmiles("Cc1ccccc1"))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    crystal = Chem.RemoveHs(mol)
    pose = Chem.Mol(crystal)
    for i, row in enumerate(pose.GetConformer().GetPositions() + np.array(shift)):
        pose.GetConformer().SetAtomPosition(i, row.tolist())
    path = tmp_path / "p.sdf"
    with Chem.SDWriter(str(path)) as writer:
        writer.write(pose)
    return crystal, path


def test_site_overlap_is_one_when_covering_and_zero_when_far(tmp_path):
    crystal, path = toluene_sdf(tmp_path, [0, 0, 0])
    assert site_overlaps(path, crystal)[0] == 1.0
    crystal, path = toluene_sdf(tmp_path, [15, 0, 0])
    assert site_overlaps(path, crystal)[0] == 0.0


# --- summaries --------------------------------------------------------------------------------


@pytest.fixture(scope="module")
def panel():
    return build_panel(PYRAZOLONE_DRUGS, DONORS.values())


def write_result(run, panel, species_id, target, scores, overlaps):
    species = next(s for s in panel if s.species_id == species_id)
    shared = [s.species_id for s in panel if s.smiles == species.smiles]
    write_json_atomic(
        run / "jobs" / f"{target}__{species_id}.json",
        {"status": "done", "target": target, "molecule_key": molecule_key(species.smiles),
         "species_ids": shared, "pose_scores": scores, "pose_site_overlap": overlaps,
         "n_torsions": 3, "seconds": 5.0},
    )  # fmt: skip


def test_collect_and_compare_use_the_better_enantiomer_and_the_site_filter(tmp_path, panel):
    run = tmp_path / "run"
    write_result(run, panel, "edaravone__parent", "T", [-6.0, -5.0], [0.9, 0.8])
    write_result(run, panel, "edaravone__open__diethylamine", "T", [-9.0, -7.0], [0.1, 0.8])
    write_result(run, panel, "edaravone__closed__diethylamine__a", "T", [-6.5, -6.0], [0.9, 0.9])
    write_result(run, panel, "edaravone__closed__diethylamine__b", "T", [-7.5, -5.0], [0.9, 0.9])
    scores = collect(run, panel)
    open_row = scores[scores.species_id == "edaravone__open__diethylamine"].iloc[0]
    assert open_row.top1_score == -9.0 and open_row.top1_site_overlap == 0.1
    assert open_row.best_site_score == -7.0 and open_row.n_site_poses == 1  # -9.0 is off-site

    row = compare(scores).iloc[0]
    assert row.closed_top1_score == -7.5  # better of the two enantiomers
    assert row.delta_top1_score == pytest.approx(1.5)  # closed - open: positive = open tighter
    # on-site only: open's single on-site pose is -7.0, closed's better enantiomer is -7.5
    assert row.open_best_site_score == -7.0 and row.closed_best_site_score == -7.5
    assert row.delta_best_site_score == pytest.approx(-0.5)  # closed tighter than open on-site
    assert row.parent_top1_score == -6.0 and row.scaffold_top1_score == -6.0  # edaravone: parent


def test_a_shared_molecule_fans_out_to_every_species_that_uses_it(tmp_path, panel):
    run = tmp_path / "run"
    write_result(run, panel, "antipyrine__open__diethylamine", "T", [-7.0], [0.9])
    scores = collect(run, panel)
    assert set(scores.drug) == {"antipyrine", "aminophenazone", "propyphenazone", "metamizole"}
    assert scores.molecule_key.nunique() == 1


def test_unfinished_or_failed_jobs_are_left_out(tmp_path, panel):
    run = tmp_path / "run"
    write_json_atomic(run / "jobs" / "x.json", {"status": "failed", "error": "boom"})
    assert collect(run, panel).empty
    assert compare(collect(run, panel)).empty


# --- the real engine --------------------------------------------------------------------------


@pytest.mark.skipif(
    not engine_available()
    or not CONFORMERS.exists()
    or not (RECEPTOR_DIR / "1EQG_receptor.pdb").exists(),
    reason="docking env, ligands or targets not available",
)
def test_real_jobs_are_cached_and_never_redone(tmp_path):
    panel = build_panel([p for p in PYRAZOLONE_DRUGS if p.name == "edaravone"], DONORS.values())
    small = [
        s for s in panel if s.species_id in ("edaravone__parent", "edaravone__open__diethylamine")
    ]
    jobs = plan_jobs(distinct_molecules(small, CONFORMERS), ["1EQG"])
    sites = jobs_mod.load_sites(ROOT, ["1EQG"])
    cfg = RunConfig(seed=1234, exhaustiveness=4, n_poses=3, cpu=2)
    run = tmp_path / "run"

    assert run_jobs(run, jobs, sites, cfg, limit=1, log=lambda _: None)["executed"] == 1
    first = run / "jobs" / f"{jobs[0].job_id}.json"
    before = first.read_bytes()
    record = json.loads(before)
    assert record["status"] == "done" and len(record["pose_site_overlap"]) == len(
        record["pose_scores"]
    )

    assert run_jobs(run, jobs, sites, cfg, log=lambda _: None) == {
        "executed": 1, "cached": 1, "failed": 0,
    }  # fmt: skip
    assert first.read_bytes() == before  # the cached job was not touched
    assert run_jobs(run, jobs, sites, cfg, log=lambda _: None)["executed"] == 0
    assert status(run)["done"] == 2
