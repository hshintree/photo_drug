"""Resumable docking runs.

A run is a directory under ``results/docking/``. It holds the plan (``config.json``), one small
JSON per finished job (``jobs/``), the poses, a progress file, and a lock. A job's JSON is its
commit marker: it is written atomically after the docking finishes, so killing the process loses at
most the job in flight, and a re-run skips every job whose cached result still matches its inputs.

A cached result is reused only if its *fingerprint* matches: the ligand PDBQT, the receptor PDBQT,
the box, the seed, the exhaustiveness, the pose count and the Vina/Meeko versions. Change any of
those and the job is redone; the CPU count is deliberately not part of it (it does not change
results). Failed jobs are recorded and skipped unless you ask to retry them.
"""

from __future__ import annotations

import hashlib
import json
import os
import time
from collections import defaultdict
from collections.abc import Callable, Iterable, Sequence
from dataclasses import asdict, dataclass
from datetime import UTC, datetime
from pathlib import Path

import pandas as pd
from rdkit import Chem

from photodrug.chem.panel import Species
from photodrug.docking.engine import (
    Box,
    EngineError,
    dock,
    engine_versions,
    prepare_ligand,
    prepare_receptor,
)
from photodrug.docking.redock import crystal_ligand, site_overlaps
from photodrug.targets.config import load_targets

DEFAULT_TARGET_ORDER = ("3LN1", "1EQG", "1OG5", "2BXD", "7ZUB", "2VN0")


class RunLocked(RuntimeError):
    """Another process is already running this run directory."""


@dataclass(frozen=True)
class RunConfig:
    seed: int
    exhaustiveness: int
    n_poses: int
    cpu: int
    site_radius: float = 2.5

    def science(self) -> dict:
        """The settings that change docking results (cpu does not)."""
        return {"seed": self.seed, "exhaustiveness": self.exhaustiveness, "n_poses": self.n_poses}


@dataclass(frozen=True)
class Molecule:
    key: str  # content-addressed: "m_" + hash of the canonical isomeric SMILES
    name: str  # first species id with this molecule, for humans
    smiles: str
    species_ids: tuple[str, ...]
    sdf: Path  # conformer SDF of the first species, lowest-energy record first


@dataclass(frozen=True)
class Job:
    job_id: str
    target: str
    molecule: Molecule


@dataclass(frozen=True, eq=False)
class TargetSite:
    pdb_id: str
    label: str
    receptor_pdbqt: Path
    receptor_sha: str
    box: Box
    crystal: Chem.Mol
    n_truncated: int


# --- small file helpers -----------------------------------------------------------------------


def sha256_file(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_json_atomic(path: Path, payload: dict) -> None:
    """Write via a temp file and rename, so a reader never sees a half-written file."""
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n")
    os.replace(tmp, path)


def read_json(path: Path) -> dict | None:
    """The parsed file, or None if it is missing or unreadable."""
    try:
        return json.loads(path.read_text())
    except (FileNotFoundError, json.JSONDecodeError):
        return None


def _now() -> str:
    return datetime.now(UTC).isoformat(timespec="seconds")


# --- lock -------------------------------------------------------------------------------------


def _pid_alive(pid: int) -> bool:
    try:
        os.kill(pid, 0)
    except ProcessLookupError:
        return False
    except PermissionError:
        return True
    return True


def acquire_lock(run_dir: Path) -> Path:
    """Claim the run directory. A lock left by a dead process is taken over."""
    run_dir.mkdir(parents=True, exist_ok=True)
    lock = run_dir / "run.lock"
    if lock.exists():
        text = lock.read_text().strip()
        if text.isdigit() and _pid_alive(int(text)):
            raise RunLocked(f"run {run_dir.name!r} is already running (pid {text})")
    lock.write_text(str(os.getpid()))
    return lock


def lock_holder(run_dir: Path) -> int | None:
    text = (run_dir / "run.lock").read_text().strip() if (run_dir / "run.lock").exists() else ""
    return int(text) if text.isdigit() and _pid_alive(int(text)) else None


# --- planning ---------------------------------------------------------------------------------


def molecule_key(smiles: str) -> str:
    return "m_" + hashlib.sha1(smiles.encode()).hexdigest()[:10]


def distinct_molecules(species: Iterable[Species], conformer_dir: Path) -> list[Molecule]:
    """Collapse species that are the same molecule, keeping first-seen order."""
    groups: dict[str, list[Species]] = {}
    for sp in species:
        groups.setdefault(sp.smiles, []).append(sp)
    molecules = []
    for smiles, members in groups.items():
        sdf = conformer_dir / f"{members[0].species_id}.sdf"
        if not sdf.exists():
            raise FileNotFoundError(f"{sdf} is missing; run scripts/build_ligands.py first")
        molecules.append(
            Molecule(
                key=molecule_key(smiles),
                name=members[0].species_id,
                smiles=smiles,
                species_ids=tuple(m.species_id for m in members),
                sdf=sdf,
            )
        )
    return molecules


def plan_jobs(molecules: Sequence[Molecule], targets: Sequence[str]) -> list[Job]:
    """Target-major order, so a stopped run leaves whole targets finished, not a thin slice."""
    return [Job(f"{t}__{m.key}", t, m) for t in targets for m in molecules]


# --- inputs: receptors, ligands, sites --------------------------------------------------------


def ensure_receptor(pdb: Path, prefix: Path) -> tuple[Path, str, int]:
    """Receptor PDBQT, reused only while its source PDB is unchanged.

    Returns (path, sha256, number of repaired residues).
    """
    pdbqt, sidecar = prefix.with_suffix(".pdbqt"), prefix.with_suffix(".prep.json")
    src_sha, meta = sha256_file(pdb), read_json(sidecar)
    if pdbqt.exists() and meta and meta.get("src_sha256") == src_sha:
        return pdbqt, sha256_file(pdbqt), int(meta["n_truncated"])
    prep = prepare_receptor(pdb, prefix)
    write_json_atomic(
        sidecar,
        {
            "src_sha256": src_sha,
            "n_truncated": len(prep.truncated),
            "truncated": [asdict(t) for t in prep.truncated],
        },
    )
    return prep.pdbqt, sha256_file(prep.pdbqt), len(prep.truncated)


def ensure_ligand(molecule: Molecule, ligands_dir: Path) -> tuple[Path, str, int | None]:
    """Ligand PDBQT, content-addressed by the conformer SDF it came from."""
    path = ligands_dir / f"{molecule.key}__{sha256_file(molecule.sdf)[:8]}.pdbqt"
    if not path.exists():
        prepare_ligand(molecule.sdf, path)
    text = path.read_text()
    line = next((ln for ln in text.splitlines() if ln.startswith("TORSDOF")), None)
    return path, hashlib.sha256(text.encode()).hexdigest(), int(line.split()[1]) if line else None


def load_sites(root: Path, target_ids: Sequence[str]) -> dict[str, TargetSite]:
    """Prepared receptor, box and crystal ligand for each target (stage 3 outputs plus Meeko)."""
    targets = {t.pdb_id: t for t in load_targets(root / "configs" / "targets.yaml")}
    pockets = pd.read_csv(root / "results" / "targets" / "pockets.csv").set_index("pdb_id")
    receptors = root / "data" / "receptors"
    sites = {}
    for pid in target_ids:
        target, row = targets[pid], pockets.loc[pid]
        pdbqt, sha, n_truncated = ensure_receptor(
            receptors / f"{pid}_receptor.pdb", receptors / f"{pid}_receptor"
        )
        sites[pid] = TargetSite(
            pdb_id=pid,
            label=target.label,
            receptor_pdbqt=pdbqt,
            receptor_sha=sha,
            box=Box(
                (float(row.center_x), float(row.center_y), float(row.center_z)),
                (float(row.size_x), float(row.size_y), float(row.size_z)),
            ),
            crystal=crystal_ligand(receptors / f"{pid}_ligand.pdb", target.pocket_ligand.smiles),
            n_truncated=n_truncated,
        )
    return sites


def fingerprint(ligand_sha: str, site: TargetSite, cfg: RunConfig, versions: dict) -> str:
    payload = {
        "ligand": ligand_sha,
        "receptor": site.receptor_sha,
        "box": [list(site.box.center), list(site.box.size)],
        **cfg.science(),
        "vina": versions.get("vina"),
        "meeko": versions.get("meeko"),
    }
    return hashlib.sha256(json.dumps(payload, sort_keys=True).encode()).hexdigest()


# --- status -----------------------------------------------------------------------------------


def status(run_dir: Path) -> dict:
    """Progress of a run, computed from its files only; safe to call while the run is going."""
    plan = read_json(run_dir / "config.json")
    if plan is None:
        raise FileNotFoundError(f"no run at {run_dir} (missing config.json)")
    per_target: dict[str, dict] = defaultdict(lambda: {"total": 0, "done": 0, "failed": 0})
    seconds, last = [], []
    labels = {j["job_id"]: f"{j['target']} {j['molecule']}" for j in plan["jobs"]}
    for job in plan["jobs"]:
        row = per_target[job["target"]]
        row["total"] += 1
        result = read_json(run_dir / "jobs" / f"{job['job_id']}.json")
        if result is None:
            continue
        if result["status"] == "done":
            row["done"] += 1
            seconds.append(result["seconds"])
            last.append((result["finished_utc"], labels[job["job_id"]]))
        else:
            row["failed"] += 1
    total = len(plan["jobs"])
    done = sum(r["done"] for r in per_target.values())
    failed = sum(r["failed"] for r in per_target.values())
    pending = total - done - failed
    mean = sum(seconds) / len(seconds) if seconds else None
    holder = lock_holder(run_dir)
    return {
        "run": plan["run"],
        "total": total,
        "done": done,
        "failed": failed,
        "pending": pending,
        "mean_seconds_per_job": mean,
        "eta_seconds": pending * mean if mean is not None else None,
        "per_target": dict(per_target),
        "running": holder is not None,
        "pid": holder,
        "current": read_json(run_dir / "current.json") if holder else None,
        "last_finished": [j for _, j in sorted(last)[-3:]],
        "config": plan["config"],
    }


def _hms(seconds: float | None) -> str:
    if seconds is None:
        return "unknown"
    seconds = int(seconds)
    return f"{seconds // 3600}h {seconds % 3600 // 60:02d}m"


def format_status(st: dict) -> str:
    cfg = st["config"]
    lines = [
        f"run {st['run']}: {st['done']}/{st['total']} done, {st['failed']} failed, "
        f"{st['pending']} pending  "
        f"({'RUNNING, pid ' + str(st['pid']) if st['running'] else 'not running'})",
        f"settings: seed {cfg['seed']}, exhaustiveness {cfg['exhaustiveness']}, "
        f"{cfg['n_poses']} poses, {cfg['cpu']} cpu",
        f"mean {st['mean_seconds_per_job']:.0f} s per job, "
        f"remaining about {_hms(st['eta_seconds'])}"
        if st["mean_seconds_per_job"] is not None
        else "no finished jobs yet, so no time estimate",
    ]
    for target, row in st["per_target"].items():
        lines.append(
            f"  {target}: {row['done']}/{row['total']} done"
            + (f", {row['failed']} failed" if row["failed"] else "")
        )
    if st["current"]:
        now = st["current"]
        lines.append(
            f"now docking: {now.get('target', '?')} {now.get('molecule', now['job_id'])} "
            f"(started {now['started_utc']})"
        )
    if st["last_finished"]:
        lines.append("last finished: " + ", ".join(st["last_finished"]))
    return "\n".join(lines)


# --- running ----------------------------------------------------------------------------------


def _write_plan(run_dir: Path, jobs: Sequence[Job], cfg: RunConfig, versions: dict) -> None:
    write_json_atomic(
        run_dir / "config.json",
        {
            "run": run_dir.name,
            "updated_utc": _now(),
            "config": asdict(cfg),
            "engine": versions,
            "n_molecules": len({j.molecule.key for j in jobs}),
            "jobs": [
                {
                    "job_id": j.job_id,
                    "target": j.target,
                    "molecule": j.molecule.name,
                    "key": j.molecule.key,
                }
                for j in jobs
            ],
        },
    )


def run_jobs(
    run_dir: Path,
    jobs: Sequence[Job],
    sites: dict[str, TargetSite],
    cfg: RunConfig,
    *,
    retry_failed: bool = False,
    limit: int | None = None,
    log: Callable[[str], None] = print,
) -> dict:
    """Run (or resume) a plan. Returns counts: executed, cached, failed.

    ``limit`` caps the number of jobs actually executed this call (cache hits are free), which is
    how a run is tried out, or paused after a set amount of work.
    """
    lock = acquire_lock(run_dir)
    counts = {"executed": 0, "cached": 0, "failed": 0}
    try:
        versions = engine_versions()
        _write_plan(run_dir, jobs, cfg, versions)
        ligands: dict[str, tuple[Path, str, int | None]] = {}
        for index, job in enumerate(jobs, start=1):
            if limit is not None and counts["executed"] >= limit:
                break
            if job.molecule.key not in ligands:
                ligands[job.molecule.key] = ensure_ligand(job.molecule, run_dir / "ligands")
            ligand_path, ligand_sha, n_torsions = ligands[job.molecule.key]
            site = sites[job.target]
            fp = fingerprint(ligand_sha, site, cfg, versions)

            result_path = run_dir / "jobs" / f"{job.job_id}.json"
            cached = read_json(result_path)
            if cached and cached.get("fingerprint") == fp:
                if cached["status"] == "done" or not retry_failed:
                    counts["cached"] += 1
                    continue

            write_json_atomic(
                run_dir / "current.json",
                {
                    "job_id": job.job_id,
                    "target": job.target,
                    "molecule": job.molecule.name,
                    "started_utc": _now(),
                    "index": index,
                },
            )
            started = time.perf_counter()
            record = {
                "job_id": job.job_id,
                "target": job.target,
                "molecule": job.molecule.name,
                "molecule_key": job.molecule.key,
                "species_ids": list(job.molecule.species_ids),
                "smiles": job.molecule.smiles,
                "fingerprint": fp,
                "n_torsions": n_torsions,
                **cfg.science(),
            }
            try:
                result = dock(
                    site.receptor_pdbqt,
                    ligand_path,
                    site.box,
                    seed=cfg.seed,
                    exhaustiveness=cfg.exhaustiveness,
                    n_poses=cfg.n_poses,
                    cpu=cfg.cpu,
                    out_prefix=run_dir / "poses" / job.job_id,
                )
                overlaps = site_overlaps(result.poses_sdf, site.crystal, cfg.site_radius)
                record |= {
                    "status": "done",
                    "energies": [list(e) for e in result.energies],
                    "pose_scores": [e[0] for e in result.energies],
                    "pose_site_overlap": overlaps,
                    "site_radius": cfg.site_radius,
                    "poses_sdf": str(result.poses_sdf.relative_to(run_dir)),
                }
                counts["executed"] += 1
            except EngineError as error:
                record |= {"status": "failed", "error": str(error)[:500]}
                counts["failed"] += 1
            record["seconds"] = round(time.perf_counter() - started, 2)
            record["finished_utc"] = _now()
            write_json_atomic(result_path, record)  # the commit marker
            (run_dir / "current.json").unlink(missing_ok=True)

            best = f"{record['pose_scores'][0]:.2f}" if record["status"] == "done" else "FAILED"
            line = (
                f"{record['finished_utc']} {job.job_id} {record['status']} "
                f"{record['seconds']:.0f}s best={best}"
            )
            with (run_dir / "events.log").open("a") as events:
                events.write(line + "\n")
            write_json_atomic(run_dir / "progress.json", status(run_dir))
            log(
                f"[{index}/{len(jobs)}] {job.target} {job.molecule.name}: {best} "
                f"({record['seconds']:.0f}s)"
            )
        return counts
    finally:
        (run_dir / "current.json").unlink(missing_ok=True)
        lock.unlink(missing_ok=True)
