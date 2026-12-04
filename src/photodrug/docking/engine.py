"""Project-side interface to the docking engine (Vina + Meeko in a separate conda env).

Everything goes through ``engine_runner.py`` run by the docking env's Python, with files and JSON
as the only interface. Every stochastic call takes an explicit ``seed``.
"""

from __future__ import annotations

import json
import os
import subprocess
from dataclasses import dataclass
from pathlib import Path

RUNNER = Path(__file__).with_name("engine_runner.py")
DEFAULT_ENV_PYTHON = Path.home() / "miniconda3" / "envs" / "vina" / "bin" / "python"
ENV_VAR = "PHOTODRUG_DOCK_PYTHON"


class EngineError(RuntimeError):
    """The docking environment is missing or the runner reported a failure."""


def docking_python() -> Path:
    """The docking env's interpreter: $PHOTODRUG_DOCK_PYTHON, else the default conda location."""
    path = Path(os.environ.get(ENV_VAR, DEFAULT_ENV_PYTHON))
    if not path.exists():
        raise EngineError(
            f"docking environment not found at {path}. Create it with "
            f"`conda env create -f envs/docking.yml` or set {ENV_VAR}."
        )
    return path


def engine_available() -> bool:
    try:
        docking_python()
    except EngineError:
        return False
    return True


def _run(args: list[str], *, timeout: float | None = None) -> dict:
    command = [str(docking_python()), "-I", str(RUNNER), *args]
    proc = subprocess.run(command, capture_output=True, text=True, timeout=timeout)
    lines = [line for line in proc.stdout.splitlines() if line.strip()]
    try:
        payload = json.loads(lines[-1])
    except (IndexError, json.JSONDecodeError):
        raise EngineError(
            f"runner produced no JSON.\nstdout: {proc.stdout[-500:]}\nstderr: {proc.stderr[-500:]}"
        ) from None
    if proc.returncode != 0 or "error" in payload:
        raise EngineError(payload.get("error", f"runner exited with {proc.returncode}"))
    return payload


@dataclass(frozen=True)
class Box:
    center: tuple[float, float, float]
    size: tuple[float, float, float]


@dataclass(frozen=True)
class TruncatedResidue:
    residue: str  # "A:12"
    resname: str
    new_resname: str
    atoms_removed: int


@dataclass(frozen=True)
class ReceptorPrep:
    pdbqt: Path
    truncated: tuple[TruncatedResidue, ...]


@dataclass(frozen=True)
class LigandPrep:
    pdbqt: Path
    n_torsions: int | None
    n_atoms: int


@dataclass(frozen=True)
class DockResult:
    poses_pdbqt: Path
    poses_sdf: Path
    energies: tuple[tuple[float, ...], ...]  # per pose: total, inter, intra, torsion, intra-best
    seed: int
    exhaustiveness: int

    @property
    def best_score(self) -> float:
        return self.energies[0][0]


def prepare_receptor(pdb: Path, out_prefix: Path) -> ReceptorPrep:
    """Receptor PDB -> PDBQT with polar hydrogens and charges; truncated residues are reported."""
    out = _run(["prep-receptor", "--pdb", str(pdb), "--out-prefix", str(out_prefix)])
    return ReceptorPrep(
        pdbqt=Path(out["pdbqt"]),
        truncated=tuple(TruncatedResidue(**t) for t in out["truncated"]),
    )


def prepare_ligand(sdf: Path, out_pdbqt: Path) -> LigandPrep:
    """First record of an SDF (the lowest-energy conformer) -> ligand PDBQT."""
    out = _run(["prep-ligand", "--sdf", str(sdf), "--out", str(out_pdbqt)])
    return LigandPrep(Path(out["pdbqt"]), out["n_torsions"], out["n_pdbqt_atoms"])


def dock(
    receptor_pdbqt: Path,
    ligand_pdbqt: Path,
    box: Box,
    *,
    seed: int,
    exhaustiveness: int,
    n_poses: int,
    cpu: int,
    out_prefix: Path,
) -> DockResult:
    out = _run(
        [
            "dock",
            "--receptor", str(receptor_pdbqt),
            "--ligand", str(ligand_pdbqt),
            "--center", *map(str, box.center),
            "--size", *map(str, box.size),
            "--seed", str(seed),
            "--exhaustiveness", str(exhaustiveness),
            "--n-poses", str(n_poses),
            "--cpu", str(cpu),
            "--out-prefix", str(out_prefix),
        ]
    )  # fmt: skip
    return DockResult(
        poses_pdbqt=Path(out["poses_pdbqt"]),
        poses_sdf=Path(out["poses_sdf"]),
        energies=tuple(tuple(row) for row in out["energies"]),
        seed=out["seed"],
        exhaustiveness=out["exhaustiveness"],
    )


def score_pose(
    receptor_pdbqt: Path, ligand_pdbqt: Path, box: Box, *, minimize: bool = False
) -> dict:
    """Vina score of the pose already in ``ligand_pdbqt`` (no search, so no seed is needed)."""
    args = [
        "dock",
        "--receptor", str(receptor_pdbqt),
        "--ligand", str(ligand_pdbqt),
        "--center", *map(str, box.center),
        "--size", *map(str, box.size),
        "--seed", "0",
        "--score-only",
    ]  # fmt: skip
    if minimize:
        args.append("--minimize")
    return _run(args)


def engine_versions() -> dict[str, str]:
    """Package versions inside the docking env, for run manifests."""
    return _run(["versions"])
