"""Stage 4 validation: redock each target's co-crystal ligand and measure how well it is recovered.

For every target: clean receptor -> Meeko PDBQT (truncated residues repaired and reported), fresh
seeded conformer of the native ligand -> PDBQT, dock into the stage-3 box with Vina, then compare
every pose with the crystal ligand (symmetry-aware heavy-atom RMSD, no alignment). A top-ranked
pose within 2 A counts as a success.

Writes results/redocking/{redocking.csv, manifest.json}; PDBQT/SDF work files are gitignored.

    .venv/bin/python -I scripts/redock_native.py              # every target
    .venv/bin/python -I scripts/redock_native.py --only 7ZUB  # just one, merged into the results
"""

from __future__ import annotations

import argparse
import re
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

from photodrug.docking import (
    Box,
    dock,
    engine_versions,
    prepare_ligand,
    prepare_receptor,
    score_pose,
)
from photodrug.docking.redock import (
    SUCCESS_RMSD,
    crystal_ligand,
    pose_rmsds,
    write_crystal_pose_sdf,
    write_fresh_conformer_sdf,
)
from photodrug.manifest import write_manifest
from photodrug.targets.config import load_targets
from photodrug.targets.pdb import parse_atoms

ROOT = Path(__file__).resolve().parents[1]
RECEPTOR_DIR = ROOT / "data" / "receptors"
OUT_DIR = ROOT / "results" / "redocking"

SEED = 1234
EXHAUSTIVENESS = 32
N_POSES = 9
CPU = 4


def touching_box(pdb_path: Path, keys: list[str], box: Box) -> list[str]:
    """Which of the residues ('A:12') have an atom inside the docking box."""
    atoms = parse_atoms(pdb_path.read_text())
    center, half = np.array(box.center), np.array(box.size) / 2
    hits = []
    for key in keys:
        chain, number = key.split(":")
        xyz = np.array([a.xyz for a in atoms if a.chain == chain and a.resseq == int(number)])
        if xyz.size and np.any(np.all(np.abs(xyz - center) <= half, axis=1)):
            hits.append(key)
    return hits


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--only", nargs="+", help="redock just these PDB ids and merge into the CSV"
    )
    args = parser.parse_args()
    start = time.perf_counter()
    pockets = pd.read_csv(ROOT / "results" / "targets" / "pockets.csv").set_index("pdb_id")
    rows = []
    all_targets = load_targets(ROOT / "configs" / "targets.yaml")
    for target in [t for t in all_targets if not args.only or t.pdb_id in args.only]:
        pid = target.pdb_id
        pocket = pockets.loc[pid]
        box = Box(
            (pocket.center_x, pocket.center_y, pocket.center_z),
            (pocket.size_x, pocket.size_y, pocket.size_z),
        )
        work = OUT_DIR / pid
        smiles = target.pocket_ligand.smiles

        crystal = crystal_ligand(RECEPTOR_DIR / f"{pid}_ligand.pdb", smiles)
        write_crystal_pose_sdf(crystal, work / "crystal.sdf")
        write_fresh_conformer_sdf(smiles, pid, work / "start.sdf", seed=SEED)

        receptor = prepare_receptor(
            RECEPTOR_DIR / f"{pid}_receptor.pdb", RECEPTOR_DIR / f"{pid}_receptor"
        )
        start_lig = prepare_ligand(work / "start.sdf", work / "start.pdbqt")
        crystal_lig = prepare_ligand(work / "crystal.sdf", work / "crystal.pdbqt")
        crystal_score = score_pose(receptor.pdbqt, crystal_lig.pdbqt, box, minimize=True)

        t0 = time.perf_counter()
        result = dock(
            receptor.pdbqt,
            start_lig.pdbqt,
            box,
            seed=SEED,
            exhaustiveness=EXHAUSTIVENESS,
            n_poses=N_POSES,
            cpu=CPU,
            out_prefix=work / "docked",
        )
        dock_seconds = time.perf_counter() - t0
        rmsds = pose_rmsds(result.poses_sdf, crystal)

        truncated = [t.residue for t in receptor.truncated]
        contact_keys = {  # "A:ILE89" -> "A:89"
            f"{c}:{n}" for c, n in re.findall(r"(\w):[A-Z0-9]{3}(-?\d+)", pocket.contact_residues)
        }
        in_contact = [k for k in truncated if k in contact_keys]
        in_box = touching_box(RECEPTOR_DIR / f"{pid}_receptor.pdb", truncated, box)
        rows.append(
            {
                "pdb_id": pid,
                "label": target.label,
                "ligand": target.pocket_ligand.resname,
                "n_torsions": start_lig.n_torsions,
                "n_truncated_residues": len(truncated),
                "truncated_in_5A_contact": " ".join(in_contact),
                "truncated_inside_box": len(
                    touching_box(RECEPTOR_DIR / f"{pid}_receptor.pdb", truncated, box)
                ),
                "crystal_pose_vina": round(crystal_score["score_only"][0], 3),
                "crystal_pose_vina_minimized": round(crystal_score["minimized"][0], 3),
                "best_docked_vina": round(result.best_score, 3),
                "top1_rmsd": round(rmsds[0], 2),
                "best_rmsd": round(min(rmsds), 2),
                "rank_of_best_rmsd": int(np.argmin(rmsds)) + 1,
                "top1_success": rmsds[0] <= SUCCESS_RMSD,
                "any_pose_success": min(rmsds) <= SUCCESS_RMSD,
                "dock_seconds": round(dock_seconds, 1),
            }
        )
        r = rows[-1]
        print(
            f"{pid} {target.label:8s} {r['ligand']}: top-1 RMSD {r['top1_rmsd']:5.2f} A, "
            f"best {r['best_rmsd']:5.2f} A (pose {r['rank_of_best_rmsd']}), "
            f"docked {r['best_docked_vina']:6.2f} vs "
            f"crystal {r['crystal_pose_vina_minimized']:6.2f}; "
            f"truncated {len(truncated)} (contact {len(in_contact)}, in box {len(in_box)})",
            file=sys.stderr,
        )

    df = pd.DataFrame(rows)
    targets_run = list(df["pdb_id"])
    csv_path = OUT_DIR / "redocking.csv"
    if args.only and csv_path.exists():  # merge: keep earlier rows for the targets not redone
        earlier = pd.read_csv(csv_path)
        df = pd.concat([earlier[~earlier["pdb_id"].isin(targets_run)], df], ignore_index=True)
        order = {t.pdb_id: i for i, t in enumerate(all_targets)}
        df = df[df["pdb_id"].isin(order)].sort_values("pdb_id", key=lambda c: c.map(order))
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(csv_path, index=False)
    write_manifest(
        OUT_DIR,
        root=ROOT,
        stage="redocking",
        seed=SEED,
        wall_time_s=time.perf_counter() - start,
        exhaustiveness=EXHAUSTIVENESS,
        n_poses=N_POSES,
        cpu=CPU,
        success_rmsd_A=SUCCESS_RMSD,
        scoring_function="vina",
        docking_env=engine_versions(),
        top1_successes=int(df["top1_success"].sum()),
        n_targets=len(df),
        targets_run=targets_run,
    )
    print(f"top-1 success: {int(df['top1_success'].sum())}/{len(df)}", file=sys.stderr)


if __name__ == "__main__":
    main()
