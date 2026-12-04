"""Stage 3: clean each receptor and define its docking box from the co-crystal ligand.

Reads configs/targets.yaml and data/pdb/<ID>/<ID>.pdb (run scripts/fetch_pdb.py first).
Writes data/receptors/<ID>_{receptor,ligand}.pdb (gitignored), results/targets/pockets.csv and
results/targets/manifest.json.

    .venv/bin/python -I scripts/prepare_targets.py
"""

from __future__ import annotations

import hashlib
import sys
import time
from pathlib import Path

import pandas as pd

from photodrug.manifest import write_manifest
from photodrug.targets.config import load_targets
from photodrug.targets.fetch import pdb_path
from photodrug.targets.pdb import parse_atoms
from photodrug.targets.prep import (
    DEFAULT_MIN_SIZE,
    DEFAULT_PADDING,
    clean_receptor,
    define_pocket,
    omitted_hetero_near,
    select_ligand,
    write_pdb,
)

ROOT = Path(__file__).resolve().parents[1]
PDB_DIR = ROOT / "data" / "pdb"
RECEPTOR_DIR = ROOT / "data" / "receptors"
OUT_DIR = ROOT / "results" / "targets"


def main() -> None:
    start = time.perf_counter()
    rows = []
    checksums = {}
    for target in load_targets(ROOT / "configs" / "targets.yaml"):
        raw = pdb_path(PDB_DIR, target.pdb_id)
        checksums[target.pdb_id] = hashlib.sha256(raw.read_bytes()).hexdigest()
        atoms = parse_atoms(raw.read_text())

        ligand = select_ligand(atoms, target.pocket_ligand)
        receptor = clean_receptor(atoms, target)
        pocket = define_pocket(ligand, receptor)
        near = omitted_hetero_near(atoms, target, ligand)

        write_pdb(receptor, RECEPTOR_DIR / f"{target.pdb_id}_receptor.pdb")
        write_pdb(ligand, RECEPTOR_DIR / f"{target.pdb_id}_ligand.pdb")

        residues = {a.residue_key for a in receptor}
        rows.append(
            {
                "pdb_id": target.pdb_id,
                "label": target.label,
                "species": target.species,
                "pocket_ligand": f"{target.pocket_ligand.resname} {target.pocket_ligand.chain}"
                f"{target.pocket_ligand.resseq}",
                "receptor_chains": "".join(target.receptor_chains),
                "kept_hetero": " ".join(target.keep_hetero),
                "n_receptor_atoms": len(receptor),
                "n_receptor_residues": len(residues),
                "n_ligand_atoms": pocket.n_ligand_atoms,
                "center_x": pocket.center[0],
                "center_y": pocket.center[1],
                "center_z": pocket.center[2],
                "size_x": pocket.size[0],
                "size_y": pocket.size[1],
                "size_z": pocket.size[2],
                "ligand_fraction_in_box": pocket.ligand_fraction_in_box,
                "min_ligand_receptor_distance": pocket.min_ligand_receptor_distance,
                "n_contact_residues": len(pocket.contact_residues),
                "contact_residues": " ".join(f"{c}:{r}{n}" for c, r, n in pocket.contact_residues),
                "dropped_hetero_within_8A": "; ".join(
                    f"{res} {chain}{seq} ({d:.1f} A)" for res, chain, seq, d in near
                ),
            }
        )
        flag = f"  dropped near ligand: {rows[-1]['dropped_hetero_within_8A']}" if near else ""
        print(
            f"{target.pdb_id} {target.label:8s} {len(residues):4d} residues, "
            f"{pocket.n_ligand_atoms:2d}-atom ligand, box {pocket.size[0]:.0f} A, "
            f"{len(pocket.contact_residues):2d} contacts{flag}",
            file=sys.stderr,
        )

    df = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_DIR / "pockets.csv", index=False)
    write_manifest(
        OUT_DIR,
        root=ROOT,
        stage="target_prep",
        seed=None,  # deterministic
        wall_time_s=time.perf_counter() - start,
        n_targets=len(df),
        padding_A=DEFAULT_PADDING,
        min_box_A=DEFAULT_MIN_SIZE,
        input_sha256=checksums,
    )
    print(f"wrote {OUT_DIR.relative_to(ROOT)}/", file=sys.stderr)


if __name__ == "__main__":
    main()
