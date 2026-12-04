"""Print what is in each fetched PDB entry: molecules, chains, ligands, cofactors, altlocs.

Run this before filling in the pocket/receptor fields of configs/targets.yaml.

    .venv/bin/python -I scripts/inspect_pdb.py
"""

from __future__ import annotations

from collections import Counter
from pathlib import Path

import yaml

from photodrug.targets.pdb import WATER, hetero_inventory, parse_atoms, parse_header
from photodrug.targets.fetch import pdb_path

ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = ROOT / "data" / "pdb"


def main() -> None:
    config = yaml.safe_load((ROOT / "configs" / "targets.yaml").read_text())
    for entry in config["targets"]:
        text = pdb_path(DATA_DIR, entry["pdb_id"]).read_text()
        header, atoms = parse_header(text), parse_atoms(text)
        print(f"\n=== {entry['pdb_id']} ({entry['label']})  {header.title}")
        print(f"resolution: {header.resolution} A")
        for name, chains, organism in header.molecules:
            print(f"  molecule: {name} | chains {','.join(chains)} | {organism}")

        residues = {a.residue_key for a in atoms if a.record == "ATOM"}
        per_chain = Counter(chain for chain, _, _ in residues)
        print("  protein residues per chain:", dict(sorted(per_chain.items())))
        waters = len({a.residue_key for a in atoms if a.resname in WATER})
        altlocs = len({a.residue_key for a in atoms if a.altloc != " "})
        hydrogens = sum(a.is_hydrogen for a in atoms)
        print(f"  waters: {waters}   residues with altlocs: {altlocs}   hydrogens: {hydrogens}")
        print("  hetero groups (resname chain resseq n_atoms):")
        for res, chain, seq, n in hetero_inventory(atoms):
            print(f"    {res:4s} {chain} {seq:5d} {n:4d}")


if __name__ == "__main__":
    main()
