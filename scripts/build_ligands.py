"""Stage 2: build the ligand panel (parents, C4-nor analogs, open/closed DASAs) and 3D conformers.

Writes results/ligands/{ligand_panel.csv, manifest.json} and conformers/<species_id>.sdf
(SDFs are gitignored; regenerate them from the seed).

    .venv/bin/python scripts/build_ligands.py
"""

from __future__ import annotations

import sys
import time
from collections import Counter
from pathlib import Path

import pandas as pd

from photodrug.chem import (
    DONORS,
    PYRAZOLONE_DRUGS,
    build_panel,
    embed_conformers,
    properties,
    write_sdf,
)
from photodrug.manifest import write_manifest

ROOT = Path(__file__).resolve().parents[1]
OUT_DIR = ROOT / "results" / "ligands"
SEED = 1234
N_CONFS = 50


def main() -> None:
    start = time.perf_counter()
    panel = build_panel(PYRAZOLONE_DRUGS, DONORS.values())

    rows = []
    force_fields: Counter[str] = Counter()
    for species in panel:
        confs = embed_conformers(species.mol, N_CONFS, seed=SEED)
        write_sdf(confs, species.species_id, OUT_DIR / "conformers" / f"{species.species_id}.sdf")
        force_fields[confs.force_field] += 1
        rows.append(
            {
                "species_id": species.species_id,
                "drug": species.drug,
                "role": species.role.value,
                "route": species.route.value,
                "scaffold": species.scaffold,
                "donor": species.donor,
                "enantiomer": species.enantiomer,
                "smiles": species.smiles,
                **properties(species.mol),
                "n_conformers": confs.n_conformers,
                "force_field": confs.force_field,
                "n_converged": confs.n_converged,
                "min_energy_kcal_mol": round(min(confs.energies), 2),
            }
        )
        print(f"{species.species_id:48s} {confs.n_conformers:3d} conformers ({confs.force_field})")

    df = pd.DataFrame(rows)
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    df.to_csv(OUT_DIR / "ligand_panel.csv", index=False)

    write_manifest(
        OUT_DIR,
        root=ROOT,
        stage="ligand_panel",
        seed=SEED,
        wall_time_s=time.perf_counter() - start,
        n_conformers_requested=N_CONFS,
        n_species=len(df),
        donors=list(DONORS),
        species_per_role=df["role"].value_counts().to_dict(),
        force_fields=dict(force_fields),
    )
    print(f"wrote {OUT_DIR.relative_to(ROOT)}/ ({len(df)} species)", file=sys.stderr)


if __name__ == "__main__":
    main()
