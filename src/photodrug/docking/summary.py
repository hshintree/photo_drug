"""Turn a docking run's job files into tables. Works on a partial run.

Scores are Vina scores in kcal/mol (more negative = predicted tighter). Two views are kept side by
side because they answer different questions:

* ``top1``: the best-scoring pose anywhere in the box, which may not be in the intended site.
* ``site``: the best-scoring pose that actually overlaps the native ligand's footprint
  (``IN_SITE_OVERLAP`` or more of its heavy atoms within the run's site radius), or NaN if no pose
  does. Prefer this for any statement about binding in a given site.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from photodrug.chem.panel import Role, Species
from photodrug.docking.jobs import read_json

IN_SITE_OVERLAP = (
    0.5  # a heuristic, stated here and recorded in the tables; the raw overlaps stay in jobs/
)
SCAFFOLD_ROLE = {"parent": Role.PARENT, "reduced": Role.REDUCED, "nor_analog": Role.NOR_ANALOG}
COLUMNS = [
    "species_id", "drug", "role", "scaffold", "donor", "enantiomer", "molecule_key", "target",
    "top1_score", "top1_site_overlap", "best_site_score", "n_site_poses", "heavy_atoms",
    "n_torsions", "seconds",
]  # fmt: skip


def collect(run_dir: Path, panel: list[Species], in_site: float = IN_SITE_OVERLAP) -> pd.DataFrame:
    """One row per (species, target) for every finished job; shared molecules fan out to species."""
    by_id = {s.species_id: s for s in panel}
    rows = []
    for path in sorted((run_dir / "jobs").glob("*.json")):
        result = read_json(path)
        if not result or result["status"] != "done":
            continue
        scores, overlaps = result["pose_scores"], result["pose_site_overlap"]
        in_site_scores = [s for s, o in zip(scores, overlaps, strict=True) if o >= in_site]
        for species_id in result["species_ids"]:
            species = by_id[species_id]
            rows.append(
                {
                    "species_id": species_id,
                    "drug": species.drug,
                    "role": species.role.value,
                    "scaffold": species.scaffold,
                    "donor": species.donor,
                    "enantiomer": species.enantiomer,
                    "molecule_key": result["molecule_key"],
                    "target": result["target"],
                    "top1_score": scores[0],
                    "top1_site_overlap": overlaps[0],
                    "best_site_score": min(in_site_scores) if in_site_scores else np.nan,
                    "n_site_poses": len(in_site_scores),
                    "heavy_atoms": species.mol.GetNumHeavyAtoms(),
                    "n_torsions": result["n_torsions"],
                    "seconds": result["seconds"],
                }
            )
    return pd.DataFrame(rows, columns=COLUMNS)


def compare(scores: pd.DataFrame) -> pd.DataFrame:
    """Open vs closed vs reference, one row per (drug, donor, target) with both forms finished.

    ``delta_*`` = closed - open, so a positive value means the open form scores better (is
    predicted tighter) than the closed form: the direction of "light releases it". The closed score
    is the better of the two enantiomers. ``scaffold_*`` is the molecule the switch was built on
    (the parent itself for edaravone, otherwise the reduced or nor analog).
    """
    rows = []
    switched = scores[scores["role"].isin(["open", "closed"])]
    for (drug, donor, target), group in switched.groupby(["drug", "donor", "target"]):
        open_rows, closed_rows = group[group.role == "open"], group[group.role == "closed"]
        if open_rows.empty or closed_rows.empty:
            continue
        opened = open_rows.iloc[0]
        row = {
            "drug": drug,
            "donor": donor,
            "target": target,
            "switch_scaffold": opened["scaffold"],
            "n_closed_enantiomers": len(closed_rows),
            "open_site_overlap": opened["top1_site_overlap"],
            "closed_site_overlap": closed_rows["top1_site_overlap"].max(),
            "open_n_site_poses": int(opened["n_site_poses"]),
            "closed_n_site_poses": int(closed_rows["n_site_poses"].max()),
            "open_heavy_atoms": int(opened["heavy_atoms"]),
        }
        for metric in ("top1_score", "best_site_score"):
            open_value, closed_value = opened[metric], closed_rows[metric].min()
            row |= {
                f"open_{metric}": open_value,
                f"closed_{metric}": closed_value,
                f"delta_{metric}": closed_value - open_value,
            }
        same = scores[(scores["drug"] == drug) & (scores["target"] == target)]
        for label, role in (
            ("parent", Role.PARENT),
            ("scaffold", SCAFFOLD_ROLE[opened["scaffold"]]),
        ):
            ref = same[same["role"] == role.value]
            for metric in ("top1_score", "best_site_score"):
                row[f"{label}_{metric}"] = ref[metric].iloc[0] if len(ref) else np.nan
            row[f"{label}_heavy_atoms"] = int(ref["heavy_atoms"].iloc[0]) if len(ref) else np.nan
        rows.append(row)
    return pd.DataFrame(rows)
