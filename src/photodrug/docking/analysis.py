"""Retention and release: do DASAs still bind the drug's proteins, and does the closed form let go?

Built on ``summary.compare``. Every threshold is a named, stated heuristic in ``Criteria``; the raw
numbers stay in the table so any of them can be changed after the fact. None of this is a
significance test: there is no seed-to-seed noise estimate and no decoy baseline yet, so a verdict
here means "worth following up", not "binds".
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from photodrug.docking.binding_mode import CORE_RMSD_SAME_MODE, core_rmsd, read_poses
from photodrug.docking.jobs import read_json
from photodrug.docking.plans import DrugSites
from photodrug.docking.summary import IN_SITE_OVERLAP, compare


@dataclass(frozen=True)
class Criteria:
    competitive_margin: float = 1.0  # kcal/mol: open scores within this of the parent (or better)
    release_margin: float = 1.0  # kcal/mol: closed is at least this much weaker than open in-site
    core_rmsd: float = (
        CORE_RMSD_SAME_MODE  # A: core within this of the parent's counts as same mode
    )


def retention(
    scores: pd.DataFrame, drug_sites: DrugSites, criteria: Criteria = Criteria()
) -> pd.DataFrame:
    """One row per (drug, donor, site) with open, closed and parent finished, flags added.

    Only (drug, site) pairs the plan asks for are kept (extra cached results are ignored).
    ``open_vs_parent`` is open minus parent, so negative means the DASA scores better. If the parent
    itself has no pose in the site (``parent_in_site`` False: a real drug that this setup fails to
    place, such as phenylbutazone in COX-1) there is no baseline and nothing is called competitive.
    ``released`` means the closed form has no pose in the site, or scores at least
    ``release_margin`` weaker than the open form there.
    """
    table = compare(scores)
    if table.empty:
        return table
    table = table[
        [t in drug_sites.sites(d) for d, t in zip(table["drug"], table["target"], strict=True)]
    ].copy()
    table["basis"] = [
        "brief target" if t in drug_sites.own_targets.get(d, ()) else "literature guess"
        for d, t in zip(table["drug"], table["target"], strict=True)
    ]
    table["parent_in_site"] = table["parent_best_site_score"].notna()
    table["open_in_site"] = table["open_n_site_poses"] >= 1
    table["closed_in_site"] = table["closed_n_site_poses"] >= 1
    table["open_vs_parent"] = table["open_best_site_score"] - table["parent_best_site_score"]
    # With no in-site parent pose there is no baseline, so "competitive" is simply False.
    table["open_competitive"] = (
        table["parent_in_site"]
        & table["open_in_site"]
        & (table["open_vs_parent"] <= criteria.competitive_margin)
    )
    closed_much_weaker = (
        table["closed_best_site_score"] - table["open_best_site_score"] >= criteria.release_margin
    )
    table["released"] = ~table["closed_in_site"] | closed_much_weaker
    table["le_parent"] = -table["parent_best_site_score"] / table["parent_heavy_atoms"]
    table["le_open"] = -table["open_best_site_score"] / table["open_heavy_atoms"]
    return table.reset_index(drop=True)


def add_core_rmsd(
    table: pd.DataFrame, run_dir: Path, in_site: float = IN_SITE_OVERLAP
) -> pd.DataFrame:
    """Add the core RMSD of each DASA's in-site poses to the parent's best in-site pose.

    ``open_core_rmsd`` and ``closed_core_rmsd`` are the best (smallest) over the form's in-site
    poses (both enantiomers for closed); NaN when the form has no pose in the site.
    """
    poses = {}
    for path in (run_dir / "jobs").glob("*.json"):
        result = read_json(path)
        if result and result["status"] == "done":
            for species_id in result["species_ids"]:
                poses[(species_id, result["target"])] = result

    def in_site_poses(species_id: str, target: str) -> list:
        result = poses.get((species_id, target))
        if result is None:
            return []
        loaded = read_poses(run_dir / result["poses_sdf"])
        return [p for p, o in zip(loaded, result["pose_site_overlap"], strict=True) if o >= in_site]

    table = table.copy()
    open_rmsd, closed_rmsd = [], []
    for row in table.itertuples():
        # The reference is the parent's best-scoring pose that is in the site. A parent with no
        # in-site pose has no reference, so there is nothing to measure against.
        reference = in_site_poses(f"{row.drug}__parent", row.target)
        if not reference:
            open_rmsd.append(np.nan)
            closed_rmsd.append(np.nan)
            continue
        top = reference[0]
        found = [
            core_rmsd(p, top) for p in in_site_poses(f"{row.drug}__open__{row.donor}", row.target)
        ]
        open_rmsd.append(min(found) if found else np.nan)
        found = [
            core_rmsd(p, top)
            for enantiomer in "ab"
            for p in in_site_poses(f"{row.drug}__closed__{row.donor}__{enantiomer}", row.target)
        ]
        closed_rmsd.append(min(found) if found else np.nan)
    table["open_core_rmsd"], table["closed_core_rmsd"] = open_rmsd, closed_rmsd
    return table


def verdict(row: pd.Series, criteria: Criteria = Criteria()) -> str:
    """A one-line reading of a row. Heuristic labels, not significance."""
    if not row["parent_in_site"]:
        reach = "open form does reach it" if row["open_in_site"] else "neither does the open form"
        return f"parent has no pose in the site, so no baseline ({reach})"
    if not row["open_in_site"]:
        return "open form never reaches the site"
    if not row["open_competitive"]:
        return f"open form is {row['open_vs_parent']:+.1f} kcal/mol weaker than the parent"
    same_mode = row.get("open_core_rmsd", np.nan) <= criteria.core_rmsd
    base = (
        "open form binds like the parent" if same_mode else "open form binds, in a different mode"
    )
    return base + (", closed form leaves" if row["released"] else ", closed form stays")
