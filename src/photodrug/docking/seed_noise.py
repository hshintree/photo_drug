"""How far a docking result moves when only the search seed changes.

Vina's search is stochastic, so one seed gives one draw. The same ligand, receptor and settings
re-docked with other seeds show how much of a difference between two scores could be chance. This
measures that search noise only; it says nothing about whether the scoring function is right.

Inputs are ``summary.collect`` tables and ``analysis.retention`` tables, one per seed. Only the
dockings (or drug/donor/site rows) present under every seed are compared.
"""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np
import pandas as pd

KEYS = ["target", "molecule_key"]
TIE_FACTOR = (
    2.0  # a gap smaller than this many pooled spreads is called a tie (set before the data)
)


def _sd(values: list[float]) -> float:
    """Sample standard deviation, NaN if any value is missing (a seed with no in-site pose)."""
    array = np.asarray(values, dtype=float)
    return float(np.std(array, ddof=1)) if np.isfinite(array).all() else float("nan")


def score_spread(scores_by_seed: Mapping[int, pd.DataFrame]) -> pd.DataFrame:
    """One row per docking found under every seed: its scores under each seed, and their spread.

    ``top1`` is the best pose anywhere in the box, ``site`` the best pose in the site (NaN if no
    pose is). ``in_site_flips`` is True when some seeds find an in-site pose and others do not, the
    case where a "no pose in the site" statement is not stable. Shared molecules appear once.
    """
    seeds = sorted(scores_by_seed)
    wide = {seed: scores_by_seed[seed].drop_duplicates(KEYS).set_index(KEYS) for seed in seeds}
    common = sorted(set.intersection(*(set(table.index) for table in wide.values())))
    rows = []
    for key in common:
        cells = {seed: wide[seed].loc[key] for seed in seeds}
        n_site = [int(cells[s]["n_site_poses"]) for s in seeds]
        row = {"target": key[0], "molecule_key": key[1], "molecule": cells[seeds[0]]["species_id"]}
        for seed in seeds:
            row[f"top1_{seed}"] = cells[seed]["top1_score"]
            row[f"site_{seed}"] = cells[seed]["best_site_score"]
            row[f"n_site_{seed}"] = n_site[seeds.index(seed)]
        row["top1_sd"] = _sd([cells[s]["top1_score"] for s in seeds])
        row["site_sd"] = _sd([cells[s]["best_site_score"] for s in seeds])
        row["n_site_min"], row["n_site_max"] = min(n_site), max(n_site)
        row["in_site_flips"] = (min(n_site) == 0) != (max(n_site) == 0)
        rows.append(row)
    return pd.DataFrame(rows)


def pooled_sd(sds: pd.Series) -> float:
    """Pooled standard deviation of groups with equal numbers of seeds (root mean variance)."""
    values = sds.dropna().to_numpy(dtype=float)
    return float(np.sqrt(np.mean(values**2))) if len(values) else float("nan")


def gap_call(gap: float, pooled: float, factor: float = TIE_FACTOR) -> str:
    """Read an open-minus-parent score gap against the noise (negative gap = open scores better)."""
    if not (np.isfinite(gap) and np.isfinite(pooled)):
        return "no baseline"
    if abs(gap) < factor * pooled:
        return "tie"
    return "open tighter" if gap < 0 else "open weaker"


def verdict_stability(
    retention_by_seed: Mapping[int, pd.DataFrame], pooled: float = float("nan")
) -> pd.DataFrame:
    """One row per (drug, donor, site) under every seed: verdict, gap and core distance by seed.

    ``stable`` is True when every seed gives the same verdict text. ``gap`` is open minus parent in
    the site; ``gap_call`` reads the mean gap against the pooled spread (``pooled``).
    """
    seeds = sorted(retention_by_seed)
    keys = ["drug", "donor", "target"]
    tables = {s: retention_by_seed[s].set_index(keys) for s in seeds if len(retention_by_seed[s])}
    if len(tables) < len(seeds):
        return pd.DataFrame()
    common = sorted(set.intersection(*(set(t.index) for t in tables.values())))
    rows = []
    for key in common:
        cells = {s: tables[s].loc[key] for s in seeds}
        gaps = [cells[s]["open_vs_parent"] for s in seeds]
        cores = [cells[s]["open_core_rmsd"] for s in seeds]
        verdicts = [cells[s]["verdict"] for s in seeds]
        row = dict(zip(keys, key, strict=True))
        for s in seeds:
            row[f"verdict_{s}"] = cells[s]["verdict"]
            row[f"gap_{s}"] = cells[s]["open_vs_parent"]
            row[f"closed_n_site_{s}"] = int(cells[s]["closed_n_site_poses"])
        row["stable"] = len(set(verdicts)) == 1
        row["gap_mean"] = float(np.mean(gaps)) if np.isfinite(gaps).all() else float("nan")
        row["gap_sd"] = _sd(gaps)
        row["core_sd"] = _sd(cores)
        row["gap_call"] = gap_call(row["gap_mean"], pooled)
        rows.append(row)
    return pd.DataFrame(rows)
