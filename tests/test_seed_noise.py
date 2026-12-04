import numpy as np
import pandas as pd
import pytest

from photodrug.docking.seed_noise import gap_call, pooled_sd, score_spread, verdict_stability


def scores(rows):
    """A summary.collect-shaped table from (target, key, species, top1, site, n_site) tuples."""
    return pd.DataFrame(
        rows,
        columns=[
            "target", "molecule_key", "species_id", "top1_score", "best_site_score", "n_site_poses",
        ],
    )  # fmt: skip


def test_spread_is_the_sample_sd_of_each_score_over_the_seeds():
    by_seed = {
        1: scores([("COX2", "m1", "pbz", -9.0, -9.0, 5)]),
        2: scores([("COX2", "m1", "pbz", -9.4, -9.2, 4)]),
        3: scores([("COX2", "m1", "pbz", -9.2, -8.8, 6)]),
    }
    row = score_spread(by_seed).iloc[0]
    assert row["top1_sd"] == pytest.approx(np.std([-9.0, -9.4, -9.2], ddof=1))
    assert row["site_sd"] == pytest.approx(np.std([-9.0, -9.2, -8.8], ddof=1))
    assert (row["n_site_min"], row["n_site_max"]) == (4, 6)
    assert not row["in_site_flips"]
    assert row["molecule"] == "pbz"
    assert row["site_2"] == -9.2  # each seed's own score is kept


def test_only_dockings_present_under_every_seed_are_compared_and_shared_molecules_count_once():
    shared = [
        ("COX2", "m1", "antipyrine", -7.0, -7.0, 9),
        ("COX2", "m1", "propyphenazone", -7.0, -7.0, 9),
    ]
    by_seed = {
        1: scores([*shared, ("COX2", "m2", "x", -8.0, -8.0, 3)]),
        2: scores([*shared]),  # m2 was not re-docked
    }
    result = score_spread(by_seed)
    assert list(result["molecule_key"]) == ["m1"]  # one row although two species share it


def test_a_pose_in_the_site_under_one_seed_only_is_flagged_and_gives_no_in_site_sd():
    by_seed = {
        1: scores([("COX2", "m1", "closed", -7.0, np.nan, 0)]),
        2: scores([("COX2", "m1", "closed", -7.2, -6.9, 1)]),
    }
    row = score_spread(by_seed).iloc[0]
    assert row["in_site_flips"]
    assert np.isnan(row["site_sd"])  # no in-site score under seed 1
    assert row["top1_sd"] == pytest.approx(np.std([-7.0, -7.2], ddof=1))


def test_never_in_the_site_under_any_seed_is_not_a_flip():
    by_seed = {s: scores([("COX2", "m1", "closed", -7.0 - s / 10, np.nan, 0)]) for s in (1, 2, 3)}
    row = score_spread(by_seed).iloc[0]
    assert not row["in_site_flips"]
    assert (row["n_site_min"], row["n_site_max"]) == (0, 0)


def test_pooled_sd_is_the_root_mean_variance_and_skips_missing():
    assert pooled_sd(pd.Series([0.3, 0.4])) == pytest.approx(np.sqrt((0.09 + 0.16) / 2))
    assert pooled_sd(pd.Series([0.3, np.nan])) == pytest.approx(0.3)
    assert np.isnan(pooled_sd(pd.Series([np.nan])))


def test_gap_call_reads_the_gap_against_twice_the_pooled_spread():
    assert gap_call(-0.4, 0.3) == "tie"  # |gap| 0.4 < 0.6
    assert gap_call(-0.9, 0.3) == "open tighter"
    assert gap_call(0.9, 0.3) == "open weaker"
    assert gap_call(-0.6, 0.3) == "open tighter"  # exactly twice is not a tie
    assert gap_call(np.nan, 0.3) == "no baseline"
    assert gap_call(-0.4, np.nan) == "no baseline"


def retained(verdict, gap, core=0.8, closed_n=0):
    return pd.DataFrame(
        [
            {
                "drug": "phenylbutazone", "donor": "indoline", "target": "COX2",
                "verdict": verdict, "open_vs_parent": gap, "open_core_rmsd": core,
                "closed_n_site_poses": closed_n,
            }
        ]
    )  # fmt: skip


def test_verdict_stability_flags_a_verdict_that_changes_with_the_seed():
    same = {1: retained("binds like the parent", -0.4), 2: retained("binds like the parent", -0.6)}
    row = verdict_stability(same, pooled=0.3).iloc[0]
    assert row["stable"]
    assert row["gap_mean"] == pytest.approx(-0.5)
    assert row["gap_sd"] == pytest.approx(np.std([-0.4, -0.6], ddof=1))
    assert row["gap_call"] == "tie"

    changed = {
        1: retained("binds like the parent", -0.4),
        2: retained("binds, different mode", 0.2),
    }
    assert not verdict_stability(changed, pooled=0.3).iloc[0]["stable"]


def test_verdict_stability_is_empty_when_a_seed_has_no_complete_rows():
    assert verdict_stability({1: retained("v", -0.4), 2: pd.DataFrame()}).empty
