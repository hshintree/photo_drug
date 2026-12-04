import numpy as np
import pandas as pd
import pytest
from PIL import Image

from photodrug.chem import DONORS, PYRAZOLONE_DRUGS, build_panel
from photodrug.docking.analysis import retention
from photodrug.docking.jobs import read_json
from photodrug.docking.plans import load_drug_sites
from photodrug.viz.results import (
    FIGURES,
    Results,
    _molecule_rows,
    load_results,
    make_all,
    mode_scatter,
)
from tests.paths import ROOT
from tests.test_analysis import DRUG_SITES, scores_for

RUN = ROOT / "results" / "docking" / "stage5"


def synthetic_results() -> Results:
    rows = scores_for("phenylbutazone", "3LN1", -9.0, (-9.5, 3), (None, 0), (None, 0))
    rows += scores_for(
        "phenylbutazone", "1EQG", -6.6, (-7.5, 5), (None, 0), (None, 0), parent_site=False
    )
    scores = pd.DataFrame(rows)
    scores["role"] = scores["role"].replace({"nor_analog": "nor_analog"})
    table = retention(scores, DrugSitesAllowing1EQG())
    table["open_core_rmsd"] = np.where(table["open_in_site"], 0.8, np.nan)
    table["closed_core_rmsd"] = np.nan
    redock = pd.DataFrame(
        {
            "pdb_id": ["3LN1", "1EQG"], "ligand": ["CEL", "IBP"], "top1_rmsd": [0.5, 6.1],
            "best_rmsd": [0.5, 1.4], "rank_of_best_rmsd": [1, 3],
        }
    )  # fmt: skip
    return Results(
        scores, table, redock,
        {"3LN1": "COX-2", "1EQG": "COX-1"}, {"3LN1": ("CEL", -12.3), "1EQG": ("IBP", -7.3)},
    )  # fmt: skip


def DrugSitesAllowing1EQG():
    from photodrug.docking.plans import DrugSites

    return DrugSites(
        {"phenylbutazone": ("3LN1", "1EQG"), "edaravone": ()}, DRUG_SITES.literature_targets
    )


def test_every_figure_renders_and_writes_its_table_twin(tmp_path):
    paths = make_all(synthetic_results(), tmp_path)
    assert set(paths) == set(FIGURES)
    for path in paths.values():
        with Image.open(path) as image:
            assert image.width > 500 and image.height > 300
        twin = pd.read_csv(path.with_suffix(".csv"))
        assert len(twin) > 0, path.name


def test_the_mode_figure_says_which_rows_it_left_out_and_why(tmp_path):
    # phenylbutazone in COX-1 has no in-site parent, so it has no baseline and is not plotted.
    res = synthetic_results()
    path = mode_scatter(res, tmp_path / "mode.png")
    plotted = pd.read_csv(path.with_suffix(".csv"))
    assert set(plotted["target"]) == {"3LN1"}
    assert not res.table.loc[res.table["target"] == "1EQG", "parent_in_site"].any()


def test_molecule_rows_group_by_family_and_order_forms():
    frame = pd.DataFrame(
        scores_for("phenylbutazone", "3LN1", -9.0, (-9.5, 3), (-8.0, 1), (-8.5, 1))
    )
    frame["donor"] = frame["donor"].replace({"dea": "diethylamine"})  # the real donor name
    labels = list(_molecule_rows(frame)["label"])
    assert labels[0] == "phenylbutazone (parent)"
    assert labels[1] == "phenylbutazone nor analog"
    assert labels[2].startswith("PBZ-nor DASA open")
    assert "closed a" in labels[3] and "DEA" in labels[3]
    assert labels.index(next(x for x in labels if "closed a" in x)) < labels.index(
        next(x for x in labels if "closed b" in x)
    )


def test_a_shared_molecule_is_one_row_with_the_family_label():
    # The same molecule under two drugs of the saturated-antipyrine family is one heatmap row.
    rows = scores_for("antipyrine", "3LN1", -7.4, (-7.0, 2), (-6.7, 2), (-6.0, 0))
    shared = pd.DataFrame(rows)
    other = shared[shared["role"] == "open"].copy()
    other["drug"] = "propyphenazone"
    combined = pd.concat([shared, other], ignore_index=True)
    open_rows = _molecule_rows(combined)
    assert (open_rows["family"] == "sat-AP").all()
    assert open_rows["molecule_key"].is_unique


def test_basis_must_be_known():
    with pytest.raises(ValueError, match="basis"):
        load_results(RUN, [], DRUG_SITES, pd.DataFrame(), {}, {}, basis="everything")


@pytest.mark.skipif(not (RUN / "config.json").exists(), reason="docking run not present")
def test_real_run_brief_basis_keeps_only_the_briefs_pairs():
    plan = read_json(RUN / "config.json")
    finished = len(list((RUN / "jobs").glob("*.json")))
    if finished < len(plan["jobs"]) or len(plan["jobs"]) < 97:
        pytest.skip("run not finished")
    panel = build_panel(PYRAZOLONE_DRUGS, DONORS.values())
    drug_sites = load_drug_sites(ROOT / "configs" / "drug_targets.yaml")
    redock = pd.read_csv(ROOT / "results" / "redocking" / "redocking.csv")
    res = load_results(RUN, panel, drug_sites, redock, {}, {}, basis="brief")
    assert set(res.scores["target"]) == {"3LN1", "1EQG", "1OG5"}
    assert (res.table["basis"] == "brief target").all()
    assert len(res.table) == 22  # COX-2 10 + COX-1 10 + CYP2C9 2 (drug x donor rows)
    assert not res.scores["drug"].isin(["edaravone", "eltrombopag"]).any()
