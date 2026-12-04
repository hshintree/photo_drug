import pytest

pytest.importorskip("matplotlib")

from PIL import Image  # noqa: E402

from photodrug.chem import DONORS, PYRAZOLONE_DRUGS, Role, build_panel  # noqa: E402
from photodrug.viz import draw_overview, draw_species  # noqa: E402

SUBSET = [d for d in PYRAZOLONE_DRUGS if d.name in {"edaravone", "antipyrine", "phenylbutazone"}]


@pytest.fixture(scope="module")
def panel():
    return build_panel(SUBSET, DONORS.values())


def test_draw_species_returns_a_non_blank_image_of_the_requested_size(panel):
    for species in panel:
        img = draw_species(species, size=(300, 240))
        assert img.size == (300, 240)
        low, high = img.convert("L").getextrema()
        assert low < high  # not a single flat colour


def test_overview_is_written_for_each_donor(panel, tmp_path):
    for donor in DONORS:
        path = tmp_path / f"{donor}.png"
        draw_overview(panel, donor, path)
        with Image.open(path) as img:
            assert img.width > 1000 and img.height > 1000


def test_overview_exercises_the_reduced_scaffold_row(panel):
    # Antipyrine is blocked but becomes switchable after C3=C4 saturation, so its row has a
    # reduced-parent step in front of the open and closed forms.
    roles = {s.role for s in panel if s.drug == "antipyrine"}
    assert {Role.PARENT, Role.REDUCED, Role.OPEN, Role.CLOSED} <= roles
