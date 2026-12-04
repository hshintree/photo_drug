"""Before / after structure figures for the pyrazolone drugs and their DASA photoswitches.

One row per drug: parent drug, C4-nor analog (only where the drug needs one), open DASA, closed
DASA. Drugs that cannot be turned into a DASA get their parent drawn and the reason written out,
instead of an invented "after" structure.
"""

from __future__ import annotations

import io
import textwrap
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.gridspec import GridSpec  # noqa: E402
from PIL import Image  # noqa: E402
from rdkit import Chem  # noqa: E402
from rdkit.Chem import rdCoordGen  # noqa: E402
from rdkit.Chem.Draw import rdMolDraw2D  # noqa: E402

from photodrug.chem import (  # noqa: E402
    DasaRoute,
    Role,
    Species,
    classify_dasa_compatibility,
    get_drug,
)

C4_COLOR = (1.0, 0.72, 0.25)  # orange: the pyrazolone C4, where the DASA chemistry happens
ARM_COLOR = (0.60, 0.78, 0.98)  # blue: atoms added by the photoswitch
IMG_SIZE = (560, 420)


def draw_species(species: Species, size: tuple[int, int] = IMG_SIZE) -> Image.Image:
    """Draw one species with C4 in orange and the DASA arm (if any) in blue."""
    mol = Chem.Mol(species.mol)
    rdCoordGen.AddCoords(mol)

    colors: dict[int, tuple[float, float, float]] = {i: ARM_COLOR for i in species.switch_atoms}
    if species.c4 is not None:
        colors[species.c4] = C4_COLOR
    bonds = [
        b.GetIdx()
        for b in mol.GetBonds()
        if b.GetBeginAtomIdx() in colors and b.GetEndAtomIdx() in colors
    ]
    bond_colors = {i: ARM_COLOR for i in bonds}

    drawer = rdMolDraw2D.MolDraw2DCairo(*size)
    opts = drawer.drawOptions()
    opts.bondLineWidth = 2
    opts.padding = 0.06
    opts.useBWAtomPalette()  # black atom labels; the highlight carries the colour
    drawer.DrawMolecule(
        mol,
        highlightAtoms=list(colors),
        highlightAtomColors=colors,
        highlightBonds=bonds,
        highlightBondColors=bond_colors,
    )
    drawer.FinishDrawing()
    return Image.open(io.BytesIO(drawer.GetDrawingText())).convert("RGB")


def _cell(ax, species: Species, caption: str) -> None:
    ax.imshow(draw_species(species))
    ax.set_title(caption, fontsize=10, pad=2)
    ax.axis("off")


def _text_cell(ax, text: str, *, width: int = 52, color: str = "#555555") -> None:
    ax.text(
        0.5, 0.5, textwrap.fill(text, width), ha="center", va="center", fontsize=10, color=color
    )
    ax.axis("off")


def _arrow(ax, label: str = "", *, back_label: str | None = None) -> None:
    """A right arrow with a label above; with ``back_label`` a left arrow below it too."""
    ax.set_xlim(0, 1)
    ax.set_ylim(0, 1)
    ax.axis("off")
    y = 0.58 if back_label else 0.5
    ax.annotate("", (0.96, y), (0.04, y), arrowprops={"arrowstyle": "-|>", "lw": 1.6, "color": "k"})
    ax.text(0.5, y + 0.06, label, ha="center", va="bottom", fontsize=8.5)
    if back_label:
        ax.annotate("", (0.04, 0.34), (0.96, 0.34), arrowprops={"arrowstyle": "-|>", "lw": 1.6})
        ax.text(0.5, 0.28, back_label, ha="center", va="top", fontsize=8.5)


def draw_overview(panel: list[Species], donor: str, path: Path) -> None:
    """Write the before/after figure for every drug in ``panel`` using one donor amine."""
    drugs = list(dict.fromkeys(s.drug for s in panel))
    n_rows = len(drugs)

    fig = plt.figure(figsize=(19, 3.05 * n_rows + 1.6), facecolor="white")
    gs = GridSpec(
        n_rows + 1,
        7,
        figure=fig,
        width_ratios=[3, 1.35, 3, 1.35, 3, 1.5, 3],
        height_ratios=[0.28] + [3] * n_rows,
        hspace=0.28,
        wspace=0.02,
        left=0.01,
        right=0.99,
        top=0.93,
        bottom=0.05,
    )
    for col, title in (
        (0, "Before: parent drug"),
        (2, "C4-nor analog"),
        (4, "After: DASA, open"),
        (6, "After light: DASA, closed"),
    ):
        ax = fig.add_subplot(gs[0, col])
        ax.text(0.5, 0.3, title, ha="center", va="center", fontsize=12, weight="bold")
        ax.axis("off")

    switch_label = f"+ furfural, + {donor}\n(− H₂O)"
    photo_up, photo_back = "visible light", "dark / heat"
    for row, drug in enumerate(drugs, start=1):
        members = [s for s in panel if s.drug == drug]
        parent = next(s for s in members if s.role is Role.PARENT)
        reduced = next((s for s in members if s.role is Role.REDUCED), None)
        nor = next((s for s in members if s.role is Role.NOR_ANALOG), None)
        open_form = next((s for s in members if s.role is Role.OPEN and s.donor == donor), None)
        closed = next(
            (
                s
                for s in members
                if s.role is Role.CLOSED and s.donor == donor and s.enantiomer == "a"
            ),
            None,
        )
        drug_note = {
            DasaRoute.DIRECT: "C4 is CH₂",
            DasaRoute.SINGLE_H: "C4 carries one substituent",
            DasaRoute.BLOCKED: "C4 blocked",
        }[parent.route]
        _cell(fig.add_subplot(gs[row, 0]), parent, f"{drug}  ({drug_note})")

        if open_form is None:
            reason = classify_dasa_compatibility(drug, get_drug(drug).smiles).reason
            _text_cell(
                fig.add_subplot(gs[row, 1:]),
                f"No photoswitch can be built on {drug}.\n\n{reason}",
                width=75,
                color="#a33",
            )
            continue

        if reduced is not None and nor is None:
            # Blocked drug made dasafiable by C3=C4 saturation → DIRECT route.
            # col 2 shows the reduced (now active-methylene) form.
            _arrow(fig.add_subplot(gs[row, 1]), "reduce C3=C4")
            _cell(fig.add_subplot(gs[row, 2]), reduced, f"{drug}  (C3=C4 sat.)")
            _arrow(fig.add_subplot(gs[row, 3]), switch_label)
        elif reduced is not None and nor is not None:
            # Blocked drug reduced to SINGLE_H → still needs a nor analog.
            # Combine the two preparative steps into one arrow to save columns.
            _arrow(fig.add_subplot(gs[row, 1]), "reduce C3=C4\n→ C4-nor analog")
            _cell(fig.add_subplot(gs[row, 2]), nor, f"{drug}  nor analog\n(of sat. form)")
            _arrow(fig.add_subplot(gs[row, 3]), switch_label)
        elif nor is not None:
            _arrow(fig.add_subplot(gs[row, 1]), "replace the C4\nsubstituent with H")
            _cell(fig.add_subplot(gs[row, 2]), nor, f"{drug} C4-nor analog")
            _arrow(fig.add_subplot(gs[row, 3]), switch_label)
        else:
            _arrow(fig.add_subplot(gs[row, 1:4]), switch_label)
        _cell(fig.add_subplot(gs[row, 4]), open_form, f"open DASA ({donor} donor)")
        _arrow(fig.add_subplot(gs[row, 5]), photo_up, back_label=photo_back)
        _cell(fig.add_subplot(gs[row, 6]), closed, "closed DASA (zwitterion, one enantiomer)")

    fig.suptitle(
        "Pyrazolone drugs before and after photoswitchification",
        fontsize=15,
        weight="bold",
        y=0.985,
    )
    fig.text(
        0.5,
        0.012,
        "Orange: pyrazolone C4, the position the DASA chemistry needs.  Blue: atoms the switch "
        "adds.  Computational models, not drawn from crystal structures.",
        ha="center",
        fontsize=9.5,
        color="#444",
    )
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=150, facecolor="white")
    plt.close(fig)
