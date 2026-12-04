"""Figures for the docking results: what the DASAs do in each protein, and how far to trust it.

Five figures, one question each (see ``FIGURES``). Colours come from the validated reference palette
(blue, orange, aqua; neutral gray for the reference): ``scripts``-free, the same hex values as
``dataviz`` ``palette.md``. Scores are shown as *binding strength* = -(Vina score) so that tighter
is to the right; the axis says so. Every figure writes a CSV of exactly the data it plots beside the
PNG, which is the table view of the figure.

Hollow markers mean "this form's best pose is NOT in the site"; the number plotted is then its best
pose anywhere in the box, shown so it is clear it still scores, just somewhere else.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

from photodrug.docking.analysis import Criteria, add_core_rmsd, retention  # noqa: E402
from photodrug.docking.jobs import DEFAULT_TARGET_ORDER  # noqa: E402
from photodrug.docking.plans import DrugSites  # noqa: E402
from photodrug.docking.summary import collect  # noqa: E402

# --- palette (reference instance of the dataviz skill; light surface) -------------------------
SURFACE, INK, INK2, MUTED = "#fcfcfb", "#0b0b0b", "#52514e", "#898781"
GRID, AXIS = "#e1e0d9", "#c3c2b7"
BLUE, ORANGE, AQUA = "#2a78d6", "#eb6834", "#1baf7a"  # categorical slots 1-3
SEQ = ["#e9f1fc", "#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"]  # one hue, light -> dark
PROTEIN_COLOUR = {"3LN1": BLUE, "1EQG": ORANGE, "1OG5": AQUA}  # only three: an all-pairs form
DONOR_SHORT = {"diethylamine": "DEA", "indoline": "IND"}
FAMILY = {
    "phenylbutazone": "PBZ-nor", "oxyphenbutazone": "OXY-nor", "antipyrine": "sat-AP",
    "aminophenazone": "sat-AP", "propyphenazone": "sat-AP", "metamizole": "sat-AP",
    "edaravone": "EDA", "eltrombopag": "ELT",
}  # fmt: skip
FAMILY_ORDER = ["PBZ-nor", "OXY-nor", "sat-AP", "EDA", "ELT"]
FIGURES = {
    "retention": "Does each DASA score near its parent drug, in the drug's own protein?",
    "mode": "Is it the same score and the same binding mode as the parent?",
    "pose_map": "Where do the poses go: in the site, or elsewhere in the box?",
    "size": "Is the score just a matter of size?",
    "controls": "Can the engine place a known ligand in each protein?",
}


def style() -> None:
    plt.rcParams.update(
        {
            "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE,
            "font.family": "sans-serif",
            "font.sans-serif": ["Helvetica Neue", "Arial", "DejaVu Sans"],
            "text.color": INK, "axes.labelcolor": INK2, "xtick.color": MUTED, "ytick.color": INK2,
            "axes.edgecolor": AXIS, "axes.linewidth": 0.8, "axes.spines.top": False,
            "axes.spines.right": False, "axes.grid": True, "grid.color": GRID,
            "grid.linewidth": 0.6, "axes.axisbelow": True, "xtick.labelsize": 9,
            "ytick.labelsize": 9, "axes.labelsize": 9.5, "legend.frameon": False,
        }
    )  # fmt: skip


@dataclass
class Results:
    scores: pd.DataFrame  # species x protein rows for the plan's pairs
    table: pd.DataFrame  # open / closed / parent per drug, donor, protein, with core RMSD
    redock: pd.DataFrame
    labels: dict[str, str]  # PDB id -> protein name
    natives: dict[str, tuple[str, float]]  # PDB id -> (native ligand, crystal-pose score)


def load_results(
    run_dir: Path,
    panel: list,
    drug_sites: DrugSites,
    redock: pd.DataFrame,
    labels: dict[str, str],
    natives: dict[str, tuple[str, float]],
    basis: str = "brief",
    criteria: Criteria | None = None,
) -> Results:
    """Finished jobs of a run, restricted to the plan's (drug, protein) pairs for the chosen basis.

    ``basis``: ``brief`` keeps only the brief's targets; ``all`` adds the literature-guess sites.
    """
    if basis not in ("brief", "all"):
        raise ValueError("basis must be 'brief' or 'all'")
    scores = collect(run_dir, panel)

    def planned(drug: str, target: str) -> bool:
        own = target in drug_sites.own_targets.get(drug, ())
        return own or (basis == "all" and target in drug_sites.literature_targets.get(drug, {}))

    scores = scores[[planned(d, t) for d, t in zip(scores["drug"], scores["target"], strict=True)]]
    table = retention(collect(run_dir, panel), drug_sites, criteria or Criteria())
    if basis == "brief" and not table.empty:
        table = table[table["basis"] == "brief target"]
    table = add_core_rmsd(table.reset_index(drop=True), run_dir) if not table.empty else table
    return Results(scores.reset_index(drop=True), table, redock, labels, natives)


def _targets_present(res: Results) -> list[str]:
    seen = set(res.scores["target"]) if len(res.scores) else set()
    return [t for t in DEFAULT_TARGET_ORDER if t in seen]


def _save(fig, path: Path, data: pd.DataFrame) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path, dpi=200)
    plt.close(fig)
    data.to_csv(path.with_suffix(".csv"), index=False)  # the table view of the figure
    return path


def _title(ax, text: str) -> None:
    ax.set_title(text, loc="left", fontsize=10.5, fontweight="bold", color=INK, pad=8)


def _marker(ax, x, y, colour, shape, filled, size=7.5, zorder=3):
    """One data mark: filled when the pose is in the site, hollow when it is elsewhere."""
    ax.plot(
        [x], [y], shape, ms=size, zorder=zorder, color=colour,
        markerfacecolor=colour if filled else SURFACE, markeredgecolor=colour if filled else colour,
        markeredgewidth=1.6 if not filled else 1.4,
    )  # fmt: skip


# --- 1. retention: parent / open / closed on one rail per drug and donor -------------------------


def retention_dumbbell(res: Results, path: Path) -> Path:
    """One panel per protein. Each row is a drug and donor: parent, open DASA and closed DASA."""
    table, targets = res.table, [t for t in _targets_present(res) if t in set(res.table["target"])]
    rows = {t: table[table["target"] == t].sort_values(["drug", "donor"]) for t in targets}
    heights = [max(len(rows[t]), 2) for t in targets]
    fig, axes = plt.subplots(
        len(targets), 1, sharex=True, squeeze=False,
        figsize=(10.5, 1.9 + 0.33 * sum(heights) + 0.55 * len(targets)),
        gridspec_kw={"height_ratios": heights},
    )  # fmt: skip
    axes = axes[:, 0]
    plotted = []
    for ax, target in zip(axes, targets, strict=True):
        sub = rows[target].reset_index(drop=True)
        ypos = np.arange(len(sub))[::-1]
        for y, r in zip(ypos, sub.itertuples(), strict=True):
            parent = -(r.parent_best_site_score if r.parent_in_site else r.parent_top1_score)
            opened = -(r.open_best_site_score if r.open_in_site else r.open_top1_score)
            closed = -(r.closed_best_site_score if r.closed_in_site else r.closed_top1_score)
            ax.plot([min(parent, opened, closed), max(parent, opened, closed)], [y, y],
                    color=AXIS, lw=1.2, zorder=1, solid_capstyle="round")  # fmt: skip
            _marker(ax, parent, y, MUTED, "D", r.parent_in_site, size=6.5)
            _marker(ax, closed, y, ORANGE, "o", r.closed_in_site)
            _marker(ax, opened, y, BLUE, "o", r.open_in_site, zorder=4)
            plotted.append(
                {"protein": target, "drug": r.drug, "donor": r.donor, "parent": -parent,
                 "parent_in_site": r.parent_in_site, "open": -opened,
                 "open_in_site": r.open_in_site,
                 "closed": -closed, "closed_in_site": r.closed_in_site}
            )  # fmt: skip
        shared = {d for d in sub["drug"] if FAMILY.get(d) == "sat-AP"}
        ax.set_yticks(ypos)
        ax.set_yticklabels(
            [f"{d} · {DONOR_SHORT.get(o, o)}{' †' if d in shared else ''}"
             for d, o in zip(sub["drug"], sub["donor"], strict=True)]
        )  # fmt: skip
        ax.set_ylim(-0.7, len(sub) - 0.3)
        ax.grid(axis="y", visible=False)
        native = res.natives.get(target)
        if native:
            ax.axvline(-native[1], color=MUTED, lw=0.9, zorder=0)
            ax.text(-native[1], len(sub) - 0.35, f" {native[0]} crystal pose", fontsize=7.5,
                    color=MUTED, va="bottom", ha="left")  # fmt: skip
        _title(ax, f"{res.labels.get(target, target)} ({target})")
    axes[-1].set_xlabel(
        "predicted binding strength = −(Vina score), kcal/mol  (tighter to the right)"
    )
    handles = [
        Line2D([], [], marker="D", ls="", color=MUTED, ms=6.5, label="parent drug"),
        Line2D([], [], marker="o", ls="", color=BLUE, ms=7.5, label="open DASA"),
        Line2D([], [], marker="o", ls="", color=ORANGE, ms=7.5, label="closed DASA (better one)"),
        Line2D([], [], marker="o", ls="", color=INK2, markerfacecolor=SURFACE, ms=7.5,
               markeredgewidth=1.6, label="hollow: best pose is outside the site"),
    ]  # fmt: skip
    fig.legend(handles=handles, loc="upper center", ncol=4, fontsize=8.5, bbox_to_anchor=(0.5, 1.0))
    fig.text(0.01, 0.005, "† the saturated-antipyrine DASA, shared by antipyrine, propyphenazone, "
             "metamizole and aminophenazone; it stands for the scaffold, not for those drugs.",
             fontsize=7.5, color=MUTED, ha="left", va="bottom")  # fmt: skip
    fig.tight_layout(rect=(0, 0.03, 1, 0.955))
    return _save(fig, path, pd.DataFrame(plotted))


# --- 2. binding mode vs score ---------------------------------------------------------------------


def mode_scatter(res: Results, path: Path, criteria: Criteria | None = None) -> Path:
    """Open DASAs only: score gap to the parent against the ring core's distance from its."""
    criteria = criteria or Criteria()
    t = res.table
    skipped = t[~t["parent_in_site"]]
    keep = t[t["parent_in_site"] & t["open_in_site"] & t["open_core_rmsd"].notna()]
    keep = keep[keep["target"].isin(PROTEIN_COLOUR)]
    fig, ax = plt.subplots(figsize=(8.6, 6.2))
    xmin = min(-1.6, keep["open_vs_parent"].min() - 0.4) if len(keep) else -1.6
    xmax = max(3.2, keep["open_vs_parent"].max() + 0.4) if len(keep) else 3.2
    ymax = max(5.0, keep["open_core_rmsd"].max() + 0.5) if len(keep) else 5.0
    ax.add_patch(Rectangle((xmin, 0), criteria.competitive_margin - xmin, criteria.core_rmsd,
                           facecolor=SEQ[1], alpha=0.55, edgecolor="none", zorder=0))  # fmt: skip
    ax.axvline(criteria.competitive_margin, color=AXIS, lw=1)
    ax.axhline(criteria.core_rmsd, color=AXIS, lw=1)
    ax.text(xmin + 0.05, criteria.core_rmsd - 0.12, "same pocket, mode and score as the parent",
            fontsize=8.5, color=BLUE, va="top", ha="left", fontweight="bold")  # fmt: skip
    labelled = set()
    for r in keep.itertuples():
        shape = "o" if r.donor == "diethylamine" else "s"
        ax.plot([r.open_vs_parent], [r.open_core_rmsd], shape, ms=9, color=PROTEIN_COLOUR[r.target],
                markeredgecolor=SURFACE, markeredgewidth=1.5, zorder=3)  # fmt: skip
        key = (FAMILY.get(r.drug), r.target, r.donor)
        inside = (
            r.open_vs_parent <= criteria.competitive_margin
            and r.open_core_rmsd <= criteria.core_rmsd
        )
        if inside and key not in labelled:
            labelled.add(key)
            ax.annotate(FAMILY.get(r.drug, r.drug), (r.open_vs_parent, r.open_core_rmsd),
                        xytext=(7, 6), textcoords="offset points", fontsize=8,
                        color=INK2)  # fmt: skip
    ax.set_xlim(xmin, xmax)
    ax.set_ylim(0, ymax)
    ax.set_xlabel(
        "open DASA minus parent, in-site Vina score (kcal/mol)\n"
        "negative: the DASA scores better than the parent"
    )
    ax.set_ylabel("distance of the ring core from the parent's core (Å)\nlower: same binding mode")
    _title(ax, FIGURES["mode"])
    handles = [Line2D([], [], marker="o", ls="", color=c, ms=8, label=res.labels.get(p, p))
               for p, c in PROTEIN_COLOUR.items() if p in set(keep["target"])]  # fmt: skip
    handles += [
        Line2D([], [], marker="o", ls="", color=INK2, ms=8, label="diethylamine donor"),
        Line2D([], [], marker="s", ls="", color=INK2, ms=8, label="indoline donor"),
    ]
    ax.legend(
        handles=handles, loc="upper right", fontsize=8.5, title="protein, donor", title_fontsize=8.5
    )
    if len(skipped):
        names = sorted(
            {
                f"{d} in {res.labels.get(x, x)}"
                for d, x in zip(skipped["drug"], skipped["target"], strict=True)
            }
        )
        fig.text(
            0.01,
            0.005,
            "Not plotted (the parent drug itself has no pose in the site, so no baseline): "
            + ", ".join(names)
            + ".",
            fontsize=7.5,
            color=MUTED,
            ha="left",
            va="bottom",
        )
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    cols = ["drug", "donor", "target", "open_vs_parent", "open_core_rmsd", "open_n_site_poses"]
    return _save(fig, path, keep[cols])


# --- 3. where the poses go --------------------------------------------------------------------


def _molecule_rows(scores: pd.DataFrame) -> pd.DataFrame:
    """One row per distinct molecule with a readable label and a sort key (family, then form)."""
    form_rank = {"parent": 0, "reduced_parent": 1, "nor_analog": 2}
    out = []
    for key, grp in scores.groupby("molecule_key", sort=False):
        first = grp.iloc[0]
        drugs = sorted(set(grp["drug"]))
        family = FAMILY.get(drugs[0], drugs[0])
        donor = DONOR_SHORT.get(first["donor"], first["donor"])
        if first["role"] == "parent":
            label, order = f"{first['drug']} (parent)", form_rank["parent"]
        elif first["role"] in ("reduced_parent", "nor_analog"):
            who = family if len(drugs) > 1 else first["drug"]
            label = f"{who} {'reduced' if first['role'] == 'reduced_parent' else 'nor analog'}"
            order = form_rank[first["role"]]
        else:
            enantiomer = f" {first['enantiomer']}" if first["role"] == "closed" else ""
            label = f"{family} DASA {first['role']}{enantiomer} · {donor}"
            base = 3 if first["donor"] == "diethylamine" else 6
            order = base + (0 if first["role"] == "open" else 1 + (first["enantiomer"] == "b"))
        out.append({"molecule_key": key, "label": label, "family": family, "order": order,
                    "drug_for_sort": drugs[0]})  # fmt: skip
    rows = pd.DataFrame(out)
    rows["family_rank"] = rows["family"].map(
        lambda f: FAMILY_ORDER.index(f) if f in FAMILY_ORDER else 99
    )
    return rows.sort_values(["family_rank", "order", "drug_for_sort"]).reset_index(drop=True)


def pose_map(res: Results, path: Path) -> Path:
    """Heatmap: how many of the 9 docked poses sit in the site, per molecule and protein."""
    scores = res.scores
    targets = _targets_present(res)
    rows = _molecule_rows(scores)
    grid = np.full((len(rows), len(targets)), np.nan)
    for i, key in enumerate(rows["molecule_key"]):
        for j, target in enumerate(targets):
            hit = scores[(scores["molecule_key"] == key) & (scores["target"] == target)]
            if len(hit):
                grid[i, j] = hit["n_site_poses"].iloc[0]
    fig, ax = plt.subplots(figsize=(1.4 + 1.25 * len(targets) + 4.2, 1.6 + 0.27 * len(rows)))
    cmap = LinearSegmentedColormap.from_list("seq", SEQ).with_extremes(bad=SURFACE)
    ax.imshow(np.ma.masked_invalid(grid), cmap=cmap, vmin=0, vmax=9, aspect="auto")
    ax.set_xticks(range(len(targets)))
    ax.set_xticklabels([f"{res.labels.get(t, t)}\n{t}" for t in targets], fontsize=9)
    ax.xaxis.tick_top()
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows["label"], fontsize=8)
    ax.grid(False)
    ax.set_xticks(np.arange(-0.5, len(targets)), minor=True)
    ax.set_yticks(np.arange(-0.5, len(rows)), minor=True)
    ax.grid(which="minor", color=SURFACE, linewidth=2)
    ax.tick_params(which="both", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for i in range(len(rows)):
        for j in range(len(targets)):
            if np.isnan(grid[i, j]):
                ax.text(j, i, "–", ha="center", va="center", fontsize=8, color=MUTED)
            else:
                dark = grid[i, j] >= 5
                ax.text(j, i, f"{int(grid[i, j])}", ha="center", va="center", fontsize=8,
                        color="#ffffff" if dark else INK2)  # fmt: skip
    prev = None
    for i, family in enumerate(rows["family"]):  # a thin rule between scaffold families
        if prev is not None and family != prev:
            ax.axhline(i - 0.5, color=AXIS, lw=1.2)
        prev = family
    _title(ax, FIGURES["pose_map"])
    ax.set_title(FIGURES["pose_map"], loc="left", fontsize=10.5, fontweight="bold", pad=34)
    fig.text(0.01, 0.005, "number of the 9 docked poses covering at least half of the native "
             "footprint; – = not docked in that protein. 0 means no pose in the site.",
             fontsize=7.5, color=MUTED, ha="left", va="bottom")  # fmt: skip
    fig.tight_layout(rect=(0, 0.02, 1, 1))
    table = pd.DataFrame(grid, columns=targets)
    table.insert(0, "molecule", rows["label"])
    return _save(fig, path, table)


# --- 4. size ----------------------------------------------------------------------------------


def size_scatter(res: Results, path: Path) -> Path:
    """Score against heavy-atom count per protein, with ligand-efficiency guide lines."""
    scores = res.scores.drop_duplicates(["molecule_key", "target"])
    targets = _targets_present(res)
    fig, axes = plt.subplots(1, len(targets), sharey=True, squeeze=False,
                             figsize=(3.9 * len(targets) + 0.6, 4.6))  # fmt: skip
    plotted = []
    for ax, target in zip(axes[0], targets, strict=True):
        sub = scores[scores["target"] == target]
        xs = np.array([8, 40])
        for le, label in ((0.4, "0.40"), (0.3, "0.30")):
            ax.plot(xs, le * xs, color=AXIS, lw=1, zorder=1)
            ax.text(xs[1] - 0.3, le * xs[1], f"efficiency {label} ", fontsize=7.5, color=MUTED,
                    ha="right", va="bottom")  # fmt: skip
        for r in sub.itertuples():
            in_site = r.n_site_poses >= 1
            value = -(r.best_site_score if in_site else r.top1_score)
            colour = BLUE if r.role == "open" else ORANGE if r.role == "closed" else MUTED
            _marker(ax, r.heavy_atoms, value, colour, "o", in_site, size=6.5)
            plotted.append({"protein": target, "molecule": r.species_id, "role": r.role,
                            "heavy_atoms": r.heavy_atoms, "strength": value,
                            "in_site": in_site})  # fmt: skip
        ax.set_xlim(10, 38)
        ax.set_xlabel("heavy atoms")
        _title(ax, f"{res.labels.get(target, target)}")
    axes[0][0].set_ylabel("predicted binding strength = −(Vina score), kcal/mol")
    handles = [
        Line2D([], [], marker="o", ls="", color=MUTED, ms=7, label="parent drugs and analogs"),
        Line2D([], [], marker="o", ls="", color=BLUE, ms=7, label="open DASA"),
        Line2D([], [], marker="o", ls="", color=ORANGE, ms=7, label="closed DASA"),
        Line2D([], [], marker="o", ls="", color=INK2, markerfacecolor=SURFACE, ms=7,
               markeredgewidth=1.6, label="hollow: best pose outside the site"),
    ]  # fmt: skip
    fig.legend(handles=handles, loc="upper center", ncol=4, fontsize=8.5, bbox_to_anchor=(0.5, 1.0))
    fig.tight_layout(rect=(0, 0, 1, 0.92))
    return _save(fig, path, pd.DataFrame(plotted))


# --- 5. controls ------------------------------------------------------------------------------


def controls(res: Results, path: Path, threshold: float = 2.0) -> Path:
    """Redocking of each protein's native ligand: top-ranked pose against the best of nine."""
    r = res.redock.reset_index(drop=True)
    fig, ax = plt.subplots(figsize=(8.6, 1.5 + 0.55 * len(r)))
    ypos = np.arange(len(r))[::-1]
    for y, row in zip(ypos, r.itertuples(), strict=True):
        ax.plot([row.best_rmsd, row.top1_rmsd], [y, y], color=AXIS, lw=1.2, zorder=1)
        ok = row.top1_rmsd <= threshold
        _marker(ax, row.top1_rmsd, y, BLUE if ok else ORANGE, "o", True, size=8)
        _marker(ax, row.best_rmsd, y, INK2, "D", False, size=6)
        note = (
            ""
            if ok
            else f"  native-like pose found at rank {int(row.rank_of_best_rmsd)}"
            if row.best_rmsd <= threshold
            else "  native pose never found"
        )
        ax.text(max(row.top1_rmsd, row.best_rmsd) + 0.15, y, f"{row.top1_rmsd:.2f} Å{note}",
                fontsize=8.5, color=INK2, va="center")  # fmt: skip
    ax.axvline(threshold, color=MUTED, lw=1)
    ax.text(threshold + 0.05, len(r) - 0.45, "2 Å: counts as recovered", fontsize=8, color=MUTED)
    ax.set_yticks(ypos)
    ax.set_yticklabels(
        [f"{res.labels.get(p, p)} ({lig})" for p, lig in zip(r["pdb_id"], r["ligand"], strict=True)]
    )
    ax.set_xlim(0, max(7.5, r["top1_rmsd"].max() + 3))
    ax.set_ylim(-0.7, len(r) - 0.1)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("distance of the docked ligand from its crystal pose (Å, lower is better)")
    handles = [
        Line2D([], [], marker="o", ls="", color=BLUE, ms=8, label="top pose, recovered"),
        Line2D([], [], marker="o", ls="", color=ORANGE, ms=8, label="top pose, not recovered"),
        Line2D([], [], marker="D", ls="", color=INK2, markerfacecolor=SURFACE, markeredgewidth=1.6,
               ms=6, label="best of the nine poses"),
    ]  # fmt: skip
    ax.legend(handles=handles, loc="upper right", fontsize=8.5)
    _title(ax, FIGURES["controls"])
    fig.tight_layout()
    return _save(fig, path, r[["pdb_id", "ligand", "top1_rmsd", "best_rmsd", "rank_of_best_rmsd"]])


def make_all(res: Results, out_dir: Path) -> dict[str, Path]:
    style()
    paths = {
        "retention": retention_dumbbell(res, out_dir / "results_1_retention.png"),
        "mode": mode_scatter(res, out_dir / "results_2_binding_mode.png"),
        "pose_map": pose_map(res, out_dir / "results_3_pose_map.png"),
        "size": size_scatter(res, out_dir / "results_4_size.png"),
        "controls": controls(res, out_dir / "results_5_controls.png"),
    }
    return paths
