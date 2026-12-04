# photodrug

Does turning a pyrazolone drug into a donor–acceptor Stenhouse adduct (DASA) photoswitch keep it
bound to its protein targets, and can light make it let go? Computational study by inverse
docking. See `docs/RESEARCH_DESIGN.md` for the design, the stage plan, and the open items that
still need verifying.

## Setup

```bash
uv venv --python 3.12 .venv
uv pip install --python .venv/bin/python -e ".[dev,viz]"
```

## Use

```bash
.venv/bin/pytest -q
.venv/bin/ruff check .
.venv/bin/python scripts/run_dasa_filter.py   # stage 1: which drugs can be DASA-ified
.venv/bin/python scripts/build_ligands.py     # stage 2: ligand panel + 3D conformers
.venv/bin/python scripts/draw_structures.py   # before/after figures in results/figures/
```

## Layout

```
src/photodrug/chem/   drug set, DASA filter, DASA builder, ligand panel, conformers
src/photodrug/viz/    structure figures (needs the `viz` extra)
scripts/              one runnable script per stage; each writes a manifest.json
tests/
docs/                 RESEARCH_DESIGN.md, RESULTS_LOG.md
results/              outputs; large files are gitignored, manifests are kept
```

Conventions: any stochastic function takes an explicit `seed: int`; every run writes a
`manifest.json` (git SHA, versions, seed, wall time); results without a manifest do not get
reported.
