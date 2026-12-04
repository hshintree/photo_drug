# Results log

One entry per run: what was run, what came out, what was surprising.

## Stage 1: DASA-compatibility filter

Run: `.venv/bin/python scripts/run_dasa_filter.py` (deterministic; no seed). Output in
`results/dasa_filter/`, manifest included. RDKit 2026.09.3.

Result: 1 direct (edaravone), 2 c4_single_h (phenylbutazone, oxyphenbutazone), 5 blocked
(antipyrine, aminophenazone, propyphenazone, metamizole, eltrombopag).

Surprises:
- Two entries in the earlier hand-written table were wrong (phenylbutazone's reasoning,
  metamizole's C4 substituent); see `docs/RESEARCH_DESIGN.md`.
- RDKit's default tautomer enumeration gives eltrombopag an sp3 C4–H azo tautomer by moving the
  exocyclic hydrazone N–H onto C4. Left unrestricted, the filter would have called eltrombopag
  `c4_single_h`. The filter now accepts only tautomers whose H moves among the pyrazolone ring
  atoms and their ring oxygens; `tests/test_dasa_filter.py::test_eltrombopag_azo_tautomer_is_rejected`
  pins this.
- Consequence for the design: the retention track shrinks to phenylbutazone and oxyphenbutazone
  C4-nor analogs against COX, plus edaravone in the discovery track.

## Stage 2: ligand panel and structure figures

Run: `.venv/bin/python scripts/build_ligands.py` (seed 1234, 50 conformers requested per species,
RDKit ETKDGv3 then MMFF94; 34 s) and `.venv/bin/python scripts/draw_structures.py`. Output in
`results/ligands/` and `results/figures/`, manifest included.

Result: 28 species (8 parents, 2 nor analogs, 6 open, 12 closed). MMFF94 had parameters for all
of them, including the zwitterions. After RMS pruning the DASAs keep 14–39 conformers; the open
forms keep the fewest (14–18) because the cis/trans-locked conjugated chain is rigid.

Surprises:
- RDKit silently drops hand-set cis/trans markers when writing SMILES unless
  `AssignStereochemistry(cleanIt=False, force=True)` is called after setting them. Without it the
  open form's geometry never reached the SMILES or any downstream tool. Pinned by tests.
- A single dihedral from one raw embedding mislabelled a trans ring isomer (−62° for a trans
  pair). The cis/trans ring test now uses the ring-face side of each substituent in relaxed
  conformers, and requires several embeddings to agree.
- The symmetric phenylbutazone nor analog has no E/Z isomerism at C4=CHa. The first builder set a
  geometry there anyway; the 3D round-trip test caught it.
- The switch arm adds 11–15 heavy atoms to edaravone's 13, so the DASA is about twice the size of
  the drug. Crippen logP falls about 3 units from open to closed, entirely from the zwitterion's
  charges, which Crippen handles poorly.

## Stage 3: target structures

Run: `.venv/bin/python -I scripts/fetch_pdb.py`, then `scripts/inspect_pdb.py`, then
`scripts/prepare_targets.py` (deterministic, no seed). Output in `results/targets/`.

Result: five receptors cleaned (551 / 552 / 462 / 578 / 846 residues) with a 26 A box each; the
co-crystal ligand lies fully inside every box and its closest receptor atom is 2.0–4.5 A away.
Raw files match the recorded checksums.

Surprises:
- 2BXD is HSA with **R**-warfarin (`RWF`), not S; 1OG5 is S-warfarin (`SWF`), as expected.
- 1SA0's ligand `CN2` is not colchicine but a 2-mercapto-acetamide derivative (30 heavy atoms).
- The COX-1 entry has a detergent molecule (BOG) 5.5 A from ibuprofen. The prep script reports any
  dropped hetero group within 8 A of the ligand so a decision like this is never silent.
- Heme is only a pocket component for CYP2C9 (6.5 A); in both COX entries it is 9 A away.
- The dimer partner is irrelevant to the COX, HSA and CYP2C9 pockets (every contact residue is in
  one chain); tubulin's site genuinely needs chains A and B.

## Stage 4: docking engine and the redocking control

Run: `.venv/bin/python -I scripts/redock_native.py` (Vina 1.2.7, Meeko 0.8.0, exhaustiveness 32, 9
poses, 4 CPUs, seed 1234; 229 s). Output in `results/redocking/`, manifest included.

Result: the native pose is recovered as the top-ranked pose for COX-1 (0.47 A), COX-2 (0.53 A),
CYP2C9 (1.01 A) and HSA (0.51 A); tubulin fails (10.33 A). 4 of 5.

Surprises:
- `vina` has no macOS wheels on PyPI. It runs from a conda-forge env instead, driven by
  subprocess. The conda-forge `meeko` 0.6.0 build is missing its data files and Meeko 0.8.0's
  wheel does not declare the `scipy` and `gemmi` it imports; both were found by running it.
- Meeko accepts heavy-atom-only receptors (it adds polar hydrogens from templates) but rejects any
  residue with an unmodelled side-chain atom. HSA had 72 such residues and tubulin 27, none in
  5 A contact with the ligand. They are cut back to alanine and reported.
- HSA redocks to 0.51 A despite the 72 repaired residues; the repair does not hurt where it
  matters here.
- Vina is reproducible from the seed, and gave identical energies at 1 and 4 CPUs.
- The crystal-pose rescore is a useful cross-check: docked scores were at or slightly better than
  the crystal pose for every target (-7.63/-7.30, -12.35/-12.27, -9.59/-9.40, -9.54/-9.52),
  which is what a search that has converged looks like. For tubulin the docked score was better
  than the crystal pose by 0.8 kcal/mol at the wrong place: a scoring failure, not a search
  failure.
- All 28 ligand species prepare in Meeko (1-9 torsions), zwitterions included.
- A first-pass diagnostic I started for tubulin (three runs at exhaustiveness 128) was stopped
  after it proved far slower than it was worth; what it would have tested is recorded as untried
  in `docs/RESEARCH_DESIGN.md`.
