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
