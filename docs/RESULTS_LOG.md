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
