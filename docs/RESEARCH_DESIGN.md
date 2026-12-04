# Research design

## Question

Nobody has tested whether a pyrazolone drug that is turned into a photoswitch (a donor–acceptor
Stenhouse adduct, DASA) still binds its protein targets, and whether light can then make it let
go. This project asks that computationally: dock both photoisomers of each DASA-ified pyrazolone
into experimentally determined binding sites and compare.

Everything here is a docking prediction. No result in this repo is evidence of binding.

## Design

**Ligand panel per drug.** Parent drug, then (where the drug itself cannot be DASA-ified) its
C4-nor analog, then DASA open form, then DASA closed form. The nor-analog row separates "lost the
C4 substituent" from "added the switch"; without it, any change in score is confounded.

**Two tracks.**
- *Retention*: for drugs with a defined target, dock parent / nor-analog / open / closed into the
  target's own site.
- *Discovery*: for edaravone, which has no defined protein target (it is a radical scavenger),
  sweep a few hundred PDB sites and ask what the open and closed forms could bind.

**Metric.** Per pocket, `dz = z(open) - z(closed)`, where z is the docking score normalised
against property-matched decoys for that pocket. Differencing inside one pocket cancels most of
the per-target scoring bias that makes raw reverse-docking scores incomparable across proteins.

**Controls (not optional).** Native-ligand redocking per structure; recovery of known
pyrazolone–target pairs; decoy normalisation. Without these the floppy triene's absolute scores
mean very little.

## Stages

| # | Stage | Status |
|---|---|---|
| 1 | Drug set + DASA-compatibility filter (`photodrug.chem`) | done |
| 2 | Enumerate open/closed DASA isomers and C4-nor analogs; seeded conformers; structure figures | done |
| 3 | Target prep: fetch PDB entries, pocket definition from co-crystal ligand, redocking | next (needs PDB downloads approved) |
| 4 | Docking wrapper (smina/Vina) | |
| 5 | Decoy normalisation and `dz` | |
| 6 | Analysis, figures | |

`smina`, `vina`, `xtb` and `obabel` are not installed on this machine; stages 3–4 need them.

## Stage 1 result: which marketed pyrazolones can be DASA-ified

A pyrazolone DASA acceptor comes from Knoevenagel condensation at ring C4, which becomes the sp2
carbon of a `C4=CH-` ylidene. C4 then has only three sigma bonds, so the drug needs a C4 that can
be a CH2. Computed by `scripts/run_dasa_filter.py` (`results/dasa_filter/`):

| Drug | C4 | Route | Why |
|---|---|---|---|
| edaravone | CH2 | **direct** | active methylene |
| phenylbutazone, oxyphenbutazone | CH(butyl) | c4_single_h | aldol only; no neutral ylidene. Reachable only as the C4-nor analog (1,2-diaryl-pyrazolidine-3,5-dione) |
| antipyrine | sp2 CH | blocked | N1 and N2 both substituted, so no CH2 tautomer exists |
| aminophenazone | C–NMe2 | blocked | C4 fully substituted |
| propyphenazone | C–iPr | blocked | C4 fully substituted |
| metamizole | C–N(Me)CH2SO3⁻ | blocked | C4 fully substituted |
| eltrombopag | C=N–NH–Ar | blocked | C4 is a hydrazone ylidene |

**Corrections to the hand table in the first draft.** Phenylbutazone was marked "one acidic H,
gives tetrasubstituted alkene"; that is wrong, because C4 cannot carry both a butyl group and an
exocyclic double bond. Metamizole's C4 substituent was written `CH2NHSO3⁻`; it is
`N(CH3)CH2SO3⁻`, attached through N.

**What this does to the project.** Only edaravone is DASA-able as marketed. The only other
drugs with a defined protein target that can be reached at all are phenylbutazone and
oxyphenbutazone, and only as C4-nor analogs. So the retention track is narrower than first
framed: COX-1/COX-2 with the nor-analog of phenylbutazone (and oxyphenbutazone), plus the
discovery track for edaravone. Antipyrine, propyphenazone and metamizole cannot be tested.

## Stage 2: the ligand panel

`scripts/build_ligands.py` builds 28 species (`results/ligands/ligand_panel.csv`, seed 1234, up to
50 MMFF94-relaxed conformers each): 8 parents, 2 C4-nor analogs, and for each switchable drug and
each donor one open form and two closed enantiomers. `scripts/draw_structures.py` draws the
before/after figures (`results/figures/before_after_<donor>.png`).

**Choices I made so the work could proceed (change them if the chemistry says otherwise).**
- Plain furfural, no substituents on the furan, so the switch is as small as it can be.
- Two donors: diethylamine (aliphatic) and indoline (cyclic aniline-type). Which donors suit a
  pyrazolone acceptor in water is a literature question I have not checked.
- Open-form geometry: chain cis to the acceptor C=O (enol OH can hydrogen-bond to it), central
  C=C and enamine C=C trans. Closed form: trans ring substituents, both enantiomers kept.
- For the unsymmetric oxyphenbutazone nor analog, which carbonyl the chain sits next to is an
  arbitrary pick; the phenylbutazone nor analog is symmetric and has no E/Z choice.

**Checks that back the builder** (all in `tests/`): open form = scaffold + furfural + amine − H₂O
atom for atom; open and closed are neutral isomers; both closed enantiomers are mirror images and
trans by an independent 3D test; the cis/trans geometry survives SMILES and comes back out of
embedded 3D conformers; conformers are bit-for-bit reproducible from the seed. Mutation checks
confirmed these tests fail if the geometry is flipped or the stereo is dropped.

**What the numbers say (Crippen logP, MW):**

| Species | MW | logP |
|---|---|---|
| edaravone | 174 | 1.8 |
| open DASA (diethylamine / indoline) | 325 / 371 | 3.6 / 4.4 |
| closed DASA (diethylamine / indoline) | 325 / 371 | 0.8 / 1.6 |

Two things follow. First, the switch arm is 11–15 heavy atoms on a 13-heavy-atom drug, so the
"photoswitchified edaravone" is a molecule roughly twice the size; retention is not a small
perturbation test. Second, open and closed have identical formulas and the logP gap (about 3 units)
comes entirely from the closed form's charges. Crippen logP is not trustworthy for zwitterions, so
read it as "polarity changes a lot", not as a measured number.

## Open items (verify before they go in a proposal or report)

- **Open-form geometry and trans closed form** are my reading of the DASA literature, not checked
  against a structure (flagged `# VERIFY` in `dasa_builder.py`).
- **Protonation states.** Phenylbutazone and its nor analog (pKa around 4.5 for phenylbutazone, from
  recall) are mostly anionic at pH 7.4, and edaravone is partly so. Everything is built in the
  neutral drawn state. Anionic variants of the acidic parents and nor analogs should be added
  before docking against COX or albumin, where the carboxylate-like binding mode matters.
- **Scoring the closed form.** Score it as the better of its two enantiomers, so a predicted
  release is not an artefact of docking the wrong one.

- **Plasma-binding premise.** The brief says classic pyrazolones bind plasma proteins weakly,
  so the open DASA should bind HSA much more tightly than the parent. That holds for antipyrine
  and propyphenazone, which are blocked anyway. From recall, phenylbutazone is ~98% and edaravone
  ~92% albumin-bound, which would make "open binds HSA tighter than parent" a much weaker
  prediction for the two drugs that survive the filter. VERIFY against labels or a reference.
- **Pyrazolone acceptors in DASA literature.** The CF3-pyrazolone acceptor as a third-generation
  DASA is recalled, not re-checked here. Edaravone's 3-methyl-1-phenyl variant is the structural
  parent of that class, not necessarily a reported acceptor. VERIFY and cite.
- **Aqueous behaviour of DASAs.** Dark equilibria, hydrolysis and aggregation in water can make
  "open = bound in the dark" the wrong default. Docking says nothing about this.
- **Charge states.** The closed form is a zwitterion. Protonation and tautomer state of both
  isomers must be fixed deliberately in stage 2 and held constant across targets.
- **Decoy matching.** DUD-E decoys are matched to each target's actives, not to DASA-like triene
  properties. Decoys for normalisation should be property-matched to the DASA species.

## Target structures (titles checked against RCSB metadata)

| Entry | Title | Note |
|---|---|---|
| 1EQG | Ovine COX-1 with ibuprofen | ovine, not human |
| 3LN1 | Celecoxib bound at the COX-2 active site | murine, not human |
| 1OG5 | Human cytochrome P450 CYP2C9 | check the bound ligand before using it for pocket definition |
| 2BXD | Human serum albumin with warfarin | warfarin site (Sudlow site I) |
| 1SA0 | Tubulin–colchicine: stathmin-like domain complex | |

Eltrombopag is out of the docking set: there is no experimental structure of its c-Mpl
transmembrane-domain complex, and it is not DASA-able.
