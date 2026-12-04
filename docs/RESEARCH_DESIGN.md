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
| 3 | Target prep: fetch PDB entries, clean receptors, docking box from the co-crystal ligand | done |
| 4 | Docking engine interface (Vina 1.2.7 + Meeko 0.8.0), receptor/ligand PDBQT prep, native-ligand redocking | done: 4 of 5 targets pass the control (see below) |
| 5 | Dock the ligand panel; decoy normalisation and `dz` | next |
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

## Stage 3: target structures

`scripts/fetch_pdb.py` fetched the five entries (5.25 MB; SHA-256 in
`results/targets/fetch_manifest.json`, raw files in the gitignored `data/pdb/`).
`scripts/prepare_targets.py` cleans each receptor and writes `results/targets/pockets.csv`.
Everything below was read from the files (`scripts/inspect_pdb.py`), and two items corrected the
earlier assumptions: 2BXD holds **R**-warfarin, and 1SA0's ligand is a colchicine derivative.

| Entry | Target | Species | Res. (A) | Pocket ligand | Receptor | Contacts (5 A) | Notes |
|---|---|---|---|---|---|---|---|
| 1EQG | COX-1 | ovine | 2.61 | ibuprofen (IBP A701) | chain A | 18 | detergent BOG 5.5 A from the ligand, dropped on purpose; heme 9.4 A, dropped |
| 3LN1 | COX-2 | murine | 2.40 | celecoxib (CEL A682) | chain A of 4 | 24 | heme 8.7 A, dropped |
| 1OG5 | CYP2C9 | human | 2.55 | S-warfarin (SWF A502) | chain A + heme (HEC) | 17 | heme 6.5 A from the ligand and the pocket floor, kept |
| 2BXD | HSA | human | 3.05 | R-warfarin (RWF A2001) | chain A | 19 | Sudlow site I; no water in the entry |
| 1SA0 | tubulin | bovine | 3.58 | CN2 (B700) | chains A+B | 24 | colchicine derivative; site is at the alpha/beta interface; GTP 6.7 A away, dropped |

**Docking boxes** are the bounding box of the co-crystal ligand plus 8 A on each side, with a
26 A minimum; all five come out at 26 A. The minimum is set by the ligands to be docked: the longest
open DASA conformer spans 18.4 A, so a box fitted to a 15-atom ibuprofen would clip it. A 26 A box
is bigger than any of these sites, so poses will need clustering and a check that they sit in the
intended site, not just the best score anywhere in the box.

**Not decided yet, flagged:**
- Species. Both COX structures are non-human; this has to be said wherever a COX result appears.
- Tubulin is not a known pyrazolone target in the project brief. It came from my first proposal
  draft, not from the brief, and it fails the redocking control (stage 4). Recommendation: drop it.
- CYP2C9 heme: the engine accepts it (iron typed `Fe`) and S-warfarin redocks to 1.01 A, so the
  setup works. Vina has no metal-coordination term, so scores for any ligand that would bind the
  iron are still not trustworthy.
- Single-chain receptors for COX and HSA ignore the dimer partner. No pocket residue comes from
  another chain (checked), but the second chain could still matter for loop dynamics.

Eltrombopag is out of the docking set: there is no experimental structure of its c-Mpl
transmembrane-domain complex, and it is not DASA-able.

## Stage 4: docking engine and the redocking control

**Toolchain.** PyPI has no macOS wheels for `vina` (only Linux x86_64 plus a source tarball), and
Boost is not installed, so Vina 1.2.7 comes from a conda-forge env (`envs/docking.yml`, env name
`vina`). The conda-forge `meeko` 0.6.0 build is missing its `meeko/data/params` files and cannot
prepare anything, so Meeko 0.8.0 is installed from PyPI into that env; its code needs `scipy` and
`gemmi` although the wheel does not declare them. The project's own venv never imports Vina or
Meeko: `photodrug.docking` runs `engine_runner.py` in the conda env and exchanges only files and
JSON, so the two RDKit versions (2026.09 and 2026.03) never meet in one process.

**Receptor preparation.** Meeko adds polar hydrogens and charges from residue templates, so
heavy-atom-only input is fine, and it handled the CYP2C9 heme. Its templates need complete
residues, though, and the two lower-resolution structures have surface side chains that were
never modelled. Policy: each rejected residue is cut back to its backbone plus CB and renamed ALA
(GLY if there is no CB), and every such residue is reported.

| Receptor | Residues repaired | In 5 A contact with the ligand | Inside the docking box |
|---|---|---|---|
| COX-1, COX-2, CYP2C9 | 0 | 0 | 0 |
| HSA (3.05 A) | 72 | 0 | 7 |
| tubulin (3.58 A) | 27 | 0 | 2 |

**Settings.** Vina scoring function, exhaustiveness 32, 9 poses, 4 CPUs, seed 1234. Docking is
reproducible from the seed: repeated runs and runs at 1 and 4 CPUs gave identical energies on this
machine (pinned by a test). The docking input is a fresh seeded conformer built from the
reference SMILES, never the crystal pose; ligand stereochemistry is checked against the crystal.

**Redocking the five co-crystal ligands** (top-ranked pose RMSD to the crystal ligand, symmetry-aware,
heavy atoms, no alignment; success is at most 2 A):

| Target | Ligand | Top-1 RMSD (A) | Docked vs crystal-pose Vina score (kcal/mol) |
|---|---|---|---|
| COX-1 | ibuprofen | 0.47 | -7.63 vs -7.30 |
| COX-2 | celecoxib | 0.53 | -12.35 vs -12.27 |
| CYP2C9 | S-warfarin | 1.01 | -9.59 vs -9.40 |
| HSA | R-warfarin | 0.51 | -9.54 vs -9.52 |
| tubulin | CN2 | 10.33 | -6.48 vs -5.71 |

Every one of the 28 panel species also prepares as a ligand (1 to 9 torsions, zwitterions
included), so nothing in the panel is blocked from docking.

**Tubulin fails the control, mainly on scoring.** Of its nine poses, seven sit 5-10 A from the
crystal ligand in other parts of the 26 A box, including the top-ranked one (9.3 A away, RMSD 10.3
A). Two poses are in the right region (centroid 2.0 and 2.5 A off) but wrongly oriented (RMSD 5.2 and
6.3 A). Vina scores a wrong pose better than the crystal pose (-6.48 vs -5.71), and the crystal
pose's intermolecular term (-7.55) is cancelled down to -4.68 in total by a +2.25 penalty. That is
a scoring failure on a low-resolution (3.58 A), deeply buried interface site. Not tried, on
purpose: a tighter box would probably help here but would hide the problem, and the DASA panel
needs a box of at least 26 A. Not tried either: higher exhaustiveness or other seeds. Tubulin
scores should not be used. Since no drug in the brief targets tubulin, the simplest fix is to drop
it from the target set.

**What the control does and does not show.** It shows the receptor preparation, ligand
preparation, box and engine reproduce known poses for four different sites, including a
heme-containing one and one built from a repaired 3.05 A structure. It does not show that Vina
scores can rank a closed against an open DASA, or that a score difference of a few tenths of a
kcal/mol means anything; stage 5's decoy normalisation exists for that.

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
