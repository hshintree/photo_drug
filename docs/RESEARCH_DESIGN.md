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
| 5 | Dock each candidate into its drug's own protein targets (resumable run), then decoy normalisation | run built and tested; 97 dockings planned: 65 brief targets (running now) + 32 literature sweep (run afterwards) |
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

`scripts/build_ligands.py` builds the ligand panel (`results/ligands/ligand_panel.csv`, seed 1234,
up to 50 MMFF94-relaxed conformers each). The panel now has **67 species but only 46 distinct
molecules**. It grew from 28 when Kamal Eissa's commit `2535eb5` extended the DASA chemistry to the
five drugs the filter calls blocked, by saturating the pyrazolone C3=C4 bond (eltrombopag: the
exocyclic C4=N) so that C4 becomes sp3 (`c4_reduce_double_bond`, new role `reduced_parent`):
8 parents, 5 reduced parents, 6 C4-nor analogs, and for each drug with a switch and each donor
one open form and two closed enantiomers.

**Three things to keep in mind about that extension.**
- *These are not the marketed drugs.* Saturating the ring removes the conjugated pyrazolone and
  gives a different molecule; "photoswitchified aminophenazone" is a DASA on a reduced analog with
  its C4 substituent also removed.
- *Four drugs collapse onto one scaffold.* Antipyrine, aminophenazone, propyphenazone and metamizole
  all end up as 1,5-dimethyl-2-phenylpyrazolidin-3-one, so their open and closed DASAs are
  identical molecules under four drug names (21 duplicate species). Dock the distinct molecules
  once; a "drug" label on those DASAs says nothing about the parent. A test pins this.
- *A new stereocentre is left unspecified.* Saturation makes C5 (the methyl-bearing carbon) a
  stereocentre in the reduced, nor, open and closed species of those drugs, and neither enantiomer
  is enumerated, so the embedded geometry is whichever one the embedder picked.

All 67 species prepare as docking ligands (1 to 9 torsions, zwitterions included).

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

`scripts/fetch_pdb.py` fetched five entries (5.25 MB) and, later, two more for the literature
sweep (7ZUB 2.38 MB, 2VN0 0.36 MB; I had estimated 7ZUB at 1.3 MB: the estimate was low because
cryo-EM files carry far more non-coordinate text than the X-ray files it was calibrated on). SHA-256
in `results/targets/fetch_manifest.json`, raw files in the gitignored `data/pdb/`. Tubulin (1SA0)
was dropped, see below, so six remain.
`scripts/prepare_targets.py` cleans each receptor and writes `results/targets/pockets.csv`.
Everything below was read from the files (`scripts/inspect_pdb.py`), and one item corrected an
earlier assumption: 2BXD holds **R**-warfarin.

| Entry | Target | Species | Res. (A) | Pocket ligand | Receptor | Contacts (5 A) | Notes |
|---|---|---|---|---|---|---|---|
| 1EQG | COX-1 | ovine | 2.61 | ibuprofen (IBP A701) | chain A | 18 | detergent BOG 5.5 A from the ligand, dropped on purpose; heme 9.4 A, dropped |
| 3LN1 | COX-2 | murine | 2.40 | celecoxib (CEL A682) | chain A of 4 | 24 | heme 8.7 A, dropped |
| 1OG5 | CYP2C9 | human | 2.55 | S-warfarin (SWF A502) | chain A + heme (HEC) | 17 | heme 6.5 A from the ligand and the pocket floor, kept |
| 2BXD | HSA | human | 3.05 | R-warfarin (RWF A2001) | chain A | 19 | Sudlow site I; no water in the entry |
| 7ZUB | AHR | human | 2.85 (cryo-EM) | indirubin (JY6 D1001) | chain D only (157 residues) | 19 | **literature guess for edaravone**; PAS-B domain from the Hsp90-XAP2-AHR complex; Hsp90, XAP2, ADP/Mg/molybdate dropped; no hetero within 10 A |
| 2VN0 | CYP2C8 | human | 2.70 | troglitazone (TDZ A501) | chain A + heme (HEM) | 20 | **literature guess for eltrombopag**; heme 7.5 A from the ligand, kept; palmitate 7.7 A away, dropped |

**Docking boxes** are the bounding box of the co-crystal ligand plus 8 A on each side, with a
26 A minimum; four come out at exactly 26 A and COX-2 at 26.4 A on one axis (celecoxib is the longest ligand, 10.4 A). The minimum is set by the ligands to be docked: the longest
open DASA conformer spans 18.4 A, so a box fitted to a 15-atom ibuprofen would clip it. A 26 A box
is bigger than any of these sites, so poses will need clustering and a check that they sit in the
intended site, not just the best score anywhere in the box.

**Not decided yet, flagged:**
- Species. Both COX structures are non-human; this has to be said wherever a COX result appears.
- Tubulin (1SA0) was removed. It is not an original target of any drug in the brief (it came from
  my first proposal draft), and it failed the redocking control (top pose 10.3 A off). The history
  is in `docs/RESULTS_LOG.md`.
- Albumin (HSA, 2BXD) stays prepared and passes redocking, but no drug in the brief has it as a
  target, so it is not part of the docking plan.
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
residues, though, and the lower-resolution HSA structure has surface side chains that were
never modelled. Policy: each rejected residue is cut back to its backbone plus CB and renamed ALA
(GLY if there is no CB), and every such residue is reported.

| Receptor | Residues repaired | In 5 A contact with the ligand | Inside the docking box |
|---|---|---|---|
| COX-1, COX-2, CYP2C9 | 0 | 0 | 0 |
| HSA (3.05 A) | 72 | 0 | 7 |

**Settings.** Vina scoring function, exhaustiveness 32, 9 poses, 4 CPUs, seed 1234. Docking is
reproducible from the seed: repeated runs and runs at 1 and 4 CPUs gave identical energies on this
machine (pinned by a test). The docking input is a fresh seeded conformer built from the
reference SMILES, never the crystal pose; ligand stereochemistry is checked against the crystal.

**Redocking the six co-crystal ligands** (top-ranked pose RMSD to the crystal ligand, symmetry-aware,
heavy atoms, no alignment; success is at most 2 A):

| Target | Ligand | Top-1 RMSD (A) | Docked vs crystal-pose Vina score (kcal/mol) |
|---|---|---|---|
| COX-1 | ibuprofen | 0.47 | -7.63 vs -7.30 |
| COX-2 | celecoxib | 0.53 | -12.35 vs -12.27 |
| CYP2C9 | S-warfarin | 1.01 | -9.59 vs -9.40 |
| HSA | R-warfarin | 0.51 | -9.54 vs -9.52 |
| AHR | indirubin | 0.44 | -12.65 vs -12.67 |
| CYP2C8 | troglitazone | 6.09 (a native-like pose, 1.44, is at rank 3) | -10.97 vs -10.76 |

**CYP2C8 is a partial pass.** The top-ranked pose is 6.09 A from the crystal ligand, so it fails the
top-1 criterion, but the search did find the native pose at rank 3 (1.44 A, site overlap 1.00), only
0.37 kcal/mol below the top pose. All nine poses lie within about 1 kcal/mol (-10.97 to -9.92), and
the wrong poses still overlap the native footprint by 0.52-0.74, so the in-site flag is permissive
here. The pocket is large and Vina cannot rank orientations in it; CYP2C8 results are lower
confidence and score differences below about 1 kcal/mol there are noise. This differs from the
dropped tubulin case, where no native-like pose appeared at all. AHR passes cleanly (indirubin is
rigid, 0 torsions, so it is the easy case).

All 67 panel species prepare as ligands (1 to 9 torsions, zwitterions included), so nothing in
the panel is blocked from docking; 28 of them were checked before the saturation extension and the
other 39 after it.

**Removed: tubulin.** A fifth site, tubulin (1SA0, a colchicine-site ligand), was tried and failed
the control: the top pose was 10.3 A from the crystal ligand and Vina scored a wrong pose better
than the crystal pose (-6.48 vs -5.71). It was dropped from the project because it is not an
original target of any drug in the brief. The failure was not diagnosed further. Details are in
`docs/RESULTS_LOG.md`.

**What the control does and does not show.** It shows the receptor preparation, ligand
preparation, box and engine reproduce known poses at five of the six sites (the sixth, CYP2C8, only partly), including
heme-containing ones and one built from a repaired 3.05 A structure. It does not show that Vina
scores can rank a closed against an open DASA, or that a score difference of a few tenths of a
kcal/mol means anything; stage 5's decoy normalisation exists for that.

## Stage 5: what is run, what it tests, and why

**The flow.** An original drug binds a few proteins. Small edits turn it into a DASA. Do the edited
molecules still bind those same proteins, and does the closed form let go? So every candidate is
docked only into the protein targets of the drug(s) it was made from, taken from the brief
(`configs/drug_targets.yaml`):

| Original drug(s) | Own targets (from the brief) | Structure docked |
|---|---|---|
| antipyrine, propyphenazone, metamizole, phenylbutazone, oxyphenbutazone | COX-1 and COX-2 (phenylbutazone also prostacyclin synthase: no structure) | 1EQG, 3LN1 |
| aminophenazone | CYP450 substrate | 1OG5 (CYP2C9) |
| edaravone | none (a free-radical scavenger) | none |
| eltrombopag | TPO receptor | none (no usable structure) |

Edaravone and eltrombopag have no protein target with a structure among those in the brief, so
they get *literature best guesses* instead (next section), kept separate from the brief's targets.
A molecule goes into the sites of every drug it stands for.

**What is docked.** The 8 drugs carry a switch on only 5 distinct scaffolds, because four drugs
reduce to the same one:

| Scaffold the switch is built on | Drugs that use it | Close to a marketed drug? |
|---|---|---|
| edaravone itself | edaravone | yes |
| 1,2-diphenylpyrazolidine-3,5-dione | phenylbutazone | the drug minus its butyl group |
| the 4-hydroxyphenyl analog of that | oxyphenbutazone | the drug minus its butyl group |
| 1,5-dimethyl-2-phenylpyrazolidin-3-one (saturated antipyrine) | antipyrine, aminophenazone, propyphenazone, metamizole | no: saturated ring, and three of the four also lose their C4 group |
| 3-methyl-1-(3,4-dimethylphenyl)pyrazol-5-one | eltrombopag | no: an edaravone-like pyrazolone with none of eltrombopag's binding groups |

Each scaffold becomes 6 DASA molecules (2 donor amines x [1 open + 2 closed enantiomers]), so 30
DASAs, plus 16 reference molecules (8 parents, 8 edited analogs): 46 distinct molecules in the
panel. Under the plan **all 46 are docked, in 97 dockings**, in two parts. The brief's targets are
65 dockings (COX-2 28, COX-1 28, CYP2C9 9) and are running now. The literature sweep is 32 more,
and **only for edaravone's 7 molecules and eltrombopag's 9** (each a parent, its analogs and its
DASAs): albumin 16, AHR 7 (edaravone only), CYP2C8 9 (eltrombopag only). It runs as a separate
pass after the first one completes; no other drug is touched.

| In the plan | Molecules |
|---|---|
| parent drugs | 8 |
| reduced / nor analogs | 8 |
| open DASAs | 10 |
| closed DASAs (both enantiomers) | 20 |

**Why each group is in the run.**
- *Parent drugs:* does the original drug dock into its own proteins at all? This is the baseline
  for what "binds" looks like in our setup.
- *Reduced / nor analogs:* separate "I edited the scaffold" from "I added the switch".
- *Open DASAs:* the dark-adapted form, the "does it still bind" question.
- *Closed DASAs:* the light-induced form, the "does it let go" question. Both enantiomers are
  docked and the better one counts, so a predicted release is not an artefact of the wrong one.
- *Two donors:* the donor amine was my choice, so two are docked to see if conclusions depend on it.

**What is compared.**
1. *Retention:* open DASA against its parent and its scaffold analog, in the drug's own proteins.
2. *Release:* closed against open in the same protein. `delta = closed - open`; positive means the
   open form scores better (tighter), the direction "light releases it" needs.
3. *Controls:* native ligands redocked (done, stage 4). Still to do: the seed-to-seed noise of a
   score (how big a difference is real), and decoys (is a score better than drug-like molecules in
   the same pocket). Decoys need a download I will ask about first.

A pose only counts as binding the site if it overlaps the native ligand's footprint (half or more
of its heavy atoms within 2.5 A of a pose atom). The summaries report the best pose anywhere in the
box and the best pose in the site side by side; for a statement about a site, use the in-site one.
The 0.5 threshold is a stated heuristic, and the raw overlaps are kept so it can be changed.

**Literature best guesses for edaravone and eltrombopag.** The brief gives no usable protein for
these two, so I searched the literature and the PDB. The evidence is weaker than the brief's
targets and is reported as guesses, in `configs/drug_targets.yaml` under `literature_targets`.
Everything below comes from search results and summaries, not full papers; verify before citing.

| Drug | Candidate | What was found | Strength | Structure | Status |
|---|---|---|---|---|---|
| edaravone | albumin | 91-92% bound to human serum proteins, mostly albumin (clinical pharmacology protocol NCT04176224) | measured, site unknown | 2BXD (have) | **in the plan** |
| edaravone | aryl hydrocarbon receptor (AHR) | Veroni et al. 2024, *Biomolecules* 14:443: "binds" AHR, from docking and molecular dynamics plus cell (SH-SY5Y) and zebrafish pathway activation | computational and cell; no binding assay or complex structure found | 7ZUB (human Hsp90-XAP2-AHR cryo-EM, indirubin, 2.85 A) | **in the plan** (redocking control passes, 0.44 A) |
| eltrombopag | albumin | more than 99% (about 99.9%) plasma-protein bound, mainly albumin (clinical protocol NCT03988608) | measured, site unknown | 2BXD (have) | **in the plan** |
| eltrombopag | CYP2C8 and CYP1A2 | label: in vitro oxidative metabolism by CYP1A2 and CYP2C8 (it is their substrate) | label statement | 2VN0 (CYP2C8 with troglitazone, 2.7 A); CYP1A2 (2HI4) not downloaded | **CYP2C8 in the plan** (control partial, see stage 4); CYP1A2 not used |

Considered and not used:
- *Edaravone, fragment-screening hits.* The PDB has 10 entries with edaravone itself bound
  (component W1P): SARS-CoV-2 PLpro and nsp3 macrodomain, enterovirus 3C and 2A proteases,
  chikungunya nsP3, FtsZ, a plant thioesterase, human TRF1, and tubulin (5S52). All come from
  crystallographic fragment soaks, which show a small molecule can sit in a small pocket, not that
  the protein is a target. Tubulin is not re-added.
- *Edaravone and COX or lipoxygenase.* No direct enzyme-inhibition data were found; reports describe
  radical scavenging. My earlier idea of sweeping edaravone across the COX sites had no literature
  behind it and was dropped. *SOD1:* ebselen, structurally similar, binds it; no edaravone-SOD1
  structure was found. *TDP-43 / XBP1:* pathway-level effects. One review the search surfaced says
  there is no definitive evidence of a direct interaction with any proposed target.
- *Eltrombopag and CYP2C9.* Not supported by the label text I could read (one clinical protocol
  mentions in vitro CYP2C8 inhibition and a CYP2C9 comparison; not confirmed against the label).
  Not claimed, not docked.
- *Eltrombopag, OATP1B1 and BCRP.* In vitro inhibitor of both (IC50 about 2.7 uM each) with a
  clinical rosuvastatin interaction, and a BCRP substrate. Real, but these are membrane transporters
  and a poor fit for a rigid-receptor docking box. UGT1A1/1A3 (glucuronidation): no usable structure.
- *Eltrombopag, TPO receptor.* The actual target; no experimental structure, as before. No PDB
  entry has eltrombopag bound to anything (exact structure match).

Caveat for the albumin dockings: the albumin box is the warfarin site (Sudlow site I). Where
edaravone and eltrombopag actually bind albumin is not known, so a score there says only how they
fit that one site.

**Speed, measured.** DASAs averaged about 40 s and reference molecules a few seconds in these sites
at exhaustiveness 32 on 4 CPUs. The cache is shared across plans, and finished jobs are never redone.

**Running it, stopping it, checking it.**
- `scripts/dock_panel.py --dry-run` shows the plan and needs no engine; `--plan all` is the wide
  scan (every molecule in every given site), `--targets` restricts the sites.
- `scripts/dock_panel.py` runs, or resumes. Each finished job is saved on its own under
  `results/docking/<run>/jobs/`, so a stop loses at most the job in flight. A re-run reuses every
  job whose inputs still match (ligand, receptor, box, seed, exhaustiveness, pose count, Vina and
  Meeko versions); change any of those and only the affected jobs are redone. Changing the CPU
  count does not invalidate anything. Failed jobs are recorded and skipped unless `--retry-failed`.
- `scripts/dock_panel.py --status` reports done/pending/failed, per-site progress, the job in
  progress and an estimate, and is safe while a run is going. `progress.json` and `events.log` in
  the run folder hold the same information.
- A lock stops two copies running on one folder; a lock left by a dead process is taken over.
- `scripts/summarize_docking.py` writes `scores.csv` and `compare.csv` from whatever has finished.

## Stage 5 results: the brief's targets (all 65 dockings finished)

Generated by `scripts/analyze_retention.py` (`results/docking/stage5/retention.csv`) and drawn by
`scripts/make_results_figures.py` (`results/figures/results_*.png`). Scores are Vina kcal/mol, more
negative is predicted tighter, single seed. "In site" means a pose covers at least half of the
native ligand's footprint. Thresholds (`Criteria` in `photodrug.docking.analysis`): open is
competitive if within 1 kcal/mol of a parent that is itself in the site; released if the closed form
has no in-site pose or is 1 kcal/mol weaker than open; same binding mode if the ring core is within
2 A of the parent's. The core distance is measured from the parent's best in-site pose and is blank
when the parent has no in-site pose.

**COX-2 (murine).** Native ligand: celecoxib's crystal pose scores -12.27.

| DASA scaffold | Donor | Parent drug (score) | Open DASA (in-site score, core from parent's) | Closed form |
|---|---|---|---|---|
| phenylbutazone-nor | indoline | phenylbutazone -9.76 | **-10.25** (1.0 A) | no pose in the site, either enantiomer |
| phenylbutazone-nor | diethylamine | phenylbutazone -9.76 | -7.80 (0.4 A): 2.0 weaker | no pose in the site |
| oxyphenbutazone-nor | indoline | oxyphenbutazone -9.39 | **-9.84** (0.8 A) | no pose in the site |
| oxyphenbutazone-nor | diethylamine | oxyphenbutazone -9.39 | **-9.44** (0.6 A) | no pose in the site |
| saturated antipyrine (stands for antipyrine, propyphenazone, metamizole, aminophenazone) | indoline | -7.41, -7.38, -7.91 | -9.13 (2.3-3.8 A: a different mode) | -7.36, 1.8 weaker |
| saturated antipyrine | diethylamine | same three | -7.04 (2.5-2.9 A) | -6.74, stays |

**COX-1 (ovine).** Native ligand ibuprofen, crystal pose -7.30.
- Phenylbutazone and oxyphenbutazone themselves never put a pose in the site (phenylbutazone: 8 of
  9 poses with zero overlap and the ninth 0.4; -6.62 elsewhere), although both inhibit COX-1 in
  reality. So their DASAs have no baseline: the open forms do reach the site (5-7 of 9 poses;
  phenylbutazone-nor -7.49 / -10.04, oxyphenbutazone-nor -7.88 / -9.96, diethylamine / indoline), and
  their closed forms again have no pose in it, but "retained" cannot be claimed.
- The saturated-antipyrine DASA: open -7.31 / -8.82 against parents -7.41 (antipyrine), -8.30
  (metamizole), -7.84 (propyphenazone), core 2.1-3.0 A away, so a different mode. Closed forms
  mostly have no in-site pose (one pose, -6.52, for the indoline one).

**CYP2C9 (human).** Native ligand S-warfarin, crystal pose -9.40; parent aminophenazone -6.88.
- The saturated-antipyrine DASA's open form scores -7.78 (diethylamine) and -9.37 (indoline), 0.9 and
  2.5 better than the parent, but with its core 2.5-2.8 A from the parent's, a different mode.
- **The closed form does not release here:** it stays in the site with 4-5 poses and scores *better*
  than the open form (-8.46 and -10.31). The pocket is large enough to take it.

**Reading across the three proteins.**
1. The best lead: the open DASAs of phenylbutazone-nor and oxyphenbutazone-nor in COX-2 dock in the
   site with the pyrazolidinedione core 0.4-1.0 A from where the parent's core docks, three of four
   scoring as well as or slightly better than the parent. Removing the butyl group alone moves
   phenylbutazone's core 1.15 A, so this is about as steady as the edit itself.
2. Release depends on the pocket. In the narrow COX channels the closed zwitterions put no pose in the
   site for these two scaffolds (0 of 18 poses per scaffold and donor in COX-2, 0 in COX-1), while
   still scoring about -6 to -8 elsewhere in the box. In CYP2C9's larger pocket the closed form stays
   and scores better. So "the closed form lets go" is a statement about these narrow channels, not a
   general property of the switch.
3. COX-1 is the weaker test: the structure is ovine, the ibuprofen site is small, and the baseline
   fails for the two most relevant drugs.
4. The saturated-antipyrine DASA reaches every site but never binds the way the parents do, and it
   stands for four drugs it was not derived from, so it says something about that scaffold only.

**Why these are leads and not findings.**
- *Noise is unmeasured.* One seed per job. The differences that matter (0.4-0.5 kcal/mol better than
  the parent) are smaller than Vina's usual error, so "equal to the parent" is the defensible
  reading, not "better". Seed replicates on a small sample will measure it.
- *Size.* The DASAs have 30-35 heavy atoms against 23-24 for the parents, so matching the parent's
  score costs about ten extra atoms: ligand efficiency drops from 0.39-0.42 to 0.26-0.30.
- *No electrostatics.* Vina cannot see charge, so the closed form's absence from the COX sites comes
  from shape and size (a bulky three-dimensional molecule in a narrow channel), not from its charge
  separation. These results cannot support a claim about the zwitterion's charge, and the CYP2C9
  result shows shape alone does not guarantee release.
- *No decoys yet.* Whether -9.8 means anything for a drug-like molecule in COX-2 is not known.
- *Species and site.* COX-2 is murine and COX-1 ovine. The in-site test uses celecoxib's, ibuprofen's
  or warfarin's footprint, which is a proxy for the true pocket.

**The figures** (`results/figures/`, regenerate with `scripts/make_results_figures.py`; each PNG has a
CSV of the plotted data beside it, which is the table view). Blue, orange and aqua are the validated
palette's first three slots (aqua is below 3:1 contrast on the light surface, so every figure has a
legend or direct labels as well); gray is the neutral reference.
1. `results_1_retention.png` - per protein, each drug and donor on one rail: parent (gray diamond),
   open DASA (blue), closed DASA (orange). A hollow marker means the best pose is outside the site; the
   number is then its best score elsewhere in the box. Thin vertical line: the native ligand's score.
2. `results_2_binding_mode.png` - open DASAs only. Score gap to the parent (x) against how far the ring
   core is from the parent's (y). The shaded region is "same pocket, mode and score as the parent";
   only the phenylbutazone-nor and oxyphenbutazone-nor points fall in it. Rows with no in-site parent
   (phenylbutazone and oxyphenbutazone in COX-1) are not plotted, and a footnote says so.
3. `results_3_pose_map.png` - heatmap of how many of the 9 poses sit in the site, per molecule and
   protein. The closed rows for the two nor scaffolds read 0 in both COX sites.
4. `results_4_size.png` - score against heavy atoms with ligand-efficiency guide lines: the DASAs sit
   near 0.30, the parents near 0.40.
5. `results_5_controls.png` - how well each protein's native ligand was recovered: five of six at the
   top rank, CYP2C8 at rank 3.
`--basis all` (used for the committed figures once the sweep finished) adds albumin, AHR and CYP2C8 panels
to figures 1, 3 and 4. Figure 2 stays on the brief's three proteins, since a scatter takes at most three
hues.

## Stage 5 results: the literature-guess sweep (edaravone and eltrombopag; 32 dockings, all finished)

These two drugs had no target in the brief, so each was docked into proteins chosen from the
literature (`literature_targets` in `configs/drug_targets.yaml`, with the evidence string for each).
They are guesses about where the drug might bind, so they carry less weight than the brief's targets.
Same scoring, same seed (1234), same thresholds. CYP2C8 is the weakest: its redocking control put the
native pose at rank 3, 6.1 A off at rank 1 (best 1.4 A), so its in-site counts are lower confidence.

| Protein | Drug | Donor | Parent | Open DASA (in-site poses, core from parent's) | Closed DASA (better enantiomer, in-site poses) |
|---|---|---|---|---|---|
| albumin (2BXD) | edaravone | diethylamine | -6.57 | -8.21 (7, 0.8 A) | -8.72 (7) |
| albumin | edaravone | indoline | -6.57 | -10.06 (7, 4.8 A) | -9.75 (4) |
| albumin | eltrombopag | diethylamine | -10.32 | -7.94 (4, 2.3 A) | -8.32 (4) |
| albumin | eltrombopag | indoline | -10.32 | -9.69 (7, 2.3 A) | -9.48 (2) |
| AHR (7ZUB) | edaravone | diethylamine | -7.60 | -9.15 (4, 3.4 A) | -8.77 (8) |
| AHR | edaravone | indoline | -7.60 | -7.88 (2, 4.2 A) | -9.68 (4) |
| CYP2C8 (2VN0) | eltrombopag | diethylamine | -10.61 | -7.71 (2, 3.2 A) | -8.62 (9) |
| CYP2C8 | eltrombopag | indoline | -10.61 | -8.49 (4, 3.8 A) | -11.96 (7) |

**What it shows.**
1. *The closed form never releases here.* In all eight protein-and-donor pairs it keeps 2-9 of 9 poses
   in the site, and in five of the eight it scores better than the open form; in the other three it is
   within 0.4 kcal/mol. These three sites are large (albumin's drug site, AHR's PAS-B pocket, CYP2C8's
   cavity), which matches the CYP2C9 result and contrasts with the narrow COX channels.
2. *Eltrombopag does not keep its binding.* Its parent is a strong, large (33 heavy atoms) binder, and
   its open DASA scores 0.6-2.9 kcal/mol weaker in every protein, always in a different mode (core 2.3-3.8 A).
3. *Edaravone looks better than it is.* One pair does match the parent's mode, edaravone with
   diethylamine in albumin (core 0.8 A, 1.6 kcal/mol tighter than the parent). But edaravone is tiny (13
   heavy atoms, efficiency 0.51-0.58) and these sites are big, so a molecule more than twice its size
   scores better almost regardless of how it binds; ligand efficiency falls to 0.28-0.38. This is a
   statement about size, not about retained binding, and AHR is a long shot to begin with (edaravone's
   AHR link is a literature suggestion, and its parent scores -7.6 against -12.7 for the native ligand).
4. So the sweep adds no clear positive lead. The COX-2 results for the phenylbutazone and
   oxyphenbutazone scaffolds remain the only ones where an open DASA keeps both the site and the
   parent's mode.

## Seed replicates: how far a score moves by chance (planned, not yet run)

The base run used one seed (1234), so nothing yet says how much a score or a pose count moves when the
search is restarted. The differences that carry the COX-2 lead are a few tenths of a kcal/mol, which
may be inside that spread. `configs/seed_replicates.yaml` lists the dockings that conclusions lean on,
29 per seed, repeated with seeds 2718 and 3141 (three seeds in all, so each molecule and protein has
three scores). `scripts/dock_panel.py --replicates configs/seed_replicates.yaml` runs them, each seed in
its own folder (`results/docking/stage5_seed<seed>`); the base run is never touched, and a guard refuses
to run a different seed into a folder that holds results from another one. About 21 minutes per seed
(timed from the base run).

| Site | Molecules | Why |
|---|---|---|
| COX-2 (16) | phenylbutazone and oxyphenbutazone: parent, nor analog, both open DASAs, all four closed enantiomers | the lead: open DASA matches the parent and the closed forms have no pose in the site |
| COX-1 (2) | the same two parents | they put no pose in the site, so their DASAs have no baseline |
| CYP2C9 (7) | aminophenazone, and the saturated-antipyrine DASA open and closed (both donors) | the contrast: the closed form stays and scores better |
| albumin (4) | edaravone, its diethylamine open and both closed forms | the one sweep pair matching the parent's mode, possibly only because of size |

Left out on purpose: the saturated-antipyrine DASA in the COX channels (a different mode, no claim
depends on it), eltrombopag everywhere (weaker than the parent regardless), edaravone in AHR and with
indoline. A tenth of a kcal/mol cannot change what is said about them.

**What will be reported, fixed before the data are in.** The standard deviation of the best score over
the three seeds for each docking, and the pooled value across all 29; the range of in-site pose counts
(does "0 of 9" stay 0?); and whether each lead's retention verdict is the same under every seed. A
parent-to-DASA gap smaller than twice the pooled spread is called a tie, not an advantage or a
disadvantage. A verdict that changes with the seed is reported as unstable.

**What it cannot show.** This measures only the search's randomness at a fixed receptor, ligand state
and scoring function. It says nothing about whether the scoring function is right (no electrostatics,
rigid receptor, fixed protonation), so a small spread would not make a score accurate.

## How the score works, and what it cannot see

**What we run.** AutoDock Vina 1.2.7 with its own empirical scoring function (`sf_name="vina"`, set
explicitly in `engine_runner.py`); not the AutoDock4 force field and not Vinardo.

**Search and score are separate.** The receptor is rigid and the ligand is flexible inside the
box. Vina starts from random placements and repeatedly takes Monte Carlo steps followed by local
(BFGS) optimisation, `exhaustiveness` times (we use 32), and returns up to 9 distinct poses ranked
by score. With a seed this is reproducible.

**The score.** A sum over ligand-receptor atom pairs within 8 A, each a function of the gap between
the two atoms' surfaces: two short-range attractive "steric" terms, a repulsion term for overlap, a
hydrophobic term (hydrophobic atom with hydrophobic atom) and a hydrogen-bond term (donor with
acceptor). The weights were fitted by the authors to measured affinities of known complexes. The
favourable interaction energy is then discounted for flexible ligands, so more rotatable bonds
means a smaller (less negative) score. Units are kcal/mol, more negative means predicted tighter.
Per pose, the engine reports total, intermolecular, internal, flexibility and internal-best-pose
energies. In the outputs here, total = intermolecular + flexibility term: ibuprofen -9.20 + 1.92 =
-7.29, and a crystal pose from the removed tubulin test -7.55 + 2.87 = -4.68.

**What the number is.** A score built to put poses in the right order and give a rough affinity,
not a measured affinity. From memory (not measured here) its error against experiment is of the
order of 2 kcal/mol or worse, and it ranks different molecules poorly. There is no pass/fail
threshold for "binds"; a raw -8 means little without knowing what unrelated drug-like molecules
score in the same pocket, which is why stage 5 uses decoys.

**What it cannot see, and why that matters here.**
1. *No electrostatics.* Vina does not use partial charges; charged groups act only through their
   atom type (hydrogen-bond donor or acceptor, hydrophobic or not). The open-to-closed DASA switch
   is mainly a charge separation (neutral push-pull triene to zwitterion). Vina can respond to the
   change in shape and hydrogen-bonding pattern but not to the charge change itself. This is the
   most important limit for the project's question.
2. *Rigid receptor*, so no induced fit; truncated side chains were repaired crudely (stage 4).
3. *No explicit water*, and no entropy beyond the rotatable-bond term.
4. *No metal-coordination term*, so ligands that bind the CYP2C9 heme iron are mis-scored.
5. *Protonation is fixed as drawn.* Acidic parents (phenylbutazone and its nor analog) are probably
   anionic at pH 7.4 but are docked neutral.

**How we test it.** (a) Redock known ligands: all 4 remaining sites pass (a fifth, tubulin, failed and was dropped). (b)
Stage 5: dock drug-like decoys and express each ligand's score relative to them. (c) Compare open
and closed in the same pocket, against the seed-to-seed noise of the score. Operationally,
"binds" will mean "scores better than property-matched decoys in the intended site"; "no better
than decoys" is a valid negative result.

## Open items (verify before they go in a proposal or report)

- **Open-form geometry and trans closed form** are my reading of the DASA literature, not checked
  against a structure (flagged `# VERIFY` in `dasa_builder.py`).
- **Protonation states.** Phenylbutazone and its nor analog (pKa around 4.5 for phenylbutazone, from
  recall) are mostly anionic at pH 7.4, and edaravone is partly so. Everything is built in the
  neutral drawn state. Anionic variants of the acidic parents and nor analogs should be added
  before docking against COX, where the carboxylate-like binding mode matters.
- **Scoring the closed form.** Score it as the better of its two enantiomers, so a predicted
  release is not an artefact of docking the wrong one.

- **Plasma-binding premise** (parked: albumin is no longer in the docking plan). The brief says classic pyrazolones bind plasma proteins weakly,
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
