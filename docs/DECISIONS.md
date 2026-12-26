# Decisions: methods, data and licenses

What was decided with the user, when, and why. The short list of what must never ship or be
imported is in `CLAUDE.md`; each application's own rules are in its folder's `CLAUDE.md`. Read the
section here before you change a method, add a dependency or add data. Structural decisions are in
[ARCHITECTURE.md](ARCHITECTURE.md), "Decisions". A new decision gets its section here, with its date;
if it forbids something, it also gets a line in the right `CLAUDE.md`.

## Shared

### pKa

pKa: chemsuite's own model of Uni-pKa's design, trained on pKaHub's data in WSL and run in numpy
(`chemsuite/chem/ionization/unipka/`, `docs/UNIPKA_PLAN.md`); it replaced MolGpKa everywhere
(U5, 2026-11-18). Every pKa used to train or test it is measured in water (no cosolvent,
non-aqueous or extrapolated values). pKaHub is an aqueous compilation (Sipos-Szabó et al.,
JCIM 2026: cosolvent over 5% excluded), so its shipped sources qualify; any new source must
be checked. The app's weights are released as GPL-3.0-or-later (GitHub release
`pka-weights-N`, with Uni-Mol's MIT license, since they are fine-tuned from its backbone, and
a NOTICE), shipped in `chem/ionization/unipka/data/` (84 MB) and pinned by size and SHA-256 in
`chem/ionization/unipka/weights.py`, which a test checks.
Never add torch to the app. Uni-pKa's published weights, and the iBonD, DataWarrior
and IUPAC pKa data, never ship (licenses).

### Torsion Explorer

Torsion Explorer (Q0, gates frozen 2026-12-11, `docs/torsions/q0-review.md`): chemsuite's own
torsion library mined from COD's chemical structure collection (CC0; cite Vaitkus et al.,
J. Cheminform. 2023, and credit the original authors in a NOTICE). The CSD, DataWarrior's
statistics and the Hamburg Torsion Library (no license stated) are never used. COD's SDFs
live in `samples/torsions/` and are never committed; Wang's ligands are measurement only.
Coverage (90% of bonds read with neighbors) is Q1 work, not frozen. The shipped library
leaves out the 10% COD hold-out (decided 2026-12-11), so it stays a test set; do not rebuild
it on every compound.

### 3D pharmacophores

3D pharmacophores (H0, 2026-12-01, `docs/PHARMACOPHORE_PLAN.md`): chemsuite's own Qt-free
engine (`chemsuite/chem/pharmacophore/`: shared chemistry since H7, 2026-12-23, because the table
screens by one too; what needs a protein structure — `receptor.py`, `annotate.py` — stays in
`apps/viewer/pharmacophore/`) on numpy, scipy and numba, with RDKit for perception
only. **CDPKit is a benchmark comparator, never the engine** (no wheel on Windows 3.11/3.13, macOS
Intel or Linux arm): `CDPL.Pharm` is imported by `scripts/review/pharm_bench.py` only, never by
the app, and a test holds that. The feature scheme is Phase's
six types (A, D, H, N, P, R) plus exclusion spheres, an optional direction on A, D and R, and
a seventh metal type kept internally: they map one-to-one onto MOE's and LigandScout's, which
is what makes the exports faithful. An **eighth internal type, XB**, carries a halogen-bond
donor directed along C–X (agreed 2026-12-01: a halogen bond is directional and is not a
hydrophobe); LigandScout has the feature, MOE does not, so `.ph4` drops it and the user guide
says so. Perception SMARTS are adapted from RDKit's
`BaseFeatures.fdef` and ship as `pharmacophore/data/features.json` with RDKit's BSD notice
beside it (as `amber_charges.json` does with PDB2PQR's). **A molecule being matched offers more
than a hypothesis is built from** (`perceive.probe` against `perceive.perceive`, the user's call
2026-12-23): a hydrophobe on every aromatic ring that has none, because the fdef calls only an
all-carbon ring hydrophobic while CDPKit and LigandScout sum atom hydrophobicity and so put
hydrophobes over heteroaromatic rings — without it an imported `.ph4` or `.pml` finds no hits
(measured in `docs/pharmacophore/h7-review.md`). `perceive.counts`, which the library screen's
prefilter decides on, counts what `probe` offers, never less. The `.ph4` and `.pml` readers and
writers are **clean-room** from third-party parsers' behavior (Schrödinger's
`phase_convert_MOE` is All Rights Reserved: its behavior is read, no code copied; Pharmit's own
license is unsettled, so it is a design reference only and its files are not used as fixtures
until that is settled; pmapper is BSD-3). No vendor round trip is verified, and the user guide
says so. Phase's survival-score weights could not be verified and are not copied. DUD-E and
LIT-PCBA state no license: fetched into `samples/pharmacophore/` for local measurement only,
never committed or shipped.

### Semi-empirical QM

Semi-empirical energies and ligand strain (X0, decided 2026-12-23, `docs/QM_PLAN.md`): **GFN2-xTB
through Grimme's `xtb` binary**, run as an external program over files as gnina and AutoDock Vina
are, never imported into the app's interpreter and never a pip dependency. tblite (no optimizer
front end) and MOPAC/PM7 (weaker on the non-covalent interactions and conformer ranking medicinal
chemistry needs) were considered and are out. xtb is **LGPL-3.0-or-later** and is redistributed
unmodified, so it may ship beside GPL-3.0-or-later code; its license and a NOTICE naming the
version, the upstream tag and where its corresponding source is go in the folder with the binary, as
`apps/viewer/dock/bin` does for Vina. **Nothing of xtb ships in the installer**: it is downloaded on
request from a release of chemsuite's own, pinned by SHA-256, or pointed at in Settings ▸ External —
upstream publishes no macOS binary at all, and a bundle would cost tens of MB per platform against
the size check in `ROADMAP.md` §1. The release holds conda-forge's own
files, and only for a platform whose build has been run (macOS so far): any other is unpinned in
`install.ARCHIVES` and the download refuses.
Cite Bannwarth, Ehlert & Grimme (*JCTC* 2019, 15, 1652) and, for GFN-FF, Spicher & Grimme
(*Angew. Chem. Int. Ed.* 2020, 59, 15665). **It is a semi-empirical layer, not a QM stack**: no DFT,
no basis sets, no Gaussian, GAMESS or ORCA, and pyscf stays the build-time WSL script `MD_PLAN.md`
D6 makes it. Strain is **local** — the pose against its own nearest minimum, not against a conformer
search — so that it needs no search and cannot be moved by one; global strain is a later, separately
labeled column. **Open-shell molecules are refused**, not run as singlets, and so are a molecule
with implicit hydrogens, an element past radon, a run that did not converge, an optimization that
ended above where it began and, since 2026-12-25, **one that changed the molecule's bonds**
(`chem/qm/intact.py`, with the user): in the gas phase GFN2 moves a zwitterion's proton across or
takes the molecule apart and exits 0, so most zwitterions now get no gas-phase number rather than
another molecule's. Measured in `docs/qm/x4-review.md` X4c: 9 of 10 gas-phase relaxations of five
small amino acids changed the molecule and 0 of 10 in water, no strain that is still reported
moved by anything (0.000000 kcal/mol over 450 ligands), and the bounds — 1.3× the covalent radii
for a broken bond, 1.15× for a formed one — are measured against 9,064 real geometries, of which
one is flagged. **X0's gate 5 was reworded for it** (with the user, 2026-12-25): its charge
column is unchanged at 10 of 10 and its last column now says which four refuse to relax and why. LigBoundConf 2.0 is the benchmark set, fetched into `samples/qm/` for
local measurement only; its dataset card states **Apache-2.0**, the original LigBoundConf it derives
from (Tong & Zhao, *JCIM* 2021) states none that was found, and neither is committed or shipped
either way. The code is shared (`chemsuite/chem/qm/`), both applications having a use for it from
X2 on: the viewer measures a docked pose, the table a column of 3D structures. Each application
keeps its own dialog and job (`apps/viewer/commands/qm`, `apps/table/tools/strain`).

**The pinned version is 6.7.1, and a newer one is not taken on trust** (measured 2026-12-23,
`docs/qm/x0-review.md`): xtb **6.8.0**'s conda-forge macOS build fails every drug-sized geometry
optimization tried, inside a second, while 6.7.1 does all of them, and single points succeed on both, so the failure shows only on the thing the layer
exists for. It is not chemsuite's doing: a bare `xtb input.xyz --opt` fails identically with a plain environment and at 1, 2 and 4 threads. The cause was not found, and
6.8.0 was not tried on Windows or Linux. Moving the pin means running
`scripts/review/qm_bench.py` against the new build first. **A build known to be broken is named,
not refused** (2026-12-24): the Settings ▸ External row says what it found and warns, and the run
goes ahead — chemsuite does not turn down somebody else's build on one platform's evidence.

**Strain is measured in the gas phase, and the pose's hydrogens settle first** (X1, the user and
the measurement, 2026-12-24, `docs/qm/x1-review.md`). Gas phase rather than ALPB water because a
pose and its relaxed form are so nearly the same molecule that a continuum solvent mostly cancels,
and because nothing had been measured in solvent to compare against; neither the method nor the
solvent is a field of the dialog, so that one document's strains can be read against each other.
Before the energy is taken the pose's hydrogens and bond lengths settle with its **heavy atoms
restrained at 0.1 Eh/Bohr²** — measured as it stands a docked pose reads 60 kcal/mol, which is a
charge for the hydrogens meeko placed rather than a strain, and `$fix`ing the heavy atoms outright
makes xtb fail to converge on two poses in five. 0.1 is the loosest restraint that held every
ligand measured within 0.15 Å of where the chemist put it; at 0.02 one moved 0.29 Å, far enough to
be another pose. The number is therefore **calibrated, not absolute** — a deposited crystal pose
reads about 7 kcal/mol and a Vina pose about 12 — and the user guide says so rather than letting a
chemist read 8 as "strained". **xtb's Download… sits in Settings ▸ External** beside its path, as
REINVENT's priors do, so the path, the version and the warning are in one place.

**A relaxed torsion scan is walked by chemsuite, never by xtb's `$scan`** (X4a, measured
2026-12-24, `docs/qm/x4-review.md`). xtb's detailed input has a `$scan` block that says it performs
exactly this calculation; on 6.7.1 it **runs and moves nothing** — a frame per step into
`xtbscan.log`, every frame the geometry it started from at the energy it started at, the bias
energy climbing while the unbiased energy never leaves its starting value, exit code 0 and no
warning. A caller trusting it would hand a chemist a dead-flat profile and call it a measurement,
so `chem/torsions/gfn2.py` walks the circle itself, one constrained `run.optimize` an angle — which
also leaves the walk's shape chemsuite's own to choose and measure. **A dihedral is held at 2.0
Eh/rad², not xtb's 0.5, and every point is checked**: the constraint is a harmonic bias rather than
a restraint, so the optimizer can settle short of the angle it was asked for and report the energy
of wherever it stopped. At 0.5 a point drifted 2.5° and at 2.0 the worst was 0.6°, at no cost in
time, and past 5° the profile is **refused by name** rather than read at angles its energies do not
belong to.

**GFN2 is asked for one bond at a time, and both curves are then drawn** (X4b, with the user
2026-12-25). X4a measured what a GFN2 bond costs — **24 s at the median, 121 s at the ninetieth
and 222 s at the worst, about 19 times MMFF94's** — and that settled the surface. A remembered
MMFF94/GFN2 setting in the two torsion panes was declined: once it was set to GFN2 every bond
picked would cost a minute of xtb, which turns clicking a bond into an expensive act with
nothing to say so. Instead a flat **Scan with GFN2** button appears on a picked bond that has
no GFN2 curve yet, and goes once it has; it is hidden where xtb is not set up, rather than
offered and failed. The scan **runs as a queued, counted, cancellable job** rather than quietly
off the window's thread as MMFF94's second or two does, because a minute is long enough to be
owed the status bar, the Log and a Cancel. And **both curves stay on the plot**, GFN2 solid and
the force field's faint and dashed, because the disagreement is what the minute was spent on:
the two sit 3.8 kcal/mol apart at the median, their barriers correlate at only 0.57, and GFN2
puts the lowest point more than 30° from MMFF94's on 14 of 30 bonds. Which curve is which is in
the plot's tooltip, a pane carrying no explanatory text of its own. **One thread**, as every
GFN2 number in chemsuite is, so a pane's curve is the one the Strain column and the benchmark
give on either machine.

**The scan is offered in water as well as in the gas phase, and gas phase stays first** (X4c, with
the user 2026-12-25). Strain's gas-phase rule exists so that a column can be read down; a torsion
profile is read by itself, and it is where a gas-phase energy misleads most, since turning a bond
is what makes and breaks an internal hydrogen bond. So **Scan with GFN2** opens a menu, In Gas
Phase and In Water (ALPB through `run.Options.solvent`), and strain and conformer ranking stay as
they were. It is one button with a menu, not two buttons, because the Browser's pane is narrow
and shares the line with Fix Bad Torsions and Reset Angle. A profile's label carries its solvent
(`gfn2.labeled`), and the two are kept side by side: with both, water is drawn over gas rather
than over MMFF94, so that only the solvent differs between the curves.

**Tautomers are ranked within one charge, in water, as ΔE, and a near-tie is not an answer** (X5a,
with the user 2026-12-25). Three choices, each against an alternative that was declined.

*Within the molecule's own net charge*: two forms with the same number of protons need nothing but
their two energies, since everything constant about the molecule cancels. A protomer against its
conjugate base needs the free energy of a proton in water, which is a **fitted** quantity GFN2 does
not supply — so protomers are X5b's problem, they are measured against the pKa weights chemsuite
already trained (`docs/UNIPKA_PLAN.md`), and the plan says in advance that losing to those weights
is a result and not a surprise.

*In water, not the gas phase* — the one number in this layer where the solvent is not optional,
and the deliberate exception to strain's gas-phase rule. A tautomer equilibrium is a
charge-separation equilibrium as often as not, and the gas phase is exactly where `intact.py`'s
proton transfer fires; `run.optimize` applies that check itself, so a form that relaxed into
another form is refused by name rather than counted as its product.

*ΔE, not ΔG*, labeled as an energy as strain and MM/GBSA are. A tautomer ratio in solution is
strictly a free energy and the thermal part is missing, which is the nearest this project comes to
needing the Hessians it keeps out of scope. It is **tested rather than argued**: gate 5 of
`docs/qm/x5-review.md` measures whether the thermal correction changes the ranking, and only a
failed gate 5 opens that phase. Measured 2026-12-26: it changes the order on 3 of 70 pairs and the
hit rate by one, so that phase stays closed.

*Measured, and not shipped* (2026-12-26): GFN2 picks the measured form on 66% of 203 aqueous pairs and
RDKit's canonical tautomer on 74%, so there is no tautomer column. **Protomer energies (X5b) are closed
too**, with the user: they rest on the same energies, 3.2 kcal/mol off at the median, which is more
than two pKa units, and the trained pKa model's RMSE is 0.81. `chem/qm/tautomers.py` is kept as what
the review measures.

*A near-tie is reported as one.* Two forms within 1.0 kcal/mol (`tautomers.NEAR_TIE_KCAL`, below
GFN2's own ~1.7 kcal/mol solvation error) give **no dominant form** — "chemsuite cannot tell these
apart" — rather than whichever came out lower. The alternative, reporting the lower form with a
small gap beside it, was declined for the reason every refusal in this layer exists: a number a
chemist cannot distinguish from noise is read as a result anyway.

*The benchmark is Tautobase* (Wahl & Sander, *JCIM* 2020, doi:10.1021/acs.jcim.0c00035), aqueous
pairs only. Its Figshare record states **CC BY-NC 4.0** and it is published as a DataWarrior file
— two things this project bars from the repository — so it is treated as SAMPL6–8 and the Novartis
pKa sets are: **evaluation only**, fetched into git-ignored `samples/qm/`, never committed, never
shipped, never trained on. Nothing of it is redistributed, which is what makes the non-commercial
term compatible with GPL-3.0-or-later code that merely measures against it.

### Atom names

Atoms are named by element and index counting from zero (`C7`) everywhere the user sees
them: Top Site and Worst Bond columns, the Browser's lists and its 3D tooltip (decided
2026-12-11).

## The table

### Sketcher

The sketcher is original code that uses Ketcher (Apache-2.0) only as a reference for its
rules. Never use MolManager's `iupac_*` modules. Every rule reused from MolManager needs a
cited source and tests.

**Where a drawing is kept** (decided by the user, 2026-12-26). A cell holds chemistry only. Its full
drawing (colors, bond styles, layout, annotations) is saved beside it in the `.csd`, as JSON of the
drawing model (`chem/sketch/drawing_data.py`), and is used only while it is still the cell's own
structure. An edit that does not come from the sketcher drops it. What is not one compound or
reaction, such as a multi-step scheme, is a CDXML file: the sketcher has no file format of its own.
Annotations never go in a molfile, where other programs would drop or misread them, and the cell is
not CDXML, so that no tool needs the CDXML reader to get a molecule.

### QSAR

Auto QSAR/QSPR is chemsuite's own engine on numpy, scipy and scikit-learn
(`chemsuite/apps/table/qsar/`, `docs/QSAR_PLAN.md`, decided 2026-11-23). QSARtuna (Apache-2.0) is the
design reference, never a dependency; QSPRpred and Optuna are out. **chemprop and torch stay
out of the app**, so there is no neural candidate in the zoo; chemprop may come back only as
an optional external engine with its own interpreter, like OpenMM. Models are fitted with
scikit-learn and **applied in numpy**: a `.csqm` archive is a `.npz` plus a JSON manifest,
read with `allow_pickle=False`, and the export refuses to write when the numpy prediction
differs from scikit-learn's by more than 1e-9. The app never loads a pickle; "Export for
Python" writes one for use outside chemsuite and nothing reads it back.

## The extractor

### Recognition

- **MolScribe reads, DECIMER Segmentation finds** (`docs/extractor/bench.md`, `m0-review.md`). Both
  run as ONNX graphs in `onnxruntime` (MIT); torch and TensorFlow stay out of the app. Their code is
  MIT and is ported in part; MolScribe's weights are MIT, DECIMER's CC BY 4.0. The marks network is
  ours. Licenses and changes: `recognize/data/`.
- **PaddleOCR's PP-OCRv6 small networks read text that is only a picture** (Apache-2.0), run directly:
  the `rapidocr` package would bring OpenCV. Measured in `docs/extractor/m4-review.md`.
- **The weights are downloaded, not shipped** (695 MB): release `extractor-weights-1`, each file
  pinned by SHA-256. A changed file gets a new release and folder name, never the same one.
- **pypdfium2** (Apache-2.0 or BSD-3, PDFium BSD-3) draws pages; PyMuPDF is AGPL. **Pillow** reads
  the patents' TIFFs. No OpenCV: what is needed of it is a few lines of numpy and SciPy.
- **A patent's ChemDraw file is used, its MOL file is not:** on 150 patent drawings the
  first agreed with MolScribe on 145, the second on 122, because it drops labels such as OMe and Boc.
  Neither is the truth: both readings are kept.

## The Protein Viewer

### Protein preparation and simulation dependencies

Proteins: PDBFixer and pdb2pqr are dropped; there is no `chemsuite[protein]` extra; propka
and meeko are light pip dependencies; OpenMM and openfe never share the app's interpreter.

### Surface electrostatics

Surface electrostatics use Amber's RESP charges (Cornell et al. 1995, kept by ff14SB) from
PDB2PQR's `AMBER.DAT` (BSD-3), shipped as `apps/viewer/look/data/amber_charges.json` with
PDB2PQR's license beside it (`scripts/build_amber_charges.py`); only the numbers, never
pdb2pqr itself.

### Protein alignment

Protein alignment (`docs/ALIGN_PLAN.md`, decided 2026-11-26): MSA is chemsuite's own numpy
progressive aligner, gated against MAFFT L-INS-i on accuracy and speed; MAFFT is not bundled
(its extensions bundle carries Vienna RNA's non-commercial terms, never used) and T-Coffee is
out (non-commercial). BLOSUM/PAM matrices ship as data from NCBI's `blast/matrices` files,
cited (Henikoff 1992, Dayhoff 1978) and pinned by SHA-256. BAliBASE, PREFAB, SABmark,
HOMSTRAD and qscore state no license: they are fetched into `samples/align/` for local
measurement only, never committed or shipped. The comparators (MAFFT, FAMSA, MUSCLE 5) live
in a WSL conda env, `cs-align-bench`, never in the app. The DP kernels are numba (a direct
dependency since 2026-11-26): numpy took 8–11 s for the 1,225 pairs of 50 × 400 aa, numba 0.7 s
(`docs/align/a0-review.md`).

### Fetched structures

Fetched structures (A6, 2026-12-01): AlphaFold DB models are CC-BY-4.0 and PDB-REDO's files
are copyright-free with credit to PDB-REDO and the original authors; both are fetched on
request only, never shipped, and the credit is kept in the structure's `meta`.
Data computed from AlphaFold models may ship with credit in a NOTICE, as Annotate's nuclear
receptor LBD and trypsin-like profiles do (2026-12-21); the models themselves never do.

### Annotate

Annotate (called Family Regions until 2026-12-21; F0, approved 2026-12-09,
`docs/families/f0-review.md`): Pfam's seed
alignments (CC0) and UniProtKB sequences (CC BY 4.0, with UniProt's copyright statement in a
NOTICE) ship as the families' data, built by `scripts/build_families.py`. KLIFS and KinCore
state no license: they are fetched into `samples/families/` for measurement only, never
shipped, and no KinCore code is read for copying. Modi & Dunbrack's criteria are implemented
from the paper and cited. GPCRdb (CC BY 4.0 data, Apache-2.0 code) may ship with credit in F4,
each file's source checked then. The F1 gates in the review are frozen. Kinase conformation
(F3, approved 2026-12-10): Modi & Dunbrack's (PNAS 2019) Table S2 centroids are typed from
the paper and cited, no file copied; its Dataset S1 (the article's SI, CC BY-NC-ND 4.0) is
fetched into `samples/families/` for measurement only, never committed or shipped; no
Zenodo script or KinCore code is read.

### Zinc in MD

Zinc in MD (D6 phase C, 2026-12-09, `docs/MD_PLAN.md`): the first model is Macchiagodena et
al.'s polarized residues, the numbers typed from the papers (JCIM 2019, ACS Omega 2020), no
file copied. ZAFF ("copyrighted by authors") is fetched only for measurement and never
shipped. MCPB.py, Gaussian and GAMESS never enter the app. A later bonded model is our own
(Seminario on a pyscf Hessian in WSL). The structural-zinc deposits live in
`samples/prepare/zinc/` and are not committed.

### Density maps

Density maps (V0, approved 2026-12-10, `docs/density/v0-review.md`): PDB and EMDB maps are
CC0, fetched on request only (PDBe `entry-files`, EMDB), never committed or shipped, with the
credit kept in `meta`; benchmark maps live in `samples/density/`. gemmi, already a
dependency, is the reader, behind chemsuite's own header pre-check, which refuses a map whose
float32 size on the larger of its stored and cell grids passes 1 GiB before gemmi allocates.
No comparator (mrcfile, scikit-image) becomes a dependency. The V1 gates are frozen.

### Pocket detection

Pocket detection (P0, `docs/POCKET_PLAN.md`, `docs/pockets/p0-review.md`, decided and first
measured 2026-12-23, the second clustering pass measured 2026-12-24): the geometry is **alpha
spheres written from the paper** (Le Guilloux,
Schmidtke & Tuffery, *BMC Bioinformatics* **10**:168, 2009) over scipy's Qhull Delaunay
tessellation, in `chemsuite/apps/viewer/pockets`. **fpocket is the comparator alone**: built
from source outside the repository (MIT, `github.com/Discngine/fpocket`; on Apple silicon
`make ARCH=MACOSXARM64`, since its makefile links the Linux molfile library), never bundled,
never imported, and **none of its source is read** — only its `INSTALL.txt`, its makefile and
the coordinates in the `pocket*_vert.pqr` files a run writes. Where chemsuite's rule differs
from fpocket's, the difference is written in the plan and the benchmark judges it.

The benchmark set is the **48 bound structures of the PocketPicker set** (Weisel, Proschak &
Schneider, *Chem. Cent. J.* **1**:7, 2007, Table 1, open access), kept as a list of PDB ids and
ligand codes in `samples/pockets/set.txt` and fetched on request: no structure is committed or
shipped. The measure is that paper's own criterion, a pocket center within 4 Å of a ligand atom,
as fpocket's paper defines it. **fpocket 4.2.5 does not reproduce its paper's 83% rank-1 on that
set** (45.8% measured here, 64.6% with its pockets re-ranked by size), so the comparator is the
build in hand and the published number is not a gate.

**The clustering is two passes**: single linkage at 1.73 Å, then clusters that *face* each other —
twelve pairs of spheres within 2.5 Å, the smaller cluster under 50 spheres — joined before the
floor drops anything. It is worth 14.6 points of Top-n on the set and is what carries P0-a and
P0-b. A pass that goes by shared lining atoms instead, or by a reach without a count, welds the
protein's whole surface into one pocket; both are measured, and **any further clustering idea is
judged on the 48, never on a pair of clusters**.

The druggability score's constants are typed from Schmidtke & Barril (*J. Med. Chem.* **53**,
5858, 2010) and the residue hydrophobicity scale from Monera et al. (*J. Pept. Sci.* **1**, 319,
1995); both papers are copyrighted, live in git-ignored `samples/pockets/papers/`, and are never
committed. P0 ships no score at all — the ranking is the alpha sphere count.
