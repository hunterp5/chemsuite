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

### Atom names

Atoms are named by element and index counting from zero (`C7`) everywhere the user sees
them: Top Site and Worst Bond columns, the Browser's lists and its 3D tooltip (decided
2026-12-11).

## The table

### Sketcher

The sketcher is original code that uses Ketcher (Apache-2.0) only as a reference for its
rules. Never use MolManager's `iupac_*` modules. Every rule reused from MolManager needs a
cited source and tests.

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
