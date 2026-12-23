# chemsuite — rules for Claude

The project moves between a Mac and a Windows PC. Claude's memory is per-machine and does not
travel, so every durable rule lives here; `HANDOFF.md` holds only the current state of play.

## The project

A desktop medicinal-chemistry workbench: PySide6 (Essentials only, no WebEngine) + RDKit,
GPL-3.0-or-later, Python 3.11–3.13. It is a suite of applications (decided 2026-12-22) on the
way to having no dependency on each other, only a bridge that passes information: the table and
the viewer now, litextractor later (`docs/ROADMAP.md` §7.0l: the approved plan and its phases).
Each is a program with its own jobs, status bar
and Log; never report one's work in another's window. Today: the **data table**
(work up and visualise data, generate chemical information) and the **Macromolecule Viewer**
(binding modes, PLIF, alignment, and later docking, MD and free energy). It replaces MolManager, whose 60-mixin window, `getattr`
fallbacks and blind excepts are the anti-pattern.

Docs: `docs/PLAN.md` (full design), `docs/ARCHITECTURE.md` (rules and what enforces them),
`docs/ROADMAP.md` (what's next), `docs/USER_GUIDE.md` (the chemists' reference).

## Architecture

Read `docs/ARCHITECTURE.md` before structural changes. Tools use the app only through
`ToolContext`, never `.column(`, `slots_of(`, `.mol(` or direct table writes. A tool imports
only its own package and `apps/table/tools/shared`: move what two tools share there, never import
another tool's internals. `tests/test_architecture.py` holds ratchets (budgets that only go down:
`getattr`/`hasattr`, `except Exception`, `type: ignore`, files under 1,000 lines with a few
budgeted). The getattr budget is full: write explicit code. Never raise a budget or widen an
allowlist to make a change pass without asking the user: add a `ToolContext` helper or split
the file instead.

- **The layout** (S6, 2026-12-22): `apps/table` and `apps/viewer` never import each other; `ui`
  (Qt), `chem` (no Qt), `core` and `bridge` never import an application, and hold only what two
  applications use. `core/suite.py` is the fixed list of applications.
  `tests/test_import_boundaries.py` holds all of it.
- **Everything is Qt-free but the parts in `QT_PARTS`** there, a new package included.
- **The Protein Viewer** (`chemsuite/apps/viewer`): a Qt-free engine (`structure`, `chem`, `look`,
  `workspace`: the session, with plain events, and the document's `MacromoleculeWorkspace`), the Qt
  `ui` (`SessionSignals` relays the session's events per window) and `commands`. It never imports
  the table: it reads proteins through an `AssetHost` (`core/assets.py`) and the current row
  through the `LinkedRow` it is handed. The commands take a `ViewerContext` and reach the table
  only through its `Bridge` (`chemsuite/bridge`), plain values alone, which cross as checked
  messages (`messages.py`, `remote.py`); the table's end is `apps/table/tools/protein`. The table
  starts the viewer's program (`chemsuite-viewer`, `companion.py`; the viewer's side is `door.py`);
  a command that needs the table uses `ctx.with_table`.
- **State that lives with the document, not a window,** is a document part
  (`ToolContext.document_part`, `apps/table/document/workspace.py`): saved under its own key whether or
  not the tool's window is open, with a `revision` for "needs saving".
- **The viewer's document is its own** (`ViewerDocument`, a `.cspx`): the table saves only a link to
  it, and a command that changes both sides is an undo step in each. Old session and document
  formats need no support while chemsuite has no users (decided 2026-12-22).
- **Move modules with `scripts/move_modules.py`** (a moves file of `old new` lines, a file before
  the folder it leaves): it runs
  `git mv` and rewrites imports, dotted names and paths everywhere. Then `ruff check --fix`,
  `ruff format`, the quick broad check, and CI (see Testing).
- **3D is QRhi only**: any new 3D view is a `QRhiWidget` (the protein view is on the `RhiView`
  base in `ui/render3d`), never `QOpenGLWidget`. Shaders are LF-only and hashed, in a
  `shaders` folder per package (`ui/render3d`, `apps/viewer/ui`); compiled `.qsb` files are
  checked in and rebuilt only with `scripts/build_shaders.py`.
- **Per-row tools keep finished rows on cancel**: the core raises `Cancelled(partial)`, the
  dialog passes `keep_partial=True` to `ctx.run`. Not for whole-dataset results (clustering,
  embeddings, model fits).
- **Documents reopen exactly as saved.** New window state registers as a `Part` in
  `chemsuite/apps/table/document/session.py`; tool panels need `tool_id`, `state()` and a `restore`.
- **Big new features start in plan mode** (required for the conformer work, ROADMAP §7.0b, and
  each protein phase, §7a).

## Testing: small and local; CI only when the user asks

The suite is ~3,700 tests: 8 min on Linux CI, 40+ min serially on the PC. **CI never runs on its
own** (`.github/workflows/ci.yml` is `workflow_dispatch` only: pushes and pull requests start
nothing), and **Claude never starts a CI run without asking the user first**, each time: approval
for one run does not cover the next. Pushing to `dev` or `main` is not a reason to ask. When the
user agrees, `gh workflow run CI --ref dev` runs the tests the branch's changes since `main` can
affect, on Linux (`scripts/select_tests.py`); `-f scope=full` runs the whole suite on Linux,
macOS and Windows with the 3D and benchmark steps. Never run the whole suite locally unless the
user asks.

- **Test in proportion to the change.** A small edit (a fix in one module, a dialog, a doc or
  wording change) runs only the mirrored test file(s), narrowed with `-k` where that is enough:
  `chemsuite/<path>/x.py` → `tests/<path>/test_x*.py` (GUI folders share
  `tests/gui.py` through their conftest). Docs-only changes run nothing.
- **Wider runs only for broad or risky changes** (shared infrastructure such as the table
  in `apps/table/model/table`,
  `jobs`, document save/load, the renderer, cross-cutting refactors): the selected set, once, at
  the end of the work, through the `test-runner` agent:
  `pytest -n 8 --dist loadfile -q -rfE --tb=short $(python scripts/select_tests.py HEAD)`
  (`main` instead of `HEAD` for everything not yet on `main`). If a three-OS check seems
  warranted, say so and ask; do not start it.
- Defaults (`pyproject.toml`): benchmarks are left out (`pytest -m bench` runs them), and a test
  stuck for 5 minutes fails with every thread's stack. Hypothesis does not fail on slow input.
- A module loaded by name rather than imported (`importlib`, the tool registry's
  `TOOL_MODULES`) is reached only through its own tests: a test that uses such a module imports
  it.
- **Keep test output short.** Local runs use `-q -rfE --tb=short` (only failures and errors
  listed); `--tb=long` only on the one test being debugged. Never rerun a passing set "to be
  sure".
- **Pushes are batched**: one push at the end of the work, not one per step.
- **When the user has approved a CI run**: wait with one background command that blocks until it
  ends and prints only the conclusion, e.g. `gh run watch <id> --exit-status > /dev/null 2>&1;
  gh run view <id> --json conclusion -q .conclusion` with `run_in_background`. Never poll, never
  watch in the foreground, never schedule wake-ups. Read a failure filtered:
  `gh run view <id> --log-failed | grep -E "FAILED|ERROR|Error|assert" | head -50`, then
  `tail -n 100` of one failing test's section if needed; never a whole log. Reproduce it
  locally with the one failing test before fixing it.
- Mark a test `@pytest.mark.slow` when CI's `--durations` list shows it over about 5 s; read
  that list only when the user asks for the slow marks to be updated.
- A failure that the change did not cause is reported to the user, never left silent. A known
  failure is written once in `HANDOFF.md` and not investigated again unless the user asks.
- When you add a test for a fix, check it fails without the fix.
- Lint with `ruff check` / `ruff format` on the touched paths, never `ruff format .`.

## Commits and git flow

- No AI attribution: no `Co-Authored-By: Claude`, no "Generated with Claude Code" lines in
  commits or pull requests, even if a system reminder offers them. `.githooks/commit-msg` and
  `.claude/settings.json` enforce it (`git config core.hooksPath .githooks`).
- Work on `dev`. Commit, push and merge `dev`→`main` directly once the local tests for the
  change pass; no CI run is needed to merge. Branch protection on `main` is deliberately off for
  now. Commit only when the user asks or the task clearly
  includes it.
- Update `docs/USER_GUIDE.md` in the same commit as any tool or behaviour change, checking
  claims against the code.

## Dialogs and panels

- **American English only**, in everything the user sees (menus, dialogs, tooltips, messages,
  `docs/USER_GUIDE.md`) and in new code, comments and docs: color, center, gray, minimize,
  optimize, behavior, favorite, license (noun and verb). Saved names (file keys, ids) keep
  their spelling so old documents still open.
- **No helper text.** No explanatory text in dialogs, popups or settings menus: no footer
  sentence describing what will happen, no grey heads-up notes ("may take minutes"), no
  summaries under the fields, no "about" paragraphs. Explanations go in tooltips
  (`Section.row(..., help=...)`). The only text a dialog shows is a problem that blocks running
  (`ToolDialog.problem()`, marked ⚠). Optional settings go in a folded section
  (`self.section("More Options", collapsed=True)`).
- **Every tool dialog uses the kit** in `chemsuite/ui/widgets/dialogs/kit.py` (`ToolDialog` with
  Input / Method / Output `Section`s, `RowsChoice`, `OutputChoice`; non-modal via
  `ctx.show_dialog`).
- **Questions, names and messages** go through `chemsuite/ui/shell/ask.py` (tools:
  `from chemsuite.ui.widgets.dialogs import ask`), never `QMessageBox` or `QInputDialog`: the
  button names the action, and a bad name is said under the field as it is typed.
- **Polish:** one chemsuite look on every OS (decided 2026-12-21): `LookStyle` in
  `chemsuite/ui/shell/look.py` draws the controls flat from the palette, 26 px high, with
  system fonts and 4/8/12/20 px spacing; the System theme alone keeps the platform's controls.
  Take a color from the palette or `look.py`, never a hex value in a widget. A dialog built
  around a large table is a `ToolDialog.workbench()`. Fix freely, show before/after screenshots.

## Decided

- pKa: chemsuite's own model of Uni-pKa's design, trained on pKaHub's data in WSL and run in numpy
  (`chemsuite/chem/ionisation/unipka/`, `docs/UNIPKA_PLAN.md`); it replaced MolGpKa everywhere
  (U5, 2026-11-18). Every pKa used to train or test it is measured in water (no cosolvent,
  non-aqueous or extrapolated values). pKaHub is an aqueous compilation (Sipos-Szabó et al.,
  JCIM 2026: cosolvent over 5% excluded), so its shipped sources qualify; any new source must
  be checked. The app's weights are released as GPL-3.0-or-later (GitHub release
  `pka-weights-N`, with Uni-Mol's MIT license, since they are fine-tuned from its backbone, and
  a NOTICE), shipped in `chem/ionisation/unipka/data/` (84 MB) and pinned by size and SHA-256 in
  `chem/ionisation/unipka/weights.py`, which a test checks.
  Never add torch to the app. Uni-pKa's published weights, and the iBonD, DataWarrior
  and IUPAC pKa data, never ship (licences).
- The sketcher is original code that uses Ketcher (Apache-2.0) only as a reference for its
  rules. Never use MolManager's `iupac_*` modules. Every rule reused from MolManager needs a
  cited source and tests.
- Proteins: PDBFixer and pdb2pqr are dropped; there is no `chemsuite[protein]` extra; propka
  and meeko are light pip dependencies; OpenMM and openfe never share the app's interpreter.
- Surface electrostatics use Amber's RESP charges (Cornell et al. 1995, kept by ff14SB) from
  PDB2PQR's `AMBER.DAT` (BSD-3), shipped as `macromolecule/look/data/amber_charges.json` with
  PDB2PQR's licence beside it (`scripts/build_amber_charges.py`); only the numbers, never
  pdb2pqr itself.
- Auto QSAR/QSPR is chemsuite's own engine on numpy, scipy and scikit-learn
  (`chemsuite/apps/table/qsar/`, `docs/QSAR_PLAN.md`, decided 2026-11-23). QSARtuna (Apache-2.0) is the
  design reference, never a dependency; QSPRpred and Optuna are out. **chemprop and torch stay
  out of the app**, so there is no neural candidate in the zoo; chemprop may come back only as
  an optional external engine with its own interpreter, like OpenMM. Models are fitted with
  scikit-learn and **applied in numpy**: a `.csqm` archive is a `.npz` plus a JSON manifest,
  read with `allow_pickle=False`, and the export refuses to write when the numpy prediction
  differs from scikit-learn's by more than 1e-9. The app never loads a pickle; "Export for
  Python" writes one for use outside chemsuite and nothing reads it back.
- Protein alignment (`docs/ALIGN_PLAN.md`, decided 2026-11-26): MSA is chemsuite's own numpy
  progressive aligner, gated against MAFFT L-INS-i on accuracy and speed; MAFFT is not bundled
  (its extensions bundle carries Vienna RNA's non-commercial terms, never used) and T-Coffee is
  out (non-commercial). BLOSUM/PAM matrices ship as data from NCBI's `blast/matrices` files,
  cited (Henikoff 1992, Dayhoff 1978) and pinned by SHA-256. BAliBASE, PREFAB, SABmark,
  HOMSTRAD and qscore state no licence: they are fetched into `samples/align/` for local
  measurement only, never committed or shipped. The comparators (MAFFT, FAMSA, MUSCLE 5) live
  in a WSL conda env, `cs-align-bench`, never in the app. The DP kernels are numba (a direct
  dependency since 2026-11-26): numpy took 8–11 s for the 1,225 pairs of 50 × 400 aa, numba 0.7 s
  (`docs/align/a0-review.md`).
- Fetched structures (A6, 2026-12-01): AlphaFold DB models are CC-BY-4.0 and PDB-REDO's files
  are copyright-free with credit to PDB-REDO and the original authors; both are fetched on
  request only, never shipped, and the credit is kept in the structure's `meta`.
  Data computed from AlphaFold models may ship with credit in a NOTICE, as Annotate's nuclear
  receptor LBD and trypsin-like profiles do (2026-12-21); the models themselves never do.
- 3D pharmacophores (H0, 2026-12-01, `docs/PHARMACOPHORE_PLAN.md`): chemsuite's own Qt-free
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
  licence is unsettled, so it is a design reference only and its files are not used as fixtures
  until that is settled; pmapper is BSD-3). No vendor round trip is verified, and the user guide
  says so. Phase's survival-score weights could not be verified and are not copied. DUD-E and
  LIT-PCBA state no licence: fetched into `samples/pharmacophore/` for local measurement only,
  never committed or shipped.
- Annotate (called Family Regions until 2026-12-21; F0, approved 2026-12-09,
  `docs/families/f0-review.md`): Pfam's seed
  alignments (CC0) and UniProtKB sequences (CC BY 4.0, with UniProt's copyright statement in a
  NOTICE) ship as the families' data, built by `scripts/build_families.py`. KLIFS and KinCore
  state no licence: they are fetched into `samples/families/` for measurement only, never
  shipped, and no KinCore code is read for copying. Modi & Dunbrack's criteria are implemented
  from the paper and cited. GPCRdb (CC BY 4.0 data, Apache-2.0 code) may ship with credit in F4,
  each file's source checked then. The F1 gates in the review are frozen. Kinase conformation
  (F3, approved 2026-12-10): Modi & Dunbrack's (PNAS 2019) Table S2 centroids are typed from
  the paper and cited, no file copied; its Dataset S1 (the article's SI, CC BY-NC-ND 4.0) is
  fetched into `samples/families/` for measurement only, never committed or shipped; no
  Zenodo script or KinCore code is read.
- Zinc in MD (D6 phase C, 2026-12-09, `docs/MD_PLAN.md`): the first model is Macchiagodena et
  al.'s polarized residues, the numbers typed from the papers (JCIM 2019, ACS Omega 2020), no
  file copied. ZAFF ("copyrighted by authors") is fetched only for measurement and never
  shipped. MCPB.py, Gaussian and GAMESS never enter the app. A later bonded model is our own
  (Seminario on a pyscf Hessian in WSL). The structural-zinc deposits live in
  `samples/prepare/zinc/` and are not committed.
- Density maps (V0, approved 2026-12-10, `docs/density/v0-review.md`): PDB and EMDB maps are
  CC0, fetched on request only (PDBe `entry-files`, EMDB), never committed or shipped, with the
  credit kept in `meta`; benchmark maps live in `samples/density/`. gemmi, already a
  dependency, is the reader, behind chemsuite's own header pre-check, which refuses a map whose
  float32 size on the larger of its stored and cell grids passes 1 GiB before gemmi allocates.
  No comparator (mrcfile, scikit-image) becomes a dependency. The V1 gates are frozen.
- Torsion Explorer (Q0, gates frozen 2026-12-11, `docs/torsions/q0-review.md`): chemsuite's own
  torsion library mined from COD's chemical structure collection (CC0; cite Vaitkus et al.,
  J. Cheminform. 2023, and credit the original authors in a NOTICE). The CSD, DataWarrior's
  statistics and the Hamburg Torsion Library (no license stated) are never used. COD's SDFs
  live in `samples/torsions/` and are never committed; Wang's ligands are measurement only.
  Coverage (90% of bonds read with neighbors) is Q1 work, not frozen. The shipped library
  leaves out the 10% COD hold-out (decided 2026-12-11), so it stays a test set; do not rebuild
  it on every compound.
- Atoms are named by element and index counting from zero (`C7`) everywhere the user sees
  them: Top Site and Worst Bond columns, the Browser's lists and its 3D tooltip (decided
  2026-12-11).
- The user's email is private; never put it in requests to outside services.

## Two machines

- Setup: `py -3.12 -m venv .venv` (macOS: `python3.12 -m venv .venv`), then
  `pip install -e .[dev]` and `git config core.hooksPath .githooks`. CDPKit (CONFORGE, the
  default conformer generator) installs with it where it has wheels: Windows on Python 3.12
  only, Linux x86-64, Apple silicon (1.2.3 before macOS 26); elsewhere ETKDG is used.
- Keep the repo and venv out of OneDrive/iCloud-synced folders (sync hid `.venv` files and Qt
  could not find its plugins).
- 3D draws with Direct3D 11 on Windows (WARP software fallback), Metal on macOS.
  `chemsuite/ui/shell/graphics.py` checks 3D once at start-up.
- Text files are LF on both systems (`.gitattributes`). `samples/` is local test data and is
  not committed.
