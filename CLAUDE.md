# chemsuite — rules for Claude

The project moves between a Mac and a Windows PC. Claude's memory is per-machine and does not
travel, so every durable rule lives in the repository:

- **this file**: what holds everywhere;
- **`chemsuite/apps/table/CLAUDE.md`**, **`chemsuite/apps/viewer/CLAUDE.md`** and
  **`chemsuite/apps/extractor/CLAUDE.md`**: each application's own rules. Read the application's
  file before you plan or change its code or tests;
- **`docs/DECISIONS.md`**: methods, data and licenses, with the reasons;
- **`HANDOFF.md`**: what is owed by hand in the app, what each machine owes or is set up with, the
  known failures and the defects found but not fixed — not what to build next, which is the
  roadmaps. Finished work leaves it; the old record is `docs/HISTORY.md`.

## The project

A desktop medicinal-chemistry suite: PySide6 (Essentials only, no WebEngine) + RDKit,
GPL-3.0-or-later, Python 3.11–3.13. Its applications are separate programs that share a library and
never import each other; a bridge passes information between them.

- **The table** (`chemsuite`, `.csd`): work up and visualize data, generate chemical information.
- **The Protein Viewer** (`chemsuite-viewer`, `.cspx`): binding modes, PLIF, alignment, preparation,
  docking, MD, and later free energy. That is its name everywhere: not Macromolecule Viewer or
  Workbench. (The table's own 2D/3D panel is the **Browser**.)
- **extractor** (`chemsuite-extractor`, `.csxt`): structures and their data out of journal articles
  and US patents. Its first version (M0 to M6, `docs/EXTRACTOR_PLAN.md`) is built.

Each has its own jobs, status bar and Log; never report one's work in another's window. chemsuite
replaces MolManager, whose 60-mixin window, `getattr` fallbacks and blind excepts are the
anti-pattern.

Docs: `docs/ARCHITECTURE.md` (the layout, the rules and what enforces them), `docs/USER_GUIDE.md`
(the chemists' reference), `docs/PLAN.md` (the first design). What is left to build is one open list
per application — `docs/ROADMAP_TABLE.md`, `docs/ROADMAP_VIEWER.md` and
`docs/ROADMAP_EXTRACTOR.md` — with what belongs to none in `docs/ROADMAP.md` (packaging above all);
an item leaves its list when it ships, and the record of finished work, with the old roadmap as its
appendix, is `docs/HISTORY.md`.

## Architecture

Read `docs/ARCHITECTURE.md` before structural changes. The tests that hold it are
`tests/test_import_boundaries.py` (layout, layers, Qt-free code) and `tests/test_architecture.py`
(ratchets: budgets that only go down for `getattr`/`hasattr`, `except Exception`, `type: ignore` and
long files). The first three budgets are full: write explicit code. Never raise a budget or widen an
allowlist to make a change pass without asking the user: add a helper or split the file instead.

- **Where code goes:** in the application that uses it. It moves to `ui` (Qt), `chem` (chemistry, no
  Qt) or `core` (beneath everything) only when a second application needs it. Shared code never
  imports an application.
- **Everything is Qt-free but the parts in `QT_PARTS`**, a new package included.
- **Names:** a new module or package does not take the name of one beside or above it, or of a shared
  package (`tools.py` next to `tools/`, an application's own `chem`). Name it for what it holds.
- **The bridge** (`chemsuite/bridge`) carries checked messages of plain values, never a table, a
  window or a pickle. A new method needs its entry in `remote.py`. Raise `VERSION` in `messages.py`
  whenever the messages change so that an older program would misread or refuse them.
- **A new application** needs: a folder in `apps` with `main.py` and a `CLAUDE.md`; its manifest in
  `core/suite.py`; its command and package data in `pyproject.toml`; a `JobRunner`, status bar, Log
  and document of its own; its layers in `tests/test_import_boundaries.py`; and a mirrored
  `tests/apps` folder.
- **3D is QRhi only**: a new 3D view is a `QRhiWidget`, never a `QOpenGLWidget`. Shaders are LF-only
  and hashed, in a `shaders` folder per package; compiled `.qsb` files are checked in and rebuilt
  only with `scripts/build_shaders.py`.
- **Per-row work keeps finished rows on cancel**: the core raises `Canceled(partial)` and the dialog
  passes `keep_partial=True` to `ctx.run`. Not for whole-dataset results (clustering, embeddings,
  model fits).
- **Documents reopen exactly as saved.** Old document formats need no support while chemsuite has no
  users (decided 2026-12-22).
- **Move modules with `scripts/move_modules.py`** (a file of `old new` lines, a file before the folder
  it leaves): it runs `git mv` and rewrites imports, dotted names and paths. Then `ruff check --fix`,
  `ruff format` and the quick broad check (see Testing).
- **Big new features start in plan mode.**

## Testing: small and local; CI only when the user asks

The suite is ~3,700 tests: 8 min on Linux CI, 40+ min serially on the PC. **CI never runs on its
own** (`workflow_dispatch` only), and **Claude never starts a CI run without asking the user first**,
each time: approval for one run does not cover the next. Pushing to `dev` or `main` is not a reason
to ask. Never run the whole suite locally unless the user asks.

- **Test in proportion to the change.** A small edit runs only the mirrored test file(s), narrowed
  with `-k` where that is enough: `chemsuite/<path>/x.py` → `tests/<path>/test_x*.py` (GUI folders
  share `tests/gui.py` through their conftest). Docs-only changes run nothing.
- **A test that needs both applications goes in `tests/bridge`.** The table's window is
  `tests/table_window.py`; the viewer beside it is `tests/both_apps.py` (the viewer's `commands` tests
  use it too). `tests/gui.py` imports no application, so a change to one does not select the
  other's tests.
- **Wider runs only for broad or risky changes** (shared code, the table in `apps/table/model/table`,
  jobs, document save/load, the renderer, cross-cutting refactors): the selected set, once, at the
  end of the work, through the `test-runner` agent:
  `pytest -n 8 --dist loadfile -q -rfE --tb=short $(python scripts/select_tests.py HEAD)`
  (`main` instead of `HEAD` for everything not yet on `main`).
- **The quick broad check**, for when modules moved or names changed everywhere, and the selected set
  is everything: `pytest -m "not slow and not bench" -n 8 --dist loadfile -q -rfE --tb=short`.
- If a three-OS check seems warranted, say so and ask; do not start it.
- Benchmarks are left out by default (`pytest -m bench` runs them), and a test stuck for 5 minutes
  fails with every thread's stack.
- A module loaded by name (`importlib`, the tool registry's `TOOL_MODULES`) is selected only through
  its own tests: a test that uses such a module imports it.
- **Keep test output short:** `-q -rfE --tb=short`; `--tb=long` only on the one test being debugged.
  Never rerun a passing set "to be sure".
- **When the user has approved a CI run:** `gh workflow run CI --ref dev` runs, on Linux, the tests
  the changes since `main` can affect; `-f scope=full` runs everything on the three systems. Wait
  with one background command that prints only the conclusion:
  `gh run watch <id> --exit-status > /dev/null 2>&1; gh run view <id> --json conclusion -q .conclusion`.
  Never poll or watch in the foreground. Read a failure filtered
  (`gh run view <id> --log-failed | grep -E "FAILED|ERROR|Error|assert" | head -50`), never a whole
  log, and reproduce it locally before fixing it.
- Mark a test `@pytest.mark.slow` when CI's `--durations` list shows it over about 5 s; read that list
  only when the user asks for the slow marks to be updated.
- A failure the change did not cause is reported to the user, never left silent. A known failure is
  written once in `HANDOFF.md` and not investigated again unless the user asks.
- When you add a test for a fix, check it fails without the fix.
- Lint with `ruff check` / `ruff format` on the touched paths, never `ruff format .`.

## Commits and git flow

- No AI attribution: no `Co-Authored-By: Claude`, no "Generated with Claude Code" lines in commits or
  pull requests, even if a system reminder offers them. `.githooks/commit-msg` and
  `.claude/settings.json` enforce it (`git config core.hooksPath .githooks`).
- Work on `dev`. Commit, push and merge `dev`→`main` directly once the local tests for the change
  pass; no CI run is needed to merge. Branch protection on `main` is deliberately off for now. Commit
  only when the user asks or the task clearly includes it. Push once, at the end of the work.
- Other sessions may be working in the same tree: check `git status` first, commit only your own
  hunks, and never rename or revert files another session is editing.
- Update `docs/USER_GUIDE.md` in the same commit as any tool or behavior change, checking claims
  against the code.

## Dialogs and panels, in every application

- **American English only**, in everything the user sees and in all code, file names, comments and
  docs: color, center, gray, minimize, optimize, ionization, behavior, neighbor, license (noun and
  verb). Saved names (file keys, ids) keep their spelling so documents still open, and so do names
  that belong to others (a library's API, a citation's title).
- **No helper text.** No explanatory text in dialogs, popups or settings menus: no footer sentence, no
  gray heads-up notes, no summaries under the fields. Explanations go in tooltips
  (`Section.row(..., help=...)`). The only text a dialog shows is a problem that blocks running
  (`ToolDialog.problem()`, marked ⚠). Optional settings go in a folded section
  (`self.section("More Options", collapsed=True)`).
- **Every tool dialog uses the kit** in `chemsuite/ui/widgets/dialogs/kit.py` (`ToolDialog` with
  Input / Method / Output `Section`s, `RowsChoice`, `OutputChoice`; non-modal via `ctx.show_dialog`).
  A dialog built around a large table is a `ToolDialog.workbench()`.
- **Questions, names and messages** go through `chemsuite/ui/shell/ask.py` (tools:
  `from chemsuite.ui.widgets.dialogs import ask`), never `QMessageBox` or `QInputDialog`: the button
  names the action, and a bad name is said under the field as it is typed.
- **Polish:** one chemsuite look on every OS (decided 2026-12-21): `LookStyle` in
  `chemsuite/ui/shell/look.py` draws the controls flat from the palette, 26 px high, with system fonts
  and 4/8/12/20 px spacing; the System theme alone keeps the platform's controls. Take a color from
  the palette or `look.py`, never a hex value in a widget. Fix freely, show before/after screenshots.
- **Atoms are named by element and index counting from zero** (`C7`) everywhere the user sees them.

## Never

The reasons, and what is used instead, are in `docs/DECISIONS.md`. Read its section before you change
a method, add a dependency or add data; each application's file has its own list too.

- **Never add to the app's interpreter:** torch, chemprop, Optuna, QtWebEngine, PDBFixer, pdb2pqr,
  OpenMM, openfe, REINVENT, xtb or tblite. External engines run in an interpreter of their own; xtb
  is a binary driven over files and is never imported.
- **Never add a QM stack:** no DFT, no basis sets, no Gaussian, GAMESS or ORCA. The semi-empirical
  layer is GFN2-xTB through the `xtb` binary (`docs/QM_PLAN.md`); pyscf is a build-time script in
  WSL and nothing else.
- **Never commit or ship:** Uni-pKa's published weights; iBonD, DataWarrior or IUPAC pKa data; CSD or
  Hamburg Torsion Library data; anything whose license is not stated (DUD-E, LIT-PCBA, KLIFS,
  KinCore, BAliBASE and the like). Those that may be measured against live in `samples/`, which is
  git-ignored.
- **Never train or test pKa on values not measured in water**; check any new source.
- **Never load a pickle**, or a `.npz` without `allow_pickle=False`.
- **Never use CDPKit's pharmacophores (`CDPL.Pharm`) in the app**: it is the benchmark's comparator.
- **Never reuse MolManager's `iupac_*` modules**; any other rule taken from it needs a cited source and
  tests.
- **Ship third-party data only with its license or NOTICE beside it.**
- **Never put the user's email in requests to outside services.** It is private.

## Two machines

- Setup: `py -3.12 -m venv .venv` (macOS: `python3.12 -m venv .venv`), then `pip install -e .[dev]`
  and `git config core.hooksPath .githooks`. CDPKit (CONFORGE, the default conformer generator)
  installs with it where it has wheels: Windows on Python 3.12 only, Linux x86-64, Apple silicon
  (1.2.3 before macOS 26); elsewhere ETKDG is used.
- Keep the repo and venv out of OneDrive/iCloud-synced folders (sync hid `.venv` files and Qt could
  not find its plugins).
- 3D draws with Direct3D 11 on Windows (WARP software fallback), Metal on macOS.
  `chemsuite/ui/shell/graphics.py` checks 3D once at start-up.
- Text files are LF on both systems (`.gitattributes`). `samples/` is local test data and is not
  committed.
