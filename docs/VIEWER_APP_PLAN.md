# Standalone Macromolecule Viewer, with a bridge to chemsuite (Phase D)

Plan approved 2026-12-06. Work happens on the `viewer-app` branch (a worktree), merged into
`dev` phase by phase.

## Context

The Macromolecule Viewer only runs inside a chemsuite table document today: proteins are assets of
the document's `Table`, and the viewer's 20 menu commands are closures over a `ToolContext`
(`tools/macromolecule/tool.py:110`). The user wants the viewer usable on its own, as a second
application, with results sent to chemsuite when wanted: "two independent applications with a
bridge; complementary but independent".

Decisions taken with the user (2026-12-06):

- **Keep the embedded viewer exactly as it is** (row following, ligand rows, one undo step, the
  `protein_workspace` part); add a standalone viewer over the same window.
- Its **own command, `chemsuite-viewer`**, its own taskbar identity (the `--viewer` flag is
  dropped, see below).
- **Separate processes**; the bridge hands over files through a per-user local socket and starts
  chemsuite when it is not running.
- "Send to chemsuite" carries **ligands/poses as rows, the interaction profile, and the whole
  session**.
- **Docking works alone**: the ligand-input work in progress elsewhere (SMILES strings and files as
  ligand sources, not only table rows) is the source; the standalone Dock dialog offers those and
  never the table column.

What already holds (no work needed): the engine and `macromolecule/workspace` never import
`core.table`; `WorkbenchSession` and `MacromoleculeWorkspace` run on a bare `AssetStore`
(`core/assets.py`, own `History`); `.cspx` (`macromolecule/workspace/file.py`) is assets + the
workspace's `capture()`; `MacromoleculePanel` treats `linked`, `current`, `watch_current` as
optional; docked poses already live in the workspace (`workspace.add_docked`, `PosesPanel` with
`to_table=None`); missing command keys disable their menu item (`menubar._command`).

- **Received rows go where the user picks in the viewer**: its Send menu asks the running
  chemsuite for its open documents (New Document / Kinases.csd / …); with chemsuite not running,
  only New Document, and chemsuite starts.

## Rule changes this needs (approved with the plan, 2026-12-06; nothing else is widened)

1. **A new Qt top-level package, `chemsuite/workbench`**: the standalone viewer application. It
   is added to `QT_PACKAGES` and to the importers allowed by
   `test_only_the_bridge_imports_the_workbench_ui`. A new boundary test holds it: it imports
   `app.shell`, `app.widgets`, `app.render3d`, `core` (never `core.table`), `macromolecule.*`
   and the bridge's host-agnostic modules, never `app.document`, `app.table` or `app.main`.
   It also checks at run time that `import chemsuite.workbench.main` leaves
   `chemsuite.app.document` and `chemsuite.core.table` out of `sys.modules`.
2. **One detached launch.** Starting chemsuite from the viewer (or the viewer from chemsuite,
   later) must outlive the launcher, so it cannot go through `core/jobs/children.start`
   (kill-on-close). `app/shell/instance.py` gets a named exception in the external-programs rule
   (`POPEN_MODULES` or its equivalent, whichever holds `QProcess`), with the reason in
   `ARCHITECTURE.md`.

**Changed from the first answer:** `chemsuite --viewer` is dropped, because `app` may not
import the workbench. The commands are `chemsuite-viewer` and `python -m chemsuite.workbench`.
Keeping the flag would need a third rule change: letting `app/main.py` alone start the
workbench.

## Phase S0: groundwork, no visible change

- **Move the docking machinery down a layer.** `app/document/{dock_host,panel_dock,panel_window}.py`
  move to `app/widgets/docking/` with `scripts/move_modules.py`. They import only `shell`,
  `widgets.panel` and `core.layout`.
- **Shared start-up**, `app/shell/startup.py`:
  - `boot(argv, *, app_id, log_name) -> (QApplication, JobRunner)` covers everything `main()`
    does before `MainWindow`: freeze_support, `limit_app_threads`, logging, the app and
    organization names, `graphics.prepare/check`, the settings hub, the crash handler, the audit
    log and the runner.
  - On Windows it also calls `SetCurrentProcessExplicitAppUserModelID` (`chemsuite.table` or
    `chemsuite.viewer`) for separate taskbar groups.
  - `finish(app, runner) -> int` covers what `run_app` does after `exec()`: closing the retro,
    simulate and generate workers, `runner.shutdown`, the exit audit and the forced exit.
  - `app/main.py` becomes `boot` + `MainWindow` + `finish`.
- **Two processes, one config folder:**
  - `SettingsHub.update` and `update_quietly` (`app/shell/settings_hub.py:82`) reload the file
    before applying the change, so neither app drops the other's changes. The change is already
    a function, so this merges naturally. `SettingsStore` gets a `reload()`.
  - `logbook` file names are per app: `chemsuite.log` / `viewer.log`, and likewise the crash and
    audit logs. Otherwise both processes rotate the same file, which fails on Windows.
- **A host for the bridge's commands**, `tools/macromolecule/host.py`:
  - A `WorkbenchHost` protocol covering what the asset-only commands use:
    - `store` (an `AssetHost`) and `workspace()`;
    - `run(label, work, done, *, lane, background, keep_partial)`, `show_message`,
      `show_dialog` and `dialog_parent()`;
    - `add_panel(widget, title)`, `find_panel(tool_id)` and `viewer()`;
    - `cache_folder(name)`, `network_allowed()`, and `tool_options` / `set_tool_options` (all
      that `Memory` in `app/widgets/dialogs/memory.py:133` asks for);
    - `table`, a `TableSide | None` with the few table extras: linked-row removal for Remove and
      Clear, moving linked rows for Superpose, and the pose-row SMILES hint for Pharmacophore.
  - `DocumentHost(ctx)` implements it over `ToolContext`, in its own module (`document_host.py`),
    which the workbench never imports.
  - **Which way the imports run (checked 2026-12-06).** Today 16 bridge modules import
    `chemsuite.app.document.tools` at module level, and most also import helpers from `.tool`
    (`KIND`, `TOOL_ID`, `ccd`, `dialog_parent`, `macromolecule_workspace`, `add_protein`,
    `ligand_work`, `unique_id`). So importing any of them loads `app.document` and
    `core.table`.
    - `tools/__init__.py` and `tools/macromolecule/__init__.py` are empty, and the bridge never
      imports `tools/shared` (whose modules do import `app.document`). So the fix stays inside
      the bridge.
    - The host-agnostic helpers move to `tools/macromolecule/common.py`, written against
      `WorkbenchHost`. `tool.py` and `document_host.py` import `common`, never the other way
      round.
    - `add_protein` and `take_session`'s direct `open_viewer(ctx)` calls become
      `host.viewer()`.
    - The shared bridge modules import `ToolContext` only under `TYPE_CHECKING`.
    - The boundary test's `sys.modules` check holds all of this.
  - The bridge modules for Open, Fetch, Rename, Duplicate, Save and Clear Session, Remove,
    Prepare, Inspect, Minimize, Align, Superpose and Pharmacophore(s) take a host instead of
    `ctx`.
  - **`dock.py` and `dock_dialog.py` go last**, after the ligand-input work in progress has
    merged. It changes those same files and is not on `dev` yet.
  - `tool.open_viewer` passes `DocumentHost(ctx)`, so the embedded viewer behaves exactly as now.
  - Table-only code stays on `ctx`: `to_table.py`, `follow.py`, `rows.relabel` / `naming`,
    `RowsChoice`.
  - Representative files: `tool.py`, `session_files.py`, `prepare_dialog.py`, `superpose.py`,
    `pharmacophore.py`, `dock.py`.

## Phase S1: the standalone viewer

`chemsuite/workbench/`:

- **`main.py`** (`chemsuite-viewer [files…]`, also `__main__.py`): `boot(app_id="chemsuite.viewer",
  log_name="viewer")`, then one window per path (or an empty one), then `finish`. It quits with
  the last window through `quitting.window_closed`.
- **`document.py`**, a Qt-free `ViewerDocument`:
  - holds an `AssetStore`, a `MacromoleculeWorkspace(store, saved, deferred=True)` and a `path`;
  - `modified` is true when `store.history` is not clean or `workspace.revision` differs from
    the saved one;
  - `open(path)` and `save(path)` use `macromolecule/workspace/file.py`.
  - `.cspx` meta gains an optional `window` entry (geometry, plus the dock layout as a
    `core.layout` tree), so a session reopens exactly as saved. The embedded viewer ignores it,
    and the format version is unchanged.
- **`window.py`**, `ViewerWindow`:
  - a `PanelWindow` (moved in S0) around `MacromoleculePanel(store, session=…, run=…,
    commands=…)` with no `linked`;
  - title `Macromolecule Viewer — name.cspx` with `[*]` for unsaved changes;
  - on close it asks about running jobs (`quitting.jobs_question`), then Save / Discard / Cancel.
- **`host.py`**, `StandaloneHost(window)` implementing `WorkbenchHost`:
  - a `JobHost` per window (the quick lane for builds, the queue for Prepare, Minimize, Dock);
  - tool options from the shared settings, so dialogs remember the same values as in chemsuite;
  - `cache_folder` from `settings_hub.cache_folder`, the network from policy;
  - docks through the window's `DockHost`, messages in its status bar;
  - `table=None`.
- **`menus.py`**: what only the standalone window has.
  - **File:** New Window (Ctrl+N), Open Recent (its own `files.recent_sessions` list, so
    chemsuite's recent list never gets `.cspx` files it can't open), Save Session (Ctrl+S, to the
    current path), Save Session As…, Close Window.
  - **Settings:** Preferences (`app/shell/settings_dialog.py`) and Log.
  - **Help:** User Guide and About.
  - These come through new optional command keys in `macromolecule/ui/menubar.py`, so the
    embedded File menu is unchanged.
- **Wording follows the host.** The panel takes a destination name: "Ligands to Table" in
  chemsuite, "Send Ligands to chemsuite" alone, and "Show Table" becomes "Show chemsuite".
  The menu text comes from the host, not from a check for which app is running.
- **The table extras alone:**
  - Remove and Clear take only the structures; there are no rows to ask about.
  - Superpose moves proteins, docking runs and pharmacophores, but no rows.
  - Pharmacophore runs without the SMILES hint.
- **Packaging:** `pyproject.toml` gets `chemsuite-viewer = "chemsuite.workbench.main:main"` under
  `[project.gui-scripts]`. After pulling, run `pip install -e .` once per machine (noted in
  `HANDOFF.md`).

## Phase S2: docking alone

This waits for the ligand-input feature in progress (SMILES strings and files as ligand
sources). The Dock dialog offers the table column only when `host.table` is set, and the file
and SMILES sources always. Rescore's Docked source already uses only the workspace. In the
Poses panel, Copy to Table becomes Send to chemsuite (`PosesPanel`'s `to_table` callback, see
S3).

## Phase S3: the bridge

- **`app/shell/instance.py`:**
  - `InstanceServer(app_id)` is a `QLocalServer` per user, named from the app id and a hash of
    the config folder, so test configs never meet a real app. It listens for one JSON line per
    request and answers with one JSON line.
  - A client, `ask(app_id, request, timeout)`, and `launch(app, args)`: the detached start, the
    one rule exception.
  - Both apps run a server.
  - **Only the viewer is single-instance**: launching it with files while one runs forwards
    `open` and exits, so double-clicking a `.cspx` opens it in the running viewer.
  - chemsuite keeps starting a new process on every launch, as today. Its server answers
    `documents` and `receive`. If a second chemsuite can't take the name, the first keeps
    answering.
- **Payloads**, `macromolecule/workspace/handoff.py` (Qt-free):
  - A hand-off file is the shared container (`core/container.py`, format `chemsuite-handoff`),
    holding the rows (column → strings), which columns are structures, an undo label, and the
    proteins the rows name, as assets.
  - A whole session is simply a `.cspx`.
  - Files go in `cache_folder()/handoff/` and the receiver deletes each one after taking it.
    Files older than a day are swept at start-up.
- **Sending, from the viewer:**
  - Tools ▸ Send to chemsuite ▸ {New Document, each open document}. The list is filled on
    `aboutToShow` from a `documents` request (short timeout; on no answer, only New Document).
  - What can be sent:
    - **Ligands**, from `rows.ligand_rows`;
    - **one ligand**, from the context menu;
    - **Poses**, from the Poses panel via `dock.pose_rows`;
    - **Interactions**: the profile is computed in the viewer from `chem.profile.for_rows` over
      the session's ligands or poses, with `profile.COUNT_COLUMNS` and the contacts column;
    - **the whole Session**, which always goes to a new document.
  - `ligand_rows` and `pose_rows` move out of the table-bound modules if needed: they are
    Qt-free and table-free already.
  - With chemsuite not running: `launch` starts it with `--receive <path> --into new`.
- **Receiving, in chemsuite:**
  - A tool hook: the `Tool` declaration gains `opens` (suffixes) and `receive(ctx, payload)`.
    The app still never imports a tool.
  - `app/document/receiving.py` runs the table app's server and answers `documents` with
    `[{id, name}]` of open windows. For `receive` and `open` it dispatches to the target window,
    or to a new one.
  - Its suffix dispatch also delivers the deferred File ▸ Open of a `.cspx` in the table window.
  - `main_window.py` is at its line budget (1,505): its `open_path` change stays net-zero, and
    the new code lives in `receiving.py`.
  - The bridge's `receive` calls `ctx.add_rows(cells, label, structures=…,
    extra_ops=[PutAsset …])` in one undo step, as Ligands to Table does:
    - a protein the document already holds with the same bytes is reused;
    - a clashing id is renamed (`file.new_ids`) along with the rows' `Protein` cells.
  - A session goes through `session_files.take_session` into the new document's workspace.

## Phase S4: docs

- `docs/USER_GUIDE.md`: a section on the standalone viewer (launching, sessions, Send to
  chemsuite), and the table window's `.cspx` Open. Every claim is checked against the code.
- `docs/ARCHITECTURE.md`: the `workbench` package and its rule, the detached launch, and the
  docking classes now in `widgets`.
- `docs/ROADMAP.md` (Phase D done) and `HANDOFF.md` (state, plus the `pip install -e .` note).

Each phase is committed on `dev` when its local tests pass, staging only the files that phase
touched. The working tree also holds uncommitted ADMET changes, which stay out. Docking is part
of the first delivery; it waits only on the ligand-input work merging.

## Verification

- **Phase S0:**
  - The mirrored tests of each moved and refactored module: `tests/app/document/test_dock_host.py`
    and `test_workspace_layout.py` (their new paths), `tests/tools/macromolecule/`,
    `tests/app/shell/test_settings_hub*.py`.
  - A new `tests/app/shell/test_startup.py`; `test_exit.py` passes through `boot` / `finish`.
  - A test that two hubs on one folder keep each other's changes (it fails without the reload).
- **Phase S1:** `tests/workbench/`, sharing the Qt fixtures through a conftest like
  `tests/macromolecule/ui`:
  - document save, reopen and modified, with the window layout round trip;
  - the window's ask-to-save;
  - which commands are enabled alone;
  - quitting with the last window, via a `test_exit.py`-style subprocess.
  - Also the new import-boundary tests, including the `sys.modules` check.
- **Phase S3:**
  - `tests/app/shell/test_instance.py`: request and reply, forwarding to a running instance, a
    stale socket name, timeouts;
  - `tests/macromolecule/workspace/test_handoff.py`;
  - `tests/tools/macromolecule/test_receive.py`: rows plus protein in one undo step, a clashing
    id renamed, an identical protein reused, a session into a new document.
- **The end of S0 and of S3**: the selected set once each, through the `test-runner` agent.
  Each is a separate piece of work that is pushed and merged on its own, and each touches
  shared infrastructure (start-up, docking, settings, the bridge's 16 modules; then the socket
  and the receiving path). The tests are selected with `$(python scripts/select_tests.py main)`. A three-OS CI run is
  worth it after S3 (QLocalServer on macOS and Linux); ask before starting it.
- **By hand on the PC** (with before/after screenshots of the new menus):
  - `chemsuite-viewer` shows its own taskbar entry;
  - open, Prepare and save a `.cspx`, close, and reopen it as left;
  - dock from SMILES (after S2);
  - send poses into a chosen open document;
  - send with chemsuite closed, which starts it with the rows;
  - double-click a `.cspx` while the viewer runs, which opens it there;
  - quit the viewer while the chemsuite it started keeps running.
