# chemsuite architecture: the rules and what enforces them

MolManager, the first attempt, did not fail in one step. It had a window built from about 60
mixins, 271 places where dialogs reached into the window, about 2,000 `getattr` fallbacks and
1,088 blind `except` blocks. Each one arrived as a reasonable-looking change. chemsuite keeps
its shape with **rules that fail a check** and **ratchets that only go down**. A rule written
here and nowhere else would drift too, so every rule below names the test or lint that holds
it.

The first design is in [PLAN.md](PLAN.md), decisions on methods, data and licenses in
[DECISIONS.md](DECISIONS.md); this page is the short list to keep in mind while
changing code.

## Layout

chemsuite is a suite of applications. Each has a folder under `chemsuite/apps`; what they share
is beside it, and there only because two of them use it.

- `chemsuite/core`: jobs, settings, files, locks, layouts and downloads, beneath everything else.
  `core/suite.py` lists the applications, one short manifest each (command, file types, Settings
  pages, the external programs it sets up, what it offers and asks over the bridge).
- `chemsuite/chem`: the chemistry they share, without Qt: `io` (reading compound
  files as plain cells; the table makes its `Table` in `apps/table/model/load.py` and writes files
  in `save.py`), `sketch`, `ionization`, `conformers`, `torsions`, `pharmacophore` (the
  hypothesis, perception, matching and the `.ph4`/`.pml` formats; what needs a protein
  structure stays in `apps/viewer/pharmacophore`), `molview`, `depict.py` (2D
  pictures), `kabsch.py`.
- `chemsuite/ui`: the Qt they share, layered (`UI_LAYERS`): `shell` (what every window uses: jobs
  and `JobHost`, errors, notifications, settings, themes, commands, glyphs, `ToolWindow`) and
  `render3d` (the `RhiView` base and the shared shaders), then `widgets` (the dialog kit,
  `ToolPanel`, flow layout, docks, and `program.py`, the program of an application with one window),
  then `sketcher` (the structure editor).
- `chemsuite/bridge`: what two applications tell each other (`protocols.py`, `messages.py`,
  `link.py`, `remote.py`, the socket, and how two programs meet). It knows neither.
- `chemsuite/apps/table`: the table. `main.py` starts it.
  - Without Qt: `model` (the table itself in `model/table`, the `.csd` document in
    `csd.py`, loading and saving files, lists, selection, drawing cells) and one package per
    subject (`descriptors`, `structures`, `reactions`, `chemspace`, `statistics`, `column_math`,
    `plotdata`, `sar`, `qsar`, `generate`, `retro`, …).
  - `macros` (without Qt): a macro and its steps as JSON, which columns it needs, the user's
    library, and the table edits it can hold (`edits.py`, read from the operations an undo step
    keeps); which of its settings are files is worked out in `files.py`, never read from the macro.
    `document/macros` records and runs them.
  - With Qt, lowest first (`TABLE_LAYERS`): `widgets`; `plots` and `browser` (the
    Structure Viewer panel); `grid` (the table view and model, column actions, search and
    filters); `document` (the table window: main window, session, `ToolContext`, panels and docks,
    and the dialogs that drive the window, such as Structure Search); `tools`, one package per menu
    feature, with `apps/table/tools/shared` for what more than one uses and `apps/table/tools/protein` for the table's
    end of the bridge.
- `chemsuite/apps/viewer`: the Protein Viewer. `main.py` starts it.
  - Without Qt, the engine, lowest first (`VIEWER_LAYERS`): `structure` and `density` (what is
    read); `ligands` and `align`; `dock`, `prepare`, `families` (Annotate: chains recognized by
    profiles from shipped seed data, their landmarks read off the alignment) and `pharmacophore`
    (only what reads a structure: `receptor`, `annotate`); `look` (what is drawn); `workspace` (the
    session and the document); `simulate` (molecular dynamics, run by a worker in OpenMM's own
    interpreter).
  - With Qt: `ui`, its windows and panes, and above it `commands`, one folder per feature, with the
    `ViewerContext` they work through and the viewer's end of the bridge.
- `chemsuite/apps/extractor`: extractor. `main.py` starts it. Lowest first (`EXTRACTOR_LAYERS`):
  `pages` (an article's pages, a patent's drawings), `tables` (their tables), `recognize` (finding and
  reading structures and text, with networks it downloads), `compounds` (which compound each is, its
  values, and scaffolds joined with their R-groups) and `workspace` (the document and its `.csxt`
  file), without Qt; `ui`, its window; `commands`. It has no part in the bridge.
- `tests` mirrors the code. The folders of GUI tests share the Qt setup in `tests/gui.py`
  through a `conftest.py` each.

## Rules

| Rule | Why | Enforced by |
|---|---|---|
| The applications never import each other, and shared code (`ui`, `chem`, `core`, `bridge`) never imports an application. | Each can change, or run, without the other. | `test_the_applications_never_import_each_other`, `test_shared_code_never_imports_an_application`, `test_an_application_never_loads_another` |
| Code is shared only when two applications use it; until then it is in the one that does. A package of `chem` counts as one piece, elsewhere a module. | The shared part stays small, and what is in it is meant to be. | `test_code_is_shared_only_when_two_applications_use_it` |
| An application is listed by hand in `core/suite.py`: a fixed list of plain data, no plugins. That is all one knows of another. | Starting the other program, and its Settings pages, need no import of it. | `tests/core/test_suite.py` |
| Everything is Qt-free but the parts named in `QT_PARTS`: `ui`, the bridge's socket and wait, and each application's windows. Qt-free code imports neither Qt nor those parts. The list is default-deny, so a new package is held to it without being named. | It stays testable, scriptable and fast to import. | `test_everything_but_the_named_parts_is_qt_free` |
| A package with Qt imports only its own and lower layers: in `ui`, `shell` and `render3d`, then `widgets`, then `sketcher`; in the table, `widgets`, then `plots` and `browser`, then `grid`, then `document`, then `tools`; `main.py` above all. A dialog that drives the window lives in `document`, not beside the widget it uses. | No cycles: each layer can be read, tested and changed knowing only what is beneath it. | `test_the_qt_layers_point_down` (`UI_LAYERS`, `TABLE_LAYERS`) |
| `core` imports nothing above it, `chem` and `bridge` only `core`, `ui` only `core` and `chem`. The table window never imports a tool: it reaches one through its `Tool` declaration (`open_at` for Data ▸ Browser). | Layers only point down; tools plug in. | `test_the_shared_packages_point_down` (`MAY_USE`), `test_the_qt_layers_point_down` |
| Tools use the app only through `ToolContext` (`chemsuite.apps.table.document.tool_api`) and a short list of shared widgets. | Tools never depend on the window, so adding one never means editing it. | `test_tools_use_the_app_only_through_its_tool_api` (`TOOL_APP_IMPORTS`) |
| The viewer never imports the table: it reads proteins through an `AssetHost` and the table's current row through a `LinkedRow` (`apps/viewer/ui/host.py`). Its engine's packages are layered (`VIEWER_LAYERS`) and never import `ui`, nor `ui` the `commands`. | It runs without a table, with no cycles. | `test_an_application_never_loads_another`, `test_an_applications_layers_point_down`, `test_everything_but_the_named_parts_is_qt_free` |
| The viewer's commands (`apps/viewer/commands`) work through a `ViewerContext` (`context.py`, supplied by `viewer_host.py`) and know the table only as its `Bridge` (`bridge/protocols.py`), which carries plain values: ids, text, numbers, stored molecules and small frozen classes, never a table, a column or a window. The table's end is `apps/table/tools/protein`: `table_host.py`, `tool.py` (the Protein button) and `ligand_refs.py` (the viewer's ligands, for the table's own tools). | The viewer is a program of its own. | `test_shared_code_never_imports_an_application`, `tests/bridge/test_table_host.py` |
| A tool imports only its own package, `apps/table/tools/shared` and the protein tool's `ligand_refs`, never another tool's internals; code a second tool wants moves to `apps/table/tools/shared` (or, if it has no Qt, to the domain package beside the engine). | Changing one tool never breaks another. | `test_tools_import_no_other_tools_internals` (`SHARED_TOOL_MODULES`; `TOOL_CROSS_IMPORTS` a ratchet) |
| Tools never reach into the window or the context's private members. | MolManager's 271 `app._x` reaches. | `test_tools_never_reach_into_the_window` |
| Tools read the table through `ToolContext` (`structure_inputs`, `table.read`) and write results only through `ctx.apply_results`. | One place handles undo, name clashes, deleted rows, and speed at 200k rows. | `test_tools_use_the_table_through_the_context` (ratchet) |
| A panel that opens from a tool saves and reopens with the document. | Documents reopen exactly as saved. | `tests/apps/table/document/test_session.py` |
| A tool's panel is a `ToolPanel` (`ui/widgets/panel.py`); docks, tool windows and the saved session ask it only what that class declares. | No duck-typed protocol: a host never asks whether a panel has something. | `test_every_tool_panel_is_saved_with_the_document`, the `getattr` ratchet |
| A document window's docks and tool windows belong to its `DocumentPanels` (`apps/table/document/panels.py`); nothing else keeps or changes those lists. | MolManager's helpers reached into the window's private state. | review; `window._x` reaches fail `test_tools_never_reach_into_the_window` for tools |
| Every window with panes docked around it moves them through one `DockHost` (`ui/widgets/dock_host.py`; the document window's is `DocumentPanels`, a `PanelWindow` has its own): adding, splitting, tabbing, edges, floating and the Layout menu's arrangements. The window's own fixed panes (Filters, Advanced Search) carry a `PanePolicy`, kept in one place (`DockHost.settle`). | One set of Qt workarounds, not one per window; no pane special-cased by name. | `tests/ui/widgets/test_dock_host.py`, `tests/apps/table/document/test_workspace_layout.py` |
| A window's arrangement is saved as a Qt-free `core.layout` tree (splits, tabs, floating panes, sizes as weights) naming each pane by its dock's uid, which the panel's saved entry keeps; never as Qt's `saveState`. | A layout can be checked, pruned when a pane is missing, and read without Qt. | `tests/core/test_layout.py`, `test_dock_host.py` |
| Every window runs its work through a `JobHost` (`ui/shell/job_host.py`): progress, failures, notices, kept partial results, results dropped once the document is gone. | One way to run work, whatever the window. | `tests/ui/shell/test_jobs_ui.py` |
| Each program of the suite has its own `JobRunner` (lanes, worker processes, history), status bar and Log; none reports another's work. | Docking never holds up the table, and each window tells only of its own. | `tests/apps/viewer/commands/test_viewer_jobs.py` |
| Work runs as jobs (`ctx.run`): the queue lane for heavy work, the quick lane for interactive work; per-row tools keep finished rows on cancel; work the user did not ask for is `background=True`. | The window never blocks; nothing is lost; closing never asks about work nobody started. | `tests/ui/shell/test_jobs_ui.py` |
| Python's garbage is collected on the GUI thread only, by a timer (`ui/shell/collector.py`, started in `startup.bootstrap`); automatic collection is off. The GUI tests do the same (`tests/gui.py`). | Collected on a job's thread, a closed panel's Qt objects are destroyed there, and the program could freeze for good. | `tests/ui/shell/test_collector.py` |
| External programs (Vina, the AiZynthFinder worker, …) start through `core/jobs/children.start`; the process pools are stopped with `parallel.stop_pool`. | Quitting ends everything: each program and whatever it started (a process group on macOS and Linux, a kill-on-close Job Object on Windows), and busy pool workers. | `test_external_programs_start_through_the_registry` (`POPEN_MODULES`), `tests/ui/shell/test_exit.py` |
| No blind `except Exception` except at a top-level handler, with a reason. | Errors surface instead of hiding. | ruff `BLE001`, `S110` and the ratchet below |
| No function above complexity 15 without a stated reason. | Branchy code is where bugs hide. | ruff `C90` (exemptions are `# noqa: C901 - reason`; `RUF100` removes stale ones) |
| Every tool dialog of the table is recordable or listed in `NOT_RECORDABLE` with its reason. | A new tool reaches macros, or says why it cannot. | `tests/test_architecture.py` |
| A macro's step runs through its tool's own dialog (`Tool.dialog` builds it unshown), never a second path to the calculation. A dialog names every setting its run depends on (`ToolDialog.recordable`); settings go back exactly or the step is refused. What a dialog opens with next is kept in `keep_settings`, which a macro never calls. | A replay does what the user did, and nothing else. | `tests/apps/table/document/test_macros.py` |
| Dialogs show no helper text; explanations go in tooltips. | A clean, native look. | `CLAUDE.md`, review |

## Ratchets

`tests/test_architecture.py` holds today's counts as budgets. A change may lower a count, and
then lowers the budget in the same commit so it stays lowered. Raising a budget means editing
that file, which a reviewer sees and has to agree to.

- Column internals and direct table writes in tools, per file (`COLUMN_INTERNALS_IN_TOOLS`,
  `DIRECT_WRITES_IN_TOOLS`).
- `getattr`/`hasattr`, `except Exception` and `type: ignore` across the package (`BUDGETS`).
- File length: new files stay under 1,000 lines; the few longer ones have budgets
  (`LONG_FILES`). When a file hits its budget, split it, as `column_actions.py` and
  `list_actions.py` were split out of the main window, rather than raise the number.

## When a rule gets in the way

Change the rule on purpose rather than work around it: edit the allowlist or budget, say why
in the commit message, and update this page if the rule itself changed. A helper on
`ToolContext` (as `structure_inputs` and `workers_for` replaced five copies of the same code)
is usually better than an exemption.

## Decisions

- **chemsuite is a suite of applications** (decided 2026-12-22): the *table*, the *viewer*
  and later *extractor*. They have no dependency on each other and are joined only by a bridge
  that passes information between them (`chemsuite/bridge`). How they were split is in
  `docs/HISTORY.md` §7.0l; what a new application needs is in `CLAUDE.md`.
- **Structures are a column kind** (`StructureColumn`), not a separate store: one undo, copy and
  save path for every column. (PLAN.md §2.2)
- **3D draws through QRhi** (Qt's GPU layer): the Structure Viewer and the 3D plots, in the
  system's own API (Direct3D 11, Metal, OpenGL on Linux). Every GPU widget in a window shares
  one API, so a new 3D view must be a `QRhiWidget` too, never a `QOpenGLWidget`. Shaders are
  compiled to `.qsb` with `scripts/build_shaders.py` and checked in. Each package keeps its
  own in a `shaders` folder with its own manifest (`ui/render3d`, `apps/viewer/ui`); a view names
  its package in `RhiView.shaders`.
- **3D is checked once at start-up** (`chemsuite/ui/shell/graphics.py`): anything that draws 3D
  reads `graphics.problem()` to gray itself out with the reason instead of failing when
  opened, and a view that fails when drawing sets it.
- **One container for every file** (`core/container.py`): SQLite with a `meta` table and an
  optional `assets` table, saved atomically, opened only when its version is not newer than
  the reader's. The `.csd` adds its column chunks (`apps/table/model/csd.py`).
- **No QtWebEngine**: PySide6-Essentials only, to keep the install small. (PLAN.md §1)
- **Assets beside the rows.** Immutable assets (`core/assets.py`) live in an `AssetStore`, changed
  only by `PutAsset` ops and read through the `AssetHost` protocol. The table's document holds
  its own (GTM maps, QSAR models, superpose references) in the `Table`, on the table's undo stack.
- **The viewer's document is its own** (`ViewerDocument`, `apps/viewer/workspace/document.py`):
  the proteins in a standalone `AssetStore` with its own `History`, the `MacromoleculeWorkspace`,
  and its `.cspx` file. The table never holds a protein. It keeps a `LinkedSession`
  (`apps/table/tools/protein/table_host.py`), a `LinkedDocument` part that saves only the session file's
  path and has the way to the viewer's program (`Companion`); rows name a protein in their
  `Protein` column. A change to both sides is a step in each.
- **Two programs share files, never memory.** `chemsuite-viewer` (`apps/viewer/main.py`)
  hosts itself (`ViewerHost`); its `AttachedTable` is a `Bridge` whose table may come and go: with
  none it holds no rows, and what would add to one raises `BridgeClosed`, said at the window's
  foot. A command that needs the table goes through `ViewerContext.with_table`, which offers to
  start one and runs the command once it is there. A settings save writes only what this program
  changed (`core/settings.py merged`), each program has its own log files (`logbook.set_program`),
  and an open session file is locked (`core/locks.py`, a lock the system frees when its holder
  dies). The viewer's `door.py` and the table's `companion.py` find each other through a claim file (`claims.py`) that only this user can read; either can start the
  other (`children.start_sibling`), and neither ends the other. In tests, `viewer_context` in
  `tests/both_apps.py` joins a `ViewerHost` to a window over `loopback`; `test_meeting.py` runs the real
  programs.
- **The bridge is messages** (`chemsuite/bridge`): `protocols.py` declares what the viewer may ask
  of the table (`Bridge`) and the table of the viewer (`ViewerBridge`), and its annotations are
  what every message is checked against. `messages.py` writes and reads the bytes (JSON, raw
  arrays, never a pickle), `link.py` is one end of a connection, `remote.py` lists what a peer can
  reach. Each call waits for its answer; an end that waits still answers calls that only read and
  keeps changes for afterwards, so whatever the table asks of the viewer must only read. Within
  one program `loopback` carries the same bytes: never wait on a socket whose other end is on the
  same thread. A new method needs its entry in `remote.py`, and `VERSION` goes up when a message
  changes.
- **The Protein Viewer runs without a table** (`chemsuite/apps/viewer`): Qt-free `structure` (the arrays, files, bonds, selections),
  `chem` (ligands, poses, interactions) and `look` (displays, scenes, meshes), and the Qt
  `ui`. `apps/viewer/commands` holds its commands: `ligand_rows` (`rows.py`; the names of
  the linked columns are the bridge's, `columns.py`), following the current row (`follow.py`, the workbench's `LinkedRow`), and Ligands
  and Interactions to Table (`to_table.py`), which reach the table through the `Bridge` alone.
  An edit that also changes the linked rows is one `ViewerContext.edit` with a `RowChange`: a step
  of the viewer's and one of the table's.
- **Proteins are Qt-free arrays** (`chemsuite/apps/viewer/structure`): an immutable struct-of-arrays
  `Structure` keyed by atom uids (selections, labels, measurements and focus survive edits),
  a `Display` per protein holding how it looks, and a composed `Scene` the view uploads as a
  geometry buffer and a separate look buffer, so a selection change re-uploads colors only.
  The session (`apps/viewer/workspace/session.py`, Qt-free, with plain events) is what the tree,
  sequence, Select menu and view read and change, never each other; each viewer window
  relays its events as Qt signals (`apps/viewer/ui/session.py`, `SessionSignals`), so a closing
  window lets go cleanly while the session lives on with the document.
- **Document parts** (`apps/table/document/open_document.py`, `ToolContext.document_part`): state a tool
  keeps with the document rather than a window, saved under its own key whether or not the
  window is open, with a `revision` the document compares on save. What a file holds under a
  key no part has claimed yet is saved back as it was. The link to the
  viewer's session is one.
- **One `RhiView` base for 3D views** (`ui/render3d/rhi_view.py`): camera, picking, slab and
  fog. Meshes fall back to 16-bit index chunks where the GPU lacks 32-bit indices.
- **A workspace of its own is a program, not a dock.** Docks (`ToolContext.add_panel`) are for
  panels that sit beside the table. The Protein Viewer is a program with one `PanelWindow`
  (`ui/widgets/panel_window.py`, on `ToolWindow`), which has its own menu bar and holds panels of
  its own through the same `DockHost`; their arrangement is saved with the viewer's session.
- **Slow protein parts build in the background, never stale.** Interactions and
  large cartoons are `Build`s from `Display.pending()`, run as quick background jobs
  (`apps/viewer/ui/builds.py`); a result is kept only if the display is still shown, still holds
  the structure the work was handed, and the part's version has not moved on. The last result
  stays drawn until the new one lands. Surfaces are records the session keeps
  (`apps/viewer/workspace/surfaces.py`), any number per protein; `ui/surface_layers.py` builds
  and draws each as a layer of its own, by the same rule.
- **Every download goes through `core/download.py`**: HTTPS only, audited, refused when IT
  policy turns the network off, with an injectable opener so tests never touch the network.
  Files that can be fetched again (the CCD components) live in `ToolContext.cache_folder`.
- **Programs that cannot share the app's interpreter run as JSON-lines workers in their own**
  (AiZynthFinder, OpenMM; openfe later), so their pins never meet RDKit's and a native crash
  never takes the app down. Every one is a `core/jobs/lines.LineWorker`: one client, with
  events before a reply (progress, energies) and a cooperative stop, kept warm by
  `WarmWorkers`. The script it runs is a string passed to `python -I -c`, so it counts towards
  the ratchets like any other code (no `except Exception`, no `getattr`). The app never
  imports OpenMM or OpenFF (`test_the_simulation_side_never_loads_the_engines_or_the_table`).
