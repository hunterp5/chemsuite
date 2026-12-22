# chemsuite architecture: the rules and what enforces them

MolManager, the first attempt, did not fail in one step. It had a window built from about 60
mixins, 271 places where dialogs reached into the window, about 2,000 `getattr` fallbacks and
1,088 blind `except` blocks. Each one arrived as a reasonable-looking change. chemsuite keeps
its shape with **rules that fail a check** and **ratchets that only go down**. A rule written
here and nowhere else would drift too, so every rule below names the test or lint that holds
it.

The full design is in [PLAN.md](PLAN.md); this page is the short list to keep in mind while
changing code.

## Layout

- `chemsuite/core`: the table, documents, jobs and settings, beneath everything else.
- `chemsuite/io` (reading and writing compound files), `analysis`, `sketch`, `ionisation`,
  `molview` and the other domain packages: Qt-free, above `core`.
- `chemsuite/app`: the Qt application. `main.py` starts it; its subpackages are layered, lowest
  first, and import only downwards (`test_the_app_layers_point_down`, `APP_LAYERS`):
  - `shell`: what every window uses (jobs and `JobHost`, errors, notifications, settings,
    themes, commands, glyphs, `ToolWindow`).
  - `widgets`: shared widgets (the dialog kit, `ToolPanel`, flow layout, panes, the structure
    clipboard).
  - `render3d`: the `RhiView` base and the shared shaders.
  - `plots`, `viewer`, `sketcher`: the plot panels, the Browser, the sketcher (and the reaction
    field that opens it).
  - `table`: the table view and model, column actions, search and filters.
  - `document`: the table window (main window, session, `ToolContext`, panels and docks, and the
    dialogs that drive the window, such as Structure Search).
- `chemsuite/macromolecule`: the Protein Workbench, a subproject. `structure`, `chem`, `look`,
  `prepare`, `align`, `dock`, `simulate` (molecular dynamics, run by a worker in OpenMM's own
  interpreter), `families` (Annotate: chains recognized by profiles from shipped seed
  data, their landmarks read off the alignment) and `workspace` (the session) are Qt-free; `ui`
  is its Qt workbench.
- `chemsuite/tools`: one package per menu feature. `tools/macromolecule` holds the viewer's
  commands and, in `table_host.py`, its bridge to the table (the shared modules at the top, each
  feature in a folder: `md`, `dock`,
  `pharmacophore`, `prepare`, `align`); `tools/shared` holds what more than one tool uses (the feature chooser,
  row helpers, the rerun panel, the library builder, the heat scale).
- `tests` mirrors the code. The GUI test folders (`tests/app`, `tests/tools`,
  `tests/macromolecule/ui`) share the Qt setup in `tests/gui.py`.

## Rules

| Rule | Why | Enforced by |
|---|---|---|
| Every top-level package except `app` and `tools` (and `macromolecule/ui`) is Qt-free: it never imports Qt or the app. The list is default-deny, so a new package is held to it without being named. | They stay testable, scriptable and fast to import. | `tests/test_import_boundaries.py` (`QT_PACKAGES`) |
| Inside `chemsuite/app`, a subpackage imports only its own package and lower layers: `shell` and `render3d`, then `widgets`, then `sketcher`, `plots` and `viewer`, then `table`, then `document`; `app/main.py` above all. A dialog that drives the window lives in `document`, not beside the widget it uses. | No cycles: each layer can be read, tested and changed knowing only what is beneath it. | `test_the_app_layers_point_down` (`APP_LAYERS`) |
| `core` imports no domain package (file formats live above it, in `chemsuite/io`, which may use `sketch` to lay out reactions it writes), and the app never imports a tool: it reaches one through its `Tool` declaration (`open_at` for Data ▸ Browser). | Layers only point down; tools plug in. | `test_core_imports_no_domain_package`, `test_the_app_never_imports_a_tool` |
| Tools use the app only through `ToolContext` (`chemsuite.app.document.tools`) and a short list of shared widgets. | Tools never depend on the window, so adding one never means editing it. | `test_tools_use_the_app_only_through_its_tool_api` (`TOOL_APP_IMPORTS`) |
| The Protein Workbench's Qt layer (`macromolecule/ui`) never imports the table window, the table view or a tool; it reaches the document's current row through a `LinkedRow` (`macromolecule/ui/host.py`) its host hands it. Only the bridge, `tools/macromolecule`, imports it. | The workbench grows on its own and will run without a table. | `test_the_workbench_reaches_the_table_only_through_the_bridge` (the engine never imports `core.table` either), `test_only_the_bridge_imports_the_workbench_ui` |
| The viewer's commands (`tools/macromolecule`) work through a `ViewerContext` (`context.py`) and know the table only as its `Bridge` (`bridge.py`), which carries plain values: ids, text, numbers, stored molecules and small frozen classes, never a table, a column or a window. `table_host.py` supplies both from the table's document; only it, `entries.py` (the viewer's menu entries) and `ligand_refs.py` (the viewer's ligands, for the table's own tools) know the table. | The bridge can become messages between two programs without touching a command. | `test_the_viewers_commands_know_the_table_only_as_a_bridge` (`TABLE_SIDE`), `tests/tools/macromolecule/test_table_host.py` |
| A tool imports only its own package, `tools/shared` and the bridge's `ligand_refs`, never another tool's internals; code a second tool wants moves to `tools/shared` (or, if it has no Qt, to the domain package beside the engine). | Changing one tool never breaks another. | `test_tools_import_no_other_tools_internals` (`SHARED_TOOL_MODULES`; `TOOL_CROSS_IMPORTS` a ratchet) |
| Tools never reach into the window or the context's private members. | MolManager's 271 `app._x` reaches. | `test_tools_never_reach_into_the_window` |
| Tools read the table through `ToolContext` (`structure_inputs`, `table.read`) and write results only through `ctx.apply_results`. | One place handles undo, name clashes, deleted rows, and speed at 200k rows. | `test_tools_use_the_table_through_the_context` (ratchet) |
| A panel that opens from a tool saves and reopens with the document. | Documents reopen exactly as saved. | `tests/app/document/test_session.py` |
| A tool's panel is a `ToolPanel` (`app/widgets/panel.py`); docks, tool windows and the saved session ask it only what that class declares. | No duck-typed protocol: a host never asks whether a panel has something. | `test_every_tool_panel_is_saved_with_the_document`, the `getattr` ratchet |
| A document window's docks and tool windows belong to its `DocumentPanels` (`app/document/panels.py`); nothing else keeps or changes those lists. | MolManager's helpers reached into the window's private state. | review; `window._x` reaches fail `test_tools_never_reach_into_the_window` for tools |
| Every window with panes docked around it moves them through one `DockHost` (`app/widgets/dock_host.py`; the document window's is `DocumentPanels`, a `PanelWindow` has its own): adding, splitting, tabbing, edges, floating and the Layout menu's arrangements. The window's own fixed panes (Filters, Advanced Search) carry a `PanePolicy`, kept in one place (`DockHost.settle`). | One set of Qt workarounds, not one per window; no pane special-cased by name. | `tests/app/widgets/test_dock_host.py`, `tests/app/document/test_workspace_layout.py` |
| A window's arrangement is saved as a Qt-free `core.layout` tree (splits, tabs, floating panes, sizes as weights) naming each pane by its dock's uid, which the panel's saved entry keeps; never as Qt's `saveState`, which only older documents hold. | A layout can be checked, pruned when a pane is missing, and read without Qt. | `tests/core/test_layout.py`, `test_dock_host.py` |
| Every window runs its work through a `JobHost` (`app/shell/job_host.py`): progress, failures, notices, kept partial results, results dropped once the document is gone. | One way to run work, whatever the window. | `tests/app/shell/test_jobs_ui.py` |
| Each application of the suite has its own `JobRunner` (lanes, worker processes, history), status bar and Log. A tool names its application (`Tool.app`: `TABLE` or `VIEWER`), and its `ToolContext` runs, reports and logs there; the open viewer is the *front* its `JobHost` reports to. Only `ctx.tell_table` speaks in the table's window. | The table and the viewer are on the way to being separate applications: neither waits for, lists or reports the other's work. | `tests/tools/macromolecule/test_viewer_jobs.py`, `tests/app/shell/test_job_host.py` |
| Work runs as jobs (`ctx.run`): the queue lane for heavy work, the quick lane for interactive work; per-row tools keep finished rows on cancel; work the user did not ask for is `background=True`. | The window never blocks; nothing is lost; closing never asks about work nobody started. | `tests/app/shell/test_jobs_ui.py` |
| External programs (Vina, the AiZynthFinder worker, …) start through `core/jobs/children.start`; the process pools are stopped with `parallel.stop_pool`. | Quitting ends everything: each program and whatever it started (a process group on macOS and Linux, a kill-on-close Job Object on Windows), and busy pool workers. | `test_external_programs_start_through_the_registry` (`POPEN_MODULES`), `tests/app/shell/test_exit.py` |
| No blind `except Exception` except at a top-level handler, with a reason. | Errors surface instead of hiding. | ruff `BLE001`, `S110` and the ratchet below |
| No function above complexity 15 without a stated reason. | Branchy code is where bugs hide. | ruff `C90` (exemptions are `# noqa: C901 - reason`; `RUF100` removes stale ones) |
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
  and later *litextractor*. They are to end up with no dependency on each other, joined only by a
  bridge that passes information between them (`tools/macromolecule` for the first two). What is
  done and what still ties them is in ROADMAP §7.0l.
- **Structures are a column kind** (`StructureColumn`), not a separate store: one undo, copy and
  save path for every column. (PLAN.md §2.2)
- **3D draws through QRhi** (Qt's GPU layer): the Structure Viewer and the 3D plots, in the
  system's own API (Direct3D 11, Metal, OpenGL on Linux). Every GPU widget in a window shares
  one API, so a new 3D view must be a `QRhiWidget` too, never a `QOpenGLWidget`. Shaders are
  compiled to `.qsb` with `scripts/build_shaders.py` and checked in. Each package keeps its
  own in a `shaders` folder with its own manifest (`app/render3d`, `macromolecule/ui`); a view names
  its package in `RhiView.shaders`.
- **3D is checked once at start-up** (`chemsuite/app/shell/graphics.py`): anything that draws 3D
  reads `graphics.problem()` to grey itself out with the reason instead of failing when
  opened, and a view that fails when drawing sets it.
- **One container for every file** (`core/container.py`): SQLite with a `meta` table and an
  optional `assets` table, saved atomically, opened only when its version is not newer than
  the reader's. The `.csd` adds its column chunks (`core/document.py`).
- **No QtWebEngine**: PySide6-Essentials only, to keep the install small. (PLAN.md §1)
- **Assets beside the rows.** Immutable assets (`core/assets.py`) live in an `AssetStore`, changed
  only by `PutAsset` ops and read through the `AssetHost` protocol. The table's document holds
  its own (GTM maps, QSAR models, superpose references) in the `Table`, on the table's undo stack.
- **The viewer's document is its own** (`ViewerDocument`, `macromolecule/workspace/document.py`):
  the proteins in a standalone `AssetStore` with its own `History`, the `MacromoleculeWorkspace`,
  and its `.cspx` file. The table never holds a protein. It keeps a `LinkedSession`
  (`tools/macromolecule/table_host.py`), a `LinkedDocument` part that saves only the session file's
  path and asks about unsaved changes when the table closes; rows name a protein in their
  `Protein` column. A change to both sides is a step in each.
- **Two programs share files, never memory.** `chemsuite-viewer` (`tools/macromolecule/program.py`)
  hosts itself (`ViewerHost`); its `AttachedTable` is a `Bridge` whose table may come and go: with
  none it holds no rows, and what would add to one raises `BridgeClosed`, said at the window's
  foot. A settings save writes only what this program changed (`core/settings.py merged`), each
  program has its own log files (`logbook.set_program`), and an open session file is locked
  (`core/locks.py`, a lock the system frees when its holder dies). `meeting.py` has the two find
  each other through a claim file (`claims.py`) that only this user can read. The table's Protein
  button does not use it yet (ROADMAP §7.0l, S5 stage 2).
- **The bridge is messages** (`tools/macromolecule`): `bridge.py` declares what the viewer may ask
  of the table (`Bridge`) and the table of the viewer (`ViewerBridge`), and its annotations are
  what every message is checked against. `messages.py` writes and reads the bytes (JSON, raw
  arrays, never a pickle), `link.py` is one end of a connection, `remote.py` lists what a peer can
  reach. Each call waits for its answer; an end that waits still answers calls that only read and
  keeps changes for afterwards, so whatever the table asks of the viewer must only read. Within
  one program `loopback` carries the same bytes: never wait on a socket whose other end is on the
  same thread. A new method needs its entry in `remote.py`, and `VERSION` goes up when a message
  changes.
- **The Protein Workbench is a subproject** (`chemsuite/macromolecule`), so it can grow on its own and
  later open without a table: Qt-free `structure` (the arrays, files, bonds, selections),
  `chem` (ligands, poses, interactions) and `look` (displays, scenes, meshes), and the Qt
  `ui`. `tools/macromolecule` holds its commands: the ligand-row columns and `ligand_rows`
  (`rows.py`), following the current row (`follow.py`, the workbench's `LinkedRow`), and Ligands
  and Interactions to Table (`to_table.py`), which reach the table through the `Bridge` alone.
  An edit that also changes the linked rows is one `ViewerContext.edit` with a `RowChange`: a step
  of the viewer's and one of the table's.
- **Proteins are Qt-free arrays** (`chemsuite/macromolecule/structure`): an immutable struct-of-arrays
  `Structure` keyed by atom uids (selections, labels, measurements and focus survive edits),
  a `Display` per protein holding how it looks, and a composed `Scene` the view uploads as a
  geometry buffer and a separate look buffer, so a selection change re-uploads colours only.
  The session (`macromolecule/workspace/session.py`, Qt-free, with plain events) is what the tree,
  sequence, Select menu and view read and change, never each other; each viewer window
  relays its events as Qt signals (`macromolecule/ui/session.py`, `SessionSignals`), so a closing
  window lets go cleanly while the session lives on with the document.
- **Document parts** (`app/document/workspace.py`, `ToolContext.document_part`): state a tool
  keeps with the document rather than a window, saved under its own key whether or not the
  window is open, with a `revision` the document compares on save. What a file holds under a
  key no part has claimed yet is saved back as it was. The link to the
  viewer's session is one.
- **One `RhiView` base for 3D views** (`app/render3d/rhi_view.py`): camera, picking, slab and
  fog. Meshes fall back to 16-bit index chunks where the GPU lacks 32-bit indices.
- **A workspace of its own is a window, not a dock.** `ToolContext.add_window` hosts a tool's
  widget in a top-level `ToolWindow` (`app/shell/windows.py`, owned by the window's
  `DocumentPanels` in `app/document/panels.py`) with the tool's own menu bar
  and no toolbar: the Macromolecule Viewer. It belongs to the document (closes with it, saved and
  reopened with it, geometry included) and its shortcuts are its own. Docks
  (`add_panel`) stay for panels that sit beside the table; a `PanelWindow` holds panels of its
  own through the same `DockHost`, and their arrangement is saved with the window's entry.
- **Slow protein parts build in the background, never stale.** Interactions and
  large cartoons are `Build`s from `Display.pending()`, run as quick background jobs
  (`macromolecule/ui/builds.py`); a result is kept only if the display is still shown, still holds
  the structure the work was handed, and the part's version has not moved on. The last result
  stays drawn until the new one lands. Surfaces are records the session keeps
  (`macromolecule/workspace/surfaces.py`), any number per protein; `ui/surface_layers.py` builds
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
