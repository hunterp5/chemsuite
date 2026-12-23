# Macros in chemsuite's table

## Context

The roadmap listed macros as not started until M0–M5 shipped on 2026-12-23; what was left out is in [ROADMAP_TABLE.md](ROADMAP_TABLE.md). A chemist who prepares every new data file the same way (standardize, descriptors, pKa, MPO, filter, export) repeats each dialog by hand, and a colleague cannot repeat it at all. A macro records those steps with their settings, can be edited, replays on another table, and can be sent as a file.

Decided with the user (2026-12-23):

- **Record, then edit**: Start, work normally, Stop; then rename, reorder, turn off, delete or change steps.
- **Records**: tool dialogs, column and row edits, filters and searches, file steps.
- **Missing columns**: asked once, up front; nothing starts until all are mapped.
- **Reach**: a per-user library and a shareable file, run on the open document.

Out of scope: Run on Files, the command line, the Protein Viewer, and panels and plots (see Later).

## How it works

A macro is a list of steps; a step is plain JSON, never code:

```
Step: kind ("tool.predict_pka", "column.rename", "filters", "file.export"), title, enabled,
      settings, inputs {field: column}, input kinds, rows scope, outputs [column names written]
```

**A tool step replays through the tool's own dialog, built but not shown.** Every table tool dialog is a `ToolDialog` whose `accept()` checks `_problem()` and calls `run()` (`chemsuite/ui/widgets/dialogs/kit.py`). The runner builds the dialog, puts the settings in, checks the same problem, and calls the same `run()`. No tool's calculation is written twice.

Behavior that follows:

- **Columns made by earlier steps.** Each step stores the names it wrote. If a replay writes `pKa (2)` instead of `pKa`, later steps are pointed at the new name. Matching is by name without its number suffix, never by position, because some tools write a varying number of columns.
- **Rows.** All / Shown / Selected is stored, never row ids. Selected means the user's selection when the step runs; with none, the step stops with the dialog's usual message.
- **Not recordable.** Typed cells, pastes, sketches, and edits to hand-picked rows belong to one table. While recording they appear in the step list as "Not recorded", never dropped silently. Delete Selection is recorded only when the selection is exactly the shown rows of a filtered table, as "Delete Shown Rows".
- **Undo.** Each step stays its own undo step. A stop, cancel or failure keeps finished steps, names the step that stopped, and offers to continue from it.
- **Tools that open a new document** (enumeration, generation) are recorded, but the macro continues in the original document.
- **Seeds** are saved with the settings.

## Code

| Where | What |
|---|---|
| `chemsuite/apps/table/macros/` (new, Qt-free) | `model.py`: `Macro`, `Step`, checked JSON with a version. `columns.py`: which columns a macro needs, mapping, following renamed outputs. `library.py`: one file per macro under `config_folder()/macros`, saved atomically |
| `chemsuite/apps/table/document/macros/` (new, Qt) | `recorder.py`, `runner.py`, `filters.py`, `menu.py`, `run_dialog.py`, `manager.py`, `step_settings.py`, `file_settings.py` |
| `ui/widgets/dialogs/kit.py`, `memory.py` | `ToolDialog.recordable(fields, columns, rows)`, `capture()`, `apply_capture()`, `replay()` (runs without `Memory.save()`) |
| `document/tool_api.py` | `Tool.dialog`: a factory that builds the dialog unshown. `ToolContext.run` tells the recorder which job's results are being written, beside today's `_finishing` |
| `macros/edits.py` (Qt-free) | Built in M3 instead of a recorder callable in `column_actions.py`: a column edit is read from the operations its undo step holds, so every menu, shortcut and dialog is covered |
| `document/macros/filters.py`, `document/column_dialogs.py` | The filters as one step; Split and Join Columns as tools a macro can find |
| `macros/files.py` (Qt-free), `document/macros/file_steps.py` | Which settings are files, what to ask about them, and the shared copy without folders; Append, Merge and Export run again. `document/file_actions.py` tells the window's recorder of each |

Reuse:

- `value_of` / `set_value` (`memory.py`) for field values. Unlike `Memory.restore`, a value that does not fit stops the step instead of being skipped.
- `FilterPanel.card_states` / `load_cards`, whose skipped count must be 0.
- `CriteriaSearch.to_json` / `from_json` and `ColumnStyle.to_json` / `from_json`.
- `file_actions.write`, `append_file`, `MergeDialog`.
- MPO's `profile` / `set_profile`, Descriptors' `chosen_keys` / `set_checked`, and similarity's `search` / `set_search`, for dialogs whose settings are not simple fields.
- `formula.parse(...).columns`, to rewrite column names inside Calculator formulas.

**When a step is finished:** the runner follows the jobs started through the document's `JobHost` during the step, including one started by another's `on_done`, and goes on when none is running. Background jobs do not count.

**Limits to respect:** `main_window.py` is at its 1,452-line budget, so the menu lives in `macros/menu.py` and an equal number of lines moves out. The `getattr` budget is full, so hooks are declared methods. No budget is raised.

## What the user sees

- **Data ▸ Macros ▸** Start Recording / Stop Recording, Manage Macros…, Import…, then the saved macros. Each is a registered command, so it can be given a shortcut in Settings.
- While recording, the status bar shows a red dot and the step count; clicking it stops. Stop asks for a name.
- **Run** opens a dialog only if something must be answered: columns to map (offering only columns of the right kind), files marked "Ask each time", or an export that would replace a file. Otherwise it starts at once.
- Progress reads "Step 3 of 7: Predict pKa", with Cancel; the outcome goes to the Log.
- **Manage Macros** is a `ToolDialog.workbench()`: macros on the left, steps on the right with a check box, drag to reorder, Delete, and Edit Settings…, which opens the step's own dialog with Save Step as its button. A reorder that puts a step before the one that makes its column is marked ⚠.
- **Export** writes a `.csmacro` JSON file. File paths are removed and become "Ask each time", so a shared macro carries no folder names. **Import** checks version, size, step kinds and values, refuses what it does not know, and runs nothing.

## Phases

Each ends with its tests passing, the user guide updated, and a commit on `dev`.

- **M0: prove the replay.** The Qt-free model, the kit hooks and the runner, on five different dialogs: pKa (fields), Descriptors (tree), Calculator (formula), Cluster (fingerprint features), MPO (grid).
  *Gate:* for each, running by hand and capturing, saving to JSON and replaying on a copy give identical columns. Also prove Edit Settings on a small stand-in table holding the step's columns, for steps whose columns are not in the open table. If either fails, stop and come back to the user.
- **M1: usable end to end.** Recorder, library, menu, status-bar mark, column mapping, run progress, stop and continue, for those five tools.
- **M2: the other table dialogs**, by group: Chemistry, then Analyze, then maps and generation. A new architecture test requires every table `ToolDialog` to be recordable or listed with a reason. Expected on the list: dialogs tied to one document's contents, such as Refine Model.
- **M3 (done 2026-12-23): column and row edits, filters and searches.** Sort, rename, delete, duplicate, convert, log10, split, join, number format, colors, Delete Shown Rows. A run of filter changes becomes one "Set Filters" step, taken just before the next step. Structure Search's Show is already a filter card.
- **M4 (done 2026-12-23): file steps and sharing.** Append, Merge, Export; `.csmacro` export and import.
- **M5 (done 2026-12-23): the editor.** Manage Macros in full. A step keeps the names its columns were recorded with, which later steps know them by, and the new name of one renamed in its settings beside it (`Step.called`).

## Risks

- **Dialogs that react as fields change**: one field can refill another's choices. `apply_capture` sets fields in declared order, twice as `Memory.restore` does, then compares `capture()` with what was asked and stops on any difference.
- **Session-remembered settings**: about ten dialogs keep their last settings in a module `_last` set inside `run()`. A replay would change what they open with next, so M2 moves that assignment into `accept()`.
- **Prompts during a run**: any question a tool asks inside `run()` would stall a macro. M2 checks each dialog and moves the question into the run dialog.
- **Assets**: Apply Model and similar steps name an asset in the document. In another document they stop with the reason.

## Verification

- `tests/apps/table/macros/`: JSON round trip, damaged and newer files refused, needed columns, renamed outputs, formulas rewritten, paths removed on export.
- `tests/apps/table/document/macros/`: record and replay each step kind; replay on a table with other column names; cancel midway keeps finished steps; a failed step names itself; a closed document ends the run; remembered dialog settings unchanged.
- One parametrized test over every recordable dialog: build, capture, apply to a new one, capture again, equal.
- By hand on the Mac, with screenshots: record Standardize → Descriptors → pKa → filter → export to CSV on one file, then run it on a file whose structure column is called SMILES.
- M0 and M1 touch the shared kit and `ToolContext`, so each ends with one `test-runner` pass over the selected tests. No CI run without asking.

## Documents

First commit: this plan as `docs/MACRO_PLAN.md`. Then [ROADMAP_TABLE.md](ROADMAP_TABLE.md) as phases land, `docs/ARCHITECTURE.md` for the new packages and the recordable rule, and a Macros section in `docs/USER_GUIDE.md`.

## Later

Run on Files; plot and statistics panels as steps (their `state()` / `restore` already exist); the Protein Viewer; a command line, which needs each tool's work separated from its dialog.
