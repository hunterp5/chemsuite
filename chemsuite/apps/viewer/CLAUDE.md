# The Protein Viewer — rules for Claude

A program of its own (`chemsuite-viewer`, `.cspx` documents) that runs without a table. The rules for
the whole suite are in the root `CLAUDE.md`; the layers and what enforces them in
`docs/ARCHITECTURE.md`.

## Structure

- **The engine is Qt-free:** `structure`, `ligands` (as molecules, poses, features,
  interactions), `look`, `prepare`, `align`, `dock`, `density`, `simulate`, `families`, `pharmacophore`, `qm`, and `workspace` (the session,
  with plain events, and the document). `ui` holds the windows and panes; `commands`, above it, one
  folder per feature. The engine never imports `ui`, nor `ui` the `commands`. The engine's
  own order is `VIEWER_LAYERS` in `tests/test_import_boundaries.py`.
- **The viewer never imports the table.** It reads proteins through an `AssetHost`
  (`core/assets.py`) and the table's current row through a `LinkedRow`. Commands take a
  `ViewerContext` and reach the table only through its `Bridge`; one that needs the table uses
  `ctx.with_table`. `door.py` is where the two programs meet.
- **The session is the one source of truth** (`workspace/session.py`): tree, sequence, menus and view
  read and change it, never each other. `SessionSignals` relays its events per window.
- **Structures are immutable arrays keyed by atom uids**, so selections, labels and focus survive
  edits. A selection change re-uploads colors only.
- **The 3D view** is on the `RhiView` base (`chemsuite/ui/render3d`); its shaders are in
  `ui/shaders`.
- **Slow parts build in the background, never stale:** a result is kept only if its display is still
  shown and its version has not moved on.

## State

- The document is the viewer's own (`ViewerDocument`) with its own undo. A command that changes both
  sides is an undo step in each.
- Results worked out here stay here (reports, reviews, poses, runs); poses reach the table only through
  Copy to Table.

## Decided (reasons in `docs/DECISIONS.md`)

- **OpenMM and openfe** run as workers in an interpreter of their own; `simulate` never imports them.
  propka and meeko are ordinary dependencies. There is no `chemsuite[protein]` extra.
- **The semi-empirical layer** (`qm`, `docs/QM_PLAN.md`) drives Grimme's `xtb` binary over files, as
  `dock` drives gnina; it is never imported and nothing of it ships. It is written as shared code and
  reads nothing of the viewer — it lives here only until X2 gives it a second application, and then
  it moves to `chemsuite/chem/qm/`. Strain is local, never against a conformer search, and anything
  xtb cannot do honestly is refused by name rather than reported.
- **Alignment** is chemsuite's own. MAFFT and T-Coffee are never bundled; comparators stay in WSL.
- **Fetched files** (AlphaFold DB, PDB-REDO, PDB and EMDB maps) are fetched on request, never shipped,
  and keep their credit in `meta`. Data computed from AlphaFold models ships with credit in a NOTICE;
  the models never do.
- **Annotate:** KLIFS and KinCore are for measurement only, and no KinCore code is read. Modi &
  Dunbrack's criteria come from the paper.
- **Zinc in MD:** numbers are typed from the papers. ZAFF is never shipped; MCPB.py, Gaussian and
  GAMESS never enter the app.
- **Density:** gemmi reads maps, behind chemsuite's own check that refuses one over 1 GiB before
  anything is allocated. mrcfile and scikit-image are not dependencies.
- **Pharmacophore files** (`.ph4`, `.pml`) are clean-room: no Schrödinger or Pharmit code or files, and
  the user guide says no vendor round trip is verified.
- **Gates marked frozen in a review** (`docs/*/…-review.md`) change only with the user's agreement.
