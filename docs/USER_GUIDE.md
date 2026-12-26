# chemsuite user guide

chemsuite is a desktop workbench for compound tables. You can open a file of compounds, look at
the structures, calculate properties, search and filter, plot, and run SAR and chemical-space
analyses. All results are written back into the same table.

This guide follows the menus. Keyboard shortcuts are shown for Windows and Linux. On macOS,
read Ctrl as ⌘.

> **Keeping this guide current.** Whenever a tool is added or a feature changes, update this
> guide in the same change.

## Contents

1. [The window](#1-the-window)
2. [Files and documents](#2-files-and-documents)
3. [The table](#3-the-table)
4. [Structures](#4-structures)
5. [Selecting rows and lists](#5-selecting-rows-and-lists)
6. [Searching](#6-searching)
7. [Filters](#7-filters)
8. [Background jobs](#8-background-jobs)
9. [Plots](#9-plots)
10. [Chemistry: descriptors, pKa, standardizing, conformers and retrosynthesis](#10-chemistry-descriptors-pka-standardizing-conformers-and-retrosynthesis)
11. [Generative design](#11-generative-design)
12. [Table and analysis tools](#12-table-and-analysis-tools)
13. [Similarity](#13-similarity)
14. [SAR and QSAR](#14-sar-and-qsar)
15. [Chemical space](#15-chemical-space)
16. [Settings](#16-settings)
17. [The log and reporting problems](#17-the-log-and-reporting-problems)
18. [Keyboard shortcuts](#18-keyboard-shortcuts)
19. [Extractor](#19-extractor)

---

## 1. The window

Each document has its own window. From top to bottom:

- **Menu bar.**

  | Menu | Holds |
  |---|---|
  | File | New, New from Shown Rows, New from Selected Rows, Open, Append, Merge, Save, Export ▸ Table, Visible Rows, Selected Rows or Conformers (SDF), Close (clears the window to a new, empty document; with other windows open it closes this one) |
  | Edit | Undo, Copy and Paste, selecting rows (Select All, Invert, Clear, Delete Selection); Layout ▸; Settings ▸ |
  | Chemistry | Sketcher; Standardize; Calculate ▸ (Descriptors, pKa) and 3D ▸ (Generate Conformers, Superpose); Similarity ▸ (Fingerprint, Pharmacophore ▸ (Gobbi 2D, 3D Screen), Substructure, 3D Shape, Diverse Subset), Reaction ▸ (Perform Reaction, Parse), Retrosynthesis ▸ (Perform, Browse Routes), Enumerate ▸ (Prepare Reagents, R-Groups on a Core, Fragments), Decompose ▸ (R-Group Decomposition, Fragments, Central Ring), Design ▸ (Generate, Optimize, Fine-tune; Campaign, Models) |
  | Data | Table ▸ and Lists ▸; Standardize Values, Bin Values and Random ▸ (Random Numbers and Random Rows); Calculator and Notepad; Search ▸ and Filters; Browser |
  | Data ▸ Table | Operations ▸ (Add Compound, Add Rows, Add Column, Split Column, Join Columns), Statistics |
  | Data ▸ Search | Search Rows, Find and Replace, Advanced Search, Structure and Reaction Search, Clear Highlighting, Show All Rows |
  | Analyze | Scoring ▸ (MPO Score, Selectivity), Dose-Response ▸ (Fit Curves, Review Curves) and Cluster; SAR ▸ (SAR Matrix, Free-Wilson, Hansch, Matched Pairs, Scaffold Tree); QSAR ▸ (Auto QSAR, Apply Model, Refine Model) |
  | Plot | Scatter, Line; Bar Chart, Histogram, Box Plot, Waterfall, Distribution, Density; Heatmap, Radar; 3D Scatter, 3D Landscape; Dose-Response, Ranking Curves, Observed vs Predicted, Activity Cliffs; Dimensionality Reduction ▸, Chemical Space ▸, MedChem ▸ |
  | Plot ▸ Dimensionality Reduction | PCA, UMAP, t-SNE, PaCMAP; Self-Organizing Map, Generative Topographic Map |
  | Plot ▸ Chemical Space | Constellation Plot, TMAP, Chemical Space Network |
  | Plot ▸ MedChem | BOILED-Egg, Golden Triangle, Lipophilic Efficiency (LipE) |
  | Protein | A button beside Log at the right end of the menu bar, not a menu: opens the Protein Viewer, the workspace for proteins, with its own menus (on macOS, a menu holding Protein Viewer) |
  | Edit ▸ Settings | Theme, Hotkeys, External and General (each its own dialog), Status Bar, User Guide (this guide), Log Folder, About |

  - Every command that a tool adds appears in these menus. If a command is grayed out, its
    tooltip says why: for example, there is no structure column, or an external program is
    missing.
- **Search bar.** Hidden until you ask for it with Data ▸ Search ▸ Search Rows (Ctrl+F). See
  [Searching](#6-searching).
- **The table.** One row per compound. Structure columns show drawings.
- **Docked panels.**
  - Filters sits at the right edge at a fixed width. Advanced Search opens as its own
    floating window.
  - New plots and tool panels open to the right of the table, splitting the window left and
    right. A second plot joins the first as a tab.
  - Panels sit flush against the table, divided by a thin line you can drag to resize them
    (the grab area is a few pixels wider than the line).
    Every panel (plots, Filters, Advanced Search, Browser) has the same header
    showing its title. Drag the header to move the panel. A plot's
    header also holds the plot toolbar. The buttons at the right are:

    | Button | What it does |
    |---|---|
    | Cog | Opens the panel's settings (plots only). |
    | Split square | **Arrange**: put the panel **Beside** or **Below** another panel (splitting that panel's space in two), **Tab With** another panel, dock it **Left of**, **Right of** or **Below the Table**, or **Float** it. |
    | Window with arrow | Undocks the panel into its own window, or docks it again. |
    | ✕ | Closes the panel. |

  - **Tabbed panels.** Panels that share a space show their tabs in the header, where the
    title would be, so no extra row is taken below the plot. The current panel's tab is
    raised. Click another tab to bring that panel forward. Drag the current tab (or the
    header's empty space) to move the panel. Double-click the current tab to rename a plot or a note.
    When the header is narrow, long tab titles are shortened with "…"; hover over a tab to
    see its full title.
  - Plots leave a little space between the axis titles and the panel's edges.
  - **Arranging panels.** For stacked plots beside the table, open a second plot (it joins
    the first as a tab), then choose Arrange ▸ Below ▸ *the first plot*. You can also drag a
    panel by its header onto the top, bottom or side of another panel to split its space, or
    onto its middle to tab them.
  - **Edit ▸ Layout** lays out every docked panel at once. Each choice keeps the other two and
    applies straight away:
    - how: **As Tabs**, **Side by Side**, **Stacked** or as a **Grid**;
    - where: **Right of the Table**, **Left of the Table** or **Below the Table**;
    - how much room: **Table Focus** (the panels take a third of the window), **Balanced**
      (half) or **Pane Focus** (two thirds).

    **Dock Floating Panes** brings undocked panels back into the arrangement. **Reset Layout**
    docks every panel as tabs right of the table, at half the window. The menu's icons show
    each layout, and the last choice is saved with the document. **Larger Structures**,
    **Smaller Structures** and **Reset Structure Size**, at the bottom, size the table's
    drawings (see [Structure size](#structure-size)).
  - **The Filters panel stays put.** It always sits at the right edge of the window at a fixed
    width, whatever you do with the other panels: new panels, arrangements and moves all go
    to its left. It has no Arrange or Undock button and cannot be dragged elsewhere.

- **Status bar**, on one line:
  - At the left: what the current background job is doing, such as "Generating conformers…
    (120/500)" or "Calculating UMAP…", followed by "· 2 queued" or "· 1 failed" when that
    applies. Click it to see the jobs in the Log window.
  - Next to it: the latest message, such as "Opened compounds.sdf" or "Canceled:
    Generating conformers; partial results kept". When a tool finishes, its message says what
    it did, past tense first, with the counts and the column it wrote ("Generated 1,234
    conformers for 100 rows in “Conformers”"); anything that went wrong follows a
    semicolon. It stays for about eight seconds.
  - At the far right: the row and selection counts ("200 rows · 3 selected").

  Edit ▸ Settings ▸ Status Bar hides or shows it.

### Tool dialogs

Tool dialogs do not block the window. While one is open you can still select rows, change
filters and scroll the table, and the dialog's row counts follow along. Opening another
document closes any open tool dialogs.

Every tool dialog uses one layout, and so do Split Column, Join Columns, Precision, Align
Drawings and Structure Search. The window title names the tool, and every dialog reads the same
way, top to bottom:

- **Input.** What to work on: structures or number columns, and **Rows**.
  - Rows is **All · Shown · Selected**, with each option's count. The counts update as you
    select rows or change filters.
  - If you choose **Selected** with nothing selected, the dialog says so above its buttons. Select rows in the
    table and the dialog is ready to run.
- **Method.** The tool's settings. Settings that only apply to one method appear when you
  choose that method. Hover over a field or its label for an explanation.
- **More Options.** Optional settings whose defaults suit most runs sit in a folded section.
  Click its arrow or title to open it.
- **Output.** The name of the result column. A tool never replaces an existing column: when
  the name is taken, the result goes to a new column named "Cluster (2)", "Cluster (3)" and so
  on, so earlier results are kept.
- **Problems.** If something has to be fixed first, the problem appears above the buttons,
  marked ⚠, and the main button is grayed out. Otherwise there is no text there.
- **Main button.** It names the action and how many rows it covers, such as **Cluster 1,204
  Rows**.
- **Guide.** The button at the bottom left opens the tool's section of this guide.

### Macros

A macro repeats a series of steps, with their settings, on another table. It is in
**Data ▸ Macros**.

**Recording**

1. Choose **Start Recording**. The status bar shows **Recording** with the number of steps; its
   tooltip lists them.
2. Work as usual. Each tool you run and each column you change becomes a step.
3. Choose **Stop Recording**, or click **Recording** in the status bar, and give the macro a name.
   If a step is still running, the recording ends when it does. Canceling the name goes on
   recording.

- **What is recorded:** most of the tools under Chemistry and Analyze — Standardize, Descriptors,
  pKa, Structural Alerts, Sites of Metabolism, Generate Conformers, Ligand Strain, Rank
  Conformers, Torsion Strain, Fix Bad Torsions, Superpose, the Similarity searches and the
  3D Pharmacophore Screen, Diverse Subset, Cluster, the Reaction tools, Fragments, Central
  Ring, Prepare Reagents, R-Groups on a Core,
  Recombine Fragments, R-Group Decomposition, Retrosynthesis, Calculator and MPO Score.
- **Columns:** Rename, Duplicate, Delete, Column Type, Logarithmic, Precision, Color, Show as SMILES,
  Split Column and Join Columns, from any menu or shortcut.
- **Filters and sorting:** the filter cards, the search bar and Advanced Search's Show Only are
  recorded together as one step, **Set Filters**, as they stand when the next step runs or the
  recording stops; the sort order is recorded the same way. Filters and sorting that were on before the
  recording started are not a step.
- **Delete Shown Rows:** deleting rows is a step when the rows deleted are exactly the ones a filter
  shows. On another table it deletes the rows shown there; with no filter on, it stops instead.
- **Files:** Append, Merge, Export (Table, Visible Rows, Selected Rows) and Export ▸ Conformers (SDF),
  with the file and the settings used.
- **What is not:** typed cells, moved or added columns, and other changes to chosen rows; Show Only of
  a named list, which belongs to one document; tools that work on what one document holds
  (Apply Model, Refine Model, the maps and the plots); and anything whose result cannot repeat
  (Random Numbers, Random Rows). The tooltip and the message at the end name table changes and
  tool runs that were left out. Selections are not recorded, and are not named.
- **Undo** takes a step out of the recording, and Redo puts it back.
- **Discard Recording** ends it without saving. If the window closes first, the recording is saved
  as "Unfinished Recording".

**Running**

Choose the macro in **Data ▸ Macros**.

- **Columns.** A macro uses the columns it was recorded with. If the table lacks one, or has it as
  another kind, a dialog asks which column to use before anything runs. A column made by an earlier
  step is found by itself, even when its name was taken and it is written as "pKa (2)".
- **Names.** A column a step renames, duplicates or adds is numbered if its name is taken, and later
  steps use it under that name.
- **Filters.** Set Filters replaces the filters that are on, a named list's included.
- **Values that do not fit.** A column recorded as converting to numbers without loss stops the macro
  if this table's values are not all numbers. If you agreed to clear values when recording, it clears
  them here too.
- **Files.** A macro uses the files it was recorded with. The dialog asks for a file that is missing,
  and an export never writes over a file that exists unless you tick **Replace files that exist**. A
  file that is chosen is used for that run only.
- **Rows.** A step recorded on Shown or Selected rows runs on the rows shown or selected when it
  starts.
- **Progress.** The status bar shows the step, with **Cancel**. Each step is an undo step of its own,
  except filters and sorting, which Undo leaves alone.
- **If it stops.** Finished steps are kept, and a message names the step that could not run and why.
  **Continue** in the same menu goes on from that step.

Macros are kept for your user and listed in every window, and a macro can be given a shortcut in
Settings, like any command.

**Changing a macro**

**Manage Macros…** lists your macros and the steps of the one chosen, with the columns each step adds.
Every change is saved as you make it.

- **Turn a step off** by clearing its box, and drag steps to reorder them. A step marked ⚠ uses a
  column that a later step makes, or one that is turned off; its tooltip names it. You can still run
  the macro: it asks for the column first if the table has none of that name.
- **Edit Settings…**, or a double-click, opens the step's own dialog, with **Save Step** as its button.
  The columns do not have to be in the open table. If you rename a column the step adds, later steps
  use it under the new name. For Append, Merge and Export it has the file and their other choices.
  Filters, sorting and column changes have no settings to edit: delete the step, or record it again.
- **Files…** is for tools that read or write a file. In it, and in Edit Settings of a file step,
  **Ask each time** has the file chosen whenever the macro runs. The tool's own dialog needs a file
  chosen before it saves.
- **Delete Step** deletes one step; **Rename…**, **Export…** and **Delete** are for the whole macro.
- **Run** runs the macro.

**Sharing**

- **Export…**, in Manage Macros, writes one macro to a `.csmacro` file. It holds the steps and their settings, column
  names included. Of the files the macro uses it keeps the names, not the folders, so each is asked
  for whenever the macro runs.
- **Import…**, in Data ▸ Macros, adds the macro in such a file to yours. Nothing in it is run. A file that is damaged,
  made by a newer version, or has a step this version does not know is refused, and the files its
  steps use are always asked for.

---

## 2. Files and documents

### Opening

Use File ▸ Open (Ctrl+O) or File ▸ Open Recent, or drag files from your file manager onto an
empty window. Dropping several opens the first in that window and each of the others in a
window of its own; a window that already holds a table does not take dropped files.

| Format | Extensions | Notes |
|---|---|---|
| SD file or molfile | `.sdf`, `.sd`, `.mol` | A molfile (V2000 or V3000) opens as a one-row table. Data fields become columns. A record whose structure does not parse is **kept**: its other fields still load, and the structure cell is marked invalid. Nothing in your file disappears silently. |
| Mol2 file | `.mol2` | Tripos mol2, as docking and modeling programs write it: each molecule becomes a row with its 3D coordinates, and its name goes in a **Title** column. As with SD files, a record that does not parse is kept and marked invalid. A mol2 file without hydrogens may read with the wrong charges, since the format leaves them to be worked out from the hydrogens. |
| CSV / TSV | `.csv`, `.tsv`, `.tab`, `.txt` | A column headed SMILES, Structure, Mol, Molecule, Canonical_SMILES or Isomeric_SMILES becomes a structure column. A column whose first 20 filled cells are all reaction SMILES (such as USPTO's `rxn_smiles`) becomes a [reaction column](#reactions-in-the-table), even if its name ends in "smiles". |
| SMILES list | `.smi`, `.smiles` | One SMILES per line, with an optional name. |
| InChI list | `.inchi` | One InChI per line, with an optional name after a space or tab (it goes in a **Title** column). A line that does not parse is kept and marked invalid. |
| ChemDraw | `.cdxml`, `.cdx` | Each molecule in the drawing becomes a row. Text, arrows and other drawing objects are left out. |
| Marvin | `.mrv` | One molecule, as a one-row table. |
| Maestro | `.mae`, `.maegz` | Schrödinger's format: each structure becomes a row, its title goes in a **Title** column and its other properties become columns. |
| XYZ | `.xyz` | Each frame becomes a row, its comment line the **Title**. XYZ has no bonds, so they are worked out from the 3D coordinates, assuming a neutral molecule; a frame where that fails is kept and marked invalid. |
| Excel | `.xlsx` | The first sheet. Structure and reaction columns are found as for CSV. |
| RD file | `.rdf`, `.rd` | Reactions with their data: a **Reaction** column, and one column per data field (`$DTYPE`). Registry numbers go in an **ID** column. As with SD files, a record whose reaction does not parse is kept and marked invalid. Molecule records (`$MFMT`) go in a **Structure** column. |
| RXN file | `.rxn` | One reaction, as a one-row table. |
| chemsuite document | `.csd` | Everything exactly as it was saved (see below). |

**Hydrogens.** In SD, mol2 and Maestro files, a structure with 3D coordinates keeps the
hydrogens the file gives it (all of them, or only the polar ones of a docked pose), since their
positions are part of the structure and 3D descriptors need them. A 2D structure is read
without them, as drawn. The cell shows the SMILES without hydrogens either way.

Any of these except Excel and binary ChemDraw (`.cdx`) can also be gzip-compressed
(`compounds.sdf.gz`). The text encoding is detected
automatically (UTF-8 or Windows-1252). A character that does not fit the detected encoding is
read as Windows-1252, so a µ, ° or Å is kept wherever it sits in the file, in every text
format.

Large files open quickly. The text loads first and the table appears; structures are then parsed
in the background, using every processor core. You can scroll and work while that happens.

### Append and Merge

Both bring another file (any format above, or a chemsuite document) into the open table as
one step that Undo takes back. The table's own columns, filters and panels stay as they are.

- **File ▸ Append…** adds every row of the file at the bottom of the table and selects them.
  Columns are matched by name; a column the table does not have is added, and the table's
  other columns are blank in the new rows.
- **File ▸ Merge…** matches the file's rows to the table's and fills in what the file
  knows. Choose the table column to **Match** and the file column to match it **With** (a
  column named like ID, Name or Compound is chosen at first). Structures match however they
  were written (as canonical SMILES); other values match as the text shown.
  - **Values in the table:** **Replace them** (the file's value wins) or **Keep them, fill
    blanks**. A blank cell in the file never overwrites a value.
  - **Rows with no match:** **Add them as new rows**, or leave them out.
  - The file's other columns are added; a matched row gets their values. When the file has
    the same key twice, its first row is matched and the rest count as rows with no match.
  - Text merged into a number column (such as `>10`) turns that column into text.
- Proteins a chemsuite document's rows link to come too, unless the table already holds one
  with the same id.

### Saving

- **File ▸ Save (Ctrl+S)** and **Save As (Ctrl+Shift+S)** write a chemsuite document (`.csd`).
  A document keeps everything:
  - the table: columns, number formats, sort order, and the difference between blank, invalid
    and unparsed structures;
  - named lists;
  - filters and filter sets;
  - the advanced search and recent searches;
  - open plots and panels with their settings. Analysis panels (Free-Wilson, Hansch, Matched
    Pairs, Activity Cliffs, Scaffold Tree) rerun their analysis on the same rows when the document opens
    (they show "Recalculating…" meanwhile); Hansch keeps its substituent constants, so the CSV
    file is not needed again;
  - the selected rows, the current cell and where the table was scrolled to;
  - the workspace layout: where each panel is docked (beside, stacked, tabbed, left, right or
    below the table, floating), the size of each pane (where you dragged the dividers
    between the table and the panes, and between panes), which panes are open (Filters,
    Advanced Search, the panels), column widths, the structure row height, and the search bar with its text and
    options.
- A document reopens exactly as you left it: a pane that was closed stays closed, even when
  its filters or search are hiding rows (the status bar still says how many rows are shown).
- Saving is safe. The new file is written next to the old one and swapped in only once it is
  complete, so a crash or a full disk never damages your previous version.
- **File ▸ Export ▸ Table…** writes SDF, mol2, CSV/TSV, text (.txt), SMILES, Excel, Maestro,
  XYZ, an InChI list, ChemDraw (CDXML), Marvin (MRV), an RD file or an RXN file.
  **File ▸ Export ▸ Visible Rows…** writes only the rows the filters and searches leave
  shown, in the order the table shows them; **File ▸ Export ▸ Selected Rows…** writes only
  the selected rows.
  - An **RD file** holds the first reaction column as RXN blocks and every other column as
    data. Reactions read from SMILES have no drawing, so they are laid out as the sketcher lays
    them out (using every processor core). Blank values are left out.
  - An **RXN file** holds one reaction: export a single selected row.
  - A **text file (.txt)** or a **SMILES file (.smi)** first asks for its **Delimiter** (tab,
    comma, semicolon or pipe; a SMILES file can also use a space) and whether to write a
    **Header** line. A text file holds every column, with a header by default. A SMILES file
    holds one **Structure** column and, after it, the **Names** column you pick (Name, Title
    or ID when the table has one, or none), with no header by default; its header is
    `SMILES` and the names column's name. A field that contains a comma, semicolon or pipe
    delimiter is quoted; after a tab or space, the rest of a SMILES line is the name. The
    choices are remembered for the next export. Opening a SMILES file reads any of these
    delimiters back.
  - CSV, TSV and Excel write reactions as reaction SMILES.
  - **Excel** gets numbers as numbers and everything else as text: a cell that starts with
    `=` stays text and never becomes a formula.
  - An **SD file** ends a data field at a blank line, so blank lines inside a cell are left
    out; a line starting `$$$$` (the end of a record) is indented by one space, and `<`, `>`
    in a column name become `(`, `)`. An RD file indents a line of a cell that starts with
    `$` in the same way.
  - A **mol2 file** holds the first structure column, one molecule per row (blank and invalid
    structures are left out), with every hydrogen, SYBYL atom types and Gasteiger partial
    charges. Molecules with 3D coordinates keep them; others get 2D ones. Only the **Title**
    column is written (as each molecule's name): mol2 has no data fields.
  - **Maestro, XYZ and InChI** files hold the first structure column, one molecule per row
    (blank and invalid structures are left out), named by the **Title** column. In a Maestro
    file every other column is kept as a property (numbers as numbers). XYZ needs 3D
    coordinates, so generate conformers first; every hydrogen is written.
  - A **ChemDraw (CDXML)** or **Marvin (MRV)** file holds one molecule: export a single
    selected row.

### New and close

- **File ▸ New (Ctrl+N)** opens an empty document in a new window.
- **Close (Ctrl+F4)** closes the window. It asks first if there are unsaved changes or jobs
  still running: **Save**, **Don't Save** or **Cancel** for changes, **Stop and Close** or
  **Cancel** for jobs.

---

## 3. The table

### Cells and editing

- Double-click a cell to edit it, or start typing. Double-clicking a structure opens the
  sketcher (see [Structures](#4-structures)).
- Right-click a cell for **Browse**, Copy, Paste and Clear Cells. **Browse** opens the
  [Browser](#browser) at that row, showing the column you clicked: in 2D for a flat structure,
  and in 3D for a cell that holds conformers, so you can step through them at once. Structure cells
  offer **Edit in Sketcher…** and **Copy As ▸ Molfile / SMILES / InChI / InChIKey / Image** instead of Copy.
  Copy As takes every selected structure in that column, in the order shown: text formats one
  per line, molfiles as an SD file. A single molfile also pastes into ChemDraw as a drawing.
  Reaction cells offer **Edit in Sketcher…** and **Copy As ▸ RXN File / Reaction SMILES /
  Image** (see [Reactions in the table](#reactions-in-the-table)).
- **Copy (Ctrl+C)** copies the selected cells as tab-separated text, which pastes cleanly into
  Excel.
- **Paste (Ctrl+V)** pastes tab-separated text starting at the current cell, as one step you can
  undo. A molfile on the clipboard (from ChemDraw and similar) pastes into a structure cell, and
  an RXN file into a reaction cell.
- **Clear Cells** blanks the selected cells.
- **Undo (Ctrl+Z)** and **Redo (Ctrl+Y)** cover every edit to the table: cells, rows, columns,
  types, and results written by tools.

### Columns

Each column has a type:

| Type | Holds | Behavior |
|---|---|---|
| Text | Anything | Sorts alphabetically. |
| Number | Plain numbers | Sorts numerically and can be plotted. The number of decimals shown is kept per column. |
| Structure | Molecules | Drawn in the table; used by the chemistry tools. |

**Selecting columns.** Click a column header to select the whole column; Shift-click selects a
range and Ctrl-click (⌘-click) adds or removes one. Selected columns are not a selection of
compounds, so plots and the Browser are left alone. **Delete** removes the selected
columns in one step you can undo. Sorting is in the header's right-click menu.

**Moving columns.** Drag a column header left or right to move the column (one undoable
step, saved with the document). Hold it near the table's left or right edge to scroll the
table: the closer to the edge, the faster it scrolls, and faster still if you drag past the
edge, so a column can go anywhere in a wide table. After the drop the table stays where you
scrolled to, the moved column stays in view and, if it was selected, stays selected.

Right-click a column header for:

- **Freeze Columns** keeps that column and every column left of it in place while
  the rest of the table scrolls sideways; **Unfreeze Columns** lets them scroll again. Drag the
  columns you want to keep in view (ID, Structure) to the front first. Frozen columns are saved
  with the document.
- **Show as SMILES** (Structure columns). Shows each structure's SMILES in place of its drawing;
  choose it again for the drawings. The structures are not changed: double-clicking a cell still
  opens the sketcher, and hovering over it still shows the drawing. A structure entered as an
  InChI or a molfile is shown as SMILES too, and one that does not read keeps its text, in red.
  When no column is drawn, the rows shrink to one line of text. It is saved in the document and
  can be undone.
- **Align Drawings…** (Structure columns). Type, draw or take from the current row a core
  (SMILES or SMARTS); every structure that contains it is drawn with the core in the same place
  and orientation, so a series lines up down the column. Structures without the core keep
  their usual drawing. Only the drawings change, not the structures. **Stop Aligning
  Drawings** brings the usual drawings back. The core is saved with the document's layout, and
  the larger drawing you get by hovering over a cell is laid out on it too.
- **Highlight Atoms ▸** (Structure columns). Mark the atoms another column names on the
  drawings: the submenu lists the columns whose values name atoms of these structures, such as
  Top Site (3A4) or Sites (3A4) from [Sites of Metabolism](#sites-of-metabolism). The
  best-scoring atom is marked strongest and the others more faintly, in the order the column
  lists them, so a ranking reads at a glance; a column naming one atom marks that atom alone.
  **None** stops, and so does Data ▸ Search ▸ Clear Highlighting. A value naming an atom the
  molecule in that row does not have (the wrong element, or an index past the end) marks
  nothing, so a column written for other structures is ignored rather than drawn wrongly. Only
  the drawings change, and the choice is saved with the document's layout; write the column
  again and the marks move with it.
- **Select ▸** picks shown rows by this column's value, top to bottom: **Empty**, **Not Empty**,
  **First Occurrence** (the first row of each value), **Duplicates** (every row whose value
  appears in a row above it, so deleting them keeps one of each) and **All Duplicated Values**
  (every row whose value appears more than once). Structures count as the same when they are
  the same molecule, however they were written.
- **Sort ▸ Ascending / Descending.** **Then Ascending / Then Descending** add a second (third…)
  sort key; **Clear** returns rows to their original order.
- **Search.** Opens the search bar set to this column, ready to type.
- **Filter.** Adds a filter card for the column (see [Filters](#7-filters)).
- **Color…** Colors cell backgrounds: **Low → high** or **Low → middle → high**
  gradients for numbers (a number column starts on Low → middle → high), or **One color per
  value** for any column (the same value always gets the same color). Range ends left empty
  follow the data. Choose **None** to remove the
  colors.
- **Rename “column”…**, **Duplicate “column”** (a copy, with its formatting, to the right),
  **Delete “column”**, each naming the column you right-clicked. Delete acts on all selected
  columns when you right-click one of them (**Delete 3 Columns**).
- **Column Type ▸ Text / Number / Structure / Reaction.** Converting to Number warns you if
  some values are not numbers; those cells would be cleared. Converting to Structure or
  Reaction reads each cell's text; cells that do not read are kept and marked invalid.
- **Logarithmic (log₁₀)** (Number columns). Converts the values to log₁₀; choose it again to
  convert them back (10ˣ). The header shows "(log₁₀)". It needs every value above zero. One
  step you can undo.
- **Precision…** (Number columns). How every value is shown:

  | Format | 1234.5678 (or 0.4567 for Percent) with 2 digits |
  |---|---|
  | As typed | each cell as it was entered |
  | Fixed decimals | 1234.57 |
  | Thousands separator | 1,234.57 |
  | Scientific | 1.23e+03 |
  | Significant figures | 1200 |
  | Percent | 45.67% |

  The stored values are not rounded, so sorting, filters and tools still use the full numbers,
  and editing a cell starts from the number as typed. The quick search and Find match what the
  cells show.
- **Hover over a structure cell** for a larger drawing of the structure, drawn as the cell
  draws it: whatever the column marks (Highlight Atoms, or a structure search's match) marked
  on it, and laid out on the column's core if it is aligned. Stereocenters and double bonds are
  labeled with their CIP descriptors, as in the [Browser](#browser).
- Precision, Logarithmic and colors are saved in the document and can be undone.
- **Hover over a column's header** for a summary of the column: how many cells are filled and
  blank, and for numbers the range, mean ± standard deviation and median, or for text the
  number of distinct values and the commonest one.

From Data ▸ Table ▸ Operations:

| Command | What it does |
|---|---|
| Add Compound… | Opens the sketcher; draw (or paste) a structure, and **File ▸ Add** appends it as a new row. |
| Add Rows… | Adds empty rows. |
| Add Column… | Adds a column. |
| Split Column… / Join Columns… | Each with a live preview of the first rows shown. Choose **All**, **Shown** or **Selected** rows; other rows stay blank. Split finds the delimiter itself (**Auto**) or uses one you choose, and keeps every field or only the first, last, largest or smallest; Join can skip blank cells so no delimiters are doubled. |

### Rows

- **Edit ▸ Delete Selection (Ctrl+Backspace)** deletes the selected rows. You can undo it.
- **Delete** deletes rows picked on the row numbers, in one step you can undo. On cells
  selected in the table (including Select All), Delete clears the cells instead.
- **The row numbers** on the left are kept narrow: past 999 they are shortened (1.2k, 12k,
  1.2M); point at one for the full number. Click a row number to select the row; drag down the
  numbers for several.
- **Right-click a row number** for:
  - **Delete Rows** and **Duplicate Rows** (for the selected rows; the copies are added at the
    end, or where the sort puts them, and are selected);
  - **Freeze Rows up to Here**: that row and the ones above it stay in place while the rest
    scroll up and down (with frozen columns as well, the corner stays put). It freezes the
    rows as they are shown, so re-sorting changes which rows those are. **Unfreeze Rows** lets
    them scroll again. Frozen rows are saved with the document.
- **Data ▸ Search ▸ Show All Rows** clears every filter, search and "show only" at once.
- **File ▸ New from Shown Rows** puts exactly the rows you can see, in their shown
  order, into a new untitled document. Column types are kept, and the new document opens the same
  viewer session, as a copy (if the session has been saved).
- **File ▸ New from Selected Rows** does the same with the selected rows, in their sort
  order (selected rows a filter hides come too).

---

## 4. Structures

- Structures are edited in the **sketcher** only. **Double-click** a structure, press **F2**
  or start typing in the cell, or right-click and choose **Edit in Sketcher…**. **File ▸ Done** (Ctrl/⌘+Enter) writes the drawing back as one step
  you can undo; **File ▸ Close** leaves the cell as it was. The
  drawing is stored as a molfile, which keeps your layout and wedges.
- To bring in SMILES, InChI or a molfile, paste it onto the drawing (Ctrl+V), or paste it
  straight into the cell from the table.
- A cell whose text is not a valid structure opens an empty sketcher. Its text stays in the
  cell until you draw a replacement.
- The right-click menu of a structure or reaction cell has **Copy As** (Molfile, SMILES,
  InChI, InChIKey, Image) rather than a plain Copy, so you choose what is copied.
  Copy As works on all the selected structures in the column. A molfile pastes into drawing
  programs.
- A structure that cannot be read is shown as **invalid**. Its original text is kept, so you
  can fix it.
- Rows are taller when the table has a structure column; see [Structure size](#structure-size).

### Structure size

A drawing fills its cell, so it grows with both the row height and the column width. Every
row has the same height.

- **Drag a row divider** on the row numbers (the pointer becomes a double arrow) to make every
  row taller or shorter; the divider stays under the pointer. Double-click a divider to go back
  to the Settings height. This works on frozen rows too.
- **Ctrl+scroll wheel** (⌘+scroll on macOS) over the table zooms the drawings: the rows and the
  structure and reaction columns grow or shrink together, and zooming back returns them to
  exactly where they were. Text and number columns keep their width.
- **Edit ▸ Layout ▸ Larger Structures** (Ctrl+= or Ctrl++), **Smaller Structures** (Ctrl+-) and
  **Reset Structure Size** (Ctrl+0) do the same from the keyboard. Reset puts the rows back to
  the Settings height and leaves the column widths alone.
- Rows go from 40 to 800 pixels. The height you choose is saved with the document's layout.
- Drawings are made a few at a time so scrolling and resizing stay smooth. A structure scrolled
  into view for the first time can appear a moment after its row, and while a row or column is
  being resized its drawing is stretched to fit until the new one is made. The rows just above
  and below the window are drawn ahead.
  New documents start at the height under Edit ▸ Settings ▸ Theme (110 pixels to begin with), and
  changing it there resizes every open table.
- Drag a column's edge to make that column wider or narrower.

### Reactions in the table

A reaction column holds one reaction per cell: reactants, agents (solvents, catalysts,
reagents) and products, with any atom maps. It is drawn in the cell with the arrow and plus
signs, agents above the arrow; map numbers are not shown in cells. Reaction columns come from
RD and RXN files, from reaction SMILES in CSV and Excel files, or from **Column Type ▸
Reaction** on a column of reaction SMILES.

- **Double-click** a reaction cell, or press **F2**, to draw it in the sketcher, with the map
  numbers. OK writes it back as one step you can undo, keeping your drawing for RD and RXN
  export. A reaction cell needs a reaction: OK asks for an arrow if the drawing has none.
- **Typing** in a reaction cell edits its reaction SMILES in place. A cell whose text is not a
  valid reaction opens that way too, so you can fix it.
- **Copy As ▸ RXN File** copies one reaction as an RXN file, which pastes into ChemDraw,
  Marvin and Ketcher as a drawing (several copy as an RD file). **Reaction SMILES** copies
  one per line; **Image** copies a picture of the first.
- Pasting an RXN file fills the selected reaction cells.
- The cell shows the reaction SMILES as typed or read. A reaction read from an RXN or RD file,
  or drawn in the sketcher, shows RDKit's reaction SMILES and keeps its drawing.
- Quick search and plots leave reaction columns out, as they do structure columns.

### Reaction Search

Data ▸ Search ▸ Reaction Search… finds reactions in a reaction column. Type a reaction SMILES
or SMARTS, or click **Draw…** and draw the query in the sketcher.

| Find | Matches a reaction when |
|---|---|
| Reaction contains | each reactant, agent and product you draw is a substructure of one of the reaction's own (draw agents above the arrow) |
| A reactant contains | the structure is in one of its reactants |
| A product contains | the structure is in one of its products |
| An agent contains | the structure is in one of its agents (solvents, catalysts, reagents) |
| Any component contains | the structure is anywhere in the reaction |

- **Output**: **Select them** selects the matching rows; **Add a column** marks every row Yes
  or No in a "Reaction Search" column.
- Search runs in the background and works on all, shown or selected rows.

### Parse Reactions

Chemistry ▸ Reaction ▸ Parse… writes the parts of each reaction as structure columns.

- **One per role**: a Reactants, an Agents and a Products column, each holding all of that
  role's components.
- **One per component**: Reactant 1, Reactant 2 … Product 1 …, in the order the reaction
  lists them.
- **Keep atom map numbers** is off by default, so the same molecule compares equal across
  reactions in structure search, duplicates and descriptors.

### Perform Reaction

Chemistry ▸ Reaction ▸ Perform Reaction… applies a reaction template to building blocks.

- **Reaction**: a named reaction, or **Custom** to write your own. The named ones are grouped:
  - **Coupling**: amide (from an acid or an acyl chloride), sulfonamide, urea, carbamate,
    ester, Suzuki-Miyaura, Buchwald-Hartwig, Sonogashira, Chan-Lam, SNAr, reductive amination,
    N-alkylation, Williamson ether and the copper-catalyzed azide-alkyne cycloaddition.
  - **Ring Formation**: Hantzsch thiazole, Paal-Knorr pyrrole, pyrazole, benzimidazole,
    1,2,4-oxadiazole, Pictet-Spengler and tetrazole from a nitrile.
  - **Multicomponent**: Ugi (four components), Passerini, Biginelli,
    Groebke-Blackburn-Bienaymé and Van Leusen imidazole.
  - **Deprotection**: Boc removal and ester hydrolysis.

  Each one names its components, so the building-block rows read "Aryl halide or triflate" and
  "Boronic acid or ester" rather than "Reactant 1" and "Reactant 2". Hover a reaction for what
  it assumes and where it comes from. The templates are chemoselective: an amide nitrogen is
  not treated as an amine, an SNAr needs a ring activated by a nitrogen or a nitro group, and
  a reagent that is never varied (TosMIC in a Van Leusen, azide in a tetrazole synthesis) is
  built into the product rather than asked for.
- **Template**: the reaction SMARTS itself. A named reaction fills it in; editing it makes the
  reaction **Custom**. For your own, write atom-mapped reaction SMARTS such as
  `[C:1](=[O:2])[OH].[N;H2,H1;!$(NC=O):3]>>[C:1](=[O:2])[N:3]` (amide coupling), or **Draw…**
  and map the atoms with the sketcher's Atom Map tool. Up to four reactants.
- **Each component**: a structure column of this table, **From a File…** (SDF, CSV or any
  table chemsuite opens), or **A Single Structure…** typed or drawn, to run one building block
  against every other.
- **More Options ▸ Swap Components** exchanges the first two components when the building
  blocks are the other way round.
- **Combine: Row by row** reacts reactant 1 and reactant 2 from the same row and writes the
  product to a **Product** column, with **Products Found** counting how many products the row
  gave (a building block with two reactive sites gives two).
- **Combine: Every combination** reacts every distinct building block with every other and
  opens the virtual library in a new window, one product per row with its building blocks.
  The building-block columns take the names of a named reaction's components. Up to 2,000,000
  combinations.
- Canceling keeps the products already made.
- A component whose building blocks cannot fill its role is reported before the run, for
  example "Nothing in Amines is a carboxylic acid".
- Every named reaction is checked against hand-worked products, including that stereocenters
  away from the reaction are kept.

### Prepare Reagents

Chemistry ▸ Enumerate ▸ Prepare Reagents… turns reagents into substituents. A reagent as a
catalog lists it is not a substituent: an acyl chloride carries a chloride that leaves when
it acylates, so what joins a core is the acyl fragment. This writes that fragment with an
attachment point, ready for [R-Groups on a Core](#r-groups-on-a-core): acetyl chloride
`CC(=O)Cl` becomes `*C(C)=O`, which on the core `C1CCN([*:1])CC1` gives the amide
`CC(=O)N1CCCCC1`.

- **Reagents** is a structure column of the open table, so open a supplier's file with File ▸
  Open first.
- **Reagent** is what kind they are, grouped by the bond each makes:
  - *Acylation*: acyl chloride, carboxylic acid, sulfonyl chloride, chloroformate, isocyanate.
  - *Arylation and Alkylation*: aryl halide or triflate, boronic acid or ester, alkyl halide or
    sulfonate, aldehyde, terminal alkyne.
  - *Nucleophile*: amine (N-H), alcohol or phenol, thiol.

  Each kind's tooltip says what leaves and what attaches. An aryl halide loses iodide before
  bromide before triflate before chloride, so a bromo-chloroarene loses only its bromide.
- **Output**:
  - **New Window** (the default) holds one row per fragment — `Fragment`, `Reagent` and
    `Sites Found` — to save as a reagent file and hand back to R-Groups on a Core.
  - **Columns** writes the first fragment of each row into the table, beside the reagent it
    came from.
- **More Options ▸ Clean up** (on) strips salts and neutralizes first, so a hydrochloride is
  prepared like its free base.
- **Every matching site is prepared**, and identical fragments collapse: a symmetric diacid
  gives one fragment, an unsymmetric diol gives two. `Sites Found` counts them, which matters
  because **a fragment from a bifunctional reagent still carries the other group, live** —
  preparing terephthaloyl dichloride gives `*C(=O)c1ccc(C(=O)Cl)cc1`, with the second acyl
  chloride intact. Sort or filter on `Sites Found` to check those before building a library.
- Reagents of another kind are counted in the message rather than quietly skipped, and
  **canceling** keeps the rows already prepared.
- When no reaction template fits the bond you want, this is the way to build the library;
  when one does, [Perform Reaction](#perform-reaction) needs no preparation step at all.

### R-Groups on a Core

Chemistry ▸ Enumerate ▸ R-Groups on a Core… makes every combination of the substituents you
choose on one numbered core — the other direction from
[R-Group Decomposition](#r-group-decomposition).

- **Core**: SMILES with numbered attachment points, such as `c1cc([*:2])ccc1[*:1]`. This is
  exactly what [R-Group Decomposition](#r-group-decomposition) and
  [Central Ring](#central-ring) write, so a decomposition feeds straight back in. **Draw…**
  opens the sketcher, where the **R** button places the attachment points: an R1 on a ring
  nitrogen comes back as `C1CCN([*:1])CC1`, so the substituent replaces that hydrogen. A row
  appears for each position, up to six.
- **Substituents** for each position come from a column, a typed list or a file.
  - A **column** uses its distinct values over the chosen rows: point R1 at the `R1` column a
    decomposition wrote and you get the substituents the series already uses.
  - **Typed…** takes one substituent per line (or comma separated), written as `*Cl`, `*OC`,
    with `H` for an unsubstituted position.
  - **From a File…** takes them from a file of prepared reagents — what
    [Prepare Reagents](#prepare-reagents) saves — so a curated set of acyl chlorides or amines
    can be pointed at one position and reused across cores. Any file chemsuite opens will do
    (SDF, SMILES, CSV, TSV, Excel). The column holding the attachment points is the one used,
    so a saved set's `Reagent` column is passed over in favor of its `Fragment` column,
    whichever order they are in. The file is read when you press Enumerate, so until then the
    button says just **Enumerate** and the number of combinations is unknown.
  - **and H** also leaves the position unsubstituted, without adding `H` to the list by hand.
    It applies to a file as well.
- **Output** is a virtual library in a new window: one product per row, with an `R1`, `R2`…
  column holding the substituent it came from. Up to 2,000,000 combinations.
- A substituent that cannot be read, or cannot be attached, is counted in the message rather
  than quietly skipped.
- **Canceling** keeps the products already made.

### Recombine Fragments

Chemistry ▸ Enumerate ▸ Fragments… builds new molecules from the BRICS fragments
in the table. Two pieces are joined only where the BRICS rules allow (RDKit's `BRICSBuild`),
so an acyl goes onto an amine or linker, never straight onto an aromatic carbon.

- **Rows**: the fragment pool is every distinct fragment in the `BRICS 1`, `BRICS 2`…
  columns of these rows. Run [Fragments](#fragments) with BRICS first, with **Plain
  attachment points** off and, to keep amide and ether linkers, **Smallest piece** at 1.
  RECAP fragments carry no rule labels and cannot be recombined.
- **Most products** stops the build once that many molecules have been made (2,000 by
  default).
- **Most fragments joined** is how many pieces one product may be built from (3 by default).
- **More Options**:
  - **Drug-likeness** fills the property ranges: **Rule of 5** (Lipinski 1997: MW ≤ 500,
    cLogP ≤ 5, HBD ≤ 5, HBA ≤ 10) or **Lead-like** (Teague 1999: MW 200–350, cLogP −1 to 3,
    HBD ≤ 3, HBA ≤ 6, rotatable bonds ≤ 7).
  - **MW, cLogP, TPSA, HBD, HBA, RotB**: the least and most of each; `—` leaves that end
    unchecked.
  - **Skip compounds already in the table** (on by default) drops products that match a
    structure in the table.
- **Output** is a new window, one product per row. The message says how many candidates the
  limits and the novelty check removed. A run with tight limits gives up after examining
  50 candidates per product asked for (at least 5,000), and says so.
- **Canceling** keeps the products already made.

**Add Filter** on a reaction column gives a reaction card: the same query and **Find** choices
as Reaction Search, applied as a filter together with the other cards.

### The sketcher

Opened by double-clicking a structure cell, F2, **Add Compound…**,
**Draw…** in the structure fields of Structure Search and Similarity Search, or
blank with **Chemistry ▸ Sketcher…**.

Every sketcher window has four menus instead of buttons:

- **File:** **Open…** (Ctrl/⌘+O) replaces the drawing with the one in a file: ChemDraw (.cdx
  or .cdxml), molfile, SD file, RXN file or SMILES. Of a file with several structures it takes
  the first and says so; Undo brings the old drawing back. **Save…** (Ctrl/⌘+S) writes the
  drawing to a file: an MDL Molfile (.mol), SD file (.sdf) or SMILES (.smi), or for a reaction
  an RXN file (.rxn) or reaction SMILES, and either as ChemDraw (.cdx or .cdxml).
  **Export Image…** saves a picture for a paper or a slide (see below).
  Then the window's own action (Ctrl/⌘+Enter): **Done** gives the drawing back to the cell or
  field it came from and closes the window; **Add** (Add Compound) adds it as a new row; and
  in the Sketcher opened from Chemistry, **Add to Table** adds it as a new, selected row and
  leaves the window open for the next drawing. **Close** (Ctrl+W, ⌘W) closes the window
  without giving the drawing back, as closing the window does.
- **Edit:** the main window's Edit items for the drawing: Undo, Redo, Cut, Copy, Paste,
  Select All, Invert Selection (Ctrl/⌘+I), Clear Selection and Delete Selection. **Copy as
  Image** copies the selection, or the whole drawing, as a picture on white for slides and
  documents, at 300 dpi and in the style last used in Export Image.
- **Structure:** **Check Structure…** and Clean Structure (below), and **Save as Template…**.
- **Object:** how what is selected is drawn: **Bond Style** (plain, bold, dashed or hashed),
  **Color** (of everything when nothing is selected, text included), **Align** and **Distribute**. The last two
  move whole molecules, arrows and plus signs: Align needs two of them, Distribute three.
- **Help:** **Shortcuts and Hotkeys** lists every key.

Drawing tools are along the top, elements down the left and rings along the bottom. The **…** under
the elements opens the periodic table, for any other element. Done,
Add and Save are available only when every atom has a valid valence; a line under the drawing
says what is wrong.

**Formula and mass.** Under the drawing are the formula, molecular weight (average) and exact mass
(monoisotopic) of what is selected, or of the whole drawing; click one to copy it. They are the
values of the table's Formula, MW and Exact Mass columns. Part of a molecule is counted as drawn,
without hydrogens where its bonds would be cut. Nothing is shown for a query, an atom with a bad
valence, or a whole reaction: select one of its components.

Undo, Redo, Cut, Copy, Paste, Select All and Clear are on the keyboard (Ctrl/⌘+Z, Y, X,
C, V, A) and on the drawing's right-click menu.

**Tools**

| Tool | Click | Drag |
|---|---|---|
| Select | Select an atom or bond (Shift adds; an abbreviation is selected whole). Double-click an atom to type its label; double-click a bond to select its whole fragment. | From empty canvas: box-select. From a selection: move it. Atoms dropped on other atoms merge with them, so dragging a chain end onto its start closes a ring. With two or more atoms selected, a round handle appears above them: drag it to rotate the selection about its center (15° steps; hold Ctrl (⌘) for any angle). |
| Lasso | As Select | From empty canvas: draw a loop round the atoms to select (Shift adds). Moving and rotating work as in Select. |
| Erase | Delete the atom or bond | Delete everything you pass over (one undo step) |
| Single, double, triple bond | On an atom: add a bond in the free direction (chains zig-zag; alkynes and allenes stay straight). On a bond: set that order; the single-bond tool steps single → double → triple. On empty canvas: a new bond. | From an atom or empty canvas: draw a bond. It snaps to 15° steps; hold Ctrl (⌘) for any angle. Release on an atom to bond to it. |
| Dative bond | As for bonds, drawn as an arrow from the donor to the acceptor. Clicking a dative bond turns it round. | From the donor to the metal |
| Wedge, hash, wavy | As for bonds; clicking a bond that already has that wedge reverses it | As for bonds |
| Chain | Add a bond | Draw a zig-zag chain, one bond per bond length; the count shows by the pointer |
| Rings (benzene, 3- to 8-membered) | On empty canvas: place the ring. On an atom: the ring shares that atom, facing the free direction. On a bond: fuse the ring onto it, away from the rest of the molecule. Fusing benzene re-draws the alternating bonds of the whole aromatic system, so naphthalene or phenanthrene come out valid whichever bond you click. | On empty canvas: turn the ring (15° steps). From an atom: aim it; drag more than a bond length to attach it through a new bond. On a bond: choose the side. |
| Charge + / − | Change the atom's charge by one | — |
| Element (C, N, O …), R, A | On an atom: change its element (or make it an R-group or "any atom"). On empty canvas: a lone atom. Double-click an atom to type its label. | From an atom: a bond to a new atom of that element |
| Reaction arrow | A plain arrow, 2.5 bond lengths long, starting where you click | Draw the arrow from tail to head (15° steps; hold Ctrl (⌘) for any angle) |
| Reaction plus | Place a plus sign between two components | — |
| Atom map | On a mapped atom: clear its map number | From an atom to the same atom on the other side of the arrow: both get the next free map number |
| Text | Write there, or change the text you click (see below) | — |
| Curved arrow, fishhook arrow | On a curved arrow: curve it to the other side | From the electrons (a lone pair, a bond or an atom) to the atom or bond they go to |
| Lone pair | On an atom: two dots on its freest side | — |
| Brackets (square, round or curly) | On a molecule: a pair round it | From one corner to the opposite one |
| Lines and shapes (line, rectangle, rounded rectangle, ellipse; solid or dashed) | On a molecule: a frame round it | From corner to corner; a line from end to end, in 15° steps (Ctrl/⌘: any angle) |

**Keys over an atom or bond.** Point at an atom or bond and press a key. The keys are ChemDraw's
(version 21). **Help ▸ Shortcuts and Hotkeys** (F1 on Windows, or `?` with nothing under the
pointer) lists them all, with a field to find one, and stays open beside the drawing.

| Key over an atom | Does |
|---|---|
| `c`, `n` or `w`, `o` or `q`, `s` `p` `f` `h` `i`, `l` or Shift+`c`, `b`, `d` | That element (`l`: Cl, `b`: Br, `d`: deuterium) |
| Shift+`b` / Shift+`s` / Shift+`l` | B / Si / Li |
| `x` / `r` | Any halogen / the next R-group |
| `m` `e`; Shift+`p` `a` `f` `o` `e` `n` `z` `m` `y` `h` `q` | Me, Et; Ph, Ac, CF3, OMe, CO2Me, NO2, N3, MgBr, Boc, Cbz, Fmoc |
| `1` / `0` | A single bond that zig-zags / one that keeps turning the same way, so five on a bond close a six-membered ring. On an atom with several bonds `0` draws a longer bond. |
| `4` / `5` | A wedged / hashed bond |
| `2` / `k` | Carbonyl / sulfonyl: on a chain end, an acetyl or methylsulfonyl; in a chain, on the atom itself |
| `8` / `z` / `9` / Shift+`k` | =CH₂ / alkyne / two methyls / tert-butyl drawn out |
| `3` or `a`, `6`, `7`, `u`, `v` | Phenyl, cyclohexane, cyclopentane, cyclobutane, cyclopropane |
| `+` / `-` / `.` | Charge +1 / −1 / attachment point on or off |
| `=` / Enter | Choose an abbreviation from the list / type a label (see below) |

| Key over a bond | Does |
|---|---|
| `1` `2` `3` | Set the order |
| `w` `h` `y` | Wedged, hashed, wavy; `w` or `h` again turns it round |
| `b` / Shift+`b` / `d` / Shift+`h` | Bold, bold double, dashed, hashed without a wedge |
| `a` / `z` | Fuse a benzene / a cyclopentadiene |
| `v`, `4` to `8` | Fuse a ring of 3, or of 4 to 8 |
| `9` / `0` | Fuse a cyclohexane chair, either way round |

Delete or Backspace erases the atom or bond. ChemDraw's keys for a dashed double bond, the side
of a double bond, which bond is in front, ring ligands and atom numbers only say that the
sketcher cannot draw them.

**Typing a molecule.** After a key the marked atom moves to the end of what was added, and stays
there until you move the mouse, so keys follow one another: with the pointer on one end of a
new bond, `2` `n` `1` `3` `1` `o` types paracetamol. A new group turns aside from atoms in its
way where there is room. Undo steps back one key at a time. Without the mouse:

| Key | Does |
|---|---|
| Arrow keys | Move the mark from atom to bond to atom |
| Shift+arrow keys | From atom to atom, or bond to bond |
| Alt+Shift+arrow keys | To the nearest other molecule that way |
| Enter, with nothing marked | Back to the last atom, or else to the rightmost atom that is not carbon |

With a selection, the arrow keys move it by 1 point (Shift: 10 points; a bond is 14.4 points),
and Alt with the up and down arrows turns it by 15°, with left and right by 1°.

With nothing marked, keys choose a tool: `x` or `1` a single bond, `2` `3` the others, Shift+`x`
the chain, an element's letter that element, `j` benzene, and `t` steps through the rings.
Space or Esc returns to Select.

**Colors and bond styles.** Color and Bond Style are on the right-click menu of an atom or bond as
well as in the Object menu. They say nothing about the chemistry: a dashed bond is still a single
bond (an any-bond query is tagged *Any*), and Bond Style leaves wedges and wavy bonds alone.
Pictures, ChemDraw files and copies within the sketcher keep them; molfiles and SMILES do not.

**Text.** With the Text tool, click and type: a compound's number, a yield, a note. Enter starts a
new line; click elsewhere or press Ctrl/⌘+Enter to finish, Esc to leave the drawing as it was. The
buttons above the field, and their keys, set bold, italic, subscript and superscript, and **H₂O**
puts the numbers of chemical formulas below the line (`K2CO3, 2 h` becomes K₂CO₃, 2 h). To change
text, double-click it with Select, or point at it and press Enter; empty text is removed. Its
right-click menu has **Edit Text…**, **Size** (10 is the size of atom labels), **Alignment** and
**Color**. Text is selected, moved, copied and erased like the rest of the drawing, and stays upright
when it is turned or flipped. All text is in one font. It never changes the structure.

*Conditions:* click just over or under a level reaction arrow, and the text is centered on it, clear
of the arrow and of what is already there. Clean Structure makes the arrow long enough for it, and
moves a number written beside a molecule along with the molecule.

**Mechanisms.** A curved arrow moves two electrons, a fishhook arrow one. An end dropped on an atom, a
bond or a lone pair is attached to it: it follows when the atom moves, and the arrow goes when the
atom or bond is erased. An end dropped anywhere else stays where it is. Select an arrow by itself to
see its handles: drag the middle one to bend it, or an end to attach it somewhere else. Its
right-click menu changes it between **Two Electrons** and **One Electron (Fishhook)**, and has **Flip
Curve**, **Color** and **Delete**. Drag a lone pair with Select to turn it round its atom. Both are
drawing only: a lone pair changes no charge, hydrogens or valence, and a curved arrow makes nothing a
reaction.

**Brackets, lines and shapes.** They are drawing only and mean no repeats: the brackets of a
polymer come with the file it was opened from. Select one by itself to drag its corners, or a line's
ends. A frame is picked by its line, so what is inside it stays within reach. The right-click menu
changes one frame or bracket into another (**Shape**), a line or frame between **Solid** and
**Dashed** (**Line**), and the **Color**.

**What a table cell keeps.** A cell shows and exports only the structure or reaction. What you drew
beyond it, such as text, curved arrows, lone pairs, brackets, shapes, colors, bond styles, and a
reaction's layout and kind of arrow, is saved in the
document beside the cell and is there when you open the cell in the sketcher again. It goes when the
cell is changed any other way, and pasting the cell elsewhere copies the structure alone. Where a
drawing cannot be kept, as in a search query, the line under the drawing says so.

**Export Image.** File ▸ **Export Image…** saves the selection, or the whole drawing, at its
printed size as SVG, PDF or PNG (300, 600 or 1200 dpi, on white or transparent). The preview shows
the result, and **Printed Size** how large it is on paper: place it in a document at 100%.

| Style | Bond | Line | Bold | Margin | Hash spacing | Bond spacing | Labels |
|---|---|---|---|---|---|---|---|
| ACS 1996 | 14.4 pt | 0.6 pt | 2 pt | 1.6 pt | 2.5 pt | 18% | 10 pt |
| RSC | 0.43 cm | 0.016 cm | 0.056 cm | 0.044 cm | 0.062 cm | 20% | 9 pt |
| Science of Synthesis | 17 pt | 0.8 pt | 2 pt | 2.25 pt | 2.5 pt | 18% | 10 pt |
| Slide | 30 pt | 1.6 pt | 4 pt | 2 pt | 2.7 pt | 15% | 12 pt |

These are the sizes of ChemDraw 21's style sheets; check a journal's current instructions. Change
any of them under **Sizes** for a style of your own (Custom), which is remembered. The wide end of
a wedge is 1.5 times the bold width. **Atom Labels** are black, or in their elements' colors;
colors you gave yourself are kept either way. Letters are Arial (or Helvetica) as outlines, so the
picture looks the same everywhere, but its text cannot be edited. R/S and E/Z labels are in the
picture when they are shown in the drawing. The drawing on the screen keeps its own sizes, made
for reading.

**Template library.** Shift+T, or the last button of the ring bar, opens 64 ring systems a
medicinal chemist draws daily: aromatic and saturated heterocycles (pyridine to tetrazole,
piperazine, morpholine, oxetane…), fused bicycles (indole, 7-azaindole, quinazoline, purine,
tetrahydroisoquinoline…) and bridged and spiro systems (bicyclo[1.1.1]pentane, quinuclidine,
2-oxa-6-azaspiro[3.3]heptane…). Pick a group on the left or type part of a name; double-click
a drawing (or OK) to draw with it. It then places like a ring: on empty canvas, on an atom, or
fused onto a bond, with aromatic bonds re-drawn across the fused system.

**Your own templates.** Structure ▸ **Save as Template…** keeps the selection, or the whole drawing,
under a name in the library's **My Templates**; it attaches by its first ring atom. To choose the
atom it attaches by, right-click that atom and pick Save as Template… there. A template is one
molecule, with its charges, isotopes, radicals and wedges; it cannot hold query features, R-groups,
brackets, enhanced stereo or a reaction, and it does not keep colors. Right-click a template of your
own for **Rename…** and **Delete…**. They are kept with your settings, on this computer.

**Other keys:** Ctrl+Z / Ctrl+Shift+Z or Ctrl+Y undo and redo; Ctrl+C, Ctrl+X, Ctrl+V copy,
cut and paste (ChemDraw's own format, molfile and SMILES); Ctrl+Shift+M copies a
molfile as text; Ctrl+A selects everything; Alt+H and Alt+V flip the selection (or the whole
drawing) horizontally or vertically; Ctrl+Shift+K cleans the structure (below). Ctrl+scroll
zooms, scrolling or a middle-button drag pans.

**Clean Structure (Ctrl+Shift+K).** Redraws the molecule with even bond lengths and angles,
also on the background right-click menu. With atoms selected it cleans only the molecules they
belong to (**Clean Selection**). The cleaned drawing stays where it was and keeps its turn on
the page; it is never mirrored. Stereocenters and double bonds keep their configuration: your
wedges stay where they still mean the same thing, and are re-placed where they would not. If
a clean would change the stereochemistry, the drawing is left alone and a line says why.
A reaction is also put on one line, read from left to right: components with the plus signs centered
between them, an arrow as long as its agents and conditions need, and these over or under it as you drew them.
Clean Selection, and a drawing with several arrows, only clean the molecules where they are.

**Check Structure.** Structure ▸ **Check Structure…** lists what is probably not meant, beside the
drawing, and checks again after every edit. It never stops you from using a drawing. Click a line to
select its atoms. **Clean**, **Erase** or **Clear** on a line repairs it; the others are yours to
decide.

- Atoms with a bad valence, and wedges that do not mean what they seem to (below).
- Stereocenters without a configuration, and double bonds that are neither E nor Z. A wavy or
  crossed bond says that it is unknown, so it is not listed. Neither are the bridgeheads of a cage
  that can have only one form, such as adamantane.
- Atoms on top of each other or on another bond, bonds unusually long or short or almost on top of
  each other, and carbons hidden in a straight line. Apart from overlapping atoms, these are listed
  only where Clean draws them better.
- A carbon on its own, and a molecule drawn twice (a salt's acid or base may be).
- Radicals, and charges that do not add up to zero.
- Atom-map numbers on a drawing that is not a reaction, or on one side of it only, and arrows and
  plus signs that do not make a reaction.

**Salts and solvents.** Right-click the background for **Add Salt or Solvent**: 135 common
solvents, acids, bases, salts and buffers in groups (alcohols, ethers, polar aprotic, salts and
buffers …), named in full with their usual short name (DMF, THF, TFA). The one you pick is
drawn to the right of the drawing and selected, so you can move it straight away.

**Labels and abbreviations.** Double-click an atom (or point at it and press Enter) and type:

- an element, with an isotope, hydrogens (before or after it) or a charge if you like: `N`,
  `Cl`, `13C`, `NH2`, `H2N`, `O-`, `Fe2+`, `D`;
- or an abbreviation, which replaces the atom with that group and shows it as a label:
  Me, Et, Pr, iPr, cPr, Bu, iBu, sBu, tBu, Cy, Ph, Bn, Tol, Mes, Tr, PMB, Ac, Bz, Piv, Boc, Cbz, Fmoc, CHO, CO2H, CO2Me, CO2Et, CO2tBu, CONH2, CN, CF3, CCl3, OMe, OEt, OAc, OBn, OCF3, OTf, OTs, OMs, MOM, THP, SEM, NO2, NHAc, NHBoc, NMe2, NCO, NCS, SMe, SCN, Ms, Ts, Tf, SO2NH2, SO2Cl, SO3H, TMS, TES, TBS, TIPS, TBDPS, Bpin, N3, MgBr, PO3H2. Common spellings work too (COOH, TBDMS, Z, nBu …), and `Ac`, `Pr` and `Ts` mean
  acetyl, propyl and tosyl, not the elements.

An abbreviation goes on an atom with at most one bond, a single one. Its label is written outwards from the
bond, so CO₂Me on a bond from the right reads MeO₂C. The label moves, selects and erases as
one piece. Pressing an element key over it replaces the group with that atom. Right-click it
to **Expand** (show its atoms), **Contract** again, or **remove the label** and keep the atoms.
The molecule itself never depends on whether a label is contracted. Molfiles keep
abbreviations as superatom groups, which ChemDraw, Marvin and Ketcher show as labels.

**R-groups and query atoms.** For R-group cores, reaction templates and substructure
queries, an atom can stand for more than one element:

| Label | Means |
|---|---|
| `R1` … `R99` | R-group *n* (plain `R` is R1) |
| `A` / `AH` | any atom except hydrogen / any atom |
| `Q` / `QH` | any atom except carbon and hydrogen / any atom except carbon |
| `X` / `XH` | any halogen / any halogen or hydrogen |
| `M` / `MH` | any metal / any metal or hydrogen |
| `*` | any atom |
| `[C,N,O]` | one of the listed elements (up to 16) |
| `![F,Cl]` | none of the listed elements |

The **R** button under the elements places R-groups, numbering each new one with the next free
number (R1, R2, …); clicking an existing R-group keeps its number. The **A** button places
"any atom". Right-click an atom for the **R-Group** and **Query Atom** menus (with **Atom
List…** and **Back to Carbon**), or type any label above in the label editor. Query atoms are
drawn in the accent color and carry no hydrogens of their own.

Molfiles write them the standard CTfile way (`R#` with `M  RGP`, `A`/`Q`/`X`/`M`, `L` with
`M  ALS`), so ChemDraw, Marvin and Ketcher read them; SMILES writes an R-group as `[1*]` and
`[1*]` or `[*:1]` read back as R1. In a table cell, a structure with query atoms shows as
SMARTS (SMILES has no wildcards) and keeps its queries, so it can serve as a substructure
query or R-group core.

**Dative bonds, polymers and attached data.** A dative bond does not use up the donor's
valence, so NH₃ on platinum keeps its three hydrogens. Molfiles with a dative bond are written
as V3000, the only version that has them. Polymer brackets and data attached to atoms (CTfile
S-groups) are drawn, follow the atoms and are written back unchanged; the sketcher does not
create them. Right-click an atom inside for **Remove Brackets** or **Remove Data**, which keep
the atoms. What you draw onto a bracketed unit joins it, and erasing an atom takes
it out. A multiple group (×3) goes when its atoms change, since its repeats must be equal.

When a structure has something the sketcher cannot hold, a line under the drawing names it:
bonds to several atoms at once, hydrogen bonds, link nodes, square-planar and other metal
stereo, or query conditions on atoms. In a reaction, brackets and attached data are not kept
either. Closing without a change leaves the cell as it was.

**ChemDraw.** ChemDraw files (.cdx, .cdxml) open and save, and on Windows a drawing copied in
ChemDraw pastes into the sketcher, or into a structure or reaction cell, and the other way
round. On macOS use files: ChemDraw's clipboard is not read there.

- *Kept both ways:* atoms, charges, isotopes, stereo with its and/or groups, bond orders and
  bond queries, atom lists, R-groups, abbreviations as labels, arrows, plus signs, atom maps,
  polymer brackets, colors, bold, dashed and hashed bonds, text with its size, color and faces,
  curved arrows with one arrowhead, lone pairs, pairs of brackets, lines, rectangles and ellipses,
  solid or dashed. A curved arrow comes back from a ChemDraw file
  where it was drawn, attached to nothing.
  Text over or under a reaction arrow is saved as that step's conditions. Saved drawings use the ACS Document 1996 sizes.
- *Not kept, and named by the sketcher when it happens:* curves without an arrowhead, arcs,
  orbitals, single or turned brackets, fills, shadows, bold and wavy lines, pictures, underlined or turned text, attached data and repeat counts on brackets.
- Stereocenters that ChemDraw shows without a wedge, in a ring in perspective or with a hydrogen
  dot, get a wedge that means the same.
- A label neither program knows, such as `Gln` or `(CH2)n`, becomes "any atom", and is named so
  that you can draw what it stands for.

The exchange was checked on files written by ChemDraw 6 to 25 and with RDKit's reader, but the
files chemsuite writes have not yet been opened in ChemDraw itself.

**Bond queries.** For substructure searches a bond can match more than one kind of bond.
Right-click it for **Bond Query**:

| Choice | Matches | Drawn |
|---|---|---|
| Any bond | any bond | dashed |
| Single or double / Single or aromatic / Double or aromatic | either kind | dashed, tagged S/D, S/A or D/A |
| Aromatic | aromatic bonds | dashed second line |
| Ring only / Chain only | a bond in a ring / not in a ring | tagged Rng or Chn |

**Back to Single** makes it a plain bond again. Atoms on a query bond show no hydrogen count,
since their bond order is open. Molfiles write these as standard CTfile query bonds.

**Attachment points.** For R-group members and substituent fragments, right-click an atom for
**Attachment Point**: **First**, **Second** or **First and second**. Each is drawn as a short
wavy stub with its number. Molfiles write them as `M  APO` (V3000: `ATTCHPT=`).

**Stereo labels.** Stereocenters show their CIP label, *(R)* or *(S)* (*(r)* / *(s)* for
pseudo-asymmetric centers), and double bonds show *(E)* or *(Z)*. The labels come from
RDKit's CIP labeler reading the drawing as any molfile reader would: wedges set
stereocenters and the drawn geometry sets double bonds. Right-click the background and untick
**Show Stereo Labels** to hide them all.

- Right-click a stereocenter for **Stereocenter (R/S)**: choose **R** or **S** to set it, or
  untick **Show Label** to hide just that label. Switching swaps the wedges and hashes that
  start at the atom; an undefined center gets a new wedge, placed on a hydrogen or chain end
  where possible.
- Right-click a double bond for **Double Bond (E/Z)**: **E** or **Z** mirrors the smaller side
  of the bond, and wedges on that side swap so its stereocenters keep their labels. Double
  bonds in rings cannot be switched this way. **Unknown (crossed bond)** marks the geometry as
  not known: the bond is drawn crossed, has no E/Z label, and molfiles mark it "either".

**Wedge warnings.** A wedge or hash that does not say what it seems to is ringed in amber,
with the reason when you point at it and a note under the drawing. It is a warning only; OK
still works.

- **Defines nothing**: the atom at its narrow end is not a stereocenter.
- **Points the wrong way**: the stereocenter is at its wide end; the narrow end belongs there.
- **Contradict each other**: the wedges at an atom (for example a wedge and a hash on opposite
  bonds) give no configuration.
- **Ambiguous**: turning one bond slightly would change the configuration, as when the wedge
  sits between two bonds drawn in a straight line. Spread the bonds out.

**Enhanced stereo.** For mixtures and unknown absolute configuration, right-click a
stereocenter (or several selected ones) for **Enhanced Stereo**, or press Alt+E for the
selected centers:

- **Absolute (as drawn)**, the default, or **Absolute, labeled abs**;
- **AND Group**: a racemic mixture, this drawing and its mirror image, shown `&1`, `&2` …;
- **OR Group**: one of this drawing or its mirror image, not known which, shown `or1` …

Centers in the same group change together. The group shows after the R/S label, e.g.
*(R) &1*. A drawing with groups is saved as a V3000 molfile, which ChemDraw, Marvin and
Ketcher read; CXSMILES such as `C[C@H](N)O |&1:1|` pastes in with its groups.

**Explicit hydrogens.** Right-click an atom (or one of several selected atoms) for **Show
Explicit Hydrogens**, which draws its hydrogens as H atoms, or **Hide Explicit Hydrogens**,
which makes plain drawn hydrogens implicit again. The background menu has **Show All
Hydrogens** and **Hide All Hydrogens**. Stereocenters keep their R/S either way, and a
hydrogen on a wedge stays, since it defines its stereocenter. The molecule itself does not
change.

**Reactions.** Draw the reactants, an arrow and the products, with plus signs between the
molecules on each side. The sketcher sorts the drawing as Ketcher does:

- molecules between two plus signs (or a plus sign and the arrow) are one component, so a salt
  drawn without a plus stays together;
- a component left of the arrow's center is a reactant, one to the right a product;
- a component above or below the arrow, within its length, is an agent (solvent, catalyst or
  reagent).

Right-click an arrow to change its kind (**Plain**, **Equilibrium**, **Retrosynthetic**,
**Failed**), **Reverse Arrow** or **Delete Arrow**. A retrosynthetic arrow points from the
product to the reactants, and is read that way round. Select, move, rotate and erase work on
arrows and plus signs as on atoms. A drawing has at most one arrow.

**Atom maps** pair each atom with the atom it becomes. Use the Atom map tool, or the atom
right-click menu: **Clear Map Number**, and **Clear All Mapping** on the background menu. Map
numbers are drawn in small blue type beside the atom.

Copy puts a reaction on the clipboard as an RXN file and as reaction SMILES, so ChemDraw,
Marvin and Ketcher can paste it. Paste takes either back, and reaction SMILES typed or pasted
in (`CC(=O)O.OCC>[H+]>CC(=O)OCC`) is laid out left to right, agents above the arrow. A
reaction cannot be put into a structure cell; the sketcher asks you to delete the arrow and
plus signs. Reactions belong in a [reaction column](#reactions-in-the-table).

**Valence.** An atom with an impossible valence is shown in red inside a dotted ring; point
at it to see why. Hydrogens are worked out by the same rules as the table, so a drawing the
sketcher accepts is always a valid structure there. A copied or saved molfile marks any atom
whose hydrogen count other programs would work out differently, so they read the same
structure.

---

## 5. Selecting rows and lists

### Selection

- Click, Shift-click and Ctrl-click cells, or click the row numbers for whole rows. Every row
  with a selected cell counts as selected; a selection of cells stays a selection of cells
  when the table is sorted or filtered.
  - **Select All (Ctrl+A)**, **Invert Selection (Ctrl+I)**, **Clear Selection
    (Ctrl+Shift+A)**. Clear Selection clears every kind of selection: cells, whole columns
    and rows, including selected rows a filter hides.
- The selection is shared by the table, the plots and the tools:
  - selecting points in a plot selects the rows, and the table scrolls to the first new one
    unless one of them is already in view;
  - selecting rows highlights their points.
- Many tools can run on all rows, the shown rows or just the selected rows.

### Named lists

Lists are saved sets of rows, such as "actives", "to make" or "sent for assay". They are saved
with the document.

- **Data ▸ Lists ▸ Add Selected to List… (Ctrl+L)** adds the selected rows to a new or existing
  list.
- **Data ▸ Lists ▸ Add Visible to List…** adds every row the table shows (after filters,
  searches and Show Only These Rows) to a new or existing list.
- Each list has its own submenu:

  | Command | What it does |
  |---|---|
  | Select Rows | Selects the list's rows. |
  | Add to Selection | Adds them to the current selection. |
  | Show Only These Rows | Hides every other row. |

- **Stop Showing Only a List** brings the other rows back.
- **Manage Lists…** shows every list with its number of rows, and selects a list's rows,
  renames it or deletes it.
- Deleting a row takes it out of its lists. Undoing the delete puts it back.

---

## 6. Searching

### Quick search (Ctrl+F)

Data ▸ Search ▸ Search Rows opens the search bar above the table. As you type, the table shows only the
rows that match, and the count of matching rows appears beside the box.

- The **column menu** at the left of the bar chooses where to look: **All Columns** (every text
  and number column) or one column.
- **Field syntax.** Several words must all be found, anywhere in the row. Beyond that:

  | Type | Finds rows where |
  |---|---|
  | `kinase "cell line"` | some cell contains *kinase* and some cell contains the phrase *cell line* |
  | `ID:CPD-12` | the ID column contains CPD-12 (`ID:"two words"` for spaces) |
  | `pIC50>7` | pIC50 is above 7; also `>=`, `<`, `<=`, `=` and `!=` |
  | `Series=A` | Series is exactly A (any case); `Series!=A` for anything else |
  | `-Series:B` | Series does not contain B; a `-` or `!` excludes any term (`!kinase`) |
  | `>7` | with no column named, the column chosen in the column menu is above 7 (also `<=5`, `=A`, `!=A`) |
  | `ID:CPD*` | the whole ID starts with CPD; `*` stands for any text (`*ase`, `Series=A*`) |
  | `ID:*` | ID has a value; `-ID:*` finds blank IDs |
  | `kinase \| gpcr` | either term is met |
  | `Series=A\|B` | Series is A or B; a value after `\|` keeps the column and operator before it (`pIC50<5\|>8`, `Series!=A\|B` for neither) |
  | `"Mol Wt"<400` | quote a column name that has spaces |

  Column names ignore case. A `*` inside quotes is plain text (`"a*b"`), and so is a `|`. On
  All Columns, `>7` matches a number in any column, so a column such as molecular weight meets
  it in nearly every row: choose a column first. A word before a colon that is not a column name is searched for
  as text, so `10:30` or `http://` still work. Whole Cell and Regular Expression take the text
  exactly as typed. Hover over the box for a reminder.
- **Recent searches.** The clock button left of the box lists the last ten searches; pick one to run it again. A
  search goes on the list when you press Return or leave it in place for a moment. The list is
  saved with the document.
- **Substructure search.** Choose a structure column and type a substructure as SMILES or
  SMARTS (for example `c1ccccc1` or `[OH]a`). The table shows the rows that contain it, and
  the matching atoms are highlighted in the drawings. The search runs in the background
  shortly after you stop typing. A query that cannot be read turns the box red; hover over it
  to see why.
- The three toggles right of the box are **Match Case** (Aa), **Whole Cell** (ab) and
  **Regular Expression** (.*), for text searches only. Whole Cell and Regular Expression turn
  each other off.
- If the chosen column is removed, the bar goes back to All Columns. A renamed column stays
  chosen, and a search that names it (`pIC50>7`) is rewritten with the new name. The column is saved with the document, with the search text and options.
- Escape clears the search. A second Escape, or the ✕ button, hides the bar.
- Hiding the bar always clears its search, so you never have rows hidden by a search you cannot
  see.

### Find and Replace (Ctrl+H)

A window that steps through matching cells, with **Previous**, **Next**, **Replace** and
**Replace All**; the match count ("3 of 12") shows above the buttons. A replacement is one
step you can undo. **Hidden rows too** makes Replace All also change rows hidden by filters or
searches.

- **In** chooses where to look: **All columns**, **Selected columns** (the columns of the
  selected cells), **Selected cells**, or **Chosen columns** (tick them under **Columns…**).
  The selection is read when you choose the scope or open the window, so stepping from match
  to match, which moves the cursor, does not shrink it.
- **Groups.** With **Regular expression**, the replacement can reuse what the groups matched:
  `$1` or `\1` for the first group, `${name}` or `\g<name>` for a named one, and `$$` for a
  dollar sign. Finding `(\w+)-(\d+)` and replacing with `$2-$1` turns `CPD-12` into
  `12-CPD`. A reference to a group the expression does not have is reported, and nothing is
  replaced.

### Advanced Search

Data ▸ Search ▸ Advanced Search… opens a window of conditions. It is always its own floating window, so
it never takes room from the table or the Filters panel. Move and resize it as you like; it
reopens where you left it.

- Each condition picks a column (or **any column**), an operator and a value.
- Click **Not** to negate a condition.
- Operators depend on the column type:
  - **Text:** contains, equals, starts with, ends with, matches a regular expression, is
    blank. Each has a match-case option.
  - **Number:** =, ≠, <, ≤, >, ≥, between (either order), is blank. A blank cell never
    counts as "≠ 6".
  - **Structure:** contains a substructure, is exactly, is blank.
- **Match all / any** combines the conditions: all means every condition must match (and),
  any means one is enough (or).
- **Groups.** **Add Group** adds a group of conditions with its own **Match all / any** and
  **Not**, and groups can hold groups. For example, *Series equals A* and a group set to
  **Not**, **any** of *pIC50 ≥ 8* and *ID equals C4* finds Series A compounds that are neither
  potent nor C4: `Series equals A and not (pIC50 ≥ 8 or ID equals C4)`. The ✕ at a group's
  right removes it with its conditions. A group with no conditions keeps the search buttons
  disabled.
- To exclude values from several columns, tick **Not** on each condition: *not (Series
  equals A)* and *not (ID contains 5)*.
- A condition with a problem (for example, "between 6 and lots") is marked, and the search
  buttons stay disabled until it is fixed.
- Use the result in one of three ways:
  - **Show** shows only the matching rows. This works together with your filters.
  - **Select** selects the matching rows.
  - **Add to List** adds them to a named list.
- While a search is showing, text and number conditions follow your edits immediately, and
  structure conditions search again when a structure changes.
- The search (with its groups), whether it is showing, and your recent searches are saved
  with the document.

### Structure Search (Ctrl+Shift+M)

Data ▸ Search ▸ Structure Search… searches a structure column.

- **Query.** Draw (paste) or type the query as SMILES, a molfile or InChI. For substructure
  searches you can also type SMARTS, such as `[C,N]`.
  - The pencil opens the sketcher. A plain drawing comes back as SMILES. **Current Row** takes
    the structure in the table's current row.
  - A drawing with query features comes back as SMARTS that keeps them: R-groups, `A`/`Q`/`X`/`M`,
    atom lists, and bond queries. An R-group or `*` matches any atom there.
  - Drawing again reopens your drawing, not the SMARTS.
  - The same applies in the Structure filter card and the structure conditions of Advanced
    Search.
- **Modes:**

  | Mode | Finds |
  |---|---|
  | Substructure | Rows that contain the query. |
  | Exact | Rows that are the query, with or without stereochemistry. |
  | Similarity | Rows at or above a similarity threshold, using a fingerprint and metric you pick. |

- **Matches.** **Filter** shows them alone (as a structure card in the Filters panel, so it
  applies to every row), **Select** selects them, and **Add to List** adds them to the list you
  name. Select and Add to List search **All**, **Shown** or **Selected** rows.
- **Highlighting.** Substructure matches can be highlighted in the table's drawings. Data ▸ Search ▸ Clear
  Highlighting turns that off.
- **Speed.** Searches are fast even on 200k rows: a fingerprint screen rules out most rows
  before any atom-by-atom matching.

---

## 7. Filters

Data ▸ Filters (Ctrl+Shift+F) opens the Filters panel, pinned at the right edge of the window
at a fixed width. Each **card** filters on one column, and
a row is shown only if it passes every enabled card.

| Card | For | Controls |
|---|---|---|
| Number Range | Number columns | A two-handle slider over a histogram of the values, plus min/max boxes. Choose whether blanks are kept. |
| Category | Text or number columns (best with few distinct values) | Tick boxes, one per value, with counts. |
| Text Match | Any column | Contains / equals / starts / ends / regex (regular expression), with **Not**. |
| Structure | Structure columns | Substructure, exact or similarity query; searches in the background after you stop typing. |
| Reaction | Reaction columns | A reaction query (see [Filtering by reaction](#filtering-by-reaction)). |

- **Adding a card.** The **+** button in the panel's header lists the kinds of card. Pick one
  and it starts on a suitable column (for Category, the first column with a short list of
  values); choose its column in the box at the top of the card. Switching the column keeps the
  card's place, on/off and Not. A kind with no suitable column is grayed out. A column
  header's **Filter** adds the best kind of card for that column directly. The
  panel header's other buttons are **Filter Sets** and **Remove All Filters**; point at Remove
  All for how many rows are showing.
- Each card has an on/off tick box, a **¬** (Not) toggle that keeps the rows the card would
  hide, and **×** to remove it. Cards alternate in shade, like table rows. Point at a card's
  column box for its kind and its values (range, or how many categories are listed).
- A category card's list is as tall as its values (up to eight, then it scrolls); the two tick
  boxes beside **Find a value** tick or untick every value. The Structure card's pencil opens
  the sketcher.
- **Filter sets.** The **Filter Sets** menu saves the current cards under a name (such as
  "Actives, MW < 450") so you can switch between groups of filters. Applying a set whose column
  has since been removed restores the cards it can.
- Filters are a way of *looking* at the table. They are not edits, so they are not undone with
  Ctrl+Z and do not mark the document as changed. They are saved with the document, though, and
  the panel opens on load when filters are hiding rows, so you can see why.

---

## 8. Background jobs

Heavy work runs in the background, so the window stays usable. This includes opening big files,
descriptors, conformers, clustering, maps and searches.

- **Two lanes.**
  - Heavy jobs wait in a **queue** and run one at a time, in order.
  - Quick jobs, like a small search, never wait behind them.
- **Status bar.** The running job shows at the far left of the status bar. Tools that work
  through molecules or rows one at a time count them as they finish: "Predicting pKa…
  (120/500)", "Generating conformers… (40/500)". Work on the whole set at once, such as a
  plot, a model fit, an embedding, clustering or Matched Molecular Pairs, shows only what is
  being calculated: "Calculating TMAP…", "Calculating UMAP…". Click it to open the Log window
  at its Jobs tab.
- **Log**, at the right end of the menu bar (**Window ▸ Log** on macOS), opens the Log window.
  A red dot beside it shows that a job failed and you have not looked yet. The window opens at **Jobs** while jobs run or a failure is unseen,
  otherwise at **Messages** (see [The log](#16-the-log-and-reporting-problems)).
- **The Protein Viewer runs its own jobs.** It has its own queue, status bar and **Log** button
  (right of **Sequence**), which work as described here. Docking and a descriptor run go on side
  by side, neither waiting for the other, and each window reports and lists only its own work.
- The **Jobs** tab lists running, queued and finished jobs with their elapsed time and result.
  The tab's title counts the running and queued jobs, and turns red when one has failed.
  From there you can:
  - cancel a job;
  - remove a queued job, or move it up or down;
  - **Remove** finished, failed or canceled jobs from the list (select one or several, or
    press Delete); **Clear Finished** removes them all;
  - copy an error;
  - **Show Messages**: the job's log messages, on the Messages tab (or double-click the job).

  Right-click a job for the same commands.
- **Canceling.** A job stops within about a tenth of a second. While it stops, the status bar
  says "Canceling …".
- **Partial results.** Tools that work row by row keep what they finished when you cancel:
  - the finished rows are written to the table;
  - the message says "partial results kept";
  - rows not reached are left as they were.

  | Partial results kept on cancel | Discarded on cancel |
  |---|---|
  | Calculate Descriptors | Clustering |
  | Structural Alerts | |
  | Predict pKa | |
  | MedChem plots (descriptor step) | Dimensionality Reduction |
  | Generate Conformers | Self-Organizing Map |
  | Superpose | |
  | Standardize Values | |
  | Similarity Search | Free-Wilson |
  | R-Groups (numbered core) | Hansch |
  | Diverse Subset (the picks made so far) | Matched Pairs |
  | | Activity Cliffs |
  | | Scaffold Tree |

  The tools in the right-hand column have no meaningful result until the whole run is complete.
- **Safety.**
  - Closing a document cancels its queued jobs and asks about running ones.
  - Closing the last document window (its ✕) asks first when jobs you started are
    running or queued, in any window, and says how many background tasks (pictures, views
    made ahead, structures being read) stop with them. Background work alone stops without
    asking.
  - When the last document window closes, everything of the table's closes with it: the Log and
    Sketcher windows, the worker processes and external programs such as AutoDock
    Vina, together with anything they started. The Protein Viewer is a program of its own: it
    stays open, and ends in the same way when its own window closes. A save that was cut short leaves the old file as it was.
  - Results from a job are never written into a different document.
- **Long runs.**
  - The computer is kept awake while jobs run.
  - When a job that took more than 30 seconds finishes or fails while chemsuite is not in
    front, the dock icon (taskbar on Windows) asks for attention and a desktop notification
    names the job and its result. Edit ▸ Settings ▸ General ▸ **Notify when a long job finishes**
    turns the notification off.

---

## 9. Plots

Open a plot from the **Plot** menu. It opens to the right of the table. Plots follow the theme:
dark axes on white, or light axes on the theme's dark background. An exported figure is always
drawn on white with dark axes, whatever the theme, unless you choose a **Background** in the
[plot's settings](#plot-settings).

| Plot | Shows |
|---|---|
| **Scatter** (Ctrl+Shift+P) | One number column against another, colored and sized by others. |
| **Line** | Points joined in X order, one line per category. Rows sharing an X value (replicates, a time point) are joined through their mean. |
| **Histogram** | Rows per value range (numbers) or per value (text). |
| **Bar Chart** | The mean, median, sum, minimum or maximum of a number column per group, or the row count, with optional ± SD error bars. A text column as **Color** splits each bar, side by side or stacked (see below). |
| **Box Plot** | The spread of a number column per group, as boxes or violins, with a point per row (see below). |
| **Waterfall** | One bar per compound, ranked by a number column: where the actives stop and a series falls away (see below). |
| **Distribution** | A column's cumulative curve, or its values against a Normal or Log-normal distribution (Q-Q) — no bins to choose (see below). |
| **Density** | Where crowded points sit: a 2D histogram of X and Y, shaded by count, smoothed, or drawn as contours (**Style**, see below). Box, lasso and click still select the rows beneath. |
| **Scatter Matrix** | Several number columns against each other: scatters, histograms and correlations (see below). |
| **Radar** | Three or more number columns as spokes, each scaled to its own range (center: lowest, rim: highest). Shows the mean of the plotted rows in gray, and each selected row (up to 12) in its own color. |
| **Parallel Coordinates** | A line per compound across an axis per number column; brush ranges to select (see below). |
| **Dose-Response** | Each compound's concentration–response points and fitted curve on a log concentration axis, from a document Fit Curves wrote (its **Points (…)** column). It draws the selected compounds, up to 12 in their own colors with a legend; with none selected, the table's current row (the first 12 plotted when there is none). Points left out of a fit are hollow; an inactive compound shows its points only. Box, lasso and click select the compounds under them. Grayed out in a document without a **Points (…)** column. |
| **Heatmap** | The plotted rows × the chosen number columns (**Columns**; Plot ▸ Heatmap starts with the first 12) as colored cells: an assay panel or a selectivity profile at a glance. Blank cells are light gray, and rows with no value in any chosen column are left out. **Cluster** orders the rows, the columns or both by hierarchical clustering (Euclidean distance; **Linkage** Average, Complete or Ward) and draws the trees beside them; blank cells take their column's mean for clustering only, and more than 5,000 rows keep the table's order. **Scaling** puts each column on its own scale before it is colored (None, the default, for columns in the same units; Z-score, Min-max or Robust otherwise). **Row labels** names the rows (up to 60 rows), and the color bar beside the plot gives the scale. Click, box and lasso select rows, which are marked at the left edge; hovering a cell shows its value. Grayed out with fewer than two number columns. |
| **Pie** | The share each value of a column takes, as slices of a pie or a donut (see below). |
| **Ranking Curves** | How well a score ranks the actives first: ROC, precision-recall or enrichment, one curve per score column, with ROC-AUC, EF1% and BEDROC (see below). |
| **Observed vs Predicted** | A model's predictions (Y) against the measured values (X), on one range so the y = x line runs at 45°; or their residuals, or the two columns as a Bland-Altman plot (**View**, see below). Opened from Plot ▸ Observed vs Predicted, it picks the first **… Predicted** column, its target and its **… In Domain** column; the QSAR Models panel's **Plot** opens it on the current model. **Bands** shades ±0.5 and ±1 about y = x (log units, for a pActivity). The plot's corner gives n, R², RMSE and MAE. With an **In Domain** column as Color, the points are blue inside the applicability domain and orange outside it. Click, box and lasso select rows as on a Scatter. Grayed out with fewer than two number columns. |
| **3D Scatter** | Three number columns in a cube you can turn, colored and sized by others (see below). |
| **Constellation Plot** | The cores that analog series share, placed in chemical space: each circle is a core, sized by its compounds and colored by their activity (see below). |
| **Chemical Space Network** | Compounds joined to those they resemble, or form a matched pair with; each cluster laid out by force (see below). For hundreds to a few thousand compounds. |
| **TMAP** | A tree of nearest neighbors: each compound sits on a branch beside its closest relatives (see below). For sets of up to hundreds of thousands. |
| **GTM Landscape** | A trained Generative Topographic Map: a column's landscape over the map, with each compound at its place (see [Generative Topographic Map](#generative-topographic-map)). |
| **3D Landscape** | An activity landscape: a smooth surface of one column (the height, e.g. pIC50) over two others, usually a chemical-space map, with the compounds standing on it (see below). |
| **Activity Cliffs** | Similar pairs of compounds with very different activity: a SAS map of similarity against activity difference, colored by SALI, that switches to a table of the pairs drawn side by side (see below). |

**Box Plot.** Two settings choose what is drawn for each group:

- **Shape**: **Box** (the median and quartiles, with whiskers to the furthest values within 1.5 times
  the box's height), **Violin**, **Violin with Box** or **None**. A violin is the smoothed density of
  the group's values (a Gaussian kernel with Scott's bandwidth), cut at the lowest and highest value.
  All violins are equally wide, whatever the number of rows. On a log axis it is the density of the
  logs. A group with fewer than 5 values, or whose values are all the same, gets no violin.
- **Points**: **Strip** scatters the group's points sideways, **Swarm** sets them side by side where they
  would overlap, and **None** leaves them out. A swarm is laid out for the plot's size, and again after
  you resize it; zooming does not move the points. In a group too crowded for its room, points overlap.
- With **None**, click a box or a violin to select its group's rows. The selected rows are still marked.

**Waterfall.** **Values** is the number column the compounds are ranked by, one bar each.

- **Order** starts at the highest or the lowest value; compounds of equal value keep the table's order.
- **Baseline** is the value the bars stand on (0 by default), for differences about a reference: bars
  below it hang downwards.
- **Color** (a text column) gives each series its own color, with a legend.
- Rows without a value are left out and counted in the status line. Click a bar to select its compound,
  or drag a box or a lasso across the tops of the bars for a run of them.

**Distribution.** **Values** is the number column, and **View** what is drawn:

- **Cumulative** draws the share of compounds at or below each value, as a step curve: the median is
  where it crosses 50%, and nothing has to be binned. **Log scale ▸ X axis** is offered here.
- **Q-Q** puts each value against the value the **Distribution** (Normal or Log-normal) would give at
  its place, so a straight line means the column follows it. The line runs through the first and third
  quartiles of both axes, as a Q-Q plot's conventionally does, and is not fitted to every point.
  Log-normal leaves out values at or below zero and counts them.
- **Color** (a text column) draws a curve per category, which is how two series' distributions compare.
- Click to select the compound nearest the mouse; a box or a lasso takes the compounds inside it.

Above a few thousand compounds each bar is thinner than a pixel, so the bars in a pixel column are
drawn as one line from the lowest value in it to the highest; zooming in brings the single bars back.
The picture is the same and a long waterfall stays as quick to pan as a scatter.

**The Pie.** **Group by** divides the circle by a text column, one slice per value, clockwise from
the top and largest first; each slice is labeled with its share. **Values** sizes the slices: left
empty they are sized by the number of rows, or by the sum of a number column. A pie shows parts of a
whole, so a column that sums to a negative value in any group draws nothing and says why — use a Bar
Chart for those. **Hole** opens the middle and makes it a donut. At most twelve slices are drawn and
the rest share **Other**. Clicking a slice selects its rows, and hovering gives the share, the row
count and the sum.

**Density: cells, smooth or contours.** **Style** changes what is drawn over the same grid of counts
(**Bins** sets the grid; Auto picks it from the number of points):

- **Cells** shades each grid cell by how many points are in it, on a log scale.
- **Smooth** spreads the counts over their neighbors with a Gaussian, which reads as a surface rather
  than a mosaic. Because it works on the grid and not on the points, a million compounds cost what the
  grid costs.
- **Contours** draws a line enclosing 10, 25, 50, 75 and 90% of the compounds, the tightest strongest,
  and no shading. **Smooth with Contours** draws both.
- A contour is placed where it **encloses that share of the compounds** — the smallest region holding
  half of them for 50% — not at a level half way up the color scale. Hovering a cell says which contour
  holds it, and the status line lists the shares drawn.
- In a split plot every pane shades the same density the same way.

**Observed vs Predicted: the three views.** **View** changes what the pair of columns is drawn as; the
colors, sizes, labels and the selection work the same in all three.

- **Predicted** (the default) draws them against each other over the y = x line, with the ±0.5 and ±1
  **Bands**, and n, R², RMSE and MAE in the corner.
- **Residuals** draws the error (predicted − observed) against the prediction, so a model that is
  biased high at one end shows it as a slope or a curve rather than a thickening along y = x. The
  bands become ±0.5 and ±1 about no error at all, and the status line adds the bias.
- **Bland-Altman** draws the difference against the mean of the two, with the bias as a solid line and
  the **limits of agreement** (bias ± 1.96 SD, within which 95% of differences fall) as dashed ones.
  This one asks nothing of a model, so it is how **two assays or two methods** are compared: choose
  any two number columns as X and Y.

Opened from the menu, the plot still picks a model's columns first when the table has a
**… Predicted** column; it needs only two number columns otherwise.

**Ranking Curves.** For virtual screening and classifiers: how well each score puts the actives at the
top of the list.

- **Curve**: **ROC** draws the share of inactives passed against the share of actives found;
  **Precision-Recall** the share of actives found against how many of the compounds taken are active,
  which suits a set with few actives; **Enrichment** the actives found as the ranked list is worked
  down. The dashed line is what picking at random gives (for precision, the share of actives).
- **Actives** is the column that says which compounds are active. A text column asks for the
  **Active value** (the other values are inactive); a number column for a **Cutoff**, at least or at
  most it. Blank cells are neither, and those rows are left out.
- **Scores** ticks the score columns, a curve each, so two methods compare on one picture.
  **Best scores** says which end is the good one: High for a probability or a similarity, Low for a
  docking score or an IC50.
- Every curve is drawn over the same compounds: those with an activity and a value in **every** score
  column. The status line counts the rest.
- **Compounds of equal score move as one step**, so the arbitrary order of a tie cannot flatter or
  spoil a curve; within a tie the inactives are counted first for the same reason.
- The legend names each curve with its score: ROC-AUC, average precision, or EF1%, EF5% and BEDROC
  (α = 20). They are the numbers the pharmacophore benchmark reports, and they are comparable between
  scores on one set, not between sets.
- Click or drag a box along a curve to select the compounds ranked in that stretch; hovering says how
  many compounds have been taken there and how many of the actives were found.
- A set in which every compound is active, or none is, gets no curve: the plot says so.

**Bar Chart, split by a column.** Choosing a text column as **Color** gives each group one bar per
value of it, in the legend's colors. **Bars** then says how they stand:

- **Grouped** sets them side by side from zero, and is the only layout for Mean, Median, Minimum and
  Maximum: a stacked mean would add up to nothing. Error bars stand on each bar.
- **Stacked** sits them on each other, positives up and negatives down, and **Stacked to 100%** scales
  each group to the same height so that the shares compare. Both are offered for Count and Sum only.
  A group whose values do not add up to a positive total is drawn empty and counted in the status line.
- A segment, not the whole bar, is what the card describes and what a click selects; dragging a box or
  a lasso across a bar still selects every row of the group. Stacked, the card also gives the share.

**Scatter Matrix.** Each number column under **Columns** (2 to 8; a new plot starts with the first 5)
gets a row and a column of cells:

- On the diagonal is the column's histogram, below it a scatter of each pair, and above it the pair's
  correlation on a tint from blue (−1) to red (+1). **Correlation** is Pearson r or Spearman ρ, on the
  rows with both values; hover over a cell for that number of rows.
- Click, box and lasso work in any scatter or histogram, and the selection shows in all of them.
- Panning or zooming a cell moves its row and its column with it. **Reset View** shows all the data again.
- **Color** colors the points by a column. Past 150,000 points over all the scatters (for example 15,000
  rows with 5 columns) they are shaded by how many points fall together, as in Density, and **Color**
  has no effect. Selecting works the same.

**Parallel Coordinates.** Each number column under **Columns** (2 to 20; a new plot starts with the
first 6) is an upright axis from its lowest to its highest value, and each compound a line across them:

- **Drag along an axis** to brush a range. The compounds inside the brushes of every axis are
  selected; nothing is hidden. Drag a brush to move it, drag one of its ends to resize it, and click it
  to remove it. Past 2,000 compounds the plot shows a sample while you drag, and the selection is made
  when you let go.
- Selecting something else, here or elsewhere, removes the brushes. So does changing the kind of plot.
- Click a line to select it. **Box Select** and **Lasso Select** take every line that passes through.
- Drag a column's name sideways to move its axis.
- A missing value leaves a gap in the line. A value with a gap on both sides is a dot.
- **Color** colors the lines by a column. The selected ones are drawn on top and the others fade.
- The plot does not pan or zoom. An axis whose values are all the same cannot be brushed.
- The brushes are saved with the document, but not in a template. In a PDF or SVG, more than 5,000
  lines are saved as a picture.

**Switching plots.** The cog's **Plot** list holds every kind, 2D and 3D. Changing it redraws
in the same pane: the columns you chose, the title, the point cards and the selection carry
over, and the toolbar keeps the same buttons. Its first button is **Pan and Zoom** on a 2D
plot and **Turn** on a 3D one. A plot fits its pane until you pan or zoom, so a plot drawn
while its pane was still opening never stays small.

### Naming a plot

The plot's title in its header starts as an automatic title, such as "pIC50 vs MW" or
"Histogram: MW", and follows the columns you plot.

- **Double-click** the title to rename the plot.
- **Enter** keeps the new name. **Escape** puts the old one back.
- A named plot keeps its name when you change its columns.
- Clear the name and press Enter to go back to the automatic title.
- The name is saved with the document, and is the suggested file name when you export.

This name is the pane's, and is not drawn on the plot. To put a title on the plot itself, use
**Title** in the plot's settings.

### Plot settings

Click the **cog** in the plot's header for its settings. Changes apply immediately.

The table lists the main kinds; Line and Density take X and Y like a scatter plot (Line also
takes Color, Shape, More Y and Right Y, Density also takes Bins).

| Setting | Scatter | Histogram | Box plot |
|---|---|---|---|
| Plot | Switch to any 2D kind | | |
| X | Number column | Number or text column | **Group by** (an optional text column) |
| Y | Number column | — | **Values** (a number column) |
| More Y, Right Y | Further number columns, on the same axis or a second one | — | — |
| Color | Number (gradient) or text (one color per category) | — | — |
| Size | Number column | — | — |
| Shape | Text column (a marker shape for each value) | — | — |
| Labels | Number or text column, written beside the points | — | — |
| Bins | — | Number of bins, or Auto | — |
| Curve | — | Overlay a Normal or Log-normal fit | — |
| Fit | A least-squares curve: Polynomial (pick its **Degree**; 1 is a straight line), Exponential, Logarithmic or Power. One per category when colored by text. **95% band** shades where the curve itself lies with 95% confidence; it says nothing of where a new point would fall | — | — |

A **bar chart** has **Group by** (a text column), **Values** (a number column, or (none) to
count rows), **Summary** (Mean, Median, Sum, Minimum, Maximum or Count), **Color** (a text
column, which splits each bar) and **Error bars**.
A **radar plot** has **Axes**: tick the number columns to draw as spokes.

**Log scale.** Tick **X axis** or **Y axis** to draw that axis on a log₁₀ scale, for IC50s,
concentrations, solubility or clearance. It is offered on X and Y of Scatter, Line and
Density, on X of a Histogram of a number column, on the values of a Box Plot, and on X of a
cumulative Distribution. Not on a Bar
Chart (a bar has no zero to start from on a log axis), nor on the MedChem plots, whose axes
are fixed.

- Rows whose value is zero or below cannot be drawn on a log axis. They are left out, and the
  status line counts them apart from blank cells.
- Across several decades only the decades are labeled (0.001, 1, 10, 10,000; 10⁵ and beyond
  as powers of ten). Within a decade, the ticks between are labeled too.
- Everything works in the logged values: a Histogram's bins are equal widths of log₁₀, a Box
  Plot's quartiles are those of the logged values, and with log Y a Line's replicates join
  through their geometric mean. Hover cards show the values themselves, not their logs.
- A **Fit** on a log axis is fitted to the logged values, so a straight line on two log axes is
  a power law. Its equation is in log₁₀ terms, and the status line says so.
- With log X on, a Histogram offers no **Curve**: a Normal curve over log bins is the
  log-normal one.
- Switching a log axis on or off fits the view to the data again. The choice is saved with the
  plot.

**Axes.** **Axes ▸ Edit…** opens the settings of each axis. The plot follows as you type; **Done**
keeps the changes and **Cancel** puts back what was there. It is offered on Scatter, Line, Density,
Histogram, Bar Chart, Box Plot and Dose-Response; the MedChem plots and Observed vs Predicted set
their own axes.

| Setting | What it does |
|---|---|
| Range | What the axis runs between. An end left empty (**Auto**) follows the data. **Reset View** returns to this range. |
| Reversed | Runs the axis from its highest value to its lowest. The right Y axis runs the way the left one does. |
| Numbers | How the axis writes its numbers: Auto, with no to four decimals, with thousands separators, in scientific notation, or as a percentage (0.25 becomes 25%). |

- On a log axis, type the values themselves (1 to 1000), not their logs.
- An axis of names, such as a bar chart's groups, can only be reversed.
- Setting the range of the right Y axis alone also holds the left one at its data's range, so that
  both axes read as they are labeled.
- In a split plot every pane takes the range, with or without **Free Y axis**.

**Reference lines.** **Reference lines ▸ Edit…** marks a value on an axis with a dashed line, or a
range with a shaded band, such as a potency cutoff or a solubility window. **Add** adds a row: its
axis (X, Y or Right Y), **Line** or **Band**, the value or the two ends, a note and a color. They are
offered on every axis that holds numbers, the MedChem plots and Observed vs Predicted included.

- They are drawn behind the points and in every pane of a split plot. The note is written inside the
  plot, at the line's end.
- They do not change what the view shows: a line beyond the data appears once you zoom out or set the
  axis's **Range**.
- On a log axis, type the value itself, not its log.

**Colors and sizes.** These rows appear only where they apply:

| Setting | Shown | What it does |
|---|---|---|
| Colors | Color is a number column; always on Density and 3D Landscape | The color map the values run through: Viridis (the default), Plasma, Inferno, Magma, Cividis, Turbo, Rainbow, Jet, Red–Yellow, Blue–Red or Grays. **Reverse** runs it from high to low. |
| Color range | Color is a number column | The values at the two ends of the color map. Values beyond an end take that end's color. A box left empty (**Auto**) follows the data. |
| Size range | Size is a number column | The values given the smallest and the largest point. Values beyond an end take that end's size. A box left empty (**Auto**) follows the data. |
| Point size | Size is a number column | The smallest and largest point, in pixels (1–60; 4 and 18 to start). |

Each setting applies to Scatter, Line, 3D Scatter, Chemical Space Network and TMAP points
(Line takes no Size), and to the cores of a
Constellation Plot (where **Compounds** takes the place of Size range). The color map also
applies to the Density counts and the 3D Landscape heights. A range end that is not a number goes back to
Auto. These settings are saved with the plot.

**Shape**, on Scatter, the MedChem plots, Line and Observed vs Predicted, gives the seven most
frequent values of a text column a marker shape each. The other values share a hexagon, and blank
cells are drawn as ×. A selected point keeps its shape.

**Labels**, on Scatter, the MedChem plots, Line and Observed vs Predicted, writes a column's value,
such as the compound's ID, beside the points.

- A label never covers another label, a point or the legend. A point with no room beside it goes
  without, and at most 300 are drawn: zoom in to see more. They are placed again a moment after you
  pan, zoom, resize or select.
- Selected points get their labels first, and while any are selected the other labels are fainter.
  **Selected only** labels no others.
- With **SD**, **SEM** or **95% CI** error bars, a mean is labeled when all its rows have the same
  value in the column, and its replicates are not labeled.

**Several Y columns**, on Scatter and Line:

| Setting | What it does |
|---|---|
| More Y | Number columns drawn on the same axis as **Y**. |
| Right Y | Number columns drawn against a second Y axis at the right, for values on another scale. A column is on one axis or the other. |
| Right Y title | Names the right axis. Left empty (**Auto**), it is named after its columns. |

- Each column has its own color, listed in the legend, so **Color** is not offered while more than
  one is drawn. A Line draws a line for each.
- The two axes are matched so that the lowest and highest values on the right stand level with
  those on the left. Where a left and a right line cross therefore means nothing.
- Panning and zooming move both axes together, and **Log scale ▸ Y axis** applies to both.
- A row has a point for each column. Selecting any of them selects the row and marks them all; its
  card lists every column.
- A **Fit** and the error bars are each column's own, in its own units. **From Column** error bars
  need a single Y column.

**Error bars**, on Scatter and Line:

| Setting | What it does |
|---|---|
| Error bars | **SD**, **SEM** or **95% CI** (from Student's t) draws the mean of each set of replicates with its bar, over the replicates themselves, small and faded. **From Column** averages nothing and gives each point a bar of its own. |
| Replicates | Scatter, for SD, SEM and 95% CI. **Same X** averages the rows with the same X value. A text column, such as the compound's ID, averages the rows that share a value of it, and X has an error bar too. Rows with a blank cell there are not averaged. |
| ± column | For **From Column**: the number column with each row's ± value. A blank, zero or negative value draws no bar. |

- Points of different colors (when colored by a text column) or, on a Scatter, different shapes are
  never averaged together. A mean colored by a number column takes the color of its rows' mean.
- A mean of one row has no bar. The status line says how many there are.
- Click a mean to select all its rows, or a faded point for that row alone. Hover over a mean for
  its value, its bar and n. Box and Lasso select the rows whose own points are inside.
- On a log axis the mean and its bar are those of the logged values (a geometric mean), and the
  card shows where the bar ends. A From Column bar that would reach zero or below has no lower end.
- A **Fit** is fitted to every row, not to the means, and so is its band.

**Legend.** When a 2D plot is colored, sized or shaped by a column, a legend in its top right corner
explains it, each part headed by the column's name. A number column's colors are shown as the
whole color map, from its lowest value at the bottom to its highest at the top, with the middle
value marked. Points with no value are drawn gray and listed as **No value**. A text column
gets one dot per category, with how many points each has. Point sizes are shown as three
circles, for the lowest, middle and highest values, and marker shapes are listed with their
counts (in their colors, when one column gives both). On a Constellation Plot the colors are
headed by the summary (such as "Mean pIC50") and the sizes by **Compounds**. The legend is
saved with an exported picture. Clear **Legend**, at the bottom of the settings, to hide it;
the choice is saved with the plot.

**Titles.** **Title**, below **Plot**, draws a title above the plot. **X title**, **Y title**
and, on a 3D plot, **Z title** name the axes; left empty (**Auto**), an axis is named after its
column. They are not offered on a Radar plot, a Chemical Space Network, TMAP or GTM, which
draw no axes, nor on the MedChem plots, whose axes are fixed. Titles are saved with the plot and with an exported picture.

**Small multiples.** **Split by** draws a pane for each value of a text column, such as an assay
or a series, side by side on the same axes. It is offered on Scatter, the MedChem plots, Line,
Histogram, Bar Chart, Box Plot, Density, Radar, Observed vs Predicted and Dose-Response.

| Setting | What it does |
|---|---|
| Split by | The text column whose values get a pane each, or (none) for one plot. |
| Panes | How many values get a pane of their own (2–24; 12 to start). The most frequent are taken and put in name order (Assay 2 before Assay 10). The other values share an **Other** pane and blank cells a **(blank)** pane, both last. |
| Free Y axis | Gives each pane a Y range of its own, for values on different scales. Not on Radar or Observed vs Predicted. |

- Colors, point sizes, shapes, histogram bins, groups and density shades mean the same in every pane, and
  one legend at the right explains them. Fits, histogram curves, box statistics and R² are each
  pane's own; hover over **Fit** to read them all.
- Each pane is headed by its value and number of rows. Click the header to select those rows.
- Panning or zooming one pane moves them all; **Reset View** fits them again. Box and Lasso select
  within the pane you draw in.
- A split **Dose-Response** plot draws the compounds of each pane (up to 12) without a selection,
  and selected ones stand out. Split by **ID** for one curve per pane. It has no **Other** pane:
  compounds beyond the number of panes are left out.
- An exported picture holds all the panes. The settings are saved with the plot.

**Background.** The color behind the plot, for every kind, 2D and 3D: **Theme** (the default),
**White**, **Light Gray**, **Dark Gray**, **Black**, or **Choose Color…** for any other, which is
then listed as **Custom**. The axes, titles and legend turn dark or light to read on it. A chosen
background is saved with the plot and is the background of an exported picture; with **Theme**, an
export is on white.

Hover over **Fit** (or **Curve**) to see what was drawn: how many points there are, how
many rows were left out for missing values, and the fit's equation and R² (or μ and σ for a
fitted curve).

**Point cards** show a point's structure and values. Their settings are at the bottom of the
popup:

| Setting | Choices |
|---|---|
| Point cards | **On Hover** (the default): a card follows the mouse. **On Hover and Selected**: as well, each selected point keeps a card beside it. **Selected Points Only**: only the kept cards. **Off**. |
| Show | **Structure** (the drawing), **Label** (the row's first text column, such as its ID) and **Values** (the plotted columns: X, Y, color and size). |
| More columns | Tick any other columns to show on the cards. |
| Drawing size | The largest drawing: Small, Medium or Large. A smaller molecule gets a smaller card, drawn at the normal bond length so it stays sharp. |

- Kept cards are laid out together: each takes the nearest free spot around its point, never
  on another card or another selected point, with a thin line back to its point when it had
  to move away. They move with the plot when you pan or zoom. When many cards share a small
  plot their drawings get smaller, and in a very crowded plot they show text only. A card disappears when its point is deselected, filtered out or out of view.
- Cards are kept for up to 12 selected points; select more and none are kept (they would
  cover the plot). Hover still works.
- The card settings are saved with the plot.

**Template**, at the top of the popup, keeps a plot's settings for other plots and documents.
**Save as Template…** saves them under a name; choose the name in the menu to apply it. **Rename…** and
**Delete…** ask which template. Saving under a name that exists replaces that template.

- Templates are yours, not the document's: every table you open on this computer offers them.
- Columns are matched by name. Where the table has no such column, or one of the wrong type, the plot
  keeps its own column, and with it that axis's title, log scale, range and reference lines, or the
  color or size range.
- The plot's name, its card settings, the direction you look at a 3D plot from and the map of a GTM
  Landscape are not part of a template.

### Working with a plot

The toolbar in the plot's header has six buttons:

| Button | Name | What it does |
|---|---|---|
| Four arrows | Pan and Zoom | Drag to pan, scroll or right-drag to zoom, and click a point to select it. |
| Dashed box | Box Select | Drag a rectangle to select points. |
| Lasso loop | Lasso Select | Draw around points to select them. |
| Four corners | Reset View | Fits the plot to the data again. |
| Arrow into a tray | Export | Saves the plot as a picture, SVG or PDF, at the size you ask for (see below). |
| Two sheets | Copy | Puts the plot on the clipboard as a picture, at twice its size on screen. |

- The first three are modes, and the active one is highlighted. In Box and Lasso, Shift adds to
  the selection and Ctrl toggles points in or out of it.
- **Hover** over a point to see its structure and values (see Point cards above).
- The plot shows only the rows the table shows, and redraws when the data, filters or columns
  change.
- While you resize the plot's panel or the window, the plot is stretched to follow, then drawn
  properly at its new size a moment after you stop.
- Plots are saved with the document and reopen with it.
- Click a bar (bar chart) or a cell (density) to select its rows. On a radar plot, click a
  corner of a selected row's outline to select only that row.

**Export** opens a dialog:

- **Units**, **Width** and **Height** set the size, in pixels, cm or inches. The height follows the
  width: the plot keeps its shape on screen, and its text, points and lines grow with it. To change the
  shape, resize the plot's panel first.
- **Resolution** is the dots per inch of a picture.
- **Format**: **PNG** and **TIFF** are pictures, at most 12,000 pixels a side. **SVG** and **PDF** are
  drawings, which stay sharp at any size and can be edited; their size is in cm or inches.
- **See-through background** leaves the background out, to lay the plot on a colored slide.

A 3D plot is saved as PNG or TIFF, at most 8,000 pixels a side. Export and Copy both include the cards
shown on the plot, and are on white unless the plot has a background color of its own.

### 3D plots

**Plot ▸ 3D Scatter** draws three number columns (X, Y and Z, set with the cog) in a
cube. Each axis is scaled to the cube's side, so columns with very
different ranges share the space; the lowest and highest values are written at the ends of
each axis. **Color** takes a number or text column, **Size** a number column. **Drop lines**
draws a line from each point down to the floor, so heights read at a glance (above 20,000
points, only for the selected ones).

**Plot ▸ 3D Landscape** is an activity landscape (Peltason and Bajorath, 2007). Set **X** and
**Y** to the plane, usually the two columns of a Dimensionality Reduction map, and **Height** to the
activity. The surface at each point of a grid is the weighted mean of the compounds near it,
colored by height; where no compound is near, the surface is left open rather than made up.
Smooth plateaus are regions where structure changes alter activity little; sharp peaks
beside valleys are activity cliffs. **Grid** sets the cells along each side (Auto picks from
the number of compounds). The compounds stand on the surface and select as on any plot.

The 3D plots use the same toolbar as the 2D ones:

| Button | Name | What it does |
|---|---|---|
| Arrow round a circle | Turn | Drag to turn the cube, right-drag (or Shift-drag) to move it, scroll to zoom, click a point to select it. |
| Dashed box | Box Select | Drag a rectangle to select the points inside it, as seen from where you look. |
| Loop | Lasso Select | Draw round points to select them, as seen from where you look. |
| Four corners | Reset View | Looks at the cube from the start position again. |
| Arrow into a tray | Export | Saves the view as a PNG or TIFF picture, at the size you ask for. |
| Two sheets | Copy | Puts the view on the clipboard as a picture. |

- Shift adds to the selection; ⌘/Ctrl toggles. Hover over a point to see its card; point
  cards beside selected points follow them as you turn the cube.
- The plot is saved with the document, with the direction you were looking from.

### Constellation Plot

**Plot ▸ Chemical Space ▸ Constellation Plot** shows the analog series in a set and how they relate
(Naveja and Medina-Franco, *Front. Chem.* 2019, 7, 510).

- **Cores.** Each compound is cut at its retrosynthetic (RECAP) bonds. Every fragment that
  keeps at least two thirds of the compound's heavy atoms is one of its cores, and so is the
  compound itself. Attachment points become hydrogens. This is the compound–core relationship
  (CCR) method of Naveja et al., *ACS Omega* 2019, 4, 1027.
- **Analog series.** Compounds that share a core, directly or through other compounds, form
  one analog series. Series are numbered from the largest.
- **The plot.** Each circle is a core shared by at least **Min compounds** compounds. Of cores
  that hold exactly the same compounds, only the largest is shown. Circles are placed by the
  cores' Morgan fingerprints (radius 2) on a t-SNE map, so similar cores sit together. A
  circle's size is its number of compounds. Gray lines join cores that share a compound.
- **Color.** Choose a number column and a **Summary** (Mean, Median, Minimum, Maximum or
  Count) to color each core by its compounds' values. A core whose compounds have no value
  is gray. The Mean of a column of 0 and 1 is the share of actives.

| Setting | What it does |
|---|---|
| Structure | The structure column whose cores are found. |
| Map | t-SNE (the default), UMAP or PCA. Under five cores the map is PCA. |
| Min compounds | Cores shared by fewer compounds are left out (2 to start). |
| Core size | The share of a compound's heavy atoms a core must keep (67 % to start, as in the paper). |
| Series labels | Writes each series' number beside its largest core (up to 400 cores). |

- Cores are found in the background for the rows the table shows. A new plot opens once they
  are ready, with the job in the status bar meanwhile (canceling it opens no plot); afterwards
  the plot says "Finding cores…" while they are found again. Each structure's cores are
  remembered, so changing a filter or Min compounds only regroups and maps them again.
- Click a core, or box or lasso several, to select their compounds' rows. A core holding a
  selected row is ringed.
- Hover over a core to see its structure, its series, its number of compounds and its
  summary value.
- The settings are saved with the plot, and the cores are found again when the document
  reopens.

### Chemical Space Network

**Plot ▸ Chemical Space ▸ Chemical Space Network** draws each compound as a point and joins the ones
that are alike (Maggiora and Bajorath, *J. Comput.-Aided Mol. Des.* 2014, 28, 795; Zwierzyna et al.,
*J. Comput.-Aided Mol. Des.* 2015, 29, 113).

- **Edges.** **Similarity** joins every pair whose Tanimoto similarity (on the chosen
  **Fingerprint**, Morgan radius 2 to start) reaches the **Threshold**. **Nearest Neighbors**
  joins each compound only to its most similar compounds (**Neighbors**, 3 to start) that reach
  the threshold, as DataWarrior's activity-cliff map does: a large series stays readable, since
  no compound gets more than a few edges of its own. **Matched Pairs** joins every matched
  molecular pair, as in Analyze ▸ SAR ▸ Matched Pairs.
- **Separate by** keeps only edges between compounds with the same value in a column (an assay,
  a target); compounds with a blank value get no edges.
- **Layout.** Each connected cluster is laid out by force, so tightly joined compounds sit
  together, and the clusters are placed in rows, largest first. With Nearest Neighbors edges, the
  more alike two compounds are, the harder their edge pulls (up to three times as hard for
  twins as at the threshold), so near twins sit closest. Compounds with no edge
  (singletons) come after them, in rows; untick **Singletons** to leave them out.
- **Color and Size** work as on a scatter plot. **Edge color** colors each edge by its
  similarity, by the difference in the two compounds' Color values, or by their **SALI**,
  |difference| / (1 − similarity) (see [Activity Cliffs](#activity-cliffs-sali)): a large
  difference between alike compounds is an activity cliff.
- More than 50,000 pairs at the threshold make a network too dense to read, so the plot stops
  and says so: raise the threshold.

| Setting | What it does |
|---|---|
| Structure | The structure column. |
| Edges | Similarity, Nearest Neighbors or Matched Pairs. |
| Neighbors | How many of its most similar compounds each compound is joined to (1–10, 3 to start). Nearest Neighbors only. |
| Threshold | The similarity a pair needs (0.65 to start). Similarity and Nearest Neighbors. |
| Fingerprint | The fingerprint similarity is measured on (Tanimoto). Similarity and Nearest Neighbors. |
| Separate by | A column: only compounds with the same value in it are joined. |
| Edge color | Plain, Similarity, Activity Difference or SALI (of the Color column; SALI needs Similarity or Nearest Neighbors edges). |
| Singletons | Draws compounds with no edge. |

### TMAP

**Plot ▸ Chemical Space ▸ TMAP** lays a large set out as a tree (Probst and Reymond, *J. Cheminf.*
2020, 12, 12). Each compound is joined to its most similar compounds (**Neighbors**, by the
**Fingerprint**); the tree keeps the shortest of those links that join every compound once, and is
laid out so that each compound sits on a branch beside its closest relatives. Series show as
branches; distances between far branches mean little.

- **ECFP4** (the default) compares Morgan fingerprints, radius 2, by Tanimoto, as the
  similarity tools do. Up to 10,000 compounds the neighbors are exact. Larger sets find them
  with MinHash and a forest of sorted prefixes, as TMAP does, then check them with the exact
  similarity: about nine in ten of the true ten nearest are found. 50,000 compounds take about
  12 seconds, 250,000 about a minute (and about 1.2 GB of memory).
- **MHFP6** is the fingerprint TMAP was designed with (Probst and Reymond, *J. Cheminf.* 2018,
  10, 66): each compound's substructures up to three bonds from an atom, written as SMILES,
  reduced to 256 MinHash values. Two compounds' similarity is the share of values they agree
  on, an estimate of the overlap of their substructures. Its values go straight into the
  forest at every size. Working out MHFP6 is much slower than ECFP4: about a minute for 50,000
  compounds and four for 250,000.
- If some compounds share no neighbor with the rest, there are several trees, placed side by
  side.

| Setting | What it does |
|---|---|
| Structure | The structure column. |
| Neighbors | How many most similar compounds each is first joined to (10 to start). |
| Fingerprint | **ECFP4** or **MHFP6**: what makes compounds neighbors. |

Both plots:

- are built in the background for the rows the table shows, and are built again when a filter
  changes. A new plot opens once it is built, with the job in the status bar meanwhile
  (canceling it opens no plot); afterwards the plot says "Finding neighbors…" while it is
  built again;
- select rows as a scatter plot does (click, box, lasso), and the table scrolls to them; hover
  shows the row's card and how many edges it has;
- are drawn the same way every time, so a reopened document shows the same picture.

### Activity Cliffs (SALI)

Plot ▸ Activity Cliffs… finds similar compounds with very different activity and opens them in
one pane, as a SAS map or as a table of the pairs.

    SALI = |Δactivity| / (1 − similarity)

The dialog:

- Only pairs at least **Min. similarity** alike are considered.
- **Identical: Skip identical fingerprints** ignores salts and stereoisomers, which would otherwise divide
  by zero.
- **More Options ▸ Separate by** compares only compounds with the same value in a column (an
  assay, a target, a species), so activities measured in different assays are never set
  against each other. Compounds with a blank value are left out of the pairs.
- Each compound's highest SALI goes in a **Max SALI** column, and the partner it reaches it
  with in **Cliff Partner**.

The pane opens on the **SAS map** (structure–activity similarity map; Shanmugasundaram and
Maggiora, 2001): one point per pair (up to 200,000), at its similarity (across) and the size of
its activity difference (up), colored by SALI. Two dashed lines split it into four: similar
pairs with very different activity are **Activity Cliffs** (top right), similar pairs with
similar activity **Smooth SAR** (bottom right), dissimilar pairs with similar activity
**Scaffold Hops** (bottom left), and the rest **Nondescript** (top left). Like the other plots,
the map follows the theme and is exported on white.

The buttons in the pane's header change with the view. **Switch View**, at the right next to
the cog, stays in the same place in both views:

| Button | Name | View | What it does |
|---|---|---|---|
| Four arrows | Pan and Zoom | Map | Drag to pan, scroll or right-drag to zoom; click a pair to select its two compounds. |
| Dashed box | Box Select | Map | Drag a rectangle to select the compounds of the pairs inside. |
| Lasso loop | Lasso Select | Map | Draw around pairs to select their compounds. |
| Four corners | Reset View | Map | Fits the map to the pairs again. |
| Arrow into a tray | Export | Map | Saves the map as PNG or SVG, with the cards pinned on it. |
| Pointer | Select Compounds | Table | Selects both compounds of the chosen pairs. |
| Two sheets | Copy | Table | Copies the chosen pairs as text, or every listed pair when none is chosen. |
| Grid / axes with points | Switch View | Both | Shows the pairs as a table, or the SAS map again. |

- In Box and Lasso, Shift adds to the selection and Ctrl toggles compounds in or out of it.
- Pairs have **point cards**, as plot points do (see Point cards above): the pair's two
  compounds side by side, laid out alike with the atoms each lacks highlighted (plain drawings
  for a moment while the pair is laid out), over their names, similarity, activities and SALI.
  At first a card shows on hover, and a clicked pair keeps its card beside it. Clicking a point
  also chooses it in the table (if it is among the pairs listed).
- Pairs chosen in the table, and pairs whose two compounds are both selected elsewhere, are
  ringed on the map.
- The cog holds the map's own options, then the card options a plot has:
  - **Title**: text drawn above the map, kept in an exported picture.
  - **Similar at** (0.7 or the Min. similarity, whichever is higher) and **Large Δ** (at first
    the standard deviation of the activities): where the two guide lines sit.
  - **Color by**: SALI (the default), Similarity, |Δ activity|, or the **Higher** activity of
    the pair's two compounds, which shows whether the steepest cliffs are among your best
    compounds. The color bar is titled to match.
  - **Colors**: the color scale. **Log scale** colors by the base-10 logarithm instead (the bar
    reads "log₁₀ SALI"): SALI is skewed by nearly identical pairs, and the log keeps the few
    steepest from washing out the rest. Values at or below zero are gray.
  - **Guides and quadrants**: the two dashed lines and the quadrants' names, each with how many
    pairs it holds ("Activity Cliffs (37)"); the counts follow the lines as you move them. A
    pair on a line counts as similar, or as large.
  - **Point size** (2 to 20 px, 6 at first) and **Opacity** (80% at first): smaller, fainter
    points show where thousands of pairs crowd together.
  - **Point cards**: On Hover, On Hover and Selected (the default), Selected Points Only or
    Off. Selected means each ringed pair keeps a card beside it, up to 12; with more ringed
    pairs none is pinned.
  - **Show**: Structure (the two drawings), Label (the two names) and Values (similarity, the
    two activities and SALI).
  - **More columns**: other columns, shown for both compounds ("MW: 320 → 345").
  - **Drawing size**: Small, Medium or Large, for each of the two drawings.

The **table** shows the steepest pairs (up to 2,000) side by side. The second compound is drawn
in the same orientation as the first, on the part they share (their maximum common
substructure, found within a second), and the atoms each has that the other lacks are
highlighted. Pairs are laid out in the background as they scroll into view, so a pair's names
may show for a moment before its drawings. Columns are only as wide as they need. Double-click
a pair to select both its compounds; **Select Compounds** and **Copy** are also on the
table's right-click menu.

Double-click the pane's title ("Activity Cliffs: pIC50") to rename it, as you would a plot
(see [Naming a plot](#naming-a-plot)). The pane is saved with the document, with its name, the
view shown, its title, both lines, the color options, the guides, the point size and opacity,
and the card options. On reopening, the analysis reruns on the same rows (the
pane shows "Recalculating…" meanwhile).

### MedChem plots

The Plot ▸ MedChem menu has three plots. Each one first calculates any properties it needs that
are not already columns, then plots them. To calculate them again anyway, tick **Recalculate
existing columns** under **More Options**. Hover over **Plot** for what the plot shows.

| Plot | Axes | What it shows |
|---|---|---|
| BOILED-Egg | WLOGP against TPSA | The white predicts gut absorption; the yolk, brain penetration (Daina & Zoete 2016). |
| Golden Triangle | MW against logP | The region favored for permeability and clearance (Johnson et al. 2009). |
| Lipophilic Efficiency (LipE) | Potency (pActivity) against logP | Lines of equal LipE = pActivity − logP. |

Each one opens as a plot kind of its own (BOILED-Egg, Golden Triangle or LipE under **Plot** in
the plot's settings), colored by the column the tool wrote. Its axes are fixed: there are no X,
Y, **X title** or **Y title** settings, and the axes are named after their columns. A LipE plot
keeps **pActivity**, the activity column on Y. Color, Size, Fit and Legend work as on a scatter
plot. Choosing one of these kinds on a table without its columns shows which are missing; run
the tool from Plot ▸ MedChem to calculate them. Documents saved with the older **Guide**
setting reopen as the matching kind.

---

## 10. Chemistry: descriptors, pKa, standardizing, conformers and retrosynthesis

### Calculate Descriptors (Ctrl+Shift+D)

Chemistry ▸ Calculate ▸ Descriptors…

Pick a structure column, the rows (All, Shown or Selected), and the properties you want.
Nothing is ticked the first time the dialog opens; after a run it keeps what you ticked
until the app closes. Only the Physicochemical group starts open; click a group to open it.
The list is at the right, and **Selected** at the left names everything ticked, in folded groups
too; double-click a name there to untick it. **Find** narrows the list and opens every group with
a match; **All** and **None** tick or untick every descriptor.
Each property becomes a number (or text) column; the scaffolds become structure columns. An
existing column is never replaced: calculating MW again adds "MW (2)".

| Group | Descriptors |
|---|---|
| Physicochemical | MW, Exact Mass, cLogP, cLogD 7.4, LogS (ESOL), TPSA, TPSA (N,O,S,P), Molar Refractivity, Labute ASA, Fsp3 |
| Ionization | pKa (most acidic), pKa (most basic), Charge @ pH 7.4, % Neutral @ pH 7.4 |
| Drug-likeness | QED, SAScore, Ro5 Violations, Ro5 Pass, CNS MPO, BBB Score, AB-MPS |
| Counts | HBD, HBA, NH/OH Count, N+O Count, Rotatable Bonds, Heavy Atoms, Heteroatoms, Valence Electrons, Net Charge |
| Rings | Rings, Aromatic Rings, Aliphatic Rings, Saturated Rings, Spiro Atoms, Bridgehead Atoms |
| Atom Counts | C, N, O, S, P, F, Cl, Br, I |
| Complexity | Bertz Complexity, Balaban J, Hall-Kier Alpha, Kappa 1–3 |
| Partial Charges | Max/Min Partial Charge, Max/Min Abs Partial Charge |
| MOE-type (VSA) | SlogP_VSA1–12, SMR_VSA1–10, PEOE_VSA1–14, EState_VSA1–11, VSA_EState1–10 |
| 3D Shape | PMI 1–3, NPR1, NPR2, PBF, Radius of Gyration, Asphericity, Eccentricity, Spherocity Index, Inertial Shape Factor |
| Scaffolds | Murcko Scaffold, Generic Scaffold, Strict Murcko Scaffold, Strict Generic Scaffold |
| Identifiers | Canonical SMILES, InChIKey, InChI, Formula |

- **pKa-based values.** The Ionization group, cLogD 7.4, CNS MPO, BBB Score and AB-MPS use
  chemsuite pKa (see [Predict pKa](#predict-pka)), which takes seconds per molecule. For CNS MPO and BBB Score, a compound with no basic site is scored as if its most
  basic pKa were 2.
- **SAScore** is the synthetic accessibility score of Ertl and Schuffenhauer (2009): 1 (easy
  to make) to 10 (very hard), from how common the molecule's fragments are in known compounds
  and a penalty for size, stereocenters, macrocycles and unusual ring fusions. Most drug-like
  compounds score 2-4.
- **3D shape descriptors** use a 3D structure when the cell has conformers, with all its
  hydrogens: they carry mass, and without them PMI and PBF can be a tenth to over half too
  low. A structure read without some of them (a pose with only polar hydrogens, say) gets
  the missing ones placed before it is measured; the table is not changed.
- **Every other descriptor** sees a 3D structure as drawn: without its explicit hydrogens or
  its conformers, so it gives what the same compound's 2D cell gives. **InChI** and
  **InChIKey** in particular keep a stereocenter or double bond the structure leaves undefined
  undefined, rather than reading it from the first conformer's geometry; the Calculator, Copy As
  and InChI export give the same. A structure read from a file, taken from a protein or docked
  has its stereo set from its own geometry, so its InChI says which isomer it is.
- **MOE-type (VSA)** are Labute's binned surface-area descriptors (2000), with MOE's names and
  bins, computed by RDKit (MOE itself is not needed; values can differ slightly from MOE's).
  Each sums the surface area of the atoms whose property (Crippen logP, molar refractivity,
  Gasteiger charge or E-state) falls in one range; VSA_EState sums E-states over atoms binned
  by surface area. A column's tooltip gives its range.
- **Scaffolds.** The Murcko Scaffold is the Bemis–Murcko framework: the rings, the linkers
  between them, and the atoms double-bonded to them (a ring C=O stays). The Generic Scaffold
  is the same framework with every atom carbon and every bond single. The **Strict Murcko
  Scaffold** is the framework as Bemis and Murcko first defined it (1996): rings and linkers
  only, so a ring or linker C=O becomes CH2 and 2-pyridone becomes a dihydropyridine. The
  **Strict Generic Scaffold** (the cyclic skeleton) makes that carbon-only with single bonds:
  unlike the Generic Scaffold, which turns a ring C=O into a methyl branch, it groups
  cyclohexanone with cyclohexane. A compound with no ring has a blank scaffold.
- **Canceling** keeps the rows already calculated.

### Structural Alerts

Chemistry ▸ Calculate ▸ Structural Alerts…

Flags substructures that are known to interfere with assays, react indiscriminately or make
a poor lead. Pick a structure column, the rows (All, Shown or Selected) and the filter sets to
match (PAINS, Brenk and NIH are ticked the first time); **All** and **None** tick or untick
every set at once. Each set becomes a number column of how many of its alerts the row hits and
a text column naming them, separated by "; ".

| Set | Columns | What it covers |
|---|---|---|
| PAINS | PAINS Alerts, PAINS Alert Names | 480 pan-assay interference substructures (Baell & Holloway 2010), families A, B and C together. |
| Brenk | Brenk Alerts, … | 105 reactive, toxic or metabolically unstable groups unwanted in a screening library (Brenk et al. 2008). |
| NIH | NIH Alerts, … | 180 reactive and assay-interfering groups from the NIH Chemical Genomics Center. |
| ZINC | ZINC Alerts, … | 50 drug-likeness and reactivity filters used to build the ZINC database. |
| Glaxo | Glaxo Alerts, … | 55 Glaxo Wellcome hard filters for unsuitable leads (Hann et al. 1999). |
| Dundee | Dundee Alerts, … | 105 University of Dundee filters for neglected-disease screening libraries. |
| BMS | BMS Alerts, … | 180 Bristol-Myers Squibb HTS deck filters (Pearce et al. 2006). |
| MLSMR | MLSMR Alerts, … | 116 NIH Molecular Libraries Small Molecule Repository exclusion filters. |
| Inpharmatica | Inpharmatica Alerts, … | 91 unwanted-fragment filters from Inpharmatica. |
| SureChEMBL | SureChEMBL Alerts, … | 166 filters for fragments SureChEMBL does not count as MedChem-friendly. |
| LINT | LINT Alerts, … | 57 Pfizer LINT filters. |

- **The patterns** are RDKit's own filter catalogs; the sets overlap, and a compound often hits
  the same group in several of them under different names (a catechol is "catechol A" in PAINS
  and "catechol" in Brenk).
- **An alert is a warning, not a verdict.** Many marketed drugs hit one. Use the columns to
  sort, filter or color a plot, and look at what was matched before dropping a compound.
- **Matching** is on the structure as drawn, without explicit hydrogens, so a structure read
  from a file or made 3D gives what the same compound's flat cell gives. Blanks and structures
  that cannot be read are left blank, not zero.
- **Canceling** keeps the rows already matched.

### Predict pKa

Chemistry ▸ Calculate ▸ pKa… predicts pKa values with **chemsuite pKa**, chemsuite's own model:
the Uni-pKa method (Luo et al., JACS Au 2024) on the Uni-Mol network (Zhou et al., ICLR 2023),
trained on pKaHub's aqueous pKa data. It gives a free energy for every protonation state
(microstate) of the whole molecule, so sites that affect each other, as in zwitterions and
polyamines, are handled together. On held-out test sets (SAMPL6–8 and Novartis acids and
bases) its error is RMSE 0.81 pKa units.

- **The model** (88 MB) comes with chemsuite and needs no network. The first prediction
  unpacks it once into chemsuite's cache folder (about 190 MB on disk), and every worker
  process then shares that one copy rather than loading its own.
- **Speed.** About 1 s for a small molecule and 4–20 s for a drug-sized one, which has more
  protonation states. Rows run in parallel across the worker processes, and progress counts
  rows as they finish.
- **Input.** A structure column and the rows. Salts are reduced to the largest fragment and
  charges are neutralized before prediction, so a sodium salt gives its parent acid's values.
- **pH.** Charge, % neutral, cLogD and the major species are given at this pH (default 7.4).
  The protonation states considered start at net charges −1 to +1, and widen, up to −4 and +3,
  while more than 1% of the molecules sit at the end at this pH. So a pKa between charges
  that are not populated at the pH (a dication's, near pH 7) may be listed only at another pH.
- **Columns** (choose any):

  | Column | Meaning |
  |---|---|
  | pKa (most acidic) | The lowest acid pKa. Blank without an acid step. |
  | pKa (most basic) | The highest pKa of a protonated base (the strongest base). Blank without a base step. |
  | pKa Values | Every pKa, lowest first, each marked acid or base, for example glycine's "2.11 (acid), 9.76 (base)". |
  | Charge @ pH, % Neutral @ pH | Mean net charge, and the share of molecules with no site ionized. Zwitterions count as ionized; a permanent charge (a quaternary nitrogen) does not. |
  | cLogD *pH* | Crippen cLogP of the neutral parent plus log10(fraction neutral). |
  | Major Species @ pH | The most populated protonation state, as a structure column. |

  Each run writes new columns and never changes an earlier run's. When a name is already
  taken, all the columns of the run get the same suffix, (2), (3)…, so they read as a set:
  `pKa (most acidic) (2)` and `cLogD 7.4 (2)` come from the same run.

- **Macroscopic pKa values.** Each pKa is a step in net charge, between all the states of one
  charge and all those of the next. It is marked by the atom that loses the most hydrogen
  across the step: a base when that atom is positively charged before it loses it, an acid
  otherwise. So glycine's carboxylic acid is an acid and its ammonium a base.
- **Limits.**
  - A molecule with more than 48 protonation states is left blank; widening stops before it
    would pass 48, so a polyphosphate may lack its last pKa.
  - States that protonate an oxygen or sulfur (a carbonyl, an alcohol) are left out: their
    pKa values lie below about −2, where the model was not trained.
  - Because only the neutral form is assumed to partition, cLogD of zwitterions and of
    strong acids and bases comes out far lower than measured.
  - Treat the values as screening estimates, not measurements.
- **Canceling** keeps the rows already predicted.

### Sites of Metabolism

Chemistry ▸ Calculate ▸ Sites of Metabolism… ranks the atoms of each structure by how likely a
cytochrome P450 isoform is to metabolize them. The model is chemsuite's own: a gradient boosting
machine over 34 cheap atom descriptors (element, hybridization, ring and valence context,
Gasteiger charge, E-state and Crippen contributions) plus the isoform, trained on the measured
sites of 679 compounds across the nine isoforms. It comes with chemsuite, needs no network, and
scores a molecule in about a millisecond.

- **Isoforms.** CYP3A4, 2D6, 2C9 and 1A2 are on by default; 2A6, 2B6, 2C8, 2C19 and 2E1 are under
  More Options. Each isoform gets its own columns. The model scores them all at once, so asking
  for more of them costs almost nothing.
- **Input.** A structure column and the rows. Hydrogens are not sites: explicit ones are ignored,
  and only heavy atoms are scored. Salts are not reduced for you — run Standardize first if your
  structures have counter-ions, because the model was trained on single, neutralized fragments.
- **Columns** (choose any):

  | Column | Meaning |
  |---|---|
  | Top Site *(isoform)* | The highest-scoring atom, named by its element and its index in the structure, for example `C7`. Atoms that score identically, such as the two methyls of an isopropyl group, are reported by the lower index. |
  | Score *(isoform)* | That atom's score, 0 to 1. |
  | Sites *(isoform)* | The three highest-scoring atoms, best first, each with its score: `C7 0.59, C18 0.04, C19 0.04`. |
  | Applicability *(isoform)* | The share of the top atom's surroundings the model saw while training, 0 to 1. Below 1 means the molecule is unlike the training set at that atom, so trust the ranking less. |

  Each run writes new columns and never changes an earlier run's. When a name is already taken,
  all the columns of the run get the same suffix, (2), (3)…

- **How accurate it is.** Measured over ten random splits that keep every isoform of a molecule
  on one side of the split, so the numbers describe a molecule the model has never seen:

  | | top-1 | top-2 | top-3 | MCC |
  |---|---|---|---|---|
  | All isoforms | 0.60 | 0.73 | 0.81 | 0.47 |
  | CYP3A4 | 0.53 | 0.67 | 0.76 | 0.44 |
  | CYP2D6 | 0.59 | 0.73 | 0.82 | 0.42 |
  | CYP2C9 | 0.62 | 0.74 | 0.83 | 0.46 |
  | CYP1A2 | 0.62 | 0.74 | 0.83 | 0.47 |

  So the measured site is the top-ranked atom about three times in five, and among the top three
  atoms about four times in five. CYP3A4 is the weakest isoform even though it has the most data:
  it is the promiscuous one, with the largest substrates.

- **What counts as a site.** Only *primary* sites of metabolism — the dominant route reported for
  a compound. Published figures for other tools usually count secondary and tertiary annotations
  as hits too, which raises top-1 by about 0.10, and most of them are measured on splits that put
  one isoform of a molecule in training and another in the test set, which raises it further. The
  numbers above do neither, so they are lower than published ones and not comparable with them.
- **Limits.**
  - Scores rank the atoms of one molecule. They are not probabilities you can compare between
    molecules, and they do not say whether the compound is a substrate at all.
  - The isoform matters less than the molecule: the same atom often leads for every isoform.
  - Phase II metabolism (glucuronidation, sulfation), non-P450 enzymes and the structures of the
    metabolites themselves are out of scope.
  - Treat the ranking as a screening aid, not a measurement.
- **On the structures.** When a run finishes, the sites of the most prescribed isoform you
  asked for (CYP3A4 first, then 2D6, 2C9, 1A2, else the first isoform of the run) are marked on
  that structure column's drawings: the ranked Sites column if you asked for it, otherwise the
  Top Site column. That is how you see which atom `C7` means, since the table does not number
  atoms; hover over the cell for a larger drawing with the same atoms marked. Right-click the
  structure column's header for **Highlight Atoms ▸** to mark another isoform's column
  instead, or Data ▸ Search ▸ Clear Highlighting to stop.
- **One molecule at a time, every atom:** the Browser's
  [Sites of Metabolism overlay](#sites-of-metabolism-in-the-browser) scores the row you are
  looking at and lists all of its atoms for any isoform, without a run and without columns.
- **Canceling** keeps the rows already found.

### Standardize

Chemistry ▸ Standardize prepares structures for docking, or for any work that needs
one consistent form of each molecule. It runs the usual preparation steps in this order, the
order of the ChEMBL structure pipeline and RDKit's MolStandardize:

| Step | Default | What it does |
|---|---|---|
| Clean up | On | Removes explicit hydrogens, disconnects metals bonded to N, O or F, draws functional groups one way (for example a charge-separated pyridone becomes the pyridone), and puts charges on the strongest acid. |
| Strip salts | On | Keeps the largest organic fragment: a hydrochloride gives the free base, a hydrate the parent. |
| Neutralize | On | Adds or removes hydrogens so that charges cancel. Quaternary nitrogens stay charged. |
| Remove isotopes | Off | Deuterium becomes hydrogen, ¹³C becomes carbon. |
| Canonical tautomer | Off | One consistent tautomer per molecule (RDKit), so duplicates collapse. It is not necessarily the most stable or the bioactive form. If the canonical tautomer would lose any drawn stereo, the drawn tautomer is kept. |
| Protonate at pH | Off | The most populated protonation state at the pH (default 7.4), from chemsuite pKa (see [Predict pKa](#predict-pka) and its limits). It is never a carbanion. Kept counter-ions stay as they are. Without the model, Standardize cannot run with this step on. |
| Form salt | Off | Adds the counter-ion you pick and balances the charge. Runs last, so leaving **Strip salts** on switches one salt for another. |

- **Stereo** is never invented or lost. Each step keeps drawn stereocenters and double-bond
  geometry. Over the 3,024 FDA-approved structures, with every step on, no drawn stereo was
  lost. Undefined stereocenters and double bonds are listed in the notes, so you can
  enumerate or fix them before docking.
- **Output.**
  - **Write to.** **New Column** (the default) writes a new structure column named in
    **Column name** ("*column* (Standardized)" if you leave it blank); a name the table
    already holds is numbered rather than overwritten, so running again keeps what you had.
    **Source** overwrites the structures in the source column; a row that cannot be
    standardized keeps its structure.
  - A **Standardization Notes** column is always written (replaced on a rerun). It says what
    changed in each row, for example "salts stripped; neutralized; protonated at pH 7.4; net
    charge +1; 1 undefined stereocenter".
  - A **Salts** column is written whenever **Strip salts** removed something, holding the
    fragments it took (`Cl`, `[Na+]`), so a counter-ion is recorded rather than lost. Rows
    that had nothing stripped are blank, and the column is left out when no row had a salt.
  - Undo restores the table in one step.
- **Form salt** takes the parent to its salt form, the opposite of stripping.
  - **The counter-ion** list holds the common ones: hydrochloride, hydrobromide, sulfate,
    phosphate, mesylate, tosylate, besylate, trifluoroacetate, acetate, citrate, fumarate,
    maleate, succinate, tartrate, oxalate, sodium, potassium, lithium, calcium, magnesium,
    zinc, ammonium, choline, meglumine and tromethamine. **×** sets how many go on.
  - **The charge is balanced.** An acid's ion (chloride, mesylate) protonates the strongest
    base in the molecule; a base's ion (sodium, calcium) deprotonates the strongest acid.
    Charge the molecule already carries counts, so a quaternary ammonium just gains its ion.
  - **The strongest site** is chosen by group: for bases, guanidine, then amidine, aliphatic
    amine, aromatic nitrogen, aniline; for acids, sulfonic acid, then carboxylic acid,
    tetrazole, acyl sulfonamide, phosphonic acid, phenol. It is the usual ordering of these
    groups, not a pKa calculation; [Predict pKa](#predict-pka) does that.
  - **A multiply charged ion repeats the molecule** when one copy cannot balance it, so
    ethylamine and sulfate give the 2:1 salt, and acetic acid and calcium the calcium diacetate.
  - **A molecule with no suitable site is left alone**, and its notes say "no site for a
    hydrochloride salt".
- **Next steps.** For docking, follow with [Generate Conformers](#generate-conformers) for 3D
  coordinates. Standardized structures carry no explicit hydrogens; docking programs add them.
- **Canceling** keeps the rows already standardized.

### Generate Conformers

**Chemistry ▸ 3D ▸ Generate Conformers…** generates 3D conformers with one of two **Generators**:

- **CONFORGE (CDPKit)**, the default: builds conformers from fragment and torsion libraries
  and scores them with MMFF94s (Seidel et al., *J. Chem. Inf. Model.* 2023, 63, 5549). It
  comes from the `cdpkit` package (LGPL-2.1), which installs with chemsuite wherever CDPKit
  ships one: Windows with Python 3.12, Linux on x86-64, and Macs with Apple silicon. Elsewhere
  (Windows with Python 3.11 or 3.13, Intel Macs) the choice is grayed out and ETKDG is used.
  - It reproduced crystal poses best of the generators tested: on 3,354 drug-like PDB
    ligands (Wang et al., *J. Chem. Inf. Model.* 2023, 63, 6525), the closest of the 50
    conformers it makes by default was 0.66 Å from the crystal pose on average, and 43% of
    ligands had a conformer within 0.5 Å.
  - CONFORGE gives the same conformers every run, uses its own force field (**Optimize with**
    and **Seed** are grayed out), and applies the energy window if it is ticked.
  - Macrocycles are sampled with 200 trial conformers each, which takes several seconds per
    molecule (an 18-membered lactam: about 7 s).
- **ETKDG (RDKit)**: distance geometry, then optimization with MMFF94 (UFF where MMFF has no
  parameters). Where it is the default (no CONFORGE), the closest of 50 conformers was 0.77 Å
  from the crystal pose in the same benchmark. It is slower than CONFORGE: about 2 s a
  molecule for 50 conformers, against hundredths of a second.

- **Input:** the structure column and **All**, **Shown** or **Selected** rows.
- **Method:** the **Generator**, **Conformers** per molecule (**50** by default), **Distinct
  above** (the RMSD for two conformers to count as distinct), the force field (**Optimize
  with**), and an **Energy window**, unticked by default (tick it to drop conformers more than
  that many kcal/mol above the lowest). The random **Seed** is under **More Options**.
  - The defaults are the benchmark's most accurate settings: the energy window throws away
    conformers close to the crystal pose, costing 0.02 Å at 50 conformers and 0.04 Å at 250,
    and asking CONFORGE for 50 rather than 10 costs no measurable time. Tick the window when
    you want only low-energy conformers rather than the best coverage of poses.
- **Output.** The conformers go into one 3D structure column, lowest energy first. **Write
  to** chooses **New Column** (the default) or **Source**.
  - **New Column:** **Column name** is what it is called, **Conformers** unless you say
    otherwise; a name the table already holds is numbered rather than overwritten, so running
    again keeps what you had.
  - **Source** replaces the structures of the input column with their new conformers, to
    regenerate or enlarge a conformer column in place, say; a row that cannot be embedded
    keeps its structure. Undo restores the column.
  - Nothing else is added: a 3D column draws the same flat picture as the column it came
    from, so each of its cells carries a small badge in its top right with how many
    conformers it holds — a single pose reads `1`, an ensemble its count. Right-click such a
    cell and **Browse** to step through them in 3D.
  - Each conformer keeps its energy (kcal/mol, from MMFF94, UFF or CONFORGE's MMFF94s), its
    **ΔE** above the molecule's lowest conformer and its Boltzmann **population** at 298.15 K
    over the conformers kept. They are saved with the document, listed in the
    [Browser](#browser), written by [Export Conformers](#export-conformers-sdf) and carried
    onto superposed poses.
  - Energies compare conformers of the same molecule only. The populations come from
    gas-phase force-field energies, which favor intramolecular hydrogen bonds, so read them as
    a rough guide.
  - ETKDG with **Optimize with** set to none stores no energies. Conformers made by an
    earlier version of chemsuite, or read from a file, have none either; generate them again
    to get them. Standardize and Predict pKa drop the energies of a structure they change.
  - Running again writes a new column ("Conformers (2)"); earlier conformers are kept.
- **Canceling** keeps the molecules already done.
- A structure ETKDG cannot embed, or not within a minute (it tries twice: from its own
  geometry, then from random coordinates), gets no conformers; the message at the end says
  how many structures could not be embedded.

### Export conformers (SDF)

Writes every conformer as its own SD record, carrying the row's other columns. Choose **All**,
**Shown** or **Selected** rows (Selected when rows are selected), then **Export** asks for the
file.

**Hydrogens** sets what is written: **As Stored** (the default) writes each structure as the
table holds it, **Add** writes every hydrogen, placing missing ones on each conformer, and
**Remove** writes heavy atoms only (deuterium and hydrogens that define stereo stay). The
table itself is not changed. Conformers made by Generate Conformers already carry every
hydrogen.

Each record has a **Conformer** field numbering it (when the row has several). Conformers that
carry energies also get **Energy (kcal/mol)**, **Relative Energy (kcal/mol)** (ΔE above the
lowest), **Population (%)** and **Force Field**.

### Superpose

**Chemistry ▸ 3D ▸ Superpose…** moves molecules onto a reference in 3D, or lines up each
row's conformers on its first, optionally on a substructure you choose, into a new column or
back over the structures themselves. To view a conformational analysis on a reference, say,
superpose the conformer column onto it keeping **All Conformers**, and step through or overlay
them in the [Browser](#browser).

- **Input:**
  - **Structures:** the column to superpose (a 3D column, if there is one, at first), and
    **All**, **Shown** or **Selected** rows.
  - Every 3D conformer a row holds is tried, and the one that fits best is kept. A row with
    only a 2D structure gets conformers first, as Generate Conformers makes them (CONFORGE
    where it is installed, else ETKDG; how many is under **More Options**), except when
    writing to **Source**.
  - **Superpose:** **Onto a reference**, or **Each row's conformers onto its first**.
  - **Reference:** **Current row** (the table's current row: click another row while the
    dialog is open to change it), or a ligand of a protein in the viewer, in its bound pose
    ("1ATP ▸ E/ATP 355"). With the viewer closed, **Open Protein Viewer** in the list opens it. For a row, **Reference from** is the column its 3D structure is read
    from; its first conformer is used.
- **Method:**

  | Method | Fits | Scores |
  |---|---|---|
  | Substructure (MCS) | the largest common substructure of each row and the reference, atom on atom | **Core RMSD (Å)**, **Core Atoms** |
  | Substructure (core) | a core you type (SMILES or SMARTS) or draw (**Draw…**) | **Core RMSD (Å)**, **Core Atoms** |
  | Atoms (O3A) | atoms paired by type without a common core (Open3DALIGN; Tosco et al., *J. Comput.-Aided Mol. Des.* 2011, 25, 777) | **O3A Score** (higher is better), **RMSD (Å)** of the paired atoms |
  | Shape | the overlap of the two molecules' volumes (Gaussian atoms, as ROCS; RDKit's shape alignment, from PubChem) | **Shape Tanimoto** (0–1) |
  | Shape + Features | volume plus pharmacophore features: donors, acceptors, rings, charges | **Combo** (0–2: the two Tanimotos added), **Shape Tanimoto**, **Color Tanimoto** |
  | Field (Electrostatics + Shape) | the overlap of the two molecules' electrostatic potentials, with shape | **Field Similarity** (−1 to 1), **Shape Tanimoto** |

  - Symmetric cores are tried every way round, so a phenyl fits whichever way its atoms are
    numbered.
  - **Align on** (Atoms, Shape, Shape + Features and Field, and **Each row's conformers onto
    its first**; optional): a substructure you type (SMILES or SMARTS, at least 3 atoms) or
    draw. Onto a reference, each conformer is fitted atom on atom on it, and the method
    scores that pose and keeps the best-scoring conformer; O3A pairs the other atoms with
    those pairs held. It adds a **Core RMSD (Å)** column. A row without the substructure is
    fitted as if none were given, with Core RMSD left blank. (The substructure methods fit on
    their own core, so it is not offered for them.)
  - Field: each atom's partial charge (Gasteiger, or MMFF94 under **More Options**) gives a
    potential, and the overlap of the two potentials, as a Carbó index, is the field
    similarity. It starts from the best shape fits of the three best-fitting conformers,
    and from each turned half over about its axes, so it can tell a pyridine's nitrogen from
    its carbons where shape cannot.
  - **More Options:** the MCS settings (rings match rings only, complete rings only, compare
    elements, a time limit per row), the O3A atom typing (MMFF94 or Crippen), the **Feature
    weight** (Shape + Features) and **Field weight** (Field), each the share of the
    optimization given to features or field, and **Conformers for 2D rows**.
- **Output** (one undo step):
  - **Write to:** **New Column** (at first) or **Source**.
    - **New Column** writes a copy in a structure column named in **Column name** ("<column>
      superposed" if you leave it blank; a name already in the table is numbered, never
      overwritten). **Keep** chooses **Best Conformer** (each row's best-fitting conformer
      alone) or **All Conformers** (every conformer, each moved onto the reference by its own
      fit, in their stored order and with their energies).
    - **Source** moves the structures where they are: every conformer is kept and only the
      coordinates change (hydrogens added to fit are taken off again, and conformer energies
      stay). A row with only 2D, or that cannot be superposed, keeps its structure as it was.
  - **Best Conformer** (1 is the first stored) and a column for each score;
  - **Pose ΔE (kcal/mol)**: the kept conformer's energy above the lowest conformer of its
    molecule, a rough measure of strain. It is written when the conformers carry energies
    (from [Generate Conformers](#generate-conformers), or made here for 2D rows) and left
    blank for those that do not;
  - the reference itself, kept with the document so the [Browser](#browser) can show it
    with each superposed row. Rename or copy the column and the link stays.
  - A row with no structure, or that cannot be fitted (the core is not in it), is left blank;
    the message says how many.
- **Each row's conformers onto its first** fits every conformer of a row onto its first (the
  lowest in energy, for conformers from [Generate Conformers](#generate-conformers)) and
  writes **Mean Conformer RMSD (Å)** and **Max Conformer RMSD (Å)** to the first, over the
  heavy atoms (every atom with **Heavy atoms only**, under **More Options**, off). With **Align
  on**, it fits on that substructure's atoms, each paired with the same atom (where the
  substructure occurs more than once, its first match is used), and the RMSDs then say how far
  the rest of the molecule swings about it; a row without it, or with no substructure given,
  is fitted on the heavy atoms (or every atom). A structure superposed onto a reference before
  keeps its link to it. **Write to** works as above: a row with no 3D structure is left blank
  in a new column, and as it was in Source.
- **Canceling** keeps the rows already done.

### Ligand Strain

**Chemistry ▸ 3D ▸ Ligand Strain…** measures what each row's 3D geometry costs the molecule,
with **GFN2-xTB**, and writes it as a column to sort and filter on. It answers a different
question from [Torsion Strain](#torsion-strain) below: that one grades how unusual the torsions
are against crystal structures, this one is a real **energy** from a semi-empirical quantum
method. The Protein Viewer measures a docked pose the same way and with the same settings, so
one molecule's two numbers are the same number: [Ligand Strain of a
Pose](#ligand-strain-of-a-pose) there has the full account of what it means, what it is
not, and how to read it.

The number is **local**: the energy of the geometry as stored, less that of the nearest local
minimum found by relaxing it downhill. It is not measured against a conformer search, so no
conformer generator can move it. It is in **kcal/mol**, in the **gas phase**, with no entropy in
it — a strain *energy*, never a ΔG — and it is never negative.

- **Input:**
  - **Structures:** a column of 3D structures, such as conformers, docked poses or crystal
    structures. At first it is the current column if its first row is 3D, else the first column
    whose first row is. Each row is measured on its **first conformer** only — for a generated
    column that is the lowest-energy one, for a pose column the pose. Rows with no 3D structure
    are left blank and counted.
  - **All**, **Shown** or **Selected** rows.
- **Columns** (new ones each run, with a suffix when a name is taken):
  - **Ligand Strain:** the number, in kcal/mol.
  - **Strain Moved, Strain Settled:** optional. *Moved* is how far the heavy atoms travelled to
    shed the strain (Å) — **a large strain shed by a small movement is a clash, a small one shed
    by a large movement a floppy molecule**, and the two are worth telling apart. *Settled* is
    how far the restrained step itself moved them before the energy was taken.
- Under **More Options**, **Convergence** is how hard the relaxation is asked to converge;
  tighter costs more time for a strain that moves very little. The method and the solvent are
  deliberately not settings — every strain is GFN2 in the gas phase, so the column can be read
  down.
- **Most zwitterions get no strain.** With no water to hold them apart, opposite charges react as
  the molecule relaxes: the ammonium's proton crosses to the carboxylate, or a bond breaks. The
  energy is then another molecule's, so the row is refused with the bonds that changed rather
  than given a number. Rank Conformers refuses such a conformer for the same reason.
- **Hydrogens are added where a row has none**, which an SD file of crystal poses usually is,
  and the message counts those rows. They are placed on the geometry and settle with the heavy
  atoms held, so the shape being measured does not move; a strain measured on hydrogens
  chemsuite placed is a slightly different claim from one measured as deposited. For most ligands
  the two agree to a hundredth of a kcal/mol, but **distrust a sugar or another molecule with several
  free hydroxyls**: which way each one points is a guess, and it can be worth several kcal/mol.
- **Read the number against its baseline, not against zero**: on 30 ligands as the PDB
  deposited them the median is about **7 kcal/mol**, and on poses docked with Vina about **12**.
- A row xtb cannot do honestly is **refused by name** and counted while the rest are measured —
  an element GFN has no parameters for (anything past radon), unpaired electrons, or a run its
  SCF or optimizer gives up on. No number is reported for it.
- It costs about **a second and a half a row**, several rows at a time, so it is a column to run
  on a set worth looking at rather than on a whole library. **Canceling** keeps the rows already
  measured.
- xtb is not shipped with chemsuite: set its path, or fetch it, under **Settings ▸ External**
  (see [Setting up xtb](#setting-up-xtb)). Until it is, the dialog says so and will not start.

### Rank Conformers

**Chemistry ▸ 3D ▸ Rank Conformers (GFN2)…** relaxes each of a row's conformers to its own
GFN2-xTB minimum and writes the ensemble back ordered by that energy. The ensembles
[Generate Conformers](#generate-conformers) makes are ordered and populated by **MMFF94**, and
whether that order is right is exactly what a semi-empirical method is worth asking. The message
says **how many rows GFN2 put a different conformer first**, which is the answer to the question
the tool exists for.

It also answers the other thing people call ligand strain. [Ligand Strain](#ligand-strain) above
measures a geometry against its *own* nearest minimum; **Global Strain** measures it against the
*best* conformer the molecule has — the global minimum this ranking just found:

    global strain = local strain + (this geometry's own minimum − the global minimum)

The two are read side by side, and the second is never folded into the first. **A small local
strain with a large global one is a reasonable geometry of the wrong conformer** — the pose is not
bent, it is simply not the shape the molecule prefers. Global strain is never smaller than local: where
a pose relaxes to a minimum lower than any conformer's, that minimum is the best one known and there
is no gap to add.

- **Input:**
  - **Conformers:** the column to rank. Rows with no 3D structure are left blank and counted.
  - **All**, **Shown** or **Selected** rows.
  - **Measure:** an optional second column of poses or crystal structures to measure against the
    global minimum. Leave it at **None** to rank only. Global strain is not written for the
    ranked column itself — after ranking, its first conformer *is* the global minimum, so the
    number would be zero by construction.
- **Method:**
  - **Within:** only conformers this far above the ensemble's lowest are relaxed with GFN2 (10
    kcal/mol by default); the rest are left out of the ranked column and counted. The energies
    compared are MMFF94's **after relaxing a copy of each conformer**, not the ΔE the Browser
    lists: CONFORGE's conformers are not relaxed, so that ΔE is mostly atoms sitting too close,
    and the best conformer often has a large one. GFN2 still starts from the conformers as they
    are. On 29 ligands 10 kcal/mol kept GFN2's best conformer on 27; 5 costs about a third less
    and kept 23. An ensemble that carries no energies — an imported SD file of conformers — has
    **every** conformer relaxed, and the message says so.
  - **Geometries:** **Relaxed** (the default) writes the GFN2 minima themselves, so each energy
    belongs to the geometry it is reported for. **As Generated** keeps the coordinates and
    changes only the order.
- **Write to** a **New Column** (*Conformers (GFN2)* by default) or back into **Source**. New
  Column is the default so the generator's own ensemble stays in the table beside the ranked one.
  **The ranked column holds the conformers that were ranked and no others**: carrying the rest
  along would put MMFF94 ΔE and GFN2 ΔE in one list with no way to tell which is which.
- **Also ▸ Global Strain** writes the column described above, in kcal/mol, for the **Measure**
  column's geometry. It is available only when a Measure column is chosen.
- The ranked conformers carry their GFN2 energy, ΔE and Boltzmann population, and the
  [Browser](#browser)'s conformer list shows them with **GFN2-xTB** named in its header tooltips
  in place of the force field.
- **Cost.** Each conformer is a relaxation of a few seconds, several at a time, and
  the energy window does not by itself bound how many there are — a rigid molecule has one
  conformer inside 10 kcal/mol and a floppy one can have fifty. **The button states the most it can
  be before anything starts** (*Rank Up to 847 Conformers*), and the message at the end how many
  were ranked and how many the window left out. **Canceling** keeps the rows already
  ranked.
- A conformer xtb cannot do honestly is **refused by name** and counted while the rest of the
  ensemble ranks.
- xtb is not shipped with chemsuite: set its path, or fetch it, under **Settings ▸ External**
  (see [Setting up xtb](#setting-up-xtb)).

### Torsion Strain

**Chemistry ▸ 3D ▸ Torsion Strain…** grades every rotatable bond of each row's 3D structure
against crystal structures, as the Browser's [torsion mode](#torsions-in-the-browser) does for
one row, and writes the result as columns to sort and filter on. Use it to find docked poses or
conformers with torsions crystal structures almost never show.

- **Input:**
  - **Structures:** a column of 3D structures, such as conformers, docked poses or crystal
    structures. At first it is the current column if its first row is 3D, else the first
    column whose first row is. Rows with no 3D structure are left blank; the message counts
    those with only a 2D structure. When no row has one, nothing is written.
  - **All**, **Shown** or **Selected** rows.
- **Grade:** for a row with several conformers, **First Conformer** grades the first only, and
  **Least-Strained Conformer** grades each one and keeps the one with the least strain.
- **Columns** (new ones each run, with a suffix when a name is taken):
  - **Torsion Strain:** the statistical strain summed over the bonds, −RT ln of each bond's
    frequency relative to its most common angle. It ranks how unusual the torsions are; it is
    not an energy, and is best compared between poses of one molecule.
  - **Red Bonds, Amber Bonds:** how many rotatable bonds are red and amber.
  - **Worst Bond:** the bond with the most strain, as its atoms and angle (`C14–C20 0°`, atoms
    counted from zero as in the Browser's list), when it is red or amber. It is empty when
    every bond is green.
  - **Least-Strained Conformer:** which conformer was graded, counting from 1. This is only
    offered with **Least-Strained Conformer**.
- The grades, the statistics and their limits are those of the Browser's torsion mode: see
  [Torsions in the Browser](#torsions-in-the-browser).
- It grades about a thousand molecules a second.
- **Canceling** keeps the rows already done.

### Fix Bad Torsions

**Chemistry ▸ 3D ▸ Fix Bad Torsions…** turns the red bonds of each row's 3D structure to
angles crystal structures do show, and writes the result as structures. Use it on conformers
or docked poses that [Torsion Strain](#torsion-strain) marks red, to see what the molecule
looks like with those bonds where crystals put them.

**What it does to a bond.** Each red bond, worst first, is turned to the peak of its own
histogram nearest its current angle, moving the smaller side of the bond. The molecule is then
relaxed with MMFF94 (UFF where MMFF has no parameters for it) while every bond turned so far
is held at its new angle, so the clash the turn makes is taken up by the rest of the molecule.
A turn is kept only if it leaves the structure with fewer red bonds and turns no other bond
red; otherwise the bond is put back and left as it was. Every conformer of a row is fixed, and
no atom is added or removed, so a fixed structure keeps the row's atom numbering.

- **Input:** the **Structures** column and the rows, as in Torsion Strain. Rows with no 3D
  structure are left blank in a new column, and as they were in Source. When no row has one,
  nothing is written.
- **Write to:** a **New Column** (*Poses* Fixed by default) or back into **Source**. A row
  with no bond to turn is written back unchanged.
- **Bonds Fixed:** an optional column counting the bonds turned in the row, over all of its
  conformers. A bond that could not be turned without making another bond red is not counted;
  the message says how many those were.
- The grades, the statistics and their limits are those of the Browser's torsion mode: see
  [Torsions in the Browser](#torsions-in-the-browser). In particular the statistics are from
  small-molecule crystals, so a fix is a structure worth looking at, not a better answer than
  a conformer generator's or a docking program's. Nothing checks that a fixed pose still fits
  its protein.
- **Canceling** keeps the rows already done.

### Browser

The Browser is a panel that shows one row's structure at a time, drawn in **2D** or in
**3D**, starting at the table's current row. Open it with **Data ▸ Browser (Ctrl+Shift+B)**,
at the bottom of the Data menu: a new Browser opens in 2D, and an open one is brought forward
as it is. The **2D | 3D** switch at the left of its header changes only
how the row is drawn: the row, the structure column, the rows browsed and the caption stay as
they are, and a 3D view you turned is still turned when you come back to it.

- **Browsing rows:** ‹ and › under the view (or ← and →, Home and End) step through the rows
  in the table's order; type a number in the row box to jump to it. The table's current row
  moves along and scrolls to the top of the table (the table does not scroll sideways), and
  clicking a row in the table shows it in the viewer. While the Browser is open, the row it
  shows is outlined and lightly tinted in the table, and the outline moves whenever the row
  shown changes; the selection is left alone, so the outline also shows rows that are not
  selected.
  Which rows are browsed is set in the options menu (gear):
  - **Browse Selected:** only the selected rows. It starts on when the Browser is opened
    with more than one row selected, so a set picked in the table is what you step through.
  - **Browse Visible** (on by default): only the rows the filters and search show.
  - Both on: the selected rows that are shown. Both off: every row in the table.
  - Deselecting the row shown while browsing the selection moves on to the next one.
- **Selected** (the tick box under the view, or Space) adds the row to the selection or takes
  it out.
- **Caption:** column values drawn over the structure, in the corner, as the table shows
  them. Choose the columns in the options menu (an ID or name column is chosen at first, if
  there is one). The caption is the same in 2D and 3D, and is part of an exported picture.
- **Structure column:** chosen in the options menu.
- **Export…** draws the view again, with its caption, at the size you ask for, in 2D and in
  3D. The size, resolution, see-through background and file types are those of the protein
  viewer's **Image…** (see **Figures** under [Protein Viewer](#protein-viewer)).
- **Sites of Metabolism** (the ring button with one atom filled in) scores every atom of the
  row shown and lists them, best first, for the isoform in the box beside it. See
  [Sites of Metabolism in the Browser](#sites-of-metabolism-in-the-browser) below.
- The panel, its settings, 2D or 3D, the caption, the row and conformer shown, the 3D view,
  the sites overlay with its isoform, and the torsion mode with its picked bond and any bond
  turned or fixed are saved with the document. A Structure Viewer or 3D Viewer panel saved by an
  earlier version reopens as a Browser.

**In 2D** the structure is drawn as in the table, larger; ↑ and ↓ step through the rows too.
Stereocenters are labeled *(R)* or *(S)* (*(r)* or *(s)* for pseudoasymmetric centers, such as
the ring carbons of *cis*- or *trans*-4-methylcyclohexanol) and double bonds *(E)* or
*(Z)*, from RDKit's CIP labeler. Centers in an enhanced-stereo AND or OR group are labeled with
the group instead (*and1*, *or1*); undefined centers have no label.

**In 3D:**

- A row with only a 2D structure gets 3D coordinates in the background (one ETKDG conformer);
  they are not written to the table. They are made ahead for the rows either side of the one
  shown, in 2D as well, so switching to 3D or stepping on usually finds them ready.
- **Style:** Ball and Stick, Stick, Spacefill or Wire. In Stick and Wire an atom at the end of a
  double or triple bond (a carbonyl O, a nitrile N) is the bond's rounded ends, with no ball
  between them. **Hydrogens:** All, Polar (on atoms
  other than carbon) or None. **Color:** by element, or each conformer's carbons in a color of
  its own (with Overlay Rows, each row's). These options show in the options menu in 3D.
- **Conformers:** for a row with several, ‹ and › in the panel's header (or ↑ and ↓) step
  through them; the counter shows which one, and its ΔE above the lowest when the conformers
  carry energies. **Overlay** draws every conformer at once as thin sticks with polar
  hydrogens. **Align Conformers** (on by default) fits them onto the first on heavy atoms.
- **Conformer Energies** (on by default, beside ›): for conformers made by
  [Generate Conformers](#generate-conformers), a list under the view gives each conformer's
  number, **ΔE (kcal/mol)**, **Population (%)** (Boltzmann, 298.15 K), **Energy
  (kcal/mol)** and **Torsion Strain** (statistical, as in [Torsion Strain](#torsion-strain);
  not an energy). It follows the view: click a line to show that conformer; stepping moves the
  highlight. Select several lines (Shift- or Ctrl-click; ⌘-click on macOS) to overlay just those. Click a
  heading to sort, or **right-click a heading to hide or show columns**, which the document
  remembers; drag the boundary above the list to resize it. **The header tooltips name the
  method the energies come from** — the force field the conformers were generated with, or
  **GFN2-xTB** on a column written by [Rank Conformers](#rank-conformers). A GFN2 energy is a total
  one, tens of thousands of kcal/mol below zero, so it is ΔE that is worth reading there.
- **Overlay Rows** draws every row being browsed at once (all, shown or selected, as
  **Browse Selected** and **Browse Visible** set; up to 200), as thin sticks, each at the
  conformer shown, or all of its conformers with **Overlay** on too. On a column written by
  [Superpose](#superpose) it shows the poses a series takes on the reference; **Color ▸
  Carbons by Conformer or Row** gives each its own carbon color. Rows with only a 2D structure
  are left out, except the one browsed to. Stepping through rows keeps the view.
- **Show Reference** (on by default, in the options menu): the row is drawn with whatever it was
  fitted to. A row written by [Superpose](#superpose) shows the reference, as thin sticks with
  blue carbons. A row written by the [3D Pharmacophore Screen](#3d-pharmacophore-screen) shows
  the pharmacophore it was fitted to: each feature a see-through sphere as wide as its tolerance,
  in the colors the Protein Viewer draws it in, with a thin stick along the direction of a
  directed one, and the exclusion spheres in gray. The spheres own no atom, so measuring,
  Ctrl-click and the atom names under the pointer still see only the molecule.
- **Mouse:** drag to turn, right-drag, middle-drag or Shift-drag to move, wheel to zoom. Pointing
  at an atom names it (for example "N4"), by its element and its index counting from zero, as
  the Top Site, Worst Bond and other columns name atoms. Ctrl-click (⌘-click on macOS) an atom to add or remove
  its row from the selection (with Overlay Rows, the row that atom belongs to).
- **Measure** (ruler): click two atoms for a distance, three for an angle, four for a dihedral; a
  fifth click starts again.
- **Torsions** (a bond with an arrow turning around it) grades every rotatable bond of the
  conformer shown against crystal structures and colors it on the structure. See
  [Torsions in the Browser](#torsions-in-the-browser) below.
- **Each row browsed to** is turned square on (its longest direction along the panel's longer
  side), centered and fitted to the panel, and it stays fitted as the panel is resized until you
  turn, move or zoom it. Stepping through conformers keeps the view, so they can be compared.
- **Reset View** turns the molecule square on and fits it again.

3D drawing, here and in the 3D plots, uses each system's own graphics: Metal on macOS,
Direct3D on Windows and OpenGL on Linux. The 3D view is only created when you first switch to
it, so the 2D view works on any computer. On Windows, if the graphics card cannot draw 3D
(common on remote desktops, virtual machines and VDI), Windows draws it in software instead:
slower, but it works. chemsuite checks the graphics when it starts; where 3D cannot be drawn,
the viewer stays in 2D, the 3D switch and the 3D plot types are grayed out, and their
tooltips give the reason. Edit ▸ Settings ▸ General ▸ 3D graphics can force software drawing
(Windows and Linux) or turn 3D off.

#### Sites of Metabolism in the Browser

In 2D, the **Sites of Metabolism** button scores the row shown atom by atom and lists every atom
under the view, best first, for the isoform chosen in the box beside the button. It uses the
same model as [Sites of Metabolism](#sites-of-metabolism) and needs nothing to have been run
first: the row is scored as you browse to it, and nothing is written to the table.

What it shows that the columns cannot: **every** atom rather than the best three, each atom's
own applicability rather than the top atom's, and any of the nine isoforms without a second
run. The nine are scored in one pass and kept, so changing the isoform is immediate.

- **Atom** names the atom as the columns do — its element and its index in the structure,
  counting from zero, so `C7` here is the `C7` of a Top Site column.
- **Score** is the model's score for that atom, 0 to 1, and **Applicability** the share of
  that atom's surroundings the model saw while training (below 1: trust it less).
- **On the drawing**, up to five atoms are marked, strongest first, each labeled with its
  name. An atom scoring less than a tenth of the best is not marked: a molecule with one
  clear site is drawn with one.
- **Pick an atom** in the list to emphasize it on the drawing: it is drawn larger and in full
  color, and the other marks fade back but stay. An atom too weak to be marked is marked
  while it is picked, wherever it comes in the ranking.
- **In 3D** the button and the list are not there; switched on, they are back when you return
  to 2D.
- A row with no structure, or one the model cannot read, shows an empty list.
- The overlay and its isoform are saved with the document.

Its accuracy, what counts as a site and the limits are the same as the tool's, in
[Sites of Metabolism](#sites-of-metabolism): the ranking is a screening aid, the top-ranked
atom is the measured one about three times in five, and scores cannot be compared between
molecules.

#### Torsions in the Browser

The **Torsions** button grades every rotatable bond of the conformer shown by how often
crystal structures show that kind of bond at that angle. It is in the spirit of DataWarrior's
Torsion Explorer, on statistics of chemsuite's own. Nothing has to be run first and nothing is
written to the table. It works in 3D only, and only while one conformer of one row is drawn:
with Overlay, Overlay Rows or several conformers picked, the collars and the bond's details go
away until one is drawn again.

- **On the structure,** each rotatable bond gets a collar around its middle:
  - **green:** the angle is common for that kind of bond;
  - **amber:** rare;
  - **red:** almost never seen;
  - **gray:** no statistics for that bond.

  A rotatable bond is a single bond outside rings between two heavy atoms, neither of them
  linear (as next to a triple bond), each with another heavy neighbor. Amide C–N bonds count,
  so a twisted amide is caught. CF3 and tBu-like groups, which look the same however they turn, are left out.
- **Under the view,** a line gives the conformer's **Total strain** (the strain of its bonds,
  below, summed). It ranks how unusual a pose's torsions are; it is not an energy.
- **Click a bond** to pick it (or click one of its atoms; clicking again steps through the
  bonds at that atom). Its collar widens, and its histogram opens under the
  total strain: how often crystal structures show that kind of bond at each angle, with a band
  along the bottom giving the grade each angle would get. A line in the grade's color stands at
  the bond's own angle, labeled with:
  - its atoms, named as Sites of Metabolism names atoms, element and index counting from zero
    (`C14–C20`), as the tooltip names them when pointing at an atom;
  - its angle in degrees, −180 to 180, measured from the neighbors the statistics use;
  - its **Strain**, −RT ln of its frequency relative to its histogram's highest point.

  Point at the histogram for the rest:
  - its grade;
  - how much of its surroundings the statistics match: two shells of neighbors, one shell,
    the neighbors' elements only (**Elements**), the bond atoms only, or their
    hybridization, and how many crystal structures they come from (**seen**);
  - for a row with several conformers, how many of them have this bond green.

  A bond with no statistics has no histogram: its name and angle are given in a line instead.
  The bond stays picked
  while you step through the row's conformers; browsing to another row drops it.
- **The strain profile.** A second line is drawn over the histogram once the picked bond has
  been worked out: what turning *this* molecule's bond to each angle costs the molecule itself,
  with the rest of it relaxed around each angle. The crystal histogram knows only what kind of
  bond it is, so it cannot see that in your molecule the common angle runs a substituent into
  something; where the histogram is high and the profile low, that is what has happened. The
  two curves share the plot's height: the profile is at the top at the angle the molecule is
  happiest at and falls away as turning there costs it more, so reading them together is the
  point. The scan starts when you pick the bond, so the line appears a moment after the
  histogram: a couple of seconds for a bond in a drug-sized molecule, and ten or more for a big
  flexible one, since the rest of the molecule is relaxed at every angle. It is worked out once
  per conformer and bond, so picking that bond again is immediate while the same conformer is
  shown; stepping to another conformer or row scans afresh. The table is never changed.
- **Scan with GFN2**, on the total strain's line while a bond is picked, works that same
  profile out again with **GFN2-xTB** instead of MMFF94 and draws it solid over the force
  field's, which stays as the faint dashed line. Point at the plot to read which curve is
  which. The question is the same one and the circle is the same circle; what changes is the
  method, and it changes the answer often enough to be worth asking: measured over thirty
  drug-sized ligands the two curves sit about 4 kcal/mol apart and GFN2 puts the lowest point
  more than 30° from MMFF94's on about half the bonds. A force field's torsion term is a
  fitted parameter for a *kind* of bond, so a conjugation or hyperconjugation it has no
  parameter for is missing from its curve; GFN2 works the barrier out from the electrons of
  the molecule in front of it.

  It costs what it costs: **about half a minute for a bond in a drug-sized molecule, and up to
  about four minutes** for a big one, against a second or two for MMFF94. So it is asked for
  one bond at a time rather than set as the pane's method, and it runs as a job in the queue —
  the status bar counts its points, the Log lists it, and Cancel stops it, leaving the force
  field's curve where it was. It is kept per conformer and bond, like the other, and dropped
  on another conformer or row for the same reason: the geometry it was scanned on is gone.
  The button is there only when xtb is set up (**Settings ▸ External**, where it can also be
  downloaded).

  The button opens a menu of two. **In Gas Phase** is the molecule with nothing around it, as
  MMFF94's curve and every other GFN2 number in chemsuite are. **In Water** runs the same scan
  in xtb's implicit water (ALPB), at every angle and in the relaxation before the first. Ask for
  it where the molecule is charged or can fold onto itself: with nothing around to screen them,
  a gas-phase curve exaggerates internal hydrogen bonds and the pull between charges. **Use
  In Water for a zwitterion** (an amino acid, say): in the gas phase the ammonium's proton usually
  crosses to the carboxylate, and chemsuite then refuses the scan, naming the bonds that changed,
  because the curve would be another molecule's. It is a
  continuum, not water molecules, so a water bridging two groups is not in it. A bond can have
  both curves, each scanned as its own job: water is then drawn solid and the gas phase faint
  and dashed under it, in place of the force field's. Each choice leaves the menu once the bond
  has that curve, and the button goes with the last. The scans run on one thread, so a curve
  reads the same on either machine.
- **What if:** drag across the histogram to turn the picked bond to the angle under the
  pointer. The structure turns as you drag, moving the smaller side of the bond, and its
  collar, grade and strain follow. The turned structure is a copy drawn in place of the row's;
  the table is not changed. **Reset Angle**, on the total strain's line while a bond is turned,
  puts the bond back, as do picking another bond, stepping to another conformer and browsing to
  another row. One bond is turned at a time.
- **Fix Bad Torsions**, on the same line, turns every red bond of the conformer shown to
  the nearest angle crystal structures show and relaxes the molecule around each turn, on a
  copy drawn in place of the row's; the table is not changed. The line under the view updates,
  so the total strain and the collars show what the fix was worth. It is offered only while a bond
  is red, and goes away once there is nothing left to fix. **Reset Angle** puts the structure
  back, as do dragging the histogram, stepping to another conformer and browsing to another
  row. To write fixed structures to a column instead, use
  [Fix Bad Torsions](#fix-bad-torsions).
- **Conformers:** for a row with several conformers, each conformer's angle for the picked
  bond is a tick under the histogram's band, colored by its grade, and the histogram's
  tooltip says how many of them are green (for example "1 / 3 conformers green").
- **Grades:**
  - Green means at least 0.2 of the histogram's highest point.
  - Red means below 0.02.
  - Each angle is counted with its mirror image, because the statistics carry no stereo.

**Where the statistics come from.** chemsuite mined its own torsion library from the
Crystallography Open Database's chemical structure collection (CC0; Vaitkus et al.,
J. Cheminform. 2023). It used 99,604 distinct organic compounds whose entries COD marks
valid, each compound counted once. Another 11,334 were held back to test it. The CSD and
DataWarrior's own statistics are not used.

**How well it works,** measured on PDB crystal ligands (Wang et al. 2023) the library never saw:

- 88% of their rotatable bonds are green and 2.3% red;
- 98.5% of sp3 C–C bonds turned to eclipsed are flagged amber or red;
- every amide or ester turned 90° out of plane is flagged.

**Limits:**

- A row with only a 2D structure is graded on the Browser's own quick conformer (one ETKDG
  conformer, made for viewing). That says nothing about a pose of yours; grade a 3D column
  (conformers, docked poses, crystal structures) for that.
- Crystals favor extended chains, so a gauche bond in an n-alkyl chain (as in butane, at 60°)
  reads amber: about 0.04 of the anti peak. A gauche chain in solution or a docked pose is
  common and not a fault.
- About one bond in five is graded on its neighbors' elements only, and one in twenty on the
  bond atoms alone, where crystal structures of closer matches are too few.
- **The strain profile is a force field's answer, not a measurement.** It is MMFF94 (UFF where
  MMFF has no parameters for the molecule), the molecule on its own: gas phase, no solvent, and
  for a ligand drawn in a protein, no protein. It reproduces the shapes well (butane's gauche
  step, an amide's preference for the plane, biphenyl's twist) but its barriers are its own:
  conjugation in particular is approximated, so it reads an amide barrier lower and biphenyl's
  planar barrier higher than experiment. Read which angles cost, not how much.
- The profile is a relaxed scan, so for a flexible molecule the rest of it settles differently
  at different angles. Most bonds come out the same whichever angle the scan sets off from; for
  about one in ten of the more flexible ones the curve depends on where it began, and those are
  the ones to treat as indicative. A bond with no crystal statistics has no plot at all, so it
  gets no profile either.
- In PDB ligands, which oxygen of a carboxylic acid carries the hydrogen is often a guess, so
  an acid's torsion can read red when the pose is fine.
- The grades are statistics from small-molecule crystals, not energies. A red bond is worth a
  look, not proof the pose is wrong.

### Protein Viewer

The **Protein** button, beside Log at the right end of the menu bar (Ctrl+Shift+R; on macOS,
**Protein ▸ Protein Viewer**) opens a workspace for macromolecules — proteins, nucleic acids,
glycans and their complexes. The viewer is a program of its own, beside the table's: a window
titled after its session, with its own menu bar, jobs, Log and Settings. The button starts it, which takes a
few seconds, or brings it forward. A table saved while its viewer is open on a saved session opens
the viewer again with it, the panels docked in it (the preparation report, Inspect, Pharmacophores,
docking poses) arranged as you left them: beside, stacked, tabbed or floating. Their headers have
the same **Arrange** menu as the panels beside the table, with the window's four edges. The table is
only the way in: everything the viewer does (preparing, minimizing, docking, rescoring) is in its
own menus and the right-click menus.

**The two windows close on their own.** Closing the table leaves the viewer open with its work and its
running jobs; opening that table again and pressing **Protein** comes back to it. Closing the
viewer asks about its unsaved changes and running jobs, and the table stays. (A viewer in which
nothing was opened closes with its table.) While both are open, the table's current row shows in the
viewer, and what the viewer writes goes to the table. The viewer works with one table at a time.

**The session** is the viewer's own document, kept in a session file (`.cspx`): the structures, how
they look and everything worked out about them. It has its own Save and its own Undo, apart from
the table's. A table document (`.csd`) holds no structures: it remembers which session file goes
with it, once the session is saved, and the viewer opens that session with it. Save a new session
while its table is open, so that the table can remember it. Keep the two files in one folder and
they still find each other when the folder is moved or copied. If the session file cannot be found,
the table says so and the viewer opens empty. A session file is open in one viewer at a time.

**On its own:** the command `chemsuite-viewer` runs the viewer as a program without a table;
`chemsuite-viewer kinase.cspx 1atp.cif` opens those files in it. A session it saves brings back its panels as they were, and a newly
opened window its size and place. What needs a table, such as copying
ligands or poses to it or a trajectory analysis's results, offers to start one.

- **File:** **New** (Ctrl+N; an empty session), **Open…** (Ctrl+O; PDB or mmCIF files, gzipped or not, and session files,
  `.cspx`), **Open Recent ▸** (the structure and session files last opened or saved here; the table
  has its own list), **Fetch Structure…** (Ctrl+Shift+O; download by ID, below), **Open Map…** and
  **Fetch Map…** (density maps, under [Density Maps](#density-maps)),
  **Save** (Ctrl+S), **Save As…** (Ctrl+Shift+S), **Export ▸** (**Structures…** and
  **Selection…** as PDB or mmCIF, **Image…**, Ctrl+E, below, and **Pharmacophore ▸**),
  **Import Pharmacophore…** (MOE `.ph4` or LigandScout `.pml`, under Pharmacophores below) and
  **Clear Session…**. Ctrl+W closes the window.
  - **Dropping files:** drag structure and session files from your file manager onto the 3D view,
    empty or not, to open them as **Open…** does. Files of other kinds are ignored.
  - **Save** writes the whole session to its file, and asks for one the first time: every
    structure, how each looks, groups, residue groups, saved selections, the focus, labels,
    measurements, the view (background and depth cue), and the preparation reports, poses, records,
    alignments, pharmacophores and density maps. A `*` in the title means there are changes to
    save. Closing the viewer, **New** and opening another session ask first. When a
    session gets its first file, or a new one with **Save As…**, save the table too, so that it
    remembers it.
  - **Open…** on a session file brings it all back. With structures already open it asks:
    **Replace** opens it in place of the session here (the ligand rows in the table are kept, and
    jobs of the session it replaces are stopped); **Add** puts its structures beside these, as one
    step Undo takes back (a structure whose ID is taken gets a new one, such as 1ATP-2, everywhere
    the session names it, and a saved selection or group whose name is taken gets `_2`). A session
    holds no table rows: **Ligand ▸ Ligands to Table** makes them.
  - **Export ▸ Structures…** writes every shown structure to one PDB or mmCIF file. One structure is written
    whole (every model and alternate location); several are written as one model, and a
    chain whose ID another structure took first is renamed (the status line says how). A
    selection across several structures is written the same way.
  - **Clear Session…** removes every structure, with the focus, saved selections, groups,
    residue groups, labels and measurements: an empty workspace. When ligand rows in the table name the structures you
    choose **Delete Rows** or **Keep Rows**, once for all of them. Undo in the viewer
    brings the structures back (Undo in the table brings its rows back), looking as they did (without the residue
    groups' colors); the focus, saved selections, groups, residue groups, labels and measurements are not brought back.
  - Saving writes a temporary file first, so a save that fails leaves the old file as it was.
- **Showing and including are two different things.** Every row of the structures list — a
  group, a structure, a chain, a ligand, Ions, Waters, Additives, Glycans — carries two
  controls at its right: an **eye** that shows or hides it in the 3D view, and a **mark**
  beside the eye that includes it in Prepare, Minimize and Dock or leaves it out. Hiding a
  chain to see the pocket therefore never changes what a calculation reads, and leaving the
  waters out of docking does not take them off the screen. Click an eye to show or hide; an
  eye half open means only some of that row is drawn, and clicking it draws the rest. Click a
  mark to include or leave out; a half-filled mark means only some of the row is included, and
  clicking it includes the rest. **Show**, **Hide**, **Include** and **Leave Out** in the
  row's right-click menu do the same. What is hidden is saved with the session, as colors and
  styles are, and is not an undo step; leaving something out is an undoable edit.
  Hidden atoms are not clicked on in the view, the **Select** menu's picks pass over them, and
  they draw no interactions or labels. A file's waters are not drawn when it opens, so their
  eye starts shut; opening it draws them as balls and sticks.
- **A structure's controls are over its parts'.** Hiding a structure takes every part of it
  off the screen, and showing it again brings back exactly the parts that were drawn, so
  waters you had hidden stay hidden. Opening the eye of a part of a hidden structure brings
  the structure back with that part alone, which is the quick way to see one ligand. Its mark
  works the same way: leaving a structure out leaves all of it out, and including one part
  then leaves the rest out, so the mark is half filled. A group's eye and mark act on every
  structure in it, as one undo step for the mark.
- **The structures list:** right-click a structure for **Rename…** (the name shown; the ID the
  table's rows link to stays), **Duplicate** (a copy, `name-copy`, looking the same and keeping
  its preparation record) and **Delete…** (or press Delete). When ligand rows in the table name
  it you choose **Delete Rows** or **Keep Rows**; Undo in the viewer brings the structure
  back, and Undo in the table its rows. Making a kept row whose structure is gone current says so
  on the viewer's status line.
- **Groups:** a structure's right-click menu has **Group ▸**. **New Group…** asks for a name
  and gathers the structure, with every other shown structure that has atoms selected, into a
  folder in the list (Shift- or Ctrl-click structures first to pick several). The group's
  name in that menu moves them into an existing group, and **Remove from Group** takes them
  out. You can also drag a structure: dropped on a group, or on a structure or part in one, it
  moves into that group; dropped on a structure in no group, or on empty space, it leaves its
  group. A structure is in one group at most. A group's eye shows or hides all its structures
  (half open when only some are shown, and a click then shows them all), and its mark includes
  or leaves out all of them in one undo step; clicking the row
  selects them all, and double-clicking also frames them. Right-click a group for
  **Rename…** and **Ungroup**, which leaves its
  structures in the list. A duplicate, or a copy made by Prepare or Minimize, joins its
  source's group. Groups are saved with the session; they are not
  undo steps, as showing and hiding are not.
- **Parts of a structure:** right-click a chain, a ligand or a group (Ions, Waters, Additives,
  Glycans) under a structure to act on that part alone, each one undoable step:
  - **Show** and **Hide** draw that part or take it off the screen, as its eye does.
  - **Rename…** renames a chain or a ligand (not a group).
  - **Duplicate** adds a copy in the same place: a ligand, ion, water or additive is copied
    into its own chain, numbered on from the chain's last residue; a chain's polymer is copied
    as a new chain, under the first free chain name. A group copies all its members.
  - **Delete** (or press Delete) deletes the part.
- **An atom in the view:** right-click an atom for:
  - **Select ▸** its **Residue**, its **Chain** or the **Residues Within 5 Å**; **Add Residue**
    and **Add Chain** add to the selection instead, and **Clear Selection** empties it. On a
    ligand, water, ion or additive, this menu and those below say **Ligand**, **Water**,
    **Ion** or **Additive** in place of **Residue**.
  - **Focus ▸** its **Residue**, its **Chain** or the
    **Selection** (below), and **Clear Focus**.
  - **Center** brings the selection to the middle of the view without zooming, turning or
    fading anything; **Frame Selection** also zooms to fit it.
  - **Render Style ▸** (what **Display ▸ Show** offers), **Hide ▸**, **Color ▸**,
    **Interactions ▸** and **Residue Group ▸**, for the
    selection (no **Residue Group ▸** while only ligands are selected). **Interactions ▸** is the
    Ligand menu's: **Show Interactions** turns them on and off, **Show Protein Interactions**
    does the same for those within the protein, and the rest choose which types
    are drawn, in every protein.
  - **Label ▸** and, where there are any, **Alternate Location ▸**, for the atom clicked.
  - **Copy Selection As ▸** (PDB, mmCIF or SMILES) and **Edit Selection ▸**, then
    **Delete Atom** and **Delete Residue**, which delete what was clicked. They are left out while only ligands are
    selected. A ligand, water, ion or additive has one entry instead, such as **Delete
    Ligand**, which deletes all of it; to delete one of its atoms, select the atom and press
    Delete.

  On empty space the entries for a clicked atom are left out, and **Select ▸** has **All**.

  **Copy Selection As ▸ SMILES** is for a selection of ligands alone. It copies each, one a
  line, in the form the structure holds it: once the protein has been prepared that is the
  protomer Prepare chose, charges and all (ATP's phosphates copy as
  `[O-]`, not `O`). A ligand with no such form to read — one bonded to the protein, or an
  unprepared one — copies as its heavy-atom structure instead.
- **Including and leaving out parts:** each structure, group, chain, ligand and group of ions,
  waters, additives or glycans has a mark beside its eye. Click it to
  leave that part out of calculations: Prepare, Minimize and Dock run without it. It stays in
  the structure and stays on the screen — its name is grayed in the list to say it is left out
  — and clicking the mark again brings it back into the work. To take it off the screen as
  well, shut its eye. A mark is half filled when only some of what it stands for is left out.
  A calculation on a structure with every part left out is refused, saying so under the
  dialog's fields. Prepare and
  Minimize carry
  a part left out into their results (**X-prep**, **X-min**, or the protein prepared in place)
  exactly as it was, with no hydrogens added and not moved, and still left out; their report
  ends with a **Left out** line naming it. Include it later and it needs preparing. Dock
  leaves it out of the receptor. Leaving a part out or in is one undoable step and is saved
  with the session; it does not count as an edit, so a prepared protein stays prepared.
- **Edit:** **Undo** and **Redo** (Ctrl+Z, Ctrl+Y: the viewer's own last step,
  named in the menu; the table has its own. Where one command changes both, as deleting a protein
  with its rows, superposing, or renaming a ligand that rows name, each window undoes its own part:
  until both are undone, the rows and the structures differ), **Copy** (Ctrl+C: the selected atoms as PDB
  text), **Copy Selection As ▸ PDB / mmCIF / SMILES**, **Copy Image** (Ctrl+Shift+C: the view at twice
  its size, labels included), **Editor** (the pane below), and the edits below: **Delete**
  (Delete or Backspace), **Rename Residue…**, **Rename Chain…** and **Renumber
  Residues…**.
- **Select:** **All** (Ctrl+A), the usual picks (ligands, binding site, protein, backbone,
  side chains, waters, ions…), **Chain ▸**, **Around ▸**, **Saved Selections ▸**, **Save
  Selection…**, **Residue Group ▸** ([Residue groups](#residue-groups)) and **Clear
  Selection**.
- **Display:** everything drawn. **Show**, **Hide**, **Color** and **Label** (on the
  selection), **Hydrogens** (on every protein), **Surfaces** and **Density ▸** (below)
  and **Measure ▸**.
- **Structure:** **Prepare…**, **Inspect…**, **Minimize…**, **Superpose Proteins…**,
  **Annotate**, **Find Pockets…** and **Pockets** (below).
- **Ligand:** **Focus ▸** a ligand in its pocket,
  **Interactions ▸** (**Show Interactions**, and which types are drawn), **Torsions** (below),
  **Pharmacophores** (below), **Ligands to Table** and
  **Interactions to Table** (below).
- **Simulation:** **Dock…**, **Rescore Poses…** and **Ligand Strain…** (below),
  **Build System…**, **Restraints** and **Simulate…**, then the **Systems** and
  **Simulations** made (below).
- **View:** **Frame Selection** (F), **Center Selection** (no zoom), **Reset View**, **Background ▸** (black at first, or the
  theme's, white or gray; labels turn light on a dark background), **Orthographic** (parallel
  projection: no perspective, so sizes compare across depth), **Depth Cue** (fade what lies
  further back; off draws everything fully), **Panels ▸**, **Show Table** (brings the
  table forward) and **Full Screen**. Background, projection and depth cue are saved with the
  session.
  - **Orthographic**, **Depth Cue** and the items of **Panels ▸**, **Ligand ▸ Interactions ▸**
    and **Sequence ▸ Rows ▸**, and **Show** in **Display ▸ Density ▸**, leave the menu open, so
    several can be ticked in one visit; click elsewhere or press Esc to close it. On macOS the
    system closes the menu after each.
  - **Panels ▸** ticks what is open: the **Structures List**, **Preparation Report**,
    **Inspect**, **Poses**, **Editor**, **Surfaces**, **Pockets**, **Pharmacophores**,
    **Restraints**, **Systems**,
    **Simulations** and **Trajectory Analysis**. Choosing one opens it, or closes it when it is open, so a closed
    report or list of poses can be brought back. Preparation Report, Inspect and Poses open on
    the focused ligand's protein if it has one to show, else on a selected or visible protein
    that has; one with nothing to show is grayed out.
- **Sequence** (pinned at the right of the menu bar, before **Log**; on macOS, before **Window**): **Sequence
  Viewer** (Ctrl+Shift+L) opens the sequence in a window of its own, **Align Sequences…**
  (below) aligns chains, **Alignment ▸** shows a kept alignment in place of the chains, **Show
  Conservation** adds a conservation row under it, and **Rows ▸** chooses which of the
  sequence's rows for ligands, glycans, additives, ions and waters show (below).

**Figures.** **File ▸ Export ▸ Image…** draws the view again at the size you ask for, rather
than enlarging the screen: give the width in pixels, centimeters or inches with a resolution
(300 dpi to start; it is also written into the file), and the height follows, as the picture
keeps the view's shape so labels and measurements land where they are on screen. **See-through
background** leaves the background out (PNG and TIFF) for a colored slide. PNG, TIFF and JPEG;
at most 12,000 pixels a side. Edges are smoothed at every size; the largest pictures get a
little less smoothing. The lines of a mesh surface or density are always one pixel wide, so
they look finer the larger the picture. For a paper, a white background with Depth Cue off and
Orthographic on is a common choice.

Changing how proteins look marks the session as changed; selecting atoms
or turning the camera does not. Opening or
fetching one adds only the protein: the table is not touched. Its ligands' bond orders are worked out as it loads (asking the PDB's
chemical component dictionary when needed), and a ligand whose bond orders had to be guessed is
marked ⚠ in the structures list. Ligands become table rows only when you ask:

- **Ligand ▸ Ligands to Table** adds a row for each ligand of every protein that has none in
  the table yet. Cofactors (ATP, NAD, FAD, heme, SAM…) get a row only when they are the
  protein's only ligand.
- **Ligand ▸ Interactions to Table**: for each ligand row (the selected rows, or all), how many
  hydrogen bonds, salt bridges, π-stacking, cation–π, hydrophobic, halogen-bond, metal and
  water-bridge contacts its ligand makes, and how many clashes, one number column each, and a
  **Contacts** column naming the residues and how (`MET793 HB; LEU788 X`, a clash `CL`). With no ligand rows yet, it adds them
  first. A row's own pose is used when it has one. It runs in the job queue; canceling it
  keeps the rows finished, and running it again updates the same columns.

| Column | What it holds |
|---|---|
| Protein | Which protein the ligand belongs to (a second copy of 1ATP becomes 1ATP-2) |
| Ligand ID | Chain, residue name and number, such as `E/ATP 355` |
| Ligand | The ligand as a structure, in its pose from the file (3D kept) |
| Bond Orders | Where the bond orders came from (the first that fits): **SMILES** (one the row already had), **File** (the file's own component tables, as PDB mmCIF files carry), **CCD (downloaded)** (the PDB's chemical component dictionary, fetched once per ligand and kept, when downloads are allowed), **CCD template** (bundled with chemsuite) or **Guessed from geometry**, which is worth checking. A guessed ligand is marked ⚠ in the structures list |

Make a ligand row current in the table and the viewer shows that ligand in its pocket. When
the row's **Ligand** is 3D and no longer sits where the file has it (a docked pose, or a ligand
moved in the sketcher), the viewer shows the row's own pose instead: in sticks with its
pocket and interactions, and the ligand of the file it stands in for faded beside it for
comparison. Editing the current row's ligand updates the pose at once. The pose is not saved
with the viewer; making the row current brings it back.

**The viewer.** The structures list (at the right of every row an eye shows or hides it and a
mark beside the eye includes it in calculations; click a chain or ligand to select it)
beside the 3D view, the gap
between them dragged to resize as every gap in the window is. Clicking the **Structures** header
hides the list and gives its width to the 3D view; a click anywhere on the thin strip left at the
window's edge brings it back, as **View ▸ Panels ▸ Structures List** does. Whether it is hidden is
saved with the session. What [Annotate](#annotate) finds is listed under its chain, and your own
[residue groups](#residue-groups) after a protein's chains.

**The viewer's status bar** runs along its own foot: at the left the job that is running
("Docking 3 ligands…"; click it to see the viewer's jobs), then what just happened (prepared,
docked, minimized, aligned, exported, renamed, undone), and what the pointer is over at the
right, so pointing at an atom never wipes out the message about the run that just finished.
The viewer's work is never reported in the table window's status bar. Rows the viewer writes to
the table (ligand rows added, poses copied) are reported in both windows.

**The viewer's jobs and Log.** Docking, preparation, simulations and everything else started in
the viewer run in a queue of its own, apart from the table's (see
[background jobs](#8-background-jobs)). **Log**, at the far right of the
viewer's menu bar (**Window ▸ Log** on macOS), lists those jobs and their messages, with a red dot
when one has failed and you have not looked yet. Closing the viewer, or opening another session,
asks before it stops them; closing the table does not touch them.

The sequence has a window of its own (**Sequence ▸ Sequence
Viewer**): a row for each chain, its letters following the full sequence (residues missing
from the model show faint), and under the chains one row each for the ligands, glycans,
additives, ions and waters, every residue in a cell of its own named by its residue name
(`HOH`, `NO3`), numbered above. So one water among hundreds can be found, selected and
deleted. Point at a cell to light the residue up in 3D and read its name and number in the
window's status line. The window closes with the viewer and is saved with the session, open
or not, with the rows you chose and the alignment it shows.

**Alignments in the Sequence window.** **Sequence ▸ Alignment ▸** lists the alignments kept
with the session (from **Sequence ▸ Align Sequences…**, which shows its result here at once, and
from **Structure ▸ Superpose Proteins…**); choosing one shows its chains column for column, a gap
as `-`, and **None** goes back to the chains. Selecting, pointing and the keys work on the
aligned rows as on a chain's own. Under the rows, **Show Conservation** draws a bar per column,
as tall as the column is conserved (Jensen–Shannon divergence, Capra & Singh 2007, with
sequence weights so near-duplicate chains do not count twice; gaps lower a column's score). A
row whose protein is hidden is left out, and so is one whose chain has changed since it was
aligned.

- **Selecting.** Click selects an atom; on a cartoon, where no atom is drawn, it selects the
  residue. Double-click selects the residue, Alt-click (Option-click) the chain; Shift adds and
  Ctrl (Cmd) toggles; click empty space or press Esc to clear. In the Sequence window click or
  drag across cells, click a row's name to select the whole row (a chain, or every water), or
  use its keys: the arrows move a cursor, Shift+arrows select from where it started, Return
  selects the residue under it, Home and End jump to the ends of a row. In the viewer, Ctrl/⌘+A selects every atom, Ctrl/⌘+C copies the selection as PDB and F frames
  it (a text field keeps its own). The structures list highlights a chain or ligand that is wholly selected and puts
  one partly selected in bold. The **Select** menu has the usual picks (ligands, the binding
  site, protein, backbone, side chains, waters, ions, hetero atoms, hydrogens), **Chain ▸**,
  **Around ▸** (the residues or atoms within 3, 5, 8 or 10 Å of the selection, added to it),
  **Saved Selections ▸** and **Save Selection…**. A chain without a name (as docking and MD
  files often have) is listed as unnamed; an MD file's segments tell chains apart (`Chain
  PROA`, or `Chain PROA/A` when the chain has a name too; a PDB save keeps the segments, an
  mmCIF save does not).
- **A protein opens** with its chains as wire, its ligands and ions as sticks and balls, its
  glycans and additives as sticks, and its waters and non-polar hydrogens hidden. Ligand
  carbons are **purple** and ions amber, so a ligand reads at once against the pocket around
  it.
- **Show, Hide, Color** act on the selection: wire, sticks, ball and stick, spacefill,
  cartoon, surface; color by element, chain, secondary structure, B-factor, confidence
  (pLDDT, below), hydrophobicity,
  residue kind or a color you choose. **Color ▸ By Conservation** (while the Sequence window
  shows an alignment) colors every aligned residue of the shown proteins by its column's
  conservation, in ConSurf's nine grades from teal (variable) through white to maroon
  (conserved); the rest keep their colors, and the colors are saved with the session.
- **Bond orders** show in wire, sticks and ball and stick: a double bond is two thinner lines side
  by side, a triple bond three, and aromatic rings are drawn with alternating single and double
  bonds (a Kekulé form; a pyrrole-type NH, O or S takes no double bond). In wire and sticks an
  atom at the end of a double or triple bond (a carbonyl O, a nitrile N) is the lines' rounded
  ends, with no ball between them.
- **Label ▸ Residues / Atoms** labels what is selected (a residue on its Cα, a ligand in its
  middle); **Clear Labels** removes them. Labels stay legible: nearer ones win where they would
  overlap, faded and sliced-away atoms lose theirs, and at most 300 show at once.
- **Hydrogens** (all, polar or none) applies to every protein. A hydrogen is drawn as the
  atom it is bonded to is shown, so showing
  a residue as sticks shows its hydrogens too.
- **Surfaces** (Display ▸ Surfaces, or View ▸ Panels) opens a pane beside the viewer that makes
  and lists surfaces, as many per protein as you like. They are saved with the session.
  - **New ▸ Whole Protein**, **Chain ▸** or **Selection** wraps those atoms on their own.
    **Ligand Pocket ▸** a ligand (or the shown pose), and **Near Selection**, show the part of
    the whole protein's surface near it, so a pocket has its real wall, open where the pocket
    is open. A pocket's surface stays where it was made when you look at another ligand or
    pose, and moves with its protein when proteins are superposed. A new surface looks like the
    last one you made or changed; the first is colored by hydrophobicity. A whole protein,
    chain or pocket leaves out ligands, ions and waters.
  - **The list** has each protein with its surfaces under it. A surface's box shows or hides
    it, and the protein's box all of its surfaces. **Duplicate** and **Remove** act on the
    chosen rows; F2 renames one; double-click brings it into view. The right-click menu also
    has **Select Atoms**. Hover over a name to see what the surface covers.
  - **The settings under the list** are those of the chosen rows, several at once if you like
    (choosing a protein's row chooses all of its surfaces). **Color:** any of the schemes
    above, **Electrostatics** (below), or **Single Color…**. **Style:** **Solid**, **Mesh**
    (its wire frame) or **Dots**. **Transparency:** opaque to 80%.
  - **The legend** under **Color** says what the first chosen surface's colors mean: a gradient
    with the values at its ends and middle (hydrophobicity on Kyte and Doolittle's scale, from purple for polar through white to
    green for hydrophobic,
    B-factor, electrostatics), or a swatch for each chain, element, residue kind, secondary
    structure or confidence band the surface has. Click a color to change it; the chosen
    surfaces colored the same way all take it, and the atoms and cartoon keep theirs.
    **Reset** goes back to the usual colors. Each way of coloring keeps the colors you gave
    it, and a new surface takes them too.
  - **More Options** holds how the surface is made. **Kind:** **Molecular (SES)**, the surface
    a water-sized probe rolling over the atoms cannot pass (Connolly's; the kind a new surface
    is at first); **Solvent Accessible (SAS)**, where the probe's center can go; **Van der
    Waals**, the atoms' spheres; **Gaussian**, a smooth skin over the atoms (quicker).
    **Probe Radius** (1–2 Å; SES and SAS), **Quality** (Coarse, Normal, Fine, Very Fine or
    Ultra: how fine the grid it is made on is), **Smoothing** (Off, Low or High; not for
    Gaussian), and **Distance**, how far from the ligand or selection a pocket's surface
    reaches (3, 5, 8 or 12 Å). A molecular surface of a large protein takes a few seconds, in
    the background, and Cancel stops it. A new pocket is made at Very Fine, a whole protein
    at Normal, and after that a new surface is made like the last one you made or changed.

    The grid decides what the surface's shape is; where each point of it goes is then worked
    out from the atoms themselves, so a vertex sits on the true surface and is lit by the true
    normal there whatever the Quality. Quality says how much detail is caught, not how
    accurately it is placed: a narrow groove is missed at Coarse and found at Fine.
  - **Electrostatics** colors the surface by the Coulomb potential 1.4 Å above it (as
    ChimeraX does), by default red at −10 through white to blue at +10 kcal/(mol·e), with a
    dielectric of 4r and the charges within 15 Å. Amino acids and nucleotides take Amber's
    charges (Cornell et al. 1995, as kept by ff14SB, from PDB2PQR's table) for the protonation states their
    hydrogens show: a prepared His with HD1 and HE2 is charged, Asp with HD2 or Glu with HE2
    neutral, Lys missing a hydrogen neutral. An unprepared protein takes the usual states
    (His neutral, on NE2), its hydrogens' charges on their heavy atoms. Chain ends are charged.
    Ligands, glycans and residues the table lacks take Gasteiger charges: a prepared ligand in
    the protomer [Prepare](#prepare) chose, else in the form of its template, which may be
    neutral (ATP's phosphates are protonated there). Ions take their charge, or their usual
    one when the file gives none (Na⁺, Mg²⁺, Zn²⁺, Cl⁻ …); waters none. The surface has the
    color of zero (white by default) until the potential arrives (a few seconds for a large
    protein, in the background).
  - **Show ▸ Surface** makes a surface of the selected atoms, and **Hide ▸ Surface** hides
    every surface over any of them. A document saved when a protein had one surface and a
    pocket skin opens with each as a row of the list, looking as it did.
- **Interactions** draws dashed lines from the ligands (or the selection) to what they touch:
  hydrogen bonds (blue), salt bridges (magenta), π-stacking (green), cation–π (orange),
  hydrophobic contacts (gray), halogen bonds (cyan), metal contacts (light gold), water bridges
  (light blue) and clashes (red, on wider dashes: the one kind that is a warning). π-stacking and cation–π lines run to the ring's center; a hydrophobic contact
  runs between the two closest carbons, one line per pair of residues, and none for two
  residues already π-stacked (the stack is their contact, drawn once). **A charged pair that is
  also a hydrogen bond is drawn as the hydrogen bond**, with no salt-bridge line beside it, so a
  charged ligand reads by its bonds; a salt bridge is what is left over, charged groups within
  4 Å whose geometry makes no hydrogen bond (nearer than 2.5 Å, further than 3.5 Å, or pointing
  the wrong way). Point at an atom to read
  its interactions, each with its distance and strength, at the right of the workbench's status
  line.
  **Ligand ▸ Interactions ▸ Show Strength** (on at first) puts a collar on the middle of each line, in its
  type's color, longer the stronger the interaction, or for a clash the deeper the overlap (0.9 Å at full strength, never more than
  45% of a short line, so the dashes still read as a line; none at 0). The strength runs from 0
  to 1 and is judged on geometry
  alone: 1 at or inside the type's usual distance (2.8 Å for hydrogen bonds, salt bridges and
  water-bridge legs, 3.5 Å for hydrophobic contacts and cation–π, 3.0 Å for halogen bonds, 2.1
  Å for metal contacts, 3.8 Å face to face or 5.0 Å edge to face for π-stacking), falling
  evenly to 0 at the distance cut-off that admits it. A hydrogen bond whose hydrogen is placed
  is also scaled by its D–H···A angle (1 at 180°, 0 at 100°), and a halogen bond by its C–X···A
  angle (1 at 180°, 0 at 140°). It ranks interactions of one type; it is not an energy, and
  strengths of different types do not compare. The choice is saved with the session.
  **Ligand ▸ Interactions ▸** ticks which of these kinds are drawn (all but salt bridges,
  hydrophobic contacts and metal contacts, at first), on every structure; the choice is saved with the session and kept through Prepare and other edits.
  Ligands to Table, Interactions to Table and the interaction fingerprint still count every kind.
- **Ligand ▸ Interactions ▸ Show Protein Interactions** draws the interactions within the protein:
  those the selected residues make with each other and with the rest of the protein, or, when no
  amino acid is selected, those of the whole protein. Contacts between chains count too. It is a
  switch of its own, so the ligand's interactions and the protein's can be shown together or
  apart, with the same rules, colors, types and strengths; a contact both would draw is drawn
  once. It finds hydrogen bonds, salt bridges, π-stacking, cation–π, hydrophobic contacts,
  water bridges and clashes. Metal and halogen contacts are **Show Interactions**' alone, and
  contacts inside one residue, or hydrophobic ones between two residues bonded to each other,
  are left out.
  **Backbone Hydrogen Bonds** (off at first) adds the hydrogen bonds between two backbones, which
  hold helices and sheets and outnumber the rest; it changes the protein's interactions only.
  While something is focused, only contacts between residues that are not faded are drawn. The
  choices are saved with the session. Interactions to Table does not count them.
- **A clash** is two atoms whose van der Waals shells overlap by 0.6 Å or more, the radii the
  ones the atoms are drawn with, so a clash is where the spheres on screen run into each other.
  The cut-off and the allowance below are ChimeraX's defaults (after Word et al. 1999), read
  with the radii the view draws. Hydrogens count as any other atom where the structure places
  them, so a prepared pocket is judged all-atom and an unprepared one on its heavy atoms. Atoms
  four bonds apart or fewer are no clash (a peptide bond holds the two ends of its torsion
  2.7 Å apart), nor are two atoms of one residue, a pair already drawn as a hydrogen bond, salt
  bridge, halogen bond or metal contact, or any pair at a metal, whose contact distances are
  nothing like a van der Waals sum. A polar pair that could have hydrogen bonded and did not is
  allowed 0.4 Å of overlap before it counts, since a donor and an acceptor come closer than
  their shells. Only the worst clash of a pair of residues is drawn. The status line gives the
  overlap in Å in place of a strength, and the collar grows with it: none at 0.6 Å, full at
  1.2 Å. A refined crystal structure's pocket holds none; a docked or hand-placed pose is what
  these are for.
- **A hydrogen bond's energy**, in kcal/mol, is given on the status line beside its distance and
  strength where the structure places the donor's hydrogen and the acceptor has a heavy atom
  behind it. It is the electrostatic estimate of Kabsch & Sander's secondary-structure
  dictionary (Biopolymers 1983): the Coulomb energy of an amide hydrogen bond's four charges,
  −0.42 e on the acceptor and +0.20 e on the hydrogen with their opposites behind them. An ideal
  bond comes to about −3 kcal/mol, which is what they call a good one, and anything under
  −0.5 kcal/mol is a bond by their reckoning. The charges are an amide's, so on a hydroxyl, an
  amine or a ligand's polar atom the number weighs that geometry rather than that group, and no
  other kind of interaction carries one. Without the hydrogen there is no energy to give, and
  the strength alone is shown.
- **Torsions** grades each ligand's rotatable bonds where it sits, against the crystal statistics
  of [Torsions in the Browser](#torsions-in-the-browser), with the same green, amber, red and
  gray collars. Every ligand drawn gets them, and so does a docked or row pose; a ligand faded
  behind a pose does not. Point at a collar to read the bond at the right of the status line:
  the ligand, its two atoms by the structure's own atom names (`C12–N3`), its angle, grade,
  strain and what the statistics matched. **Click a collar** to pick it: it widens, and a pane
  under the view gives the ligand and its total strain over the
  bond's histogram, labeled as the Browser's is. Click it again or press Escape to put it down. Nothing is
  turned here: the histogram only shows. A ligand whose bond orders had to be guessed from its
  geometry (marked in the Structures list) is graded all the same, and the pane's top line
  ends with **Bond orders guessed**, since a wrong bond order can change a grade — and the profile
  below is read from those same bond orders, so treat its curve with the same caution. The mode
  and the bond picked are saved with the session.
- **The strain profile** is drawn over the picked bond's histogram, as it is in the Browser
  ([Torsions in the Browser](#torsions-in-the-browser)): what turning *this* ligand's bond to
  each angle costs the ligand itself. It is scanned when you pick the bond, so the line appears
  a moment after the histogram — a couple of seconds for a bond in a drug-sized ligand, longer
  for a big flexible one. **The scan is the ligand on its own**: it is lifted out of the
  pocket, with no protein, no water and no metal, and relaxed at every angle, so the height of
  the curve at the bound angle is not the strain of the pose in the site. Read it for which
  angles the ligand itself can reach cheaply, against which angles crystals of that kind of bond
  actually show. Playing a trajectory regrades each frame, so the curve goes with it: pick the
  bond again on the frame you want.
- **Scan with GFN2**, on the pane's top line while a bond is picked, works that profile out
  again with **GFN2-xTB** instead of MMFF94 and draws it solid over the force field's, which
  stays as the faint dashed line; point at the plot to read which is which. It is the same
  question on the same circle with a different method, and the method changes the answer often
  enough to be worth asking — see
  [Torsions in the Browser](#torsions-in-the-browser) for what that was measured to be, and for
  the rest of how it behaves. Here too it is **the ligand on its own**, lifted out of the
  pocket: GFN2 does not make the number a strain in the site. About half a minute a bond and up
  to about four minutes, run as a job in the queue that Cancel stops, leaving the force field's
  curve where it was; the button is there only while xtb is set up (**Settings ▸ External**).
  Its menu offers **In Gas Phase** and **In Water** as the Browser's does, and with both the
  water curve is solid over the gas-phase one. In Water is implicit water around the ligand on
  its own, which is not the pocket either.
- **Water bridges** need a water with a hydrogen bond to both the query and a partner that is not
  a water or an additive (2.5–3.5 Å each). Each bond must point the right way, judged as for hydrogen bonds below: a
  donor's hydrogen at a D–H···O angle of at least 100° where it has one, otherwise the donor's
  or acceptor's heavy atoms. The angle at the water between its two partners (the donor's
  hydrogen where there is one) must be 71–140°, PLIP's limits (Salentin et al. 2015, after
  Jiang et al. 2005). A water in reach of both but in line with them, or off an acceptor's
  lone pair, bridges nothing.
- **Hydrogen bonds use the hydrogen where the structure has one** — a protein you have
  prepared, an NMR model, a ligand drawn with hydrogens: the H···A distance (up to 2.5 Å, after
  Baker & Hubbard 1984) and the D–H···A angle (at least 100°, as PLIP) decide, and the dashed
  line starts at the hydrogen, which is where the bond is. A hydroxyl, thiol or ammonium
  (Ser, Thr, Tyr, Cys, Lys, a ligand's OH) is the exception: its hydrogen turns freely about
  one bond and was placed rather than seen, so when it points elsewhere the bond is judged on
  the heavy atoms as below, and drawn from them. A residue that carries hydrogens and has none
  on a polar atom does not donate there, so a prepared His donates from the nitrogen its
  tautomer protonated and not from the other. Structures from the PDB rarely carry hydrogens; without them the donor and
  acceptor heavy atoms are judged on their distance (2.5–3.5 Å) and on whether a hydrogen or
  lone pair could point the right way, and the line runs heavy atom to heavy atom. Either way
  the distance reported is the donor–acceptor one.
- **Focus ▸** a ligand shows its pocket (residues within 5 Å as wire, the waters and ions
  touching it) with its interactions, fades the rest of the protein and hides other small
  molecules. A slice of
  depth around the pocket follows the camera, with the back of the pocket fading into the
  background; faded parts of the protein between you and the ligand are cut away, so a ribbon
  never crosses in front of it. Focusing adds no surface: **New ▸ Ligand Pocket ▸** in the
  Surfaces pane (above) makes one of the pocket. **Focus ▸ Clear Focus** in the right-click menu
  undoes the fading.
  The right-click menu's **Focus ▸** does the same for a residue, a chain or the selection. Up
  to 25 residues (not counting waters and ions) are shown as sticks with their interactions, the residues around them as wire,
  and the ligands, waters and ions beside them. More than that (most chains) keep the look
  they have, with the ligands, waters and ions beside them, and only the rest is faded. Docking and
  pharmacophores never take a focused residue or chain for the ligand.
- **Measure ▸ Distance / Angle / Dihedral**, then click two, three or four atoms. Esc stops
  measuring.
- **Editing** (the Edit menu, or **Edit Selection ▸** in the right-click menu) changes the
  protein itself; each edit is one step that the viewer's Undo takes back, and is
  saved with the session. Everything else about the atoms that stay (how they are shown,
  colored, selected, labeled or measured) stays as it was.
  - **Delete** (Delete or Backspace, here and in the Sequence window) removes the selected
    atoms; an atom goes with its alternate locations. To delete some waters and keep the rest,
    pick them out in the Waters row of the Sequence window (Ctrl/⌘-click adds one at a time)
    and press Delete. Deleting every atom of a protein is refused: use **File ▸ Remove
    Protein**. When table rows name a residue that lost atoms, the status line says how many.
  - **Elements, charges, groups and bond orders** are the **Editor** pane's (below).
  - **Rename Residue…** (**Rename Ligand…** with one ligand selected, and likewise for a
    water, ion or additive) renames the selected residues (1 to 5 letters or digits); a residue
    outside the protein's chains takes the kind its new name gives it, so a water renamed `NA`
    becomes an ion. **Rename Chain…** renames the chain holding the selection (no other chain
    may have the name). **Renumber Residues…** numbers the selected residues of one chain from
    the number you give, in order; a number another residue of the chain has is refused, and
    the dialog says which. When a ligand that table rows name (**Ligand ID**) is renamed or
    renumbered, those rows follow in the same step.
- **Models.** A file with several models (an NMR ensemble) gets a bar under the view: step
  with the arrows or `[` and `]`, type a model's number, drag the slider, or press Play to loop
  through them. The selection, colors and measurements stay as the atoms move. When several
  shown proteins have models, the list at its left picks which one the bar steps. The model
  shown is saved with the session. The same bar plays an MD run's frames (see
  [Simulate](#simulate)).
- Right-click an atom to select its residue, chain or surroundings, focus on it, switch an
  alternate location (where a file models two residues at one place, such as PRO and SER at
  22 in 1EJG, the letter picks which residue is shown, one at a time), **Label ▸** its residue or the atom, **Delete Atom** or
  **Delete Residue** (what was clicked; **Delete Ligand** on a ligand), **Edit Selection ▸** (delete, rename and renumber, as
  in the Edit menu), or **Copy Selection As ▸ PDB / mmCIF / SMILES**.

Surfaces, interactions and the cartoons of very large proteins are built in the background,
so the viewer never stops answering: each appears as soon as it is ready, and until then the
previous one stays on screen.

Everything shown, selected, focused and measured is saved with the session.

**Fetch Structure…** downloads by ID from one of three sources (the dialog remembers the last):

- **RCSB PDB:** the deposited entry, by PDB ID (1ATP, or pdb_00001atp).
- **PDB-REDO:** the same entry re-refined, and often rebuilt, from its diffraction data by
  PDB-REDO. It is added as *ID*-REDO (1ATP-REDO), so it sits beside the deposited 1ATP. Only
  entries with diffraction data have one; for the others it says PDB-REDO has no model.
  PDB-REDO's files are free for any use; credit PDB-REDO and the entry's original authors.
- **AlphaFold DB:** a predicted model, by UniProt accession (P17612, or P17612-2 for an
  isoform), under CC-BY-4.0: credit AlphaFold DB (Jumper et al., Nature 2021; Bertoni et al.,
  Nucleic Acids Res. 2025). Its B-factor field holds pLDDT, the model's per-residue confidence
  from 0 to 100, so it opens colored by **Confidence (pLDDT)** in AlphaFold DB's four bands:
  dark blue above 90 (very high), light blue to 90 (confident), yellow to 70 (low) and orange
  at 50 and below (very low, often disordered). A residue with no pLDDT (a docked ligand) is
  gray. Color ▸ B-factor still shows the raw values.

Hovering a structure in the structures list shows its title, method and resolution, and, for a
PDB-REDO or AlphaFold model, how to credit it. Only the ID is sent (to files.rcsb.org,
pdb-redo.eu or alphafold.ebi.ac.uk), over HTTPS; when IT turns downloads off the dialog says so
instead.

### Editor

**Edit ▸ Editor** (also **View ▸ Panels ▸ Editor**) opens a pane beside the viewer that changes
the structure itself: the element and charge of the selected atoms, the order of a bond, and a
functional group in place of an atom. Each button acts at once and makes one step that Undo takes
back, here or in the table, and the pane stays open while you work. With no other pane beside the
viewer it opens at its narrowest, leaving the room to the view. A button whose edit cannot be
made with what is selected is grayed.

- **Element** gives the selected atoms another element — C, N, O, S, P, H, F, Cl, Br, I, or
  **…** for any other symbol. Their bonds stay as they were.
- **Charge** gives the selected atoms a formal charge, −2 to +2, or **…** for anything up to
  ±8.
- **Bond** names the bond the selection holds — two atoms that are bonded — and makes it
  **Single**, **Double**, **Triple** or **Aromatic**; the order it has now is pressed in. While
  the pane is open, every bond of the residues the selection touches (the focused ligand's, when
  nothing is selected) wears a collar in the view, gray for single, teal for double, blue for
  triple and violet for aromatic. Clicking a collar selects that bond's two atoms, which is how
  you pick a bond; the picked one is drawn wider, and the status line names the bond under the
  pointer.
- **Group** puts a functional group in place of **one** selected atom, which must have exactly
  one bond: a hydrogen, or a terminal atom such as a chlorine. The group takes the direction that
  atom had from its neighbor, at the bond length of the two elements, and is turned about the new
  bond to the angle that holds it furthest from the rest of the structure. There are 26 groups:
  alkyls (methyl to tert-butyl, cyclopropyl, trifluoromethyl), oxygens (hydroxyl, methoxy,
  carboxyl, methyl ester, aldehyde, ketone), nitrogens (amine, methylamine, amide, sulfonamide,
  nitro, nitrile), thiol, and rings (phenyl, pyridin-2-yl and -4-yl, imidazol-1-yl,
  piperidin-1-yl, morpholin-4-yl, piperazin-1-yl).

    The group is placed with the geometry of a clean small-molecule structure, not one fitted
    to its surroundings: it is a sketch in 3D, so check it, and run **Structure ▸ Minimize** to
    settle it against its neighbors. On a residue that carries hydrogens of its own — a prepared
    ligand — the group arrives with its own hydrogens, so it is ready to minimize; on one with
    none, only its heavy atoms are placed, and **Prepare** adds the hydrogens.

The view draws one set of collars at a time, so the Editor's bonds and **Ligand ▸ Torsions**
take turns: turning one on turns the other off.

### Density Maps

The experimental density behind a structure, drawn over it as a wire-frame mesh, so you can see
whether a ligand, a side chain or a water is really supported by the data.

- **File ▸ Fetch Map…** downloads a structure's deposited map. **PDBe** (X-ray) gives the 2Fo-Fc
  map PDBe computes from the entry's deposited data and, with **Difference map (Fo-Fc)** ticked,
  the difference map too; **EMDB** (cryo-EM) gives the map as deposited. The dialog picks the
  source from the structure's method and fills in its PDB ID, or the EMDB ID an EM entry names.
  Both archives' data are CC0; the credit is in the map's **Remove Map** tooltip. An entry with
  no map says so. Maps are kept in chemsuite's cache folder and fetched only once.
- **File ▸ Open Map…** opens a CCP4 or MRC map file (`.ccp4`, `.mrc` or `.map`, gzipped or not)
  and draws it over the structure you choose.
- Before a map is kept its header is checked: a file that is not a map, is damaged, is an image
  or volume stack, or would take more than 1 GiB in memory is refused with the reason, and so is
  an X-ray structure's map whose unit cell is not the structure's (it would be drawn in the
  wrong place).
- A crystal's map repeats with its unit cell, so it is drawn around the atoms wherever they lie;
  a cryo-EM map is drawn only inside its box. A difference map is drawn green at +3 σ (density
  the model lacks) and red at −3 σ (model where there is none); any other map in blue at
  1.5 σ. σ is the whole map's, so the level does not change as you move around.
- **Display ▸ Density** (a submenu per map when there are several): **Show**, **Level** (1, 1.5,
  2 or 3 σ, or **Other…**), **Style** (Mesh, Solid or Transparent), **Color…** (not for a
  difference map), **Carve Around Selection ▸** 3, 5, 8 or 12 Å (only the density near the atoms
  selected now), **Follow Selection** (the density around the selection as it changes; with
  nothing selected, around the focused ligand, else the structure's ligands; the default) and
  **Around Whole Protein**, and **Remove Map**.
- A map moves with its structure in [Superpose Proteins](#superpose-proteins), and Undo moves it
  back. It is hidden while a simulation plays over its structure (the frames are fitted, not in
  the crystal's frame) and while its structure is hidden.
- Maps are kept with the session by where their file is, not the map
  itself: on another computer, or after the cache is cleared, the status line says the file is
  missing and the map is not drawn. Too large an area to draw at once (a large cryo-EM map
  around a whole protein) asks you to carve it around the selection.

### Prepare

**Structure ▸ Prepare…** gives a structure the hydrogens, side chains and protonation states it
needs before anything is measured or docked. Crystal structures carry almost no hydrogens, and
X-ray maps cannot tell an Asn's oxygen from its nitrogen, so these are worked out here.

- **Protein** is the one to prepare (the one the viewer is looking at, by default).
- **pH** decides which form each acid, base and ligand takes.
- **Waters:** keep them all, only those near a ligand (within 5 Å, or **More Options ▸ Water
  Distance**), or none. Every water kept gets
  its two hydrogens: with Optimize on, those within 5 Å of a ligand are oriented together with
  the other choices; the rest are turned one at a time towards the N and O around them.
- **Repair** builds side-chain atoms and terminal oxygens the file is missing, from the
  component templates, turning each rebuilt side chain (in 30° steps about its first two
  bonds) to where it crowds its neighbors least. Where the file stops short of the deposited
  sequence, the ends are capped rather than left as charged termini: an **ACE** cap before the
  residue that resumes, an **NME** cap after the one that stops, as a force field needs. This
  holds at a gap inside a chain and at a chain end the sequence goes on beyond (an OXT is built
  only on a chain's true last residue). A cap within 8 Å of a ligand is marked ⚠ in the report,
  with the ligand and the distance: the residues missing there are often the loop that closes
  over the ligand, and a pocket left open moves in a simulation. A residue missing on its own
  is **built** instead (its
  backbone from its neighbors, its side chain from its template), since two caps would meet
  where it is. A **missing loop** of 2 to 8 residues (More Options ▸ Longest Loop) is built
  too: its backbone is closed onto both ends with allowed angles and kept clear of the rest of
  the protein, and its side chains come from their templates. The report has one ⚠ line per
  loop ("Loop of 4 residues built"). A loop that cannot be closed, or is longer than Longest
  Loop, is capped as before. Built loops are a model, not the deposit: on the benchmark, the
  typical loop of up to 4 residues lands within 0.5 Å of where the deposit has it, one of 6 to
  8 residues within 1.6 to 2.4 Å, and longer ones about 5 Å off. **Structure ▸ Minimize…** lets
  the built residues move, so run it after a loop is built. A residue deposited without its CA or C (or, where
  a stretch stops, its backbone O) has nothing to build a side chain on or to cap from, so it
  is **removed** (⚠ in the report, under Residues removed) and the residue before or after it
  takes the cap instead: 4AGC ends in a GLN 1169 that is only its N. A file without a deposited sequence (no SEQRES or
  entity sequence) keeps its chain ends as charged termini.
- Two ions, waters, ligands or additives on one site, each partly there and not marked as
  alternate locations (6H1M's Mg and Mn, 6L46's Cl⁻ and a water, 9KVL's MPD and MRD), are
  one: the more occupied is kept and the other **removed** (⚠). A water whose
  O is under 2.0 Å from another heavy atom (not an ion) is **removed** too (⚠, with the
  distance and what it was beside): no hydrogen bond is that short, and a minimization
  diverges there. Of two such waters, the one with the higher B-factor goes. A water kept by
  hand in Inspect stays.
- **Crystallization additives** (glycerol, ethylene glycol, PEG, sulfate, phosphate, nitrate,
  acetate, buffers such as MES and Tris) are **removed**, each named in the report ("Removed:
  a crystallization additive"). They come from the crystal, not the system a simulation asks
  about, and they can crowd the pocket. An additive bonded to another residue stays. Turn
  on **More Options ▸ Keep Additives** when one is part of the site (a sulfate in a phosphate
  pocket, say); an additive deleted by hand in the viewer beforehand stays deleted either way.
- Ions take their formal charge from the file, else from the component (``FE`` is Fe³⁺, ``FE2``
  Fe²⁺, ``CU1`` Cu⁺) or the element (Na⁺, Mg²⁺, Zn²⁺, Cl⁻). An ion with neither is marked ⚠:
  set its charge by hand (the Editor pane's **Charge**).
- Phosphoserine, phosphothreonine and phosphotyrosine (SEP, TPO, PTR) take a dianionic
  phosphate (charge −2), their form at neutral pH. A protein prepared before chemsuite did
  this has a neutral phosphate, which Minimize cannot take, and preparing it again keeps it
  (Prepare keeps the hydrogens a residue already has): prepare the original structure again.
- **Optimize** chooses each Asn/Gln flip, each His tautomer (HID, HIE or HIP) and each
  hydroxyl, thiol and amine orientation by the hydrogen bonds they make, the choices solved
  together rather than one at a time.
- **Ligand forms** (on by default, More Options ▸ Ligand Forms) let each ligand take another
  protonation state or tautomer when its pocket favors it. The forms and their free energies
  in water come from **chemsuite pKa**, chemsuite's own model (the Uni-pKa method, trained on
  pKaHub's aqueous pKa data), which scores every protonation state of the whole molecule, so
  sites that affect each other are handled together; it comes with chemsuite. The report's
  **Ligands** line names the model used. Before the model is asked, every OH on a phosphorus
  and every sulfate or sulfonate OH give up their proton, since a ligand's component draws them
  protonated (ADP at net charge 0) and at the pH a protein is prepared at they are ionized; ATP
  arrives at −4, and NADP and FAD charged. A terminal phosphate's second OH (pKa about 6.5)
  goes too: kept, its hydrogen can collapse onto the oxygen beside it in a simulation. This
  happens with Ligand Forms off too, except on a ligand that comes with hydrogens of its own,
  which keeps them. No form puts a proton on an amine that hangs from a ring with a ring
  nitrogen (adenine's or guanine's NH₂, an aminopyridine): the ring nitrogen is the base. A ligand with more than 48 protonation
  states left after that stays as drawn, phosphates still charged, and the report says so on
  its line.
- **More Options ▸ Titrate** works out each group's pKa in its surroundings and takes the form
  it mostly holds at that pH, for the groups near a ligand (Pocket) or for all of them. It is
  off by default: on the benchmark the textbook forms at pH 7 are right more often.

The rest of **More Options** fine-tunes the run. Each one defaults to what Prepare does
without it, and each has its explanation in its tooltip:

| Setting | Default | What it changes |
|---|---|---|
| **Side Chains** | on | Builds missing side-chain atoms. Off: they stay as the file has them (a residue Prepare builds from nothing still gets its side chain). |
| **Lone Residues** | on | Builds a residue missing on its own. Off: the ends either side are capped instead. |
| **Longest Loop** | 8 residues | Builds each gap in the sequence up to this long (up to 12). Off: every gap longer than one residue is capped. |
| **Cap Ends** | on | Puts ACE/NME caps on the cut ends. Off: the ends are left as the file has them. |
| **Alternate Locations** | Most Occupied | Which location an atom modeled more than once keeps: the most occupied, or the first letter. |
| **Water Distance** | 5 Å | How near a ligand a water must be, with Waters ▸ Near Ligands. |
| **Water B-factor Limit** | Off | Drops waters whose B-factor is above it. A water kept by hand in Inspect stays. |
| **Keep Additives** | off | Keeps the crystallization additives. Off: each is removed and named in the report. |
| **Orient Waters** | on | Turns the waters near ligands with the rest of the hydrogen-bond network. |
| **Ligand Forms** | on | Lets a ligand take another protomer or tautomer when its pocket favors it. Off: as drawn. |
| **His** | Auto | Gives every His one tautomer (HID, HIE or HIP) instead of choosing each. A His bound to a metal keeps its own. |
| **Flips** | on | Lets Asn, Gln and His flip. Off: they keep the file's orientation. |
| **⚠ Threshold** | 1 kcal/mol | A choice whose next best is closer than this is marked ⚠, in the report and in Inspect alike. |

The repair settings apply only with **Repair** on. His, Flips, the threshold, Titrate,
Orient Waters and Ligand Forms apply only with **Optimize** on. When a setting is changed from
its default, the report's **Settings** line, under the pH and net charge, names it, so the
report says how the structure was made.

**Keep Open** leaves the dialog open when it runs, with its settings as they were, so the next
protein can be prepared, or the same one prepared again with a setting changed, without
reopening Prepare…. The choice is remembered until chemsuite closes.

The work runs in the background and can be canceled. What comes back replaces the protein in
**one** step: Undo (Ctrl+Z, in the viewer) puts the structure back as it was.
Everything else about the protein — how it is shown, colored, selected and labeled — stays.

The **report** opens beside the structure in the viewer's window: one line per thing found or decided: alternate
locations, chain breaks, gaps and chain ends not modeled, residues built, caps, missing atoms,
covalent links, disulfides and metal sites, each flip, His state and uncommon protonation
state. A line marked ⚠ is worth your eye: a chain break or gap, a residue built from nothing,
a residue with no template, an ion of unknown charge, or a choice whose next best was nearly as
good. Click a
line to select its residue and zoom the viewer onto it, with some of its surroundings, shown
as sticks (and unfaded, if a Focus faded it) until another line is clicked or the report
closes; a line naming two residues (a gap, a chain break, a disulfide) zooms out to show both
and selects the first. A hidden protein's residue is selected but not zoomed to. On a prepared
or minimized copy (**X-prep**, **X-min**), the residue's atoms are also drawn faded where they
were in the protein it was made from, when they moved: a flipped amide or His, or a
minimization's shift. A protein prepared in place has nothing left to compare with, so it
shows no ghost. Hydroxyl and amine hydrogens with nothing to bind to
are free to spin, so they are counted in one line rather than listed. The panel opens narrow;
hover over a line cut short to read it whole. Its first two lines give
the pH and the structure's net charge; right-click (or Ctrl+C) copies the report as text. The
report is saved with the session and comes back with it.

Accuracy, against 262 neutron structures: Asn flips 86%, Gln flips 80%, His orientation 90%,
His tautomer 64% (Reduce: 85/79/88/62).

### Inspect

**Structure ▸ Inspect…** runs the same preparation as Prepare…,
with the same settings, but applies nothing: it lays out everything it found and would decide
in the **Inspect** panel beside the structure, for you to go through first. The panel's first
line gives the pH.

- **Issues** are what the file is missing or carries twice, grouped by kind: alternate
  locations, missing atoms, chain breaks, gaps in the sequence, chain ends not modeled,
  residues built, caps, residues with no template, covalent links, disulfides and metal
  sites. A missing side chain has a box: untick it and it
  is left as the file has it, a gap rather than a modeled guess. A gap that Prepare builds (a
  lone residue or a loop) has one too: untick it and the gap is capped instead. It keeps its
  box, so you can tick it again. The others are there to be seen.
- **Choices** are every decision, grouped by kind: alternate locations, amide flips, His
  states, protonation states, rotors, ligand forms, crystal waters and water orientations.
  Each line gives the state chosen and how much worse the next best would be. Double-click the
  state to choose another: each state is listed with its cost against the best, so you can see
  how close the call was. A choice made by hand is in bold. Long groups (rotors, waters) come
  folded. A His can always be made HIP; the other protonation states (ASH, GLH, LYN, CYM, TYM,
  a neutral N-terminus) are choices only for the groups that titrate, so set **Titration** to
  **Pocket** or **All** to choose them.
- **Alternate locations** has a line for each residue the file models more than once, with
  the location kept (the highest occupancy, as Prepare… keeps); choose another letter to keep
  that one instead. Each letter is listed with its mean occupancy. Two residues modeled at
  one place make one line, under the first, each letter naming the residue it keeps, so the
  prepared protein has one residue there. With **Repair** off the
  file's locations are left as they are, so there are no such lines.
- **Crystal waters** has a line for each water in the file, **Kept** or **Dropped** as the
  **Waters** setting left it; overrule any one either way.
- **⚠ Only** shows just the lines worth a look, by the same rule as the preparation report:
  near ties, mixed protonation, chain breaks, residues with no template. A water's orientation
  and a hydroxyl with nothing to bind to are never flagged (any answer is as good).
- Click a line to select its residue and zoom onto it, as in the report.
- **Re-survey** solves again with your choices held. Choices are not independent — the
  hydrogen-bond network couples neighboring sites — so holding one flip can change what the
  residues around it should do, and this shows you before anything is applied.
- **Apply** prepares the structure as reviewed, in **one** undoable step, and the review
  becomes the protein's preparation report, led by what you decided by hand ("Left as in the
  file, by hand", "Chosen by hand: … (proposed: …)") so the session records how its structure
  was made. **Reset** puts every line back as the survey proposed.

What you have decided so far is saved with the session until you apply it. Reopening the
session surveys the structure again and puts your decisions back, so the costs shown are
always worked out from the structure as it is. Decisions name their residues by chain, name
and number, so an edit elsewhere in the structure in the meantime does not move them.

### Minimize

A prepared structure can be relaxed in [OpenMM](https://openmm.org), so that hydrogens, rebuilt
side chains and flipped groups settle against their neighbors while the deposited atoms stay
near where the file put them. OpenMM must be set up first (see
[Setting up OpenMM](#setting-up-openmm)); until it is, Minimize is grayed out and says why.

- **Structure ▸ Prepare…** with **Minimize** ticked leaves the protein as it was and adds two
  new ones in **one** step: **X-prep**, the prepared structure, and **X-min**, the same
  minimized. Minimize needs **Repair** with **Side Chains** and **Cap Ends** on, since a force
  field has no template for half a residue. **Minimize** is ticked by default once OpenMM is
  set up, and Prepare remembers the choice for the session. If the minimization cannot run,
  X-prep is still added, and a ⚠ line at the top of its report says why.
- **Structure ▸ Minimize…** relaxes a prepared protein **in place**, as one step that Undo
  takes back, and can be run **again whenever the structure changes** — a water deleted, a
  ligand grown, a side chain edited. It is the tool to settle an edit with, not a step of the
  preparation. Each run holds every heavy atom near where it is at the time, so the atoms the
  edit added are the only ones free to find a place; a run that cannot name a force field for
  the structure says so and changes nothing. With several models (NMR), the model shown is
  minimized.

Besides the 20 amino acids and the ACE, NME and NH2 caps, the force fields take
phosphoserine, phosphothreonine and phosphotyrosine (SEP, TPO, PTR, as dianions or with one
proton on the phosphate) inside a chain, with Amber's phosaa14SB or phosaa19SB parameters.
Anything else stops the run, each residue named with the reason: another modified residue, a
phosphorylated residue at a chain end, a crosslink between two amino acids other than a
disulfide, a ligand bonded to the protein, nucleic acids and glycans. A crosslink the file
declares (6BBU's CYS 944 CB–LYS 953 NZ) can be broken by deleting one of its two atoms in the
original structure and preparing again: Prepare rebuilds the atom without the link. A
ligand OpenFF cannot take stops it too, named with OpenFF's reason: a heme (its charge model
takes no iron) or a peroxide (Sage has no O–O bond). So do two heavy atoms of different
residues on top of each other. A run that diverges, ending with no energy or a force above
10⁵ kJ/mol/nm, stops and names the residue where it did: two atoms there started too close.

A protein Prepare copied is shown in place of the one it was made from, which is hidden; Undo
removes the copies and shows the original again. The minimization runs in three stages: hydrogens
only; then side chains and waters, with the backbone, ligands and ions held; then the whole
complex, each heavy atom held near its deposited position. Atoms Prepare built are never held.
A transition metal (Zn, Cu, Ni, Co, Fe, Mn, Cd…) keeps its site as Prepare left it: each N, O
or S bound to it stays at its distance, and its other neighbors within 6 Å come no closer.
While the deposited heavy atoms end further than the **RMSD Limit**, the last stage runs again
held twice as hard (up to three times).

| Setting | Default | What it changes |
|---|---|---|
| **Force Field** | ff14SB | ff14SB with TIP3P water, or ff19SB with OPC water. Ligands take OpenFF Sage either way. ff19SB is not offered while crystal waters are kept and not left out (OPC's fourth site is not placed yet). |
| **Solvent** | GBn2 | GBn2 implicit solvent, or none (vacuum). Kept crystal waters stay as explicit waters in both. |
| **Restraints** | Normal | How hard the deposited heavy atoms are held: Loose (half), Normal or Firm (twice). |
| **RMSD Limit** | 0.30 Å | The heavy-atom RMSD the run must end within; above it, the report marks ⚠. |
| **Platform** | Auto | Where OpenMM runs: Auto takes the fastest that works (CUDA, OpenCL, CPU). The others are listed once OpenMM has run this session. |

In Prepare these settings are under **Minimization**; Prepare and Minimize share them, and
they are remembered until chemsuite closes.

The **report** of a minimized protein gives the energy before and after, how far the heavy
atoms moved (RMSD overall, in the pocket — the deposited atoms within 5 Å of a small molecule
— and of the ligand), the closest contact's distance before
and after and the atoms it is between now, where the largest force is left, the five
residues that moved most (click one to zoom to it), the force fields and ligand
charges used, the platform, the time and the OpenMM version. A run that ends beyond the RMSD
Limit, or with two atoms closer than 2.2 Å, is marked ⚠. The report, and how the protein was
prepared and minimized, are saved with the session.

A protein minimized more than once is measured twice over. **Moved this run** is what that run
alone moved, since each run holds the atoms near where it found them; **Moved from X-prep** is
how far they have come altogether from the protein it was first minimized from, while that one
is still in the document. A residue whose hydrogens no longer bear out the form Prepare
recorded — one you edited since — is read from its hydrogens instead, and the report lists it
under **Read from the hydrogens**.

### Build System

**Simulation ▸ Build System…** puts a prepared protein and its
ligands in a box of water and ions, ready to simulate. It needs [OpenMM](https://openmm.org) set
up (see [Setting up OpenMM](#setting-up-openmm)). The parts left out in the structures list are
left out of the system, and with several models (NMR) the model shown is built. The complex is
first minimized as **Minimize** does, in GBn2, unless **Minimize First** is unticked.

| Setting | Default | What it changes |
|---|---|---|
| **Shape** | Rhombic dodecahedron | The periodic box: a cube, a rhombic dodecahedron, a truncated octahedron, a rectangular box or a hexagonal prism. For the same padding, a dodecahedron holds 29% less water than a cube and an octahedron 23% less. A rectangular box or a hexagonal prism suits an elongated protein, with **Align to Box**. |
| **Size** | Padding | **Padding** sizes the box by the water around the complex. **Edges** gives the shape's own edges outright. |
| **Padding** | 10 Å | The least water between the complex and any face of the box, so the complex is at least twice this from its own nearest image. |
| **Edges** | 80 Å | With **Size** at Edges: a cube's edge; a dodecahedron's or octahedron's lattice length (the distance between neighboring images); a rectangular box's a, b and c; a hexagonal prism's side and height. |
| **Cation**, **Anion** | Na⁺, Cl⁻ | The ions that neutralize the complex and make up the salt: Na⁺, K⁺, Li⁺, Rb⁺ or Cs⁺, and Cl⁻, Br⁻ or F⁻. |
| **Salt** | 150 mM | The ions added beside the neutralizing ones. |
| **Neutralize** | Ticked | Counter-ions that bring the net charge to zero. |
| **Protein** (Force Field) | ff14SB | ff14SB or ff19SB. |
| **Water** | TIP3P | TIP3P, TIP3P-FB, SPC/E or OPC3. ff14SB was fitted with TIP3P and ff19SB with OPC; another water runs, but is not what the force field was made with. The 12-6-4 metal model needs TIP3P. |
| **Minimize First** (More Options) | Ticked | Minimize the complex in implicit solvent before it goes in the box. |
| **Platform** (More Options) | Auto | Where the minimization runs. |
| **Align to Box** (More Options) | Unticked | Rectangular box and hexagonal prism only: the complex is turned so its principal axes lie along the box's, the longest along z, which can shrink the box around an elongated protein; a compact protein's box may come out larger (4UJ1's rectangular box grows by 7%), and the Systems pane's Nearest Image shows the result. A protein that tumbles during a long run can then come nearer its own image across the short sides. The system is drawn fitted onto the protein as shown, so the turn is not seen. |

**How the box is sized.** The padded box is centered on the middle of the complex's bounding
box. A cube, dodecahedron or octahedron is sized by the sphere about that center through the
farthest atom: its faces nearest the center lie half a lattice length out, so the lattice
length is the sphere's diameter plus twice the padding. A rectangular box is the complex's
extent plus twice the padding along each axis. A hexagonal prism's side is twice the farthest
atom's distance from the center's z axis plus twice the padding (its faces lie half a side
out), and its height the z extent plus twice the padding. Systems built before 13 December 2026
were sized with OpenMM's own padding, which leaves half as much water at the faces; a box of
edges built then was always rectangular, and still reads so.

When the system is built it is shown over its protein, with its box and water, and listed in
the [Systems](#systems) pane. The settings are remembered until chemsuite closes.

### Simulate

**Simulation ▸ Simulate…** runs molecular dynamics of a prepared
protein and its ligands in [OpenMM](https://openmm.org), which must be set up first (see
[Setting up OpenMM](#setting-up-openmm)). A protein edited after it was prepared is not
simulated until the edit has been settled: **Minimize** it, or prepare it again.

**System** chooses what is run: one of the protein's systems from **Build System…**, run exactly
as it was built, or **Build with Defaults**. Build with Defaults minimizes the complex in GBn2
and puts it in a rhombic dodecahedron of TIP3P water 10 Å around it, with Na⁺ and Cl⁻ to
neutralize it and 150 mM on top, in ff14SB. A system built before its protein changed is
refused; build it again.

Each run then goes through the same steps:

1. The system is minimized in its box.
2. It is heated from **Heat From** to the **Temperature** over **Heating**, every restraint
   held in full.
3. It is equilibrated with its heavy atoms held, and the hold is let go in the **Release**
   steps. By default there are three: every heavy atom, then the backbone alone, then the
   backbone at a quarter of the force.
4. Production runs at constant temperature (Langevin), at the **Pressure** in NPT or in a box
   that stays as built in NVT, and writes a frame every **Frame Every**.

A transition metal is held by its site, not simulated. Each N, O or S within 2.9 Å of it after
the minimization stays within 0.2 Å of its distance, and every other N, O or S, water included,
is kept beyond 2.9 Å. The run lists each site it held. A ligand bound to a held metal is
named, since its movement is then not its own.

| Setting | Default | What it changes |
|---|---|---|
| **Production** | 10 ns | How long the run goes on after equilibration, writing frames. |
| **Temperature** | 300 K | The temperature it is heated to and held at. |
| **Ensemble** | NPT | NPT holds the pressure with a Monte Carlo barostat, so the box breathes; NVT keeps the box as it was built. |
| **Pressure** | 1 bar | The pressure an NPT run is held at. |
| **Heating** (Equilibration) | 50 ps | How long heating takes. |
| **Heat From** (Equilibration) | 50 K | Where heating starts. |
| **Equilibration** (Equilibration) | 1000 ps | How long the restraints take to let go. No frames are written. |
| **Backbone**, **Side Chains**, **Ligands**, **Ions** (Equilibration) | 2 kcal/mol/Å² each | How hard each kind of heavy atom is held where it starts, before the release scales it. |
| **Release** (Equilibration) | 3 steps | Each step's share of equilibration (the shares add up to 1) and how much of the restraints the other heavy atoms and the backbone keep in it (1 all, 0 none). **Add Step** and **Remove Step** change how many steps there are. |
| **Time Step** (Integrator) | 4 fs | 4 fs with each hydrogen made 3 amu heavier (its heavy atom lighter by as much), or 2 fs with true masses. |
| **Friction** (Integrator) | 1/ps | The Langevin thermostat's coupling. |
| **Barostat Every** (Integrator) | 25 steps | How often the barostat tries a new box in an NPT run. |
| **Cutoff** (Nonbonded) | 10 Å | Where the direct-space nonbonded forces end; PME takes the rest of the electrostatics. |
| **Ewald Tolerance** (Nonbonded) | 0.0005 | PME's error tolerance. |
| **Constraints** (Nonbonded) | Bonds to H | Bonds held at their length: None, Bonds to H, All Bonds, or Bonds and Angles to H. A step over 2 fs needs at least Bonds to H. |
| **Rigid Water** (Nonbonded) | Ticked | Water held rigid, as the water models were fitted. |
| **Frame Every** (Output) | 10 ps | How often production writes a frame. |
| **Water in Frames** (Output) | Keep | Frames hold the whole box, so the water can be shown and studied later. Unticked, they hold the complex alone, about a tenth the size. |
| **Seed** (More Options) | Random | The thermostat's seed. The same seed on the same machine repeats a run. |
| **Minimization** (More Options) | 5000 | The most iterations of the minimization in the box (0 skips it). |
| **Platform** (More Options) | Auto | Where OpenMM runs. Auto takes the fastest that works; the platforms, and each GPU where there are several ("CUDA · 1: …"), are listed once OpenMM has run this session (or after **Test** under the viewer's Settings ▸ External). |

The settings are remembered until chemsuite closes. A run waits only for another run, never for
the rest of chemsuite's work, so the table and the viewer stay free while it goes. Only one run
goes at a time; a second waits in the **Jobs** list until the first ends. The computer is kept
awake meanwhile.

**Simulations** (Simulation ▸ Simulations) is a pane beside the viewer. It lists every run of the
document, newest first. A run in progress shows its step, how far it has got, the temperature
and its speed in ns/day. **Stop** ends it at its next report and keeps the frames written so
far; a stopped run can then be resumed (see [Resuming and extending a
run](#resuming-and-extending-a-run)). Below the list are the chosen run's settings, the box
(waters, ions and atoms), how each step went, the platform and GPU it ran on, the restraints
it was held by, its last checkpoint, anything to check (⚠: a temperature that was not held, no
frame written, a held metal site), and its folder.

A run's files stay in chemsuite's cache folder (`md/runs/` within it), not in the session: the
frames are far too large. Each run's folder holds:

- `trajectory.dcd`, the frames;
- `system.json`, the solvated system, and `build.json`, how it was built;
- `start.npy`, the positions when the dynamics began;
- `run.json`, what was run and how it went;
- `request.json`, what the dynamics were asked to do, and `checkpoint.xml` with
  `checkpoint.json`, the state production last saved, which a resume goes on from.

The session keeps each run's record and where its files are. On another computer, or after
the cache is cleared, the run says **(missing)**. **Show Folder** opens the folder. **Forget**
takes a run off the list and leaves its files. A run still going when the session was saved
reopens as stopped, and can be resumed from its last checkpoint.

**Play** shows the chosen run's frames on its protein in the viewer, and the models bar
steps through them. The bar works as it does for NMR models: arrows, `[` and `]`, a frame's
number, the slider, or Play to loop. Beside the count is the simulated time of the frame shown.
The protein keeps its look (styles, colors, selection, surfaces), and its cartoon, ticked
surfaces and interactions follow the frame. Selecting by distance and **Focus Ligand** use the frame shown.
Tools that work on the structure, such as Minimize, Dock or another Simulate, still use the
structure itself, never a frame.

- Each frame is fitted on its α-carbons onto the structure as shown. A run's complex drifts
  and turns in its box, and fitting keeps the trajectory over the crystal.
- Parts left out of the run stay where the structure has them.
- **Show Box** (beside Play) draws the periodic box around the protein while the run plays. A
  run at constant pressure has a box that breathes, so the box shown is each frame's own.
- **Show Solvent** draws the water and ions the run added, each molecule at its image nearest
  the protein in that frame's box, so the water stays inside the box as the run goes. The
  frames are read again the first time, with the water, from the frame shown. It is only for a
  run whose frames hold its water (**Water in Frames**). The solvent cannot be selected or
  measured.
- Both go when the run stops playing.
- A run still going can be played. New frames join as they are written.
- A run longer than about 512 MB of frames keeps every second frame, or every third, and so on,
  as many as fit.
- **Stop Playing** (in the pane, or ✕ on the bar) shows the structure again. Editing the
  protein also stops it.
- The run playing and its frame are saved with the session, and play again when it reopens.
  If the frames are missing (another computer, or a cleared cache), the structure is shown.
- A protein edited or prepared again since its run is not played: its atoms are no longer the
  run's.

#### Resuming and extending a run

Production saves a checkpoint (OpenMM's state: positions, velocities and the box) when it
starts, every 5 minutes after a frame is written, when it is stopped and when it ends. A run
stopped, failed, or cut off by chemsuite or the computer closing can go on from there.

- **Resume** takes the place of **Stop** in the Simulations pane when the chosen run is
  stopped or failed and has a checkpoint. It goes on to the production the run asked for, on
  the platform the run chose (Auto if this computer does not have it).
- **Extend…** gives a run that is done, or stopped with a checkpoint, more production:
  **More Production** (10 ns unless changed) counted from its last checkpoint, and the
  **Platform**.
- The run reads as running again, its progress counted from where it left off. Frames written
  after the checkpoint are dropped, and the new ones join the same trajectory. When it ends the
  details list a second Production step after the first.
- A run goes on with the settings and restraints it started with, not the protein's current
  ones; its folder holds its system, so the protein need not be as it was.
- The checkpoint is portable: a run can go on on another GPU, the CPU or the other computer
  (with its folder). It is then the same run in every way that matters, though not
  bit-for-bit the run it would have been.
- A run stopped before production (while heating or equilibrating) has no checkpoint and is
  started again with **Simulate…**. So is a run made before checkpoints were added.
- Only one run goes at a time, whichever GPU each chose; a resumed run waits for the one going.

#### Systems

**Systems** (Simulation ▸ Systems) is a pane beside the viewer. It lists the solvated systems built
in the session, newest first, each with its box and how much water went in. The systems are
saved with the session, and their files stay in chemsuite's cache folder. Below the list are
the chosen system's box, ions, force fields, what was added, its **Nearest Image** (how close
the complex came to its own periodic copy as built) and where its files are.

- **Show Box** draws the periodic box around the system's protein as the shape it was built
  as: a cube, a rhombic dodecahedron, a truncated octahedron, a rectangular box or a hexagonal
  prism. The box is placed by fitting
  the system's protein onto the one shown, so it follows the protein wherever it is drawn.
- **Show Solvent** draws the water as wire and the ions as balls. Each molecule is drawn at
  its periodic image nearest the protein, so the water fills the box's own shape. The solvent
  cannot be selected or measured.
- **Simulate…** opens the Simulate dialog with this system chosen.
- **Show Folder** opens the folder that holds the system's files.
- **Forget** takes the system off the list and stops drawing it; its files stay.

The protein must be shown in the viewer for its box and solvent to be drawn. Hiding the protein
hides them too.

#### Restraints

**Restraints** (Simulation ▸ Restraints) is a pane beside the viewer. It lists the restraints every
run of a protein is held by, kept with the session. Each restraint belongs to one protein and
holds the same atoms through edits elsewhere in it.

- **Hold Selection** holds the selected heavy atoms where they start, 10 kcal/mol/Å² unless you
  change it (up to 100).
- **Freeze Selection** holds them at 100 kcal/mol/Å², as firmly as a 4 fs step allows: they
  move a few hundredths of an ångström. They are not made massless, so the pressure control,
  the time step and the hydrogen bonds' constraints stay as they are.
- **Restrain Distance** holds two atoms at a distance: the two selected, or else the last
  distance measured. The **Target** starts at their distance in the structure. Within the
  **Tolerance** there is no force; beyond it the force is harmonic, 10 kcal/mol/Å² unless you
  change it.
- **Remove** removes the chosen restraints. Runs made already keep theirs.

Hydrogens are left out of a hold, as equilibration leaves them out of its own. The restraints
are drawn over the protein in the viewer: a ring on each atom held (teal) or frozen (dark
blue), and a dashed line with its target between two atoms held at a distance (purple).

They hold for the whole run: the minimization in water, heating, equilibration and production.
An atom is held where it is when the dynamics begin, after the minimization in GBn2 and the
solvation, not where the file put it; that minimization already holds every heavy atom near
its place. Simulate refuses to run while a restraint names an atom the run will not have (a
part left out, or an atom since removed), and says which. The run's details list the
restraints it was held by.

#### Analyzing a run

**Analyze…** in the Simulations pane opens the **Trajectory Analysis** pane on the chosen run.
The pane lists what is measured in the runs of that run's protein. Each protein keeps its own
list with the session, and every run of the protein can be measured with it. A protein with
nothing on its list yet starts with the **Overview** (below), so one click on **Analyze** still
gives the ligand's RMSD, interactions and pose clusters.

The frames are read as **Play** reads them: mapped onto the protein and fitted on its
α-carbons. Parts left out of the run are left out of every measure.

| Control | What it does |
|---|---|
| **Protein** | The protein whose runs are measured; the list shows its measures. |
| **Runs** | The protein's runs, newest first: tick the ones to measure (the newest is ticked to start). Several ticked are measured together (below). |
| **Add** | A new measure: RMSD, RMSF, Distance, Angle, Dihedral, Contacts, Radius of Gyration, SASA, Secondary Structure, Backbone Torsions, Ligand Torsions, PCA, Cross-Correlation, Count or Overview. |
| **Presets** | **Standard** adds an Overview of the first ligand. **Stability** adds the RMSD of the α-carbons, the RMSD of the ligand's heavy atoms fitted on its pocket (against the structure), the α-carbons' RMSF (coloring the protein), the radius of gyration of the protein's heavy atoms, the protein's SASA and secondary structure, and, with a ligand, the first ligand's SASA in the complex, its torsions and its hydrogen bonds (a Contacts measure of hydrogen bonds per atom pair with everything else, whose count is the number of hydrogen bonds in each frame). **Ligand Interactions** adds the first ligand's Contacts of every kind with everything else (the protein, metal ions, waters and other ligands, as the Overview counts them), coloring the protein by their occupancy. |
| **From Measurements** | A distance, angle or dihedral for each measurement of two, three or four atoms made in the viewer on this protein (one already on the list is not added again). |
| **Edit…**, **Remove** | Change or remove the chosen measure (double-click edits too). |
| **Skip First** | Frames from the start of production left out while the complex settles (0 ns). |
| **Stride** | Measure every n-th frame (1), which is faster on a long run. |
| **Play Mode** | After an analysis with a PCA: plays one of its principal components over the protein in the models bar (below). |
| **Analyze** | Measures the runs ticked in the background (shown in the **Jobs** list, where it can be stopped). |

**Choosing atoms.** Each set of atoms is typed in the viewer's selection language
(`resi 50-60 and name CA`, `chain A and backbone`, `resn ATP and not hydrogen`, a saved
selection as `$site`, or `$selection` for what is selected now), or taken with **Use
Selection** from the atoms selected in the viewer. Atoms taken from the selection are kept by
atom, so later edits elsewhere in the protein leave the measure on the same atoms; typed text is
read again on the structure each time the run is analyzed. Words such as `within 5 of` are read
on the structure as shown, once, unless the set is read **Each Frame** (below). A point of a distance, angle or dihedral
that holds several atoms is their centroid (their unweighted center).

| Measure | Atoms | Settings | Gives |
|---|---|---|---|
| **RMSD** | **Measure**, **Fit On** (α-carbons of the polymer to start) | **Reference**: the first frame analyzed, the structure as shown, or the run's average structure | Å per frame |
| **RMSF** | **Measure**, **Fit On** | **Per** residue (the mean of its measured atoms) or atom; **Color Protein** | Å per residue or atom |
| **Distance**, **Angle**, **Dihedral** | **Point 1** to 2, 3 or 4, each may be read **Each Frame** | **Cutoff** (none to start) and **Count Frames** at or below, or at or above it; a distance **Between** the centroids or the nearest atoms | Å or degrees per frame |
| **Contacts** | **Set A**, **Set B** (`ligand` and `polymer` to start) | **Kinds** (every kind to start), **Per** residue pair or atom pair, **Color Protein** | the interactions of A with B: their count per frame, each one's occupancy |
| **Radius of Gyration** | **Atoms** (`polymer and not hydrogen` to start), may be read **Each Frame** | **Weight**: mass or none | Å per frame |
| **SASA** | **Atoms** (`polymer` to start) | **Context**: in the complex or alone; **Per** residue or atom; **Color Protein** | the atoms' total area per frame (Å²), each residue's mean |
| **Secondary Structure** | **Atoms** (`polymer` to start) | **Color Protein** | how many residues are helix, strand and coil per frame; each residue's shares |
| **Backbone Torsions** | **Atoms** (`polymer` to start) | none | φ, ψ and χ1 per residue, and a Ramachandran plot |
| **Ligand Torsions** | **Ligand** (with 4 heavy atoms or more) | none | each rotatable bond's dihedral per frame (degrees) |
| **PCA** | **Measure**, **Fit On** (α-carbons of the polymer to start) | **Components** (3), **Weight**: none or mass, **Color Protein** | each component's score per frame, its eigenvalue and share of the motion, each residue's share of it, and its motion to play |
| **Cross-Correlation** | **Measure**, **Fit On** (α-carbons of the polymer to start; at most 1,000 measured atoms) | none | a matrix of how each pair of atoms moves together, −1 to 1 |
| **Count** | **Atoms**, always read each frame (`water and within 3.5 of ligand` to start) | **Count**: atoms, residues or waters | how many the selection holds per frame |
| **Overview** | **Ligand** (with 4 heavy atoms or more) | **Cluster Cutoff** (More Options, 2.0 Å), **Color by RMSF**, **Cluster Rows** | D4's frames columns, colors and cluster rows (below) |

Each frame is fitted by the least-squares rotation of its **Fit On** atoms onto the
reference's (unweighted, as cpptraj's `rms`), then the **Measure** atoms' RMSD is taken. The
average structure is found by fitting every frame onto the first, averaging, and fitting onto
the average again until it settles. RMSF is each atom's fluctuation about its mean place, the
frames fitted onto the average structure. A dihedral lies between −180° and 180° and is
positive when the near bond turns clockwise onto the far one. On a 1,000-frame run of 4UJ1,
every RMSD, RMSF, distance, angle and dihedral matched cpptraj's within 0.0001 Å or degree.

**Contacts.** In each frame, Set A's interactions are found by the same rules as a pose's
(PLIP's criteria: hydrogen bonds, salt bridges, π-stacking, cation–π, hydrophobic contacts,
halogen bonds, metal coordination and water bridges, and clashes; each kind's tooltip gives its
distances and angles), and those whose partner is in Set B are kept. An interaction is named by its kind
and the two residues it joins (`Hydrogen Bond A/NVX 1351 – A/GLU 170`), or the two atoms with
**Per** atom pair, and counted once per frame however many atoms of the two residues take part.
Its **occupancy** is the share of frames it holds in. A water bridge (two hydrogen bonds through
one water) is named by its two ends, not its water, so it counts whichever water makes it in
each frame. A run that kept its solvent (the water box written into its frames) bridges through
its own waters as well as the structure's; a run written without its water bridges only through
the structure's own waters. A run's water is read only when it fits in memory with every
frame the player reads; when it does not, the status bar says so and water bridges go through
the structure's own waters, so every measure still sees the same frames. Contacts are slower
than the other measures: on the 1,000-frame 4UJ1 run (5,605 atoms without its water), one
Contacts measure of the ligand with the protein took about 21 s, and each Contacts measure (and
each Overview) searches every frame again.

**Stability and structure.**

- **Radius of gyration**: the root-mean-square distance of the atoms from their center,
  weighted by mass (as cpptraj's `radgyr`) or not.
- **SASA**: each atom's solvent-accessible surface by the Shrake–Rupley method. 960 points are
  spread over a sphere of its van der Waals radius plus a 1.4 Å probe (a water), and the
  points no neighbor covers are counted. The radii are Bondi's (1964): H 1.20, C 1.70,
  N 1.55, O 1.52, S 1.80 Å, and 1.80 Å for an element Bondi did not list.
  - **In the Complex**: the surroundings are every other atom of the complex except water,
    since water is the solvent.
  - **Alone**: the atoms are measured by themselves.
  - For a ligand, the difference between the two is the area the protein buries.
- **Secondary structure**: assigned in each frame as the cartoon assigns it, a DSSP reduced to
  three states. α-helices are helix. Ladders of β-bridges are strand. 3-10 and π helices,
  turns, bends and lone bridges count as coil.
- **Backbone torsions**: φ (C–N–CA–C), ψ (N–CA–C–N) and χ1 (N–CA–CB and the side chain's next
  heavy atom), with the IUPAC sign. φ needs the residue before, joined by its peptide bond,
  and ψ the residue after. Glycine and alanine have no χ1. χ1's shares of frames are counted
  in Lovell's three wells: p (+60°), t (180°) and m (−60°), each 120° wide.
- **Ligand torsions**: one dihedral for each rotatable bond of the ligand. A rotatable bond is
  single, out of rings, and has neither end terminal or in a triple bond. Amide C(=O)–N bonds
  and bonds to a symmetric end (CF3, a tert-butyl's C(CH3)3, CO2⁻, NO2) are left out. Each is
  named by its two middle atoms (`Torsion C1'–N9`). The bond orders come from the structure's
  own file or the built-in templates, never the online dictionary.
- **Equilibration**: each series' summary also says where it settled (Chodera's method, 2016).
  Each start is tried, and the one that leaves the most effectively independent frames after
  it is kept. A frame counts as less than a whole sample when it is correlated with the frames
  near it; the statistical inefficiency, from the series' autocorrelation, says how much less.
  From that start, the summary gives the effective samples, the standard error of the mean
  (SD × √(inefficiency ÷ frames)) and the drift (the least-squares slope, per ns). A drift
  much larger than the standard error means the measure is still moving.

On the 1,000-frame 4UJ1 run, the radius of gyration matched cpptraj's within 0.0001 Å. The
SASA's total matched MDTraj's within 0.1%, and every residue within 0.5 Å². The secondary
structure agreed with cpptraj's DSSP on 97.9% of residue-frames; most of the rest are
3-10 helices, turns and lone bridges, which DSSP names and the reduced assignment calls coil.
Every equilibration start matched pymbar's frame for frame. SASA is the slowest of these:
about 50 ms a frame for the 5,600-atom complex.

**Reading a selection each frame.** A typed set of a Distance, Angle, Dihedral or Radius of
Gyration can be read **Each Frame**, and a **Count**'s always is. Its text is then read again
on every frame, so a set such as `water and within 3.5 of ligand` holds, in each frame, the
waters near the ligand then:

- On a run that kept its water and ions, the run's own waters are included. Each water is
  placed at its image nearest the complex in that frame, as **Play** shows them; the run's
  waters are numbered after the structure's residues, so `resi 82` never means a water. Only
  their oxygens are read: `water` holds a run water's oxygen, and a structure water's every
  atom, so `water and name O` counts both alike. When the frames and their water do not fit in
  memory together, every second (or n-th) frame is read so the water can be, and the status
  bar says so.
- A point that holds nothing in a frame gives no value there. The summary is taken over the
  frames that have one, and a measure empty in more than 10% of its frames gets no
  equilibration.
- Saved selections (`$site`) and `$selection` are the atoms they named when the run was
  analyzed; secondary-structure words (`helix`) are read on the structure as shown.
- RMSD, RMSF, Contacts, SASA, Secondary Structure, the torsions, PCA and Cross-Correlation
  take fixed atoms, so a set read each frame cannot be used there.
- A Distance **Between** the **Nearest Atoms** is the distance from the closest atom of one
  point to the closest of the other in each frame, with fixed sets or sets read each frame:
  the gap between a ligand and a loop, say, rather than between their centers.

On the 1,000-frame whole-box 4UJ1 run, the number of waters whose oxygen is within 3.5 Å of the
ligand and the number of protein residues within 4 Å of it matched MDTraj's
`compute_neighbors` on every frame, and the nearest-atom distance to the closest residue
matched within 0.00001 Å. Counting the waters took under a second per 1,000 frames.

**Principal components and cross-correlation.**

- **PCA** (principal component analysis) finds the directions in which the measured atoms move
  most. Every frame is fitted on the **Fit On** atoms onto the run's average structure (found
  as for an RMSD), and the covariance of the measured atoms' positions is decomposed, as
  cpptraj's `matrix covar` and `diagmatrix` do. **Weight** by mass multiplies each coordinate
  by the square root of its atom's mass first (cpptraj's `mwcovar`). The first component is
  the collective motion with the largest variance, the second the largest at right angles to
  it, and so on. Each frame's **score** on a component (Å) is how far along it the frame lies.
  A component's sign is arbitrary; chemsuite makes its largest element positive, so the same
  run gives the same signs.
- **Cross-Correlation** is the dynamic cross-correlation matrix (Ichiye and Karplus, 1991): for
  each pair of measured atoms, the mean product of their displacements from their mean
  places, divided by both atoms' fluctuations, the frames fitted as for a PCA. +1 means the two
  move together in the same direction, −1 in opposite directions, and 0 that their motions are
  unrelated (or at right angles). Measured on α-carbons, it shows domains that move as one and
  regions that move against each other.
- **Play Mode** plays a component over the protein: the frame closest to the average moved out
  along the component to two standard deviations of its scores each way and back, in 40
  frames, stepped in the models bar like a run (the bar shows no time for them). Every atom
  moves, not only the measured ones: each atom's motion along the component is the
  least-squares fit of its fitted positions to the component's scores, so side chains and a
  ligand follow the backbone. A mode replaces a run playing over the protein, is not saved
  with the session, and is offered until the protein is analyzed again; after the protein is
  edited, Play Mode asks for a new analysis first.

On the 1,000-frame 4UJ1 run (337 α-carbons), the first ten eigenvalues matched cpptraj's within
0.0001%, the first three components' directions matched exactly, every score matched within
0.0002 Å, and every element of the cross-correlation matrix within 0.000002. On 10,000 frames
of 300 α-carbons, a PCA took about 1.7 s and a cross-correlation about 1 s.

**What comes out.** Each table opens in a new, unsaved window. Its columns can be plotted,
filtered and summarized like any table's.

- **Frames table**: one row per frame analyzed:
  - **Frame**, the number the models bar shows, and **Time (ns)**;
  - each Overview's columns: **RMSD Protein** (α-carbons), **RMSD Pocket** (protein heavy atoms
    within 5 Å of the ligand) and **RMSD Ligand** (its heavy atoms, fitted on the pocket, so a
    ligand that leaves shows it), all in Å against the first frame kept; **Cluster**, the
    frame's pose cluster; and a 0/1 column for each interaction of the ligand held in at least
    5% of the frames, named by its kind and partner residue (`Hydrogen Bond A/ASP 855`), the
    most held first, at most 40 of them. The mean of an interaction's column is its
    occupancy. The water and ions the run added are not in the frames, so only contacts with
    the structure's own waters count;
  - a column per RMSD, distance, angle and dihedral, named by the measure and its unit
    (`Salt Bridge (Å)`);
  - for each Contacts measure, a column of how many of its interactions held in each frame
    (`Contacts A/ATP 1 (count)`), and a 0/1 column for each interaction held in at least 5% of
    the frames, named as in the contacts table, the most held first, at most 40 per measure;
  - a column per radius of gyration (Å) and SASA (Å²), three per Secondary Structure (its
    helix, strand and coil residues: `Secondary Structure Helix (residues)`), and one per
    rotatable bond of a Ligand Torsions (`Torsion C1'–N9 (°)`);
  - a column per component of each PCA, its score (`PCA PC1 (Å)`; amu½ Å weighted by mass).

  Plots open with it, at most six: the Overview's RMSD Ligand (else RMSD Protein) over time, a
  line plot of each measure over time, and a histogram of each measure with a cutoff. A PCA's
  scores are not plotted over time; instead each PCA with two components or more opens a
  scatter plot of PC2 against PC1 colored by time, and a density plot of the same, on which
  the states the run visited show as separate clusters.
- **RMSF table**: one row per residue (or atom) of each RMSF, with **Measure**, **Residue** and
  **RMSF (Å)**, and a bar plot.
- **Contacts table**: one row per interaction of each Contacts measure that held in any frame,
  the most held first, with **Measure**, **Kind**, **A**, **B**, **Pair** and **Occupancy (%)**,
  and a bar plot of the occupancy.
- **SASA table**: one row per residue (or atom) of each SASA, with **Mean SASA (Å²)** and its
  **SD (Å²)** over the frames, and a bar plot.
- **Secondary Structure table**: one row per residue, with **Helix (%)**, **Strand (%)**,
  **Coil (%)** of the frames and the state it is in **Most Often**.
- **Torsions table**: one row per residue of each Backbone Torsions, with the circular mean
  and SD of φ, ψ and χ1 and **χ1 p (%)**, **χ1 t (%)**, **χ1 m (%)**.
- **Ramachandran table**: one row per residue and frame, with **Frame**, **φ (°)** and
  **ψ (°)**, and a scatter plot of ψ against φ. Past 200,000 rows, every n-th frame is kept.
- **PCA table**: one row per component of each PCA (the first 20, whatever **Components**
  says), with its **Eigenvalue** (Å², the variance of its scores), **Variance (%)** (its share
  of all the motion) and **Cumulative (%)**, and a bar plot of the shares.
- **Modes table**: one row per residue of each PCA, with each component's share of it
  (**PC1 (%)**…, the sum of its atoms' squared loadings, so each column sums to 100), and a bar
  plot of the first.
- **Cross-correlation table**: one per Cross-Correlation measure, with a row and a column per
  measured atom (named by residue when there is one atom per residue), opened as a heatmap
  from blue (−1) to red (+1).
- **Summary table**: one row per measure over time, with its **Mean**, **SD**, **Min** and
  **Max**, and for a measure with a cutoff, **Frames Within Cutoff (%)**: for a distance
  between two residues, that is how often they are within it. A dihedral's mean and SD are
  circular, so angles on either side of 180° average to 180°. Every measure but an angle also
  has **Equilibrated At (ns)**, **Effective Samples**, **SE** and **Drift (/ns)** (above).
- **Colors**: an Overview with **Color by RMSF**, and an RMSF with **Color Protein**, color each
  residue by its RMSF: dark blue under 0.75 Å, light blue to 1.25 Å, white to 2 Å, salmon to
  3 Å, red beyond. These are colors set by hand, so they are saved with the session, and a
  scheme from the **Color** menu replaces them. The status bar names the Overview's three most
  mobile residues. A Contacts measure with **Color Protein** colors each residue in its
  interactions (both sides) by the highest occupancy among them: pale yellow under 25%, orange
  to 50%, red to 75%, dark red beyond; residues in none keep their color. A SASA with **Color
  Protein** colors each residue by its mean area: dark blue under 10 Å², light blue to 30 Å²,
  white to 60 Å², salmon to 100 Å², red beyond. A Secondary Structure with **Color Protein**
  colors each residue by the state it is in most often: helix red, strand yellow, coil gray. A
  PCA with **Color Protein** colors each residue by its share of the first component, relative
  to the residue that moves most in it: dark blue under 10%, light blue to 25%, white to 50%,
  salmon to 75%, red beyond.
- **Cluster rows**: an Overview with **Cluster Rows** groups the ligand's poses (heavy-atom
  RMSD, fitted on the pocket) by the GROMOS method: the frame with the most others within the
  cutoff starts a cluster with them, and so on until every frame is in one. Each cluster's
  central pose becomes a row of this table, the largest cluster first, linked to the protein
  like a docked pose, with **MD Run**, **MD Frame**, **MD Cluster**, **MD Cluster Size** and
  **MD Share (%)** (of the frames analyzed), named apart from the **Cluster** tool's own
  column. Making a row current draws its pose in the pocket. If the protein is playing that
  run, it shows the row's frame instead.

A protein with no ligand gets, from an Overview, the protein's RMSD, its RMSF and nothing else.
Analyze is unavailable, with the reason in its tooltip, while a measure's text cannot be read,
names atoms no longer in the protein, or leaves a set with no atom in the run. If the protein is
edited while the analysis runs, the tables still open, but nothing is colored and no rows are
added.

**Several runs together.** Ticking several runs of the protein (replicas, or a run and its
extension) measures them in one go, with the same measures:

- Every table holds every run's rows, one run after another, with a **Run** column first
  (`1ATP · 2026-12-09 17:05`, as the list names it). The frames table's line plots draw one
  line per run, and a PCA's scatter plot colors its points by run.
- Each run is measured on its own, Skip First and Stride applied to each: an RMSD against the
  first frame or the average uses that run's own, each run's frames are numbered from its own
  start, the summary has a row per measure per run (where it settled read from that run
  alone), and each run's Overview adds its own cluster rows.
- A **PCA** is one analysis of every run's frames together: they are fitted onto one average
  and share one set of components, so the runs' scores lie on the same axes and the scatter
  plot shows which states each run visited. Its tables, and Play Mode, are those of the joint
  analysis. A **Cross-Correlation** pools the runs: each atom's displacements are taken from
  its mean place in its own run, so a run that drifted away does not read as motion.
- The protein is colored by each residue's value averaged over the runs (RMSF, occupancy,
  with 0 for a run in which a contact never formed, and SASA); a residue's secondary structure
  is the state most of the runs found it in.
- The runs share the memory one run's frames may take when played, so two long runs may each
  be read every second frame where one alone is read whole; the status bar says so.

Runs of different proteins are not measured together.

### Dock

**Simulation ▸ Dock…** docks the table's ligands into a pocket with
[AutoDock Vina](https://github.com/ccsb-scripps/AutoDock-Vina) 1.2.7, which ships with
chemsuite (Apache-2.0; no download and nothing to install), or with
[gnina](#setting-up-gnina) where you have installed it (**Method ▸ Engine**). The poses are kept with the
protein and listed in the **Poses** panel beside the pocket they were docked into, since that
is where the work was done; **Copy to Table** puts the ones you choose into the table, where
each becomes a row linked to its protein, draws in its pocket when its row is current, and
answers plots, filters and SAR as anything else does.

Prepare the protein first: Vina types an atom by the hydrogens on it, so a structure with none
is turned away with a line pointing at **Structure ▸ Prepare…**.

- **Protein** is the receptor. **Ligands from** is where the ligands come from:
  - **This Table** — a structure **Column**, over the **Rows** you choose (All, Shown or
    Selected).
  - **SMILES** — molecules typed or pasted in, one a line, each with an optional name after a
    space (`CCO ethanol`), as a `.smi` file's lines are. A line with no name of its own is named
    by its own text, blank lines and lines beginning `#` are left out, and a line that is not a
    structure is counted and left out. Paste a molfile and the whole block is read as the one
    molecule it is.
  - **A File** — any molecule file chemsuite opens (SD, SMILES, CSV/TSV, Excel, mol2, ChemDraw,
    Marvin, Maestro, XYZ, InChI). Each record is docked under the name the file gives it, and one
    that gives none is named after the file. The file is read when the run starts, not when it is
    chosen, so a long library does not hold up the dialog, and **Cancel** stops the reading too.

  Ligands pasted in or read from a file are **docked without becoming rows**: their poses appear
  in the **Poses** panel under the name they were given, and **Copy to Table** is still how any
  pose reaches the table. A ligand with no structure at all is skipped, and the run says how
  many rows, lines or records that was.

  **3D coordinates are recognized wherever they come from** — an SD record, a mol2 or XYZ file,
  a pose, a cell the [Conformers](#generate-conformers) tool filled — and that ligand is docked
  as it stands. A ligand that carries none (a SMILES, a flat drawing, a 2D file) is built in 3D
  by chemsuite first, never handed to Vina flat: Vina searches the rotatable bonds but it does
  not build a structure. They are built in worker processes before the docking starts, so the
  window stays usable and **Cancel** stops the run while they are being made, as
  [Generate Conformers](#generate-conformers) builds them (CONFORGE where it is installed, else
  ETKDG, with no energy window).

  **Method ▸ Conformers** is how many conformers of each ligand are docked — **one** by
  default, at most 20 — whether it carried them or they were built for it: the first of an
  ensemble, which is its lowest-energy conformer where the generator ordered them so. Each
  conformer sent is a whole Vina search, and Vina turns the rotatable bonds itself, so an
  ensemble's conformers largely search the same torsions again for a result that is then
  narrowed back to the **Poses** asked for. Raise it only for the geometry Vina holds fixed,
  such as a saturated ring's pucker: a run costs its ligands times this number.
- **Box ▸ Around** is where the search box comes from: the **Ligand** the viewer has active,
  the **Selection** there, a **Pocket** found in the protein, the whole **Protein**, or **Typed**
  numbers of your own. **Padding** is the room left around those atoms. The center and size are
  shown either way, in ångströms. The dialog is not modal, so the ligand can be focused or the
  atoms selected while it is open: the box follows what the viewer shows.
  - **Pocket** lists what **Structure ▸ Find Pockets…** found in the chosen protein, best first,
    and puts the box around that pocket's alpha spheres, which fill it, rather than around the
    atoms lining it. It is offered only for a protein that has been searched and not edited since
    — the pocket is then no longer where it was found.
- **Flexible Side Chains** are the side chains Vina may turn while it docks, by residue
  (`A/MET 790`), which you can type or fill in. **Selection** takes the side chains of what is
  picked in the viewer — click residues in the 3D view, the sequence strip or the tree, they all
  feed the same selection. **Near Box** takes the side chains reaching into the search box,
  nearest first, with the ångströms beside it saying how far past the box still counts. Leave
  the field empty and the receptor is rigid. At most eight can turn: each one multiplies the
  search. Only an amino acid's side chain can turn, and not glycine's, alanine's or proline's,
  which have none to turn; name one anyway and the run says so and leaves it rigid.

  A flexible pose is drawn with its side chains where Vina put them. The hydrogens are a
  different matter: AutoDock merges a side chain's non-polar hydrogens into the heavy atoms, so
  Vina never reports where those went, and they are hidden on a side chain that turned rather
  than drawn where they used to be. Polar hydrogens — a serine's **HG**, a threonine's **HG1** —
  do move and are drawn.

  **Affinities from a flexible run are not comparable with a rigid one**: the two are different
  calculations. Compare flexible with flexible. The search box has to hold the side chains as
  well as the ligand — Vina will not move an atom outside it — so check the box still covers them
  after choosing.

- **Engine** is which program docks: **Vina**, which ships with chemsuite, or
  **Gnina**, which runs the same search with a convolutional network scoring and reordering the
  poses. Gnina is installed by you and set up under
  [Settings ▸ External](#setting-up-gnina); until it can run — and on macOS, where it has no
  build at all — the choice is grayed out and its tooltip says why. The two engines take
  different settings, and only the chosen one's rows are shown.

- **Scoring** is Vina's own function or **Vinardo**; **Exhaustiveness** how hard the search
  tries (doubling it roughly doubles the time); **Poses** how many to keep per ligand, best
  first — over all of that ligand's conformers together, ranked afresh by affinity.
  **Conformers** is how many conformers of each ligand are docked. **More Options** holds the
  **Energy range** (how far above the best pose to keep) and the **Seed** (the same seed docks
  the same way every time).

  chemsuite starts from Vina's own defaults — **Exhaustiveness 8** and **one conformer** a
  ligand — so a run's cost is in proportion to the ligands it was given. Both are worth raising
  on a short list of ligands that matter, where a best pose less likely to be a lucky or
  unlucky search is worth the time: each doubles it.

- **With Gnina chosen**, **Scoring** and **Energy range** give way to the network's own
  settings. **CNN scoring** is how much of the search it sees: **Rescore**, where the search is
  Vina's and the network scores and reorders what it found, or **None**, the search alone with
  no network and no CNN numbers, which is about 15% faster. **Pose order** is which number
  ranks a ligand's poses — the network's **CNN score**, its **CNN affinity**, or the Vina
  **Energy**; the engines disagree about which pose is best, and that disagreement is the point
  of the network. Under **More Options**, **Min RMSD** is how far apart two poses must be to
  both be kept, which is how gnina thins redundant poses: it has no energy range at all.
  **GPU** runs it on an NVIDIA card where there is one — on one measured ligand 70 s with a
  card against 92 s without, so a GPU is worth having and is not required.

  **Gnina docks one ligand at a time.** Its work is on the GPU, which is one device it offers
  no way to share, so a library is docked ligand after ligand where Vina fills the machine.
  Exhaustiveness, Poses, Conformers, the flexible side chains, the Control and the Seed mean
  the same thing for both engines, and both are handed the same prepared receptor, which is
  what makes their numbers comparable.

- **Control** redocks one of the protein's own ligands alongside the run, starting from the
  pose it has in the structure, and measures how far its best pose landed from where it
  started: the heavy-atom RMSD, symmetry corrected, with nothing superposed, which is the
  redocking RMSD the docking literature reports. Under 2 Å is the usual line for "these
  settings can find a pose that is known to be right"; well above it says the box, the
  preparation or the search is wrong, and the run's other scores are worth little. The
  control is docked as an ordinary ligand named **(control)** after its residue, so its poses
  appear with the rest, and the result is in the run's message and on the run in the
  **Poses** panel. The row appears only when the chosen protein has a ligand.

  Where a ligand was docked as several conformers, its **RMSD l.b.** and **RMSD u.b.** are
  each within the run of the conformer that pose came from, since that is what Vina reports.

The run is a background job with progress, and canceling keeps the ligands that already
finished. Its ligands are docked beside each other, one per hardware thread but one, each in a
single-threaded Vina of its own — fewer on a machine short of memory, since Vina's search grid
over a pocket takes about half a gigabyte.

Flexible side chains are written out too: the receptor's rigid part, a `flex.pdbqt` beside it
and a `flex` line in the config, so a saved run docks the same way at the command line as it
would in the app.

**Save Input Files…** writes the run to a folder instead, to dock with Vina at the command
line; it writes a **Vina** run, so the button is grayed out while the engine is Gnina. **Command Line ▸ Write** sets how much: **Everything** (`vina.conf` with the search box
and the conditions, `receptor.pdbqt`, one file per ligand in `ligands`, `ligands.csv` saying
which row and conformer each file came from — the row is left empty for a ligand that came from
no row, one pasted or read from a file — and `run.sh` / `run.bat`, which run
`vina --config vina.conf --batch ligands --dir out`), **Receptor** (the config and the
receptor) or **Config** (the config alone). Config needs only a box, so it can be saved before
the protein is prepared, or with no protein at all when the box is typed. It writes whichever
source **Ligands from** chose, and builds its ligands exactly as a run inside chemsuite does:
3D as it stands, one file a conformer and at most **Method ▸ Conformers** of them a ligand,
that many built for a ligand that holds none, and the **Control** ligand if one is chosen. With this folder the docking can be done entirely outside chemsuite.

Every run is kept, numbered in the order it was made and labeled with how it was scored
("Run 2 · Rescored (vinardo)", "Run 3 · Docked (vina, flexible)"), so a new run never
overwrites an earlier one. The **Poses**
panel shows one protein's runs, one at a time: the list at its top chooses which, newest
first, and **Remove Run** forgets the one shown (rows already copied to the table stay). It
groups that run's poses by ligand, each ligand showing its best affinity and its poses under
it: **Pose** (1 is the engine's best), **Affinity (kcal/mol)** — **MM/GBSA ΔE** for a run
scored that way — **Strain** (only once it has been measured, below), **CNNscore** and
**CNNaffinity** (only for a run gnina's network scored), **RMSD l.b.** and
**RMSD u.b.** (Vina's own spread of that pose against the best one). Click a pose to see it in
the pocket. Ctrl+C copies the scores as text, and **Copy to Table** writes the chosen poses as
rows holding **Protein**, **Ligand** (the pose), **Pose**, **Affinity (kcal/mol)**, the two CNN
columns where the run has them, **RMSD l.b.**, **RMSD u.b.** and **Docked From** (the row it
was docked from) — then run
**Ligand ▸ Interactions to Table** on those rows to profile them.

**Gnina's two numbers run the other way from the affinity: higher is better.** **CNNscore** is
how much a pose this looks like to the network, from 0 to 1; **CNNaffinity** is its predicted
affinity in pK units, not kcal/mol. The **Affinity** beside them is gnina's
`minimizedAffinity`, a Vina score, where lower is better as always. A ligand's own row carries
its best of each: its lowest affinity and its highest CNN numbers. The runs are saved with the
document and come back with it, panel and all.

Only the parts of a receptor that AutoDock knows are used: the polymer, waters, ions and
glycans. Ligands, buffers and additives are left out — a ligand is what is being docked — and
the run says which residue names were left out.

**Simulation ▸ Rescore Poses…** scores poses that already exist exactly where they stand, with
Vina, Vinardo, **Gnina** or MM/GBSA. Gnina is the affordable way to use the network: scoring a
pose costs about a second and a half against a minute to dock one, so poses Vina found can be
reordered by the network without docking again. **Poses** chooses what to score: **Docked**, the poses of one of the
protein's runs (**Run**, the one shown in the Poses panel to begin with); or a **Table
Column** of structures over the rows you choose. The scores are a new run beside the one they
came from, which is left as it was, so the two functions can be compared pose by pose. Use it
too to score a pose moved by hand in the sketcher.

**MM/GBSA** is not a docking score: it puts each pose back into the *prepared* protein and
evaluates a force field (Amber's GBn2 implicit solvent) over the whole complex, in the same
OpenMM environment minimization and dynamics use, so **Prepare** the protein first — until it
is prepared, and until OpenMM is set up under the viewer's **Settings ▸ External**, the choice is
grayed out with the reason as its tooltip. It scores poses kept with the protein, not a table
column, and it costs seconds a pose rather than milliseconds. What it reports is an
**MM/GBSA ΔE** — the column, the clipboard and the table column are all named that, never
"Affinity" and never ΔG: there is **no entropy term** in it, so it ranks poses and does not
predict a binding free energy. The run's poses are ranked by that ΔE, best first, and each
pose's tooltip breaks it into **vdW**, **Elec**, **GB** and **SA**. Where a ligand carries an
element GBn2 has no parameters for — chlorine, bromine, iodine above all — the tooltip says so:
its solvation is approximated, as it is in Amber. A pose the force field cannot cover is
counted as failed and the rest are still scored.

#### Ligand Strain of a Pose

**Simulation ▸ Ligand Strain…** answers the question nothing else in chemsuite answers of a
docked pose: **is this geometry physically reasonable, or has the ligand been bent into the
site?** It measures each pose with **GFN2-xTB**, as a **Strain** column in the Poses panel
beside the affinity. It is not a score and does not re-rank: a pose keeps the affinity and the
rank it was docked with, and the two numbers are read together — a pose that scores well and is
badly strained is what this is for.

The number is a **local** strain: the pose's own energy less that of the nearest local minimum,
found by relaxing the pose downhill. It is not measured against a conformer search, so no
conformer generator can move it. It is a strain **energy** in **kcal/mol**, in the **gas
phase**, with **no entropy** in it — never a ΔG.

**Poses From** chooses the run, and **Measure** which of its poses: **All Poses**, the **Best
per Ligand** (the pose a chemist would look at), or the poses **Selected** in the Poses panel.
Under **More Options**, **Convergence** is how hard the relaxation is asked to converge; tighter
costs more time for a strain that moves very little. The method and the solvent are deliberately
not settings — every strain in a document is GFN2 in the gas phase, so the column can be read
down. Each pose costs about a second; cancelling keeps the poses already measured. A pose whose
bonds change as it relaxes is refused rather than given a number, which in the gas phase is what
happens to **most zwitterions**: the proton crosses from one charge to the other.

Each pose's tooltip gives how far the relaxation moved it (Å) and what measured it. **A large
strain shed by a small movement is a clash; a small one shed by a large movement is a floppy
molecule**, and the two are worth telling apart. The ligand's own row shows its lowest strain,
as it shows its best affinity.

**Read the number against its baseline, not against zero.** Before the energy is taken, the
pose's hydrogens and bond lengths are let settle with its heavy atoms restrained — without
that, a pose is charged tens of kcal/mol for hydrogens the docking program placed rather than
for its shape. Even so a crystal structure's own geometry is not a gas-phase minimum: on 30
ligands as the PDB deposited them the median strain is about **7 kcal/mol**, and on poses
docked with Vina about **12**. So a pose near the single digits is unremarkable and one in the
twenties stands out; what the column is really for is comparing the poses of one run with each
other.

A pose xtb cannot do honestly is **refused by name** and counted while the rest are measured: a
molecule with implicit hydrogens, with an element GFN has no parameters for (anything past
radon), with unpaired electrons, or one its SCF or optimizer gives up on. No number is reported
for it.

xtb is not shipped with chemsuite. Set its path, or fetch it, under **Settings ▸ External**
(below).

Docking is not yet covalent and docks one receptor at a time. Covalent docking is not
available: AutoDock Vina 1.2.7 has no covalent mode, and its own documentation lists it as
planned rather than present. Gnina 1.3 does have one, and chemsuite does not drive it yet, so
neither engine docks covalently here.

#### Setting up gnina

[gnina](https://github.com/gnina/gnina) runs the same search Vina does with a convolutional
network scoring and reordering the poses. **Nothing of it ships**: its releases are one
Linux-only CUDA file of about 2 GB, so it is an optional program you install yourself, as
OpenMM is. There is **no macOS build and no Windows one** — on Windows it runs inside WSL, and
on macOS it is not offered at all and its settings do not appear.

Two paths are set in the Protein Viewer's **Settings ▸ External**, because a path to the binary
is often not enough to start it:

- **Gnina** — the binary. On Linux, its path or just `gnina` if it is on your `PATH`; on
  Windows, its path *inside* WSL, such as `/usr/local/bin/gnina`.
- **Gnina libraries** — a folder put on `LD_LIBRARY_PATH` before it starts. A build linked
  against a conda environment's CUDA stops with `libcudnn.so.9: cannot open shared object
  file` until that environment's `lib` folder is named here. Leave it empty if gnina starts
  without one.

**Test** on either row starts the configured gnina and reports the version it prints
(`gnina 1.3.3 master:6fe1ce2`), or the reason it would not start — which is the only way to
tell whether the libraries folder is right.

A GPU is worth having but is not required: on one measured ligand gnina took 70 s on an NVIDIA
card against Vina's 69 s, and 92 s with no GPU at all. Once it is set up it is the
**Engine ▸ Gnina** of [Dock](#dock) and a scoring choice of Rescore Poses…; redocking the same
ligand into the same prepared receptor, gnina landed the pose at **0.66 Å against Vina's
1.11 Å**.

#### Setting up xtb

Ligand Strain — the table's column and the viewer's per-pose number alike — runs Grimme's
[xtb](https://github.com/grimme-lab/xtb) as a separate program over files, exactly as docking
runs Vina. It is **LGPL-3.0-or-later** and **nothing of it ships**:
it is built for Windows, macOS and Linux, but it is tens of MB a platform and the project
publishes no macOS binary at all, so chemsuite fetches it instead of carrying it.

One row in **Settings ▸ External**, in **both applications** — they share the path, the
download and the cache folder, so xtb fetched in one is xtb in the other:

- **xtb** — the binary. Its path, or just `xtb` if it is on your `PATH`. A build from
  conda-forge (`conda install -c conda-forge xtb`) or a package manager works; so does the one
  **Download…** fetches, which is kept in chemsuite's own cache and pinned by SHA-256. Download…
  has xtb for macOS only so far (21 MB on Apple silicon, 46 MB on Intel); on Windows and Linux it
  says that the build is not published yet, and xtb has to be installed and its path set here.
- **Test** starts it and reports the build it is (`xtb 6.7.1`). **It also warns about a build
  chemsuite has measured and found broken**: xtb **6.8.0 on macOS** fails every drug-sized
  geometry optimization within a second, where 6.7.1 does all of them, so strain does not work
  on it. The warning names the problem and the run still goes ahead — chemsuite does not refuse
  somebody else's build on one platform's evidence. If you see it, install 6.7.1.

If no xtb is set up, Ligand Strain says so and will not start.

### Align Sequences

**Sequence ▸ Align Sequences…** aligns chains of the session's proteins, from any of them, and
keeps the alignment with the session.

- **Chains** lists every protein chain of every protein, the first of each ticked to begin
  with.
- **Method**: **Multiple** aligns every ticked chain at once; the pairwise methods take exactly
  two. **Free End Gaps** suits chains whose termini are missing from one model, **Global**
  aligns end to end, **Local** finds the best-matching stretch.
- **Structures ▸ Use coordinates** (Multiple only, on to begin with): chains with coordinates
  are also matched by superposing them pair by pair, which lines up distant homologs that
  sequence alone cannot. Chains without coordinates are aligned by sequence.
- **More Options** holds the **Matrix** (BLOSUM45, 62, 80; PAM30, 70, 250) and the **Gap
  Open** and **Gap Extend** costs (each method's own defaults for the matrix).

The multiple aligner is chemsuite's own, measured on the BAliBASE, BALIS and SABRE benchmarks
against MAFFT L-INS-i, MUSCLE 5 and FAMSA. By sequence alone it is close to L-INS-i (level on
the RV12 set, slightly behind on the most distant RV11 set), behind MUSCLE 5 and ahead of
FAMSA; 50 chains of 400 residues take under 10 s. With coordinates it is ahead of all three
sequence-only tools on BALIS and SABRE, most on chains under 30% identical. Above 60 chains it
skips the slowest step (consistency), so large sets stay quick.

### Superpose Proteins

**Structure ▸ Superpose Proteins…** moves proteins onto a reference by their sequences: each
chain to move is aligned to the reference chain (free end gaps) and its Cα atoms are fitted
onto the reference's paired ones.

- **Reference** stays where it is; **Chain** is the one the others are fitted onto.
- **Move** lists the other proteins' chains: tick one chain of each protein to move. A
  protein moves as a whole, every model of it.
- **Fit On ▸ Whole Chain** uses every aligned pair; **Pocket** only the reference residues
  within 6 Å of the focused ligand (or of the selection in the reference), so a binding site
  can be overlaid even when the rest of the fold differs.
- **More Options**: after each fit, pairs further apart than the **Outlier Cutoff** (a
  multiple of the RMSD, 2 to begin with; pairs within 0.5 Å are always kept) are left out and
  the fit made again, for up to **Cycles** rounds, as PyMOL's `align` does.

Each moved protein takes its docked poses, its pharmacophores, its density maps and the 3D ligands of the rows
linked to it along, so they stay in their pocket. **Undo** in the viewer puts the protein, poses, pharmacophores and maps
back, and Undo in the table the rows' ligands: undo both, or the ligands stay where they were moved to.
A protein whose preparation is still under review in **Inspect** cannot be moved until the
review is applied or discarded. The status line gives each fit's RMSD and how many Cα pairs
it kept, and the alignment each fit used is kept with the session.

### Annotate

**Structure ▸ Annotate** recognizes protein kinases, GPCRs of classes A, B, C and F, nuclear receptors,
three families of proteases and Ras-like small GTPases in the chains of every protein in the viewer, colors their
landmarks on the ribbon and lists them in the **Structures** list, under the chain they are in. It
works offline on any structure, including a crystal structure, an AlphaFold model, a mutant or a fragment of the domain. Each chain is aligned
to profiles that ship with chemsuite. A chain can hold several domains, of one family (JAK's JH2
and JH1) or of different ones; where two families fit the same stretch, the better match is kept.

For the families below other than class A, B2 and F GPCRs, a chain is a member when its E-value is
1e-5 or lower.

**Protein kinases.**
- **Membership.** A chain is a member when its E-value against Pfam's kinase seed alignments
  (Pkinase and PK_Tyr_Ser-Thr) is 1e-5 or lower.
- **Numbering.** Residues are numbered in PKA's literature numbering.
- **The landmarks:**
  - glycine-rich loop (GxGxxG);
  - β3 Lys;
  - αC helix and αC Glu;
  - gatekeeper;
  - hinge;
  - αD helix;
  - catalytic loop (HRD…N);
  - DFG;
  - activation loop, which starts after the DFG, so the two can be colored together;
  - APE, at the end of the activation loop.
- **Atypical kinases** (PI3K, PIKK, RIO, ABC1) are not in the profiles and are not found.
- **Accuracy.** On a held-out half of KLIFS's human kinase structures, 94.9% of pocket residues
  get the same PKA number KLIFS gives them. The gatekeeper, hinge and DFG residues are right
  98–99% of the time, the β3 Lys and αC Glu about 98%. The weakest stretches are αD, αE and the
  linker after the hinge, where a divergent kinase can be off by a residue.

**Class A GPCRs.**
- **Membership.** A chain is a member when its E-value is 1e-10 or lower against a profile of 159
  human receptors aligned by GPCRdb. Olfactory receptors are found as
  class A, and so may a few taste and vomeronasal receptors be.
- **Numbering.** Ballesteros–Weinstein: in each helix the most conserved residue is x.50 and the
  others are counted from it along the chain. A region's row shows the numbers after its residues
  (`D130–Y132 · 3.49–3.51`). These are the sequence-based numbers, not GPCRdb's
  structure-corrected ones, which differ after a bulge.
- **The landmarks:** TM1–TM7, the loops between them (ICL1–3, ECL1–3), D2.50, W4.50, DRY, CWxP,
  NPxxY and the PIF triad (P5.50, I3.40, F6.44). Helix 8 is not marked.
- **Fused proteins.** A protein fused into a loop, such as T4 lysozyme in ICL3, is left out when
  it has 60 residues or more and the file numbers it apart from the receptor, and the loop's note says how many residues were.
  One numbered along with the receptor is counted in the loop.
- **Accuracy.** On a held-out half of the human class A receptors, 94.7% of helix residues get
  GPCRdb's number. The x.50 residues are right 97.7% of the time, DRY, CWxP and NPxxY 99.2%, and
  the PIF triad 96.4%. TM5 is the weakest helix (about 85%): in receptors with no P5.50, such as
  the prostanoid receptors, it can be off by a residue or two.

**Class B, C and F GPCRs.** They are found and numbered as class A receptors are, fused proteins
included, but each class has its own numbering: 3.50 in class B is not the residue that 3.50 is in
class A. Only the transmembrane part is marked here; class C's extracellular domain is a family of
its own, below.
- **Class B1 (secretin),** such as GLP-1R, in Wootten's numbering: TM1–TM7, H8, the loops, W4.50,
  the PxxG kink of TM6 (6.47–6.50) and the HETY network (H2.50, E3.50, T6.42, Y7.57).
- **Class B2 (adhesion),** in the same numbering: TM1–TM7, the loops and W6.53, the toggle switch
  that reads the tethered agonist. A chain is a member when its E-value is 1e-7 or lower.
- **Class C,** such as the mGlu, GABA-B and calcium-sensing receptors, in Pin's numbering: TM1–TM7,
  the loops, and the allosteric pocket (what lies within 5 Å of mavoglurant in mGlu5, 4OO9). The
  usual mGlu motifs, such as W6.50, do not hold across the class and are not marked.
- **Class F** (Frizzled and Smoothened), in Wang's numbering: TM1–TM7, H8, the loops, the switch
  R6.32–W7.55 (FZD4 has K6.32, which its note says) and the ligand pocket: the helix
  residues within 5 Å of vismodegib in Smoothened (5L7I). The pocket's loop residues are not
  marked. A chain is a member when its E-value is 1e-10 or lower.
- **Accuracy.** Measured on human receptors left out of the profiles, every one is found.
  - **Class B1:** 97.5% of helix residues get GPCRdb's number, and every x.50 and landmark does.
  - **Class B2:** 94% of helix residues, 97% of the x.50 residues and 31 of 33 W6.53.
  - **Class C:** 93% of helix residues, 97% of the x.50 residues and 99% of the pocket.
  - **Class F:** 97% of helix residues, and every x.50 residue and switch residue. TM6 is the
    weakest helix (89%).
  - **Weakest:** the most divergent receptors, such as ADGRF2, ADGRV1, the sweet and umami taste
    receptors and GPR158, where a helix can be off by several residues.

**Class C's Venus flytrap.** The extracellular domain that glutamate, GABA or calcium acts on has a
row of its own beside the receptor's, so a full-length mGlu receptor has two. It is found in the mGlu,
GABA-B, calcium-sensing and taste 1 receptors and GPRC6A, and numbered as human mGlu5 (UniProt).
- **The landmarks:** lobe 1 and lobe 2, each in two parts because the chain crosses between them
  three times; the hinge, which is those crossings; and the amino-acid pocket, what lies within 5 Å
  of glutamate in mGlu5 (3LMK).
- **The pocket marks a place, not binding.** GABA-B2 has one too, and binds no GABA there. Whether
  the flytrap is open or closed is not said, and calcium sites are not marked.
- **Related proteins** (glutamate-gated ion channels, natriuretic peptide receptors, guanylate
  cyclases) have a similar domain. No human one is called a flytrap, but another species' might be.
  A chain is a member when its E-value is 1e-22 or lower.
- **Accuracy.** Measured on human receptors left out of the profile, 14 of 15 are found; the one
  missed is GABA-B2, which the shipped profile includes. All of UniProt's glutamate residues in the
  mGlu receptors get the right number. Of all residues 85% do; most of the rest get no number, and 97%
  of the numbers given are right.

**Nuclear receptors.** The DNA-binding domain (DBD) and the ligand-binding domain (LBD) are found
separately, so a full-length receptor has two rows. Both are numbered as human ERα.
- **DBD:** the two zinc fingers and their cysteines, the recognition helix, the P-box, the D-box
  and helix 2.
- **LBD:** H3, H4/H5, H7–H9, H10/H11 and H12 (AF-2); the ligand pocket (what lies near estradiol in
  1GWR); the coactivator groove; and the charge clamp (K362 and E542 in ERα). H1, H6 and the
  β-sheet differ too much between receptors and are not marked. The regions say where a residue is
  in the sequence, not whether H12 is in its agonist position.
- **Accuracy.** On a held-out half of the human receptors, 98.4% of the DBD's residues get the
  number their place in the structure gives them. In the LBD 84.6% do; most of the rest get no
  number, and 96.1% of the numbers given are right. Its weakest regions are H7 and H12 (88%); the
  ligand pocket is 95% right and the charge clamp 90%.

**Proteases.** Each is numbered as its family's archetype, which is the numbering the literature
uses.
- **Trypsin-like serine proteases** (chymotrypsin numbering): the catalytic triad (H57, D102,
  S195), the oxyanion hole (G193), residue 189 at the floor of S1, and the S1, S2 and S3/S4 sites.
- **Papain-like cysteine proteases** (papain numbering), the cathepsins among them: the triad
  (C25, H159, N175), the oxyanion hole (Q19), S1, S2 and S3.
- **Pepsin-like aspartic proteases** (pepsin numbering), renin and BACE among them: the two DTG
  motifs, the flap and its Tyr75, S1, S2, S3 and S1′/S2′.
- **Not found:** HIV protease, subtilisins, caspases, metalloproteases and the proteasome.
- **Cut chains.** In a protease cut into chains, such as α-chymotrypsin, each chain is found by
  itself, and the landmarks in the other chain are noted as not found.
- **Accuracy.** On a held-out half of the human members, every annotated active-site residue is
  right. Of all residues, 94–96% get the number their place in the structure gives them. There
  are few human papain-like (13) and pepsin-like (10) proteases to measure on.

**Ras-like small GTPases.** The Ras, Rho, Rab and Ran proteins and their relatives, numbered as human
KRAS (isoform 4B). A chain is a member when its E-value is 1e-15 or lower.
- **The landmarks:** the P-loop (GxxxxGK, 10–17), switch I (30–38), switch II (60–76), DxxG (57–60),
  NKxD (116–119) and SAK (145–147; its K varies and is not checked).
- **Residues 12, 13 and 61,** the mutation hotspots. In KRAS, HRAS and NRAS a mutation is noted: a G12C
  protein says `C for G`. Other members often have another residue there by nature, so nothing is
  noted for them.
- **The nucleotide pocket** is what lies within 5 Å of GppNHp in KRAS (6GOD), and the **switch II
  pocket** what lies within 5 Å of sotorasib in KRAS G12C (6OIM). They mark the equivalent residues,
  not that a pocket is open or that a drug would bind.
- **GTP- or GDP-bound** is not said.
- **Related proteins.** The Arf proteins, about half of the Arf-like ones, LRRK2, RABL3 and RABL6 are
  found too, being near relatives. G protein α subunits, Rag GTPases, septins and the translation
  factors are not.
- **Accuracy.** On a held-out half of the human members, 63 of 64 are found (not RHOBTB3), 99.7% of
  UniProt's GTP-binding residues and every P-loop, DxxG and NKxD motif get the right number, and 96%
  of all residues do.

**Conformation.** Each kinase domain's row ends with its conformation as the atoms stand now,
in Modi & Dunbrack's terms (PNAS 2019), for example `DFGin · BLAminus · αC-in`. It is worked out
again whenever the protein changes, so a minimized structure, another model or an MD frame
shows its own.
- **The spatial group** is DFGin, DFGout or DFGinter. It comes from where the DFG Phe's ring
  sits: its distance from the αC-Glu(+4) Cα and from the β3-Lys Cα.
- **The dihedral cluster** is the nearest of the paper's eight centroids within that group, over
  the backbone φ/ψ of the residue before DFG, the Asp and the Phe, plus the Phe χ1. A chain far
  from every centroid is `noise`.
  - The DFGin clusters are BLAminus, BLAplus, ABAminus, BLBminus, BLBplus and BLBtrans.
  - DFGout has BBAminus, and DFGinter has BABtrans.
- **BLAminus is the active conformation.** With αC in, the tooltip says so.
- **αC-in** means the β3 Lys and αC Glu Cβ atoms are within 10 Å, close enough for their salt
  bridge.
- **The tooltip** gives the distances it was read from.
- **Blank parts.** A part that cannot be read is left out and the tooltip says why:
  - a DLG, DMG or DWG kinase has no Phe ring to place, so only αC is given;
  - a residue might not be modeled.
- **Accuracy.** Against the paper's own labels, on half of its human kinase structures held out
  until the end:
  - the spatial group agrees for 97.4% of chains;
  - the cluster agrees for 94.8%, where the differences are chains called noise;
  - BLAminus was right every time;
  - αC agrees for 99.2%.

**Searching.** **Structure ▸ Annotate**, or **Search Again** in a domain's right-click menu,
searches every protein and shows the **Structures** list if it was hidden. Its rows stay open or
closed as they were; open a chain to see the domains found in it. Each protein's new results replace its old ones: the last search's colors are taken
off first, then every region found is colored. A result is dropped if its protein was edited
while the search ran. The status line says what was found. Results are kept with the session
and never worked out again on opening, so an old document shows what was found when it was
saved.

**The rows.** Each domain found is a row under its chain, named by its family and conformation; a
chain with two domains has two. Point at it for its residues, profile, E-value and identity to
the family's reference protein (PKA, the human β2-adrenergic receptor, GLP-1R, ADGRL3, mGlu5,
Smoothened, ERα, chymotrypsin, papain or pepsin). It opens to its regions:
- **Each region row** has a swatch in the region's color, its name and, at the right, its residues
  as runs (`G50–G55`).
- **A ⚠** marks a region with a note, which its tooltip gives:
  - a motif with other letters than the usual ones, such as `YRDLKPEN for HRDxxxxN` (PKA
    has YRD) or `ALE for APE`. The motif only informs and never rejects a hit;
  - residues aligned to the region but not modeled (`not modeled: 17`, a disordered activation
    loop);
  - a region with no residue aligned to it (`not found`).
- **A stale chain.** A chain whose sequence has changed since it was searched shows
  ⚠ **sequence changed**, and its regions cannot be colored until it is searched again.

**Coloring and selecting.**
- **Click a region's swatch** to color its ribbon: filled is colored, an outline is not. The
  space bar does the same for the current row. Only the ribbon changes: side chains and every other
  atom keep their own colors, so a pocket stays readable. Click it again to give the ribbon back
  the color it had.
  - A color you give a residue afterwards shows on its ribbon too, in place of the region's.
  - A region inside another (the αC Glu in the αC helix, the APE in the activation loop)
    shows over it; both swatches stay filled, and taking the inner color off gives back the
    outer one's. Where two regions only share some residues (the PIF triad and three helices),
    the smaller one shows there.
- **The domain's swatch** colors all of its regions, or takes them all away; it is half filled
  when only some are colored. Outer regions are colored first, so nested ones show over them.
- **The swatches follow the colors.** Coloring by a scheme over a region empties its swatch.
- **Click** a region or domain to select its residues (Shift adds, Ctrl or Cmd toggles);
  **double-click** to frame them. Its row is highlighted while all of them are selected. The
  right-click menu has **Select**, **Frame**, **Show Color** or **Hide Color**, and **New Residue
  Group…**, which copies the region into a group of your own that you can edit.
- **Saved with the session.** The colors and the regions are saved with the session. A session
  from before regions colored the ribbon alone opens with its regions' colors moved from the
  carbons to the ribbon.

### Pockets

**Structure ▸ Find Pockets…** finds where a ligand could bind in one protein from its geometry
alone, with no ligand and no knowledge of the site. It is the step before docking: without it you
must already know where the site is, and an apo or modeled structure cannot be docked into at all.

**The method** is alpha spheres, fpocket's geometry written from the paper (Le Guilloux,
Schmidtke & Tuffery, *BMC Bioinformatics* **10**:168, 2009). A sphere that touches four atoms and
holds no fifth is small inside the packed protein and large out in solvent; the ones between 3 and
6 Å line a cavity, and a cluster of them is a pocket.

**What it searches** is the receptor. Ligands, waters and ions are taken away first, so a bound
structure is searched as the apo form it would be docked into — otherwise a ligand fills its own
site and the pocket is not there to find. Hydrogens never take part, so a prepared protein and a
raw one give the same pockets. Parts you have left out of calculations in the **Structures** list
are left out of the search too.

**The dialog.**
- **Protein** is the one searched: the focused protein to begin with, else the first shown.
- **Keep Cofactors** searches around the ligands, waters and ions instead of taking them away —
  for a cofactor that is part of the site, such as a heme or a bound metal. It changes the
  answer, and measurably so: a cofactor left in place fills the room its own pocket would have.
- **Fewest Alpha Spheres** (More Options) is how small a cluster still counts as a pocket. 35 is
  the measured default and the best of a sweep over 10 to 45 on the benchmark set; lowering it
  surfaces shallow sites underneath dozens of others rather than finding more real ones. The
  clustering's own settings are not offered: they are measured and fixed.

**The Pockets pane** (**Structure ▸ Pockets**, or **View ▸ Panels ▸ Pockets**) lists what each searched protein holds,
best first, with how druggable it looks (**Drug**, below), its volume (Å³, by Monte Carlo over its
alpha spheres), how many alpha spheres line it, the share of those with at least three apolar
contact atoms, and how many residues line it.
- **Click a pocket** to look into it: its lining residues are focused, so the camera frames the
  pocket, keeps a slab of depth around it and fades the rest, as focusing a ligand does.
- **Surface** draws the chosen pocket's wall: the part of the protein's surface within 5 Å of the
  alpha spheres that fill it, at Very Fine, where its detail is. It is an ordinary surface once
  made, so the **Surfaces** pane — which opens with it — colors it by hydrophobicity or any other
  scheme, restyles it, hides it and deletes it.
- **Dock here…** opens **Dock Ligands…** with its search box around that pocket's alpha spheres,
  under **Around ▸ Pocket**. Nothing else about the run changes.
- **Find…** opens the dialog again; **Forget** drops the chosen protein's search.
- **Searching again** replaces that protein's last search. A result is dropped if its protein was
  edited while the search ran.
- **Kept with the session** and never worked out again on opening, so a document shows the pockets
  it was saved with. A protein edited since its search shows ⚠ and can be neither looked into,
  drawn nor docked into until it is searched again: the atoms its pockets were found on are no
  longer the atoms that are there. Superposing a protein takes its pockets with it.

**How the pockets are ranked, and what that does not say.** The ranking is the number of alpha
spheres, the volume breaking a tie: the more of a wall a cluster covers, the more room there is
for a ligand. It is geometry, and it says nothing about whether a drug would bind: that is what
the **Drug** column is for, and it does not reorder the list.

**Drug — how druggable the pocket looks**, from 0 to 1, with **0.5 the line the published model
draws** between druggable and not. It is Schmidtke & Barril's druggability model (*J. Med. Chem.*
**53**, 5858–5867, 2010) over three things about the pocket: how tightly its apolar alpha spheres
pack together, how hydrophobic its lining residues are on Monera's scale (*J. Pept. Sci.* **1**,
319–329, 1995), and how many of them are polar.
- **It is chemsuite's reading of that model, not fpocket's number.** The papers leave two things
  open — which residues count as polar, and what the normalization is — and both were settled by
  measuring against fpocket's own reported scores over 739 pockets of the benchmark set. What came
  of it: the same score to within 0.05 for 85.7% of those pockets, the same side of 0.5 for 96.2%,
  and a tail of 9.5% that differ by more than 0.1, which neither a different normalization nor
  refitting the model's constants explains. `docs/pockets/p3-review.md` has the measurement.
- **A pocket's score depends on the other pockets found in the same protein**, because two of the
  three descriptors are read against them. Searching the same protein with **Fewest Alpha Spheres**
  lowered can move a score without the pocket itself having changed.
- **What it was trained on**: 70 druggable and 16 nondruggable cavities of the NRDD set, with
  decoys. It carries that set's idea of druggable and no other, so a low score means "not a site
  this model was trained to call druggable", never "not a site". On the benchmark's own 48 ligands
  — nucleotides, sugars, peptides and cofactors as often as drug-like — the ligand's own site
  scores 0.532 at the median against 0.019 for the pockets around it, and passes 0.5 for 51% of
  them, where fpocket's own score passes it for 28%.
- **A pocket is scored against the other pockets of its own protein**, so finding a more
  hydrophobic pocket elsewhere lowers every other score. 1ATP is the worked example in the review:
  its ATP site measures what fpocket measures there, but PKA's myristyl pocket is denser still, so
  the ATP site reads 0.18 rather than the 0.75 it would alone. Where a score looks too low for a
  site you know, read the pockets above it, and look at how far the pocket reaches — **Surface**
  draws it — before believing the number.
- **A pocket found before chemsuite scored druggability shows —**, since a stored search is never
  worked out again.

**What it was measured on.** The 48 bound structures of the PocketPicker set (Weisel, Proschak &
Schneider, *Chem. Cent. J.* **1**:7, 2007), against fpocket 4.2.5 built as a comparator. With the
cofactors stripped, the ligand's own site is somewhere in the list for 72.9% of them and first for
66.7%, which is level with or ahead of fpocket's clustering ranked by the same rule. **Five sites
are missed** (1ROB, 1OKM, 1PDZ, 2H4N, 3MTH): they are open and shallow rather than waisted, their
alpha spheres fall into pieces too small to keep, and a pass loose enough to join them welds the
protein's surface into one pocket elsewhere. A site you know is there and do not see is worth
looking for with **Fewest Alpha Spheres** lowered.

### Residue groups

A residue group is a named set of residues you choose, such as a binding site, a patch of
mutations or an allosteric pocket, with a color of its own if you want one. Each group belongs
to one protein and is a row under it in the **Structures** list, after the chains: a swatch, its
name and its residues as runs (`G50–G55, K72`; with the chain's name where it spans several).

- **Making one.** Select residues in the 3D view, the Sequence window or the list, then
  **Residue Group ▸ New…** in the **Select** menu or the 3D view's right-click menu. Any selected
  atom brings in its whole residue. A selection over several proteins makes a group of that
  name in each. A region [Annotate](#annotate) found has **New Residue Group…** in its menu; the
  region itself stays as it was found.
- **Adding and removing residues.** Select them, then **Residue Group ▸ Add to ▸** or **Remove
  from ▸** and the group, or **Add Selection** or **Remove Selection** in the row's right-click
  menu. Groups of the same name in several proteins are changed together from the Residue Group
  menu, each by the residues selected in its own protein. A group left with no residues goes.
- **Coloring.** A new group takes a color but does not show it. Click its swatch, or press the
  space bar on its row, to put the color on the ribbon and again to take it off; **Color…** in
  its menu chooses another and shows it. As with Annotate, only the ribbon is colored, so the
  color is seen where the cartoon is shown, and atoms keep their own. Ligands, waters and ions can be in a
  group but have no ribbon to color.
  - **Overlaps.** The color put on last shows. A group partly covered has a half-filled swatch,
    and taking the upper color off gives back what was under it, a region's color included.
  - **Search Again** puts the groups' colors back over the regions it finds.
- **Its row.** Click selects the residues (Shift adds, Ctrl or Cmd toggles) and double-click
  frames them. The right-click menu also has **Rename…** and **Delete**. Deleting a group, there or
  with the Delete key, never deletes its atoms.
- **Kept with the session.** Groups stay on their residues when the protein is
  edited, and a duplicate, a prepared or a minimized copy has them too. Making and changing groups
  are not undo steps.

A saved selection is different: it names atoms, in any number of proteins, for use in
selection expressions (`$site`), and has no color or row in the list.

### Pharmacophores

A pharmacophore is what a pocket asks of a ligand: where an acceptor, a donor, a hydrophobe, a
charge or an aromatic ring has to sit, how far each may stray (its tolerance), which way a
hydrogen bond or a ring has to point, and where the receptor itself leaves no room (exclusion
volumes). chemsuite keeps a pharmacophore in the frame of the protein it was worked out in, so
it belongs to that pocket and is saved with the session.

**Ligand ▸ Pharmacophores** opens the Pharmacophores panel, docked beside the pocket, and puts
**annotation points** on every ligand the viewer is drawing — each shown protein's ligands, and
the 3D ligand of the table's current row while its pose is shown — so several ligands can be
worked on at once. A point is a place a feature could go:

- **On the ligand**, a sphere around an atom or a group, colored by its type. A point that is
  more than one type (a hydroxyl oxygen is a donor and an acceptor) is **white**, and clicking
  it asks which. A metal-binding type (Met) is offered only on an atom within 2.8 Å of a metal
  in a shown protein.
- **Out from the ligand**, a smaller sphere on a thin line back to its atom: a **projected**
  feature, where the partner of a hydrogen bond, a halogen bond or a stacked ring would sit (2.9 Å
  out for a hydrogen bond, 3.0 Å for a halogen bond, 3.5 Å either side of a ring). A ligand
  meets a projected feature when its own donor, acceptor, ring or halogen points into it. Only
  atoms whose partner's place is known get one: a donor or acceptor with two or more heavy
  neighbors (an amide NH, a ring nitrogen, an ether oxygen), a donor whose hydrogens are placed
  and do not spin, a nitrile, a carbonyl, carboxylate or nitro oxygen (two, at its lone pairs)
  and an amide or aniline NH₂ (two, at its hydrogens). A hydroxyl, a thiol, an ammonium or a
  primary amine gets none, because its hydrogen or lone pair could be anywhere around its bond.

**Click a point** to add its feature, with the direction, cone and tolerance an automatic
build would give it, to the pharmacophore chosen in the list. When none is chosen, or the chosen
one belongs to another protein, a new one (**Pharmacophore 1**, 2, …) is started on the clicked
ligand's protein and chosen, so the next click adds to it. Clicking a point the pharmacophore
already has does nothing. The points of the chosen pharmacophore's features are drawn lit. A
click with **Shift**, **Ctrl** or **Alt** held selects the atom under a point as usual, which is
how you pick atoms for **Add Feature** or **Build… ▸ Selection** while the points are shown.
**Show Points** in the panel turns the points on and off, and is kept with the session.

**Build…** in the panel builds a whole pharmacophore at once from the ligand the pocket is
showing — the focused ligand, or the 3D ligand of the table's current row while its pose is
shown. Picking a ligand's atoms is enough on its own when nothing is focused. **From** says
what is read:

- **Pocket**: the interactions the ligand actually makes with the protein — its hydrogen bonds
  (with their directions), halogen bonds, hydrophobic contacts, charges, stacked rings and
  metal contacts — placed where the ligand's own features are, so the same ligand perceived on
  its own meets them exactly. This is the only source that carries **exclusion volumes**: the
  protein's own heavy atoms near the ligand, waters left out. Under **More Options** their
  **Radius** sets how wide each one is and **Within** how far from the ligand they are taken; a
  sphere that would swallow a ligand atom is dropped either way. **Water Bridges** offers hydrogen
  bonds made through a pocket water, which a binding ligand may or may not keep.
- **Ligand**: everything the ligand could do, wherever it is — the starting point to prune. No
  exclusion volumes, since only a receptor knows them.
- **Selection**: the features that sit wholly inside the atoms picked in the viewer. A ring's
  feature needs the whole ring, an acceptor only its own atom.

The dialog follows the viewer while it is open: focus another ligand, pick other atoms or move
to another row and it builds from that instead, with the name following too until you type one
of your own.

In the list each pharmacophore is a row with its features under it: the feature's name, its
type, the tolerance its sphere is drawn with, its weight, whether it is **Optional** (a feature
the pocket asks for that the ligand's own chemistry cannot provide: a match does not have to
meet it), whether its **Direction** is asked for, and what it was made from. Types are shown by
MOE's abbreviations, with the full name in the tooltip:

| Type | Abbreviation | Projected |
|---|---|---|
| Acceptor | Acc | Acc2 |
| Donor | Don | Don2 |
| Hydrophobe | Hyd | |
| Negative (anion) | Ani | |
| Positive (cation) | Cat | |
| Aromatic ring | Aro | PiN |
| Metal | Met | |
| Halogen bond | XB | XB2 |

- A row's **check box in the first column** shows or hides it in the pocket — the whole
  pharmacophore, or one feature of it. Hiding a feature only stops it being drawn; it still
  counts when a ligand is matched. What is shown and hidden is saved with the session.
- **Selecting** rows lights those features up in 3D.
- **Double-click** a name, a type, a tolerance or a weight to change it; tick or clear
  **Optional** and **Direction**. Clearing Direction leaves the feature's sphere and drops its
  cone: a match no longer has to follow it, and ticking the box again asks for exactly the
  direction and the width that were asked before. Changing a type to one that carries no direction (a hydrophobe, a charge) drops it for
  good. Choosing a projected type (Acc2, Don2, PiN, XB2) for a feature with a direction moves
  it out to where the partner sits, with a sphere half as wide again; choosing the plain type
  moves it back onto its atom. A projected feature has no Direction box: where it sits already
  says which way the interaction goes. The drawing in the pocket follows every change.
- **Add Feature** puts one feature of the type you choose at the center of whatever is selected
  in the viewer, in the pharmacophore chosen in the list — a hydrophobe on a side chain the
  ligand should reach, say. It waits for a selection and for one pharmacophore to be chosen.
- **Remove** forgets the chosen features, or a whole pharmacophore when its own row is chosen.
  The protein and the ligand it was built from stay as they are.

In the pocket a feature is a translucent sphere as wide as its tolerance, colored by type
(acceptor red, donor blue, hydrophobe gray, negative magenta, positive emerald, aromatic
ring green, metal gold, halogen bond cyan), with a cone along its direction where one is asked
for, and a projected feature has a thin line back to its atom; an exclusion volume is a small
gray sphere. A pharmacophore is drawn only while its protein is shown.

**File ▸ Export ▸ Pharmacophore ▸** lists everything the session keeps, by name; choosing one asks
where to put it and whether to write a **MOE `.ph4`** or a **LigandScout `.pml`**. **File ▸
Import Pharmacophore…** reads either back and keeps it with the protein the viewer has in hand
— the focused ligand's, or the only one shown — using the coordinates the file carries, so a
file written from that same structure lands back in its pocket and one written from anything
else lands where its own frame puts it. Superpose Proteins… is how you move it afterwards.

Neither vendor publishes a specification for its format. chemsuite's readers and writers were
worked out from real files and from other programs' readers
([h4-formats.md](pharmacophore/h4-formats.md) records every fact and how firm it is), and
**no file chemsuite writes has been read in MOE, Phase or LigandScout**. What is verified is
that chemsuite reads its own files back whole, and that CDPKit — an independent reader, not a
vendor — reads every feature and every exclusion volume of the `.pml` on five test complexes.
Within that:

- Each format drops the one feature type it has no name for: a **`.ph4` leaves out a halogen
  bond**, a **`.pml` leaves out a metal**. The status line says so when it happens.
- A `.pml` carries a feature's **weight** and whether it is **optional**; a `.ph4` has no column
  for either, so both come back at their defaults. A `.ph4` does carry how many features a match
  needs, which a `.pml` does not.
- A direction is written as a projected point in a `.ph4` and as a vector (or a ring's plane) in
  a `.pml`. A direction you switched off is written as no direction at all, since that is what it
  means. **The cone's half-angle is in neither format** and comes back at the default for the
  type, so widen it again by hand if you had.
- A **projected feature** is written to a `.ph4` as its own `Acc2`, `Don2` or `PiN` record,
  ahead of every other feature, because Phase reads a projection right after a donor, acceptor
  or ring record as that record's direction. How Phase treats a projection with no record
  before it has not been checked. One read back from a `.ph4` with no plain feature of its type right before
  it is a projected feature again. A `.pml` has no projected feature of its own, so it is
  written as the feature it was projected from, pointing at it — which is what a LigandScout
  vector says — and comes back as that directed feature. A projected halogen bond (XB2) is left
  out of a `.ph4` with the halogen bond.
- A feature you disabled is not written, which is what disabling it says.
- A name with a space in it comes back from a `.ph4` with an underscore instead: that format's
  header has no room for a space. A `.pml` keeps the name as it is.
- An aromatic ring without a direction is still a ring to chemsuite, but Phase turns one into a
  hydrophobe when it reads the file, so give a ring its normal before exporting for Phase.

Matching ligands or poses against a pharmacophore is not in this release.

### Setting up OpenMM

Minimizing a prepared complex (and, later, molecular dynamics and binding free energies) runs in
[OpenMM](https://openmm.org) with the Amber ff14SB protein force field and
[OpenFF Sage 2.3](https://openforcefield.org) for ligands, whose partial charges come from
OpenFF's NAGL model. These live in a Python environment of their own, kept warm in the
background once started. **Minimize** (see [Minimize](#minimize)) is the first thing that
uses it.

1. Install [Miniforge](https://conda-forge.org/download/) (or any conda).
2. Create the environment from the file for your system in chemsuite's `envs` folder, for
   example `conda env create --solver libmamba -f envs/openmm-win-64.yml`, which makes
   `chemsuite-openmm` in Miniforge's `envs` folder.
   On Windows and macOS, the file's first lines give one more command, which installs
   `openmmforcefields`. The environment takes about 3.5 GB.
3. In the Protein Viewer's **Settings ▸ External**, set **OpenMM Python** to that environment's `python`
   and press **Test**. It reports the OpenMM, openmmforcefields and OpenFF versions and each
   platform a calculation can run on: **CUDA** on an NVIDIA graphics card, **OpenCL**, **CPU**.
   OpenCL needs a graphics card with double precision, which Apple silicon lacks, so
   calculations there run on the CPU.

On an NVIDIA card, the environment's `cuda-version` must not be newer than the driver supports
(`nvidia-smi` shows it); a mismatch leaves CUDA out of the Test result. On Windows, an
environment inside WSL works too: set **OpenMM Python (WSL)** to its Linux path (such as
`/home/you/miniforge3/envs/openmm/bin/python`), created from `envs/openmm-linux-64.yml`. It is
used when no **OpenMM Python** is set.

### Retrosynthesis

Chemistry ▸ Retrosynthesis ▸ Perform… plans synthetic routes to each structure with
[AiZynthFinder](https://github.com/MolecularAI/aizynthfinder) (AstraZeneca, MIT). A
neural-network policy proposes reactions, a tree search takes the molecule apart, and a route
counts as **solved** when every precursor it ends on is in a stock file you supply.

Everything runs on your own machine: the policy models, the reaction templates and the stock
file all come from the `config.yml` you point chemsuite at. A config that would send
predictions to a model server (`use_remote_models: true`) or query a stock database on another
host is refused, and nothing about your structures is sent anywhere.

**Setting it up.** AiZynthFinder needs an older RDKit than chemsuite, so it gets its own Python
environment:

1. Create an environment with Python 3.10–3.12, for example
   `conda create -n aizynth python=3.12`.
2. In it, run `python -m pip install aizynthfinder "pyarrow>=19,<26"`.
3. In **Edit ▸ Settings ▸ External**, set **AiZynthFinder Python** to that environment's
   `python` and press **Test**: it reports the AiZynthFinder version it found.
4. Press **Download…** on the **AiZynthFinder config** row and choose a folder. chemsuite
   fetches AiZynthFinder's public USPTO policies, ring-breaker policy, filter and the ZINC stock
   (about 1.5 GB, from Zenodo and figshare) in the background (follow it in the Log window's Jobs tab), writes
   a `config.yml` beside them, and sets the config path when it is done. Files already in the
   folder are not fetched again, and a canceled or interrupted download resumes where it
   stopped. A `config.yml` of your own in that folder is left alone; the new one is then
   `chemsuite_config.yml`. If you already have the data, choose your own `config.yml` with
   **Browse…** instead. Press **Test** on the config row to check it.

Downloading is the only time this feature uses the network, and only to fetch these public
files. When IT turns network use off (policy `network_allowed: false`), Download… is grayed
out and the data has to be put in place by hand.

Until both are set, Retrosynthesis says what is missing and will not run.

- **Input.** A structure column and the rows. The search starts on the selected rows when you
  have a selection, because it costs a minute or more per structure: run a handful of rows, not
  a whole library. The same structure is searched once however many rows hold it.
- **Policies** and **Stocks** list what your `config.yml` offers. Every one is used unless you
  clear some; `ringbreaker` is trained on ring-forming reactions. A route is solved when its
  precursors are in one of the ticked stocks.
- **Time limit**, **Iterations** and **Routes to keep** bound one structure's search: it stops
  at whichever limit comes first, and keeps that many of the best routes.
- **More Options** holds the search **Algorithm** (Monte Carlo by default; Retro\*,
  breadth-first and proof-number search explore the same templates in a different order),
  **Exploration (C)**, the filter policies, the **Longest route** allowed, **Stop at the first
  solved route**, whether a buyable target is still taken apart, and route clustering.
- **Skip rows already searched** leaves rows that have AiZynth values alone. Clear those cells,
  or turn it off, to search them again.
- **Columns.** Each searched row gets the search's statistics:

  | Column | Meaning |
  |---|---|
  | AiZynth Solved | Yes when the best route ends entirely in the stock. |
  | AiZynth Score | The state score of the best route (0–1; 1 is a fully solved, short route). |
  | AiZynth Steps | Reactions in the best route. |
  | AiZynth Routes, AiZynth Solved Routes | How many routes were kept, and how many of those are solved. |
  | AiZynth Time (s), AiZynth First Solution (s) | How long the search took, and when its first solved route appeared. |
  | AiZynth Precursors in Stock / not in Stock | The precursor SMILES of the best route, by availability. |
  | AiZynth Nodes, AiZynth Precursors, AiZynth Policies, AiZynth Stock | The size of the search, and which policies and stocks it used. |

  Anything else your config reports (an extra scorer, a post-processing job) gets its own
  `AiZynth …` column too.
- **Canceling** keeps the structures already searched.
- **The routes** go to the **Routes** pane (below), which opens with the first result.

#### The Routes pane

Chemistry ▸ Retrosynthesis ▸ Browse Routes shows the routes found in this document. It saves
with the document, so a reopened file still has its routes.

- **Target** picks which searched structure to look at, with its number of routes.
- The **route table** lists each route: solved or not, its score, how many steps it has, and
  how many of its ending molecules are in stock. Extra scores from your config appear as
  further columns. Pick a row to draw that route.
- **The tree** puts the target on the right with its precursors branching to the left, the way
  a retrosynthetic scheme is read. A molecule's card is framed **green** when it is in stock
  and **amber** when it still needs a route of its own; its tooltip names the stock it was
  found in.
- **Step 1** is the earliest reaction and the highest number makes the target. Click a step to
  see its reaction SMILES, the policy that proposed it, that policy's probability, the reaction
  template and its classification underneath; click empty space to close it again. Right-click
  a step to copy the reaction SMILES or draw it in the sketcher.
- **Right-click a molecule** to copy it (SMILES, molfile, InChI, InChIKey or an image) or to
  add it to the table as a new row — handy for turning in-stock precursors into a
  building-block list.
- **Drag** or **scroll** to pan. **⌘-scroll** (Ctrl-scroll on Windows and Linux) or a
  trackpad **pinch** zooms around the pointer, from 20% to 400%. Structures are redrawn for the
  zoom they are shown at, so they stay sharp close up. A route is fitted to the pane when you
  open it and whenever the pane is resized, until you pan or zoom; **double-click empty space**
  to fit it again.

---

## 11. Generative design

### Generate molecules

Chemistry ▸ Design ▸ Generate asks [REINVENT 4](https://github.com/MolecularAI/REINVENT4)
(AstraZeneca, Apache-2.0) for new molecules and opens them as a table, so every descriptor, model,
plot and chemical-space view in chemsuite applies to them straight away.

Everything runs on your own machine, in REINVENT's own Python environment. chemsuite writes a
configuration file, starts REINVENT on it and reads the molecules back; nothing about your
structures is sent anywhere. REINVENT needs PyTorch, which chemsuite itself never loads, so it
always lives in a separate environment.

**Setting it up.**

1. Create the environment from `envs/reinvent-linux-64.yml` and install REINVENT into it. The
   file's header has the full recipe: a conda environment, a `git clone`, then
   `python install.py cu126 -d none`. A GPU is optional — a thousand molecules take about five
   seconds on one and ten on a CPU.
2. In **Edit ▸ Settings ▸ External**, set **REINVENT Python** to that environment's `python` and press
   **Test**: it reports the REINVENT version it found. On Windows, an environment inside WSL
   works too — set **REINVENT Python (WSL)** to its Linux path instead (such as
   `/home/you/miniconda3/envs/reinvent4/bin/python`). It is used when no **REINVENT Python** is
   set.
3. Press **Download…** on the **REINVENT priors** row and choose a folder. chemsuite fetches
   REINVENT's published prior models (about 294 MB, from Zenodo) in the background — follow it
   in the Log window's Jobs tab — checks each file against its published checksum, and sets the
   folder when it is done. Files already there are not fetched again, and a canceled or
   interrupted download resumes where it stopped. If you already have the priors, choose the
   folder with **Browse…** instead.

Downloading is the only time this feature uses the network. When IT turns network use off
(policy `network_allowed: false`), Download… is grayed out and the priors have to be put in
place by hand.

Until the interpreter and the prior for the chosen generator are both there, Generate says what
is missing and will not run.

- **Generator** chooses what kind of molecules you get, and what the input means. Each one is
  named for what it does, with REINVENT's own name for the model in brackets, so what you read in
  REINVENT's documentation, configuration files or papers maps onto what you see here:

  | Generator | REINVENT's model | Input | What it does |
  |---|---|---|---|
  | Analogs | Mol2Mol | A structure | Explores around each molecule, keeping the same scale and shape. |
  | R-groups | LibInvent | A scaffold with one or more `[*]` attachment points | Grows substituents at the marked positions. |
  | Linker | LinkInvent | Two warheads separated by a pipe (`*c1ccccc1\|*C(=O)NC`) | Invents a linker joining them. |
  | De novo | Reinvent | Nothing at all | Samples molecules from the whole model. |

  A scaffold with no attachment point, or warheads without the pipe, is refused before the
  run starts rather than after it fails. One attachment point is enough — a single substituent
  grown off a fixed core — and there is no limit on how many a scaffold may carry. Numbering the
  points does not steer which substituent lands where: REINVENT ignores the numbers, so `[*]`,
  `[*:1]` and `[*:2]` all mean the same thing to it.

  Two more of REINVENT's models are not offered: **Pepinvent** (peptides) and the two
  `*_transformer_pubchem` priors for LibInvent and LinkInvent, which write atom-map numbers into
  their SMILES.
- **Input.** **From** chooses where the structures come from. **Table** takes a structure column
  and the rows, as every tool does: blank cells are skipped, and generation starts on the selected
  rows when you have a selection. **One structure** takes a single structure instead, typed as
  SMILES or drawn — **Draw…** opens the sketcher, where the **R** button places the attachment
  points an R-groups scaffold needs, and **Current Row** fills the box from the table so you can
  mark up a structure you already have. The whole Input section disappears for De novo, which
  needs no structure at all; a document with no structure column opens on One structure.
- **Molecules** is how many are asked of each input structure, so the button names the total.
  Fewer usually arrive: REINVENT drops duplicates and molecules it cannot parse.
- **More Options** holds the **Sampling** strategy, the **Temperature**, which device to **Run
  on**, whether to keep only unique molecules, and whether to drop molecules identical to their
  input. Multinomial sampling gives varied molecules; beam search returns the most likely ones
  in order, which is reproducible but narrower, and always returns the input molecule itself as
  its own top hit — which is why dropping those is on by default. Beam search ignores the
  temperature, and only Analogs offers a strategy at all.
- **Output** either opens the molecules in a new window or adds them to the table you started
  from.
- **Columns.** Every run gives a **Structure** column and REINVENT's **NLL** (its negative
  log-likelihood: lower means the model finds the molecule more likely). Analogs add the
  **Input Structure** each molecule came from and its **Tanimoto** similarity to it; R-groups
  add the **Scaffold** and the **R-groups** fitted to it; Linker adds the **Warheads** and the
  **Linker** it invented. Anything else a model reports gets its own column too.
- **Canceling** stops the run and keeps nothing: REINVENT writes its molecules out in one go
  when sampling finishes, so a run stopped part way leaves none. Sampling takes seconds, so
  there is little to lose.
- Each run leaves its configuration and log in a folder of its own under chemsuite's cache, so a
  run that went wrong can be inspected afterwards.

### Optimize molecules

Chemistry ▸ Design ▸ Optimize trains the generator instead of only sampling it. Each step generates
a batch, chemsuite scores every molecule in it, and REINVENT learns from the score before generating
the next one. Over a few hundred steps the molecules move towards what the objective asks for, and
the Campaign pane shows whether they are.

The scoring is chemsuite's own, in chemsuite's own Python: the same desirability curves as the MPO
column, computed from the SMILES REINVENT just invented. It needs the same set-up as Generate —
REINVENT's interpreter and the priors under Edit ▸ Settings ▸ External — and nothing more.

- **Objective** is the heart of it: one row per endpoint, each with a desirability curve and a
  weight, exactly as the MPO dialog works. What differs is the first cell, because a molecule that
  has just been invented is in no table, so it names what to *compute*:

  | Kind | What it is |
  |---|---|
  | Descriptor | Any descriptor in the catalog that can be computed from a SMILES in milliseconds. |
  | Model | A model saved as a `.csqm` file (save one from the QSAR Models pane first). |
  | Alerts | How many alerts of one set the molecule hits. |
  | REINVENT | One of REINVENT's own scoring components (see below). |

  **Shape**, **Low**, **High**, **Target**, **Width**, **Steepness**, **Weight** and **Step**
  are the MPO dialog's — the S-curves included — and **Combine with** aggregates them the same
  way. The curve panel below the grid works as the MPO dialog's too, and drags the same way;
  because a generated molecule is in no table, the histogram behind the curve is the endpoint
  computed for the document's own molecules (up to 500 of them), which appears once it is
  ready. **Load…** and **Save…** keep an
  objective as a file to reuse. Endpoints too slow or impossible to compute for a generated
  molecule — anything needing a pKa prediction or a 3D conformer, a model fitted on a table
  column, a model with more than two classes — are not offered, and an objective loaded from a
  file that asks for one says so before the run starts.
- **REINVENT's own components** are the fifth kind, and they are scored inside REINVENT rather
  than by chemsuite. Most of them are offered because REINVENT's documentation names them: its
  **QED**, **SlogP**, **Molecular weight**, **TPSA**, **Synthetic accessibility** and the various
  atom and ring counts compute the same numbers the **Descriptor** kind does, and the tooltip on
  each says so — prefer the Descriptor kind unless you are following a REINVENT config. Three are
  worth the kind on their own: **Similarity to reference** (ECFP4 Tanimoto to the nearest of the
  structures you give it, one per line or comma separated), **Substructure count** (how many times
  a SMARTS matches), and the **Fragment** group, which scores only the linker Linker invented
  rather than the whole molecule and so is offered for that generator alone. **Shape (NPR1)**,
  **Shape (NPR2)** and **Molecular volume** embed a conformer for every molecule of every batch,
  which is slow.

  Two things follow from the scoring happening in REINVENT. A component row offers **five of the
  seven shapes** — the three S-curves, and Higher/Lower is better and Within a range with **Step**
  checked — because REINVENT's own curves have no straight ramp and no bell; each of the five is
  the same function on both sides, measured against the install. And there is no histogram behind
  such a row's curve, because chemsuite cannot compute the property to draw one. Everything
  REINVENT offers that chemsuite does not is listed with its reason in
  `chemsuite/apps/table/generate/components.py`: the external engines (DockStream, Icolos, Maize, a REST
  server, SynthSense/CAZP), the ones whose license the project will not take (OpenEye ROCS,
  QPTUNA), ChemProp, and the two that need a precedence database.
- **Generator** is De novo by default, which optimizes from scratch; Analogs, R-groups and Linker
  each optimize around the input structures, marked up exactly as Generate wants them. A seeded
  generator is much slower a step than De novo — on one machine, 17 seconds a step against 2.4 —
  so ask for fewer steps of one to begin with.
- **Input** works as Generate's does: **From** takes the structures from the **Table**, or from
  **One structure** typed or drawn. A whole campaign grown off a single scaffold you drew is a
  normal way to use R-groups.
- **Steps** is how long the campaign runs; **Batch** is how many molecules a step generates and
  scores. A hundred steps of 64 is a short campaign, several hundred a usual one. **Stop at
  score** ends it early once a batch's mean score reaches that.
- **More Options** holds **Must contain**, **Sigma** (how hard the score pulls the generator away
  from its prior, REINVENT's default 128), the **Learning rate**, the **Strategy**, the
  **Diversity filter**, **Start from** (inception), the sampling strategy for a seeded generator,
  which device to **Run on**, and whether to randomize the input SMILES.
- **Strategy** is how a batch's scores become one training step: *Direct (DAP)* is REINVENT's
  default and the right first choice; *Augmented likelihood (MAULI)*, *Scaled cost (MASCOF)* and
  *Sampled direct (SDAP)* weight the likelihoods differently and are worth trying when a run
  stalls.
- **Diversity filter** is what stops a run settling on one scaffold. There are five:
  - *Murcko scaffold* and *Topological scaffold* count molecules per scaffold — once **Scaffold
    memory** molecules of one have scored above **Remember above**, further ones score 0.
  - *Similar scaffold* does the same but groups scaffolds that are merely alike, at **Same
    scaffold above**.
  - *Repeated molecule* multiplies a molecule's score by the **Repeat penalty** when it comes
    back, growing with the **Penalty shape**. It reads neither the memory nor the threshold, so
    those rows are hidden when you choose it.
  - *Clustered (BitBIRCH)* keeps the batch spread over fingerprint clusters, merging two above
    **Merge clusters above**.

  Only the rows the chosen filter reads are shown. A filter lowers the Score column as well as
  shaping the run — *Repeated molecule* roughly halves it from the first step — so scores are not
  comparable between runs that used different filters.
- **Start from** gives the campaign an inception memory: that many of the best molecules are kept
  and **Mix in** of them join every step's training, so the generator learns from something worth
  copying before it has found anything itself. The molecules come from the rows you choose, and
  must be whole molecules — structures carrying REINVENT's own markup (the `[*]` attachment point
  or the `|` between two warheads, as a LibInvent or Linker run writes them) are refused, because
  the generator's vocabulary cannot read them.
- **Must contain** is a SMARTS every molecule should keep, and it is not an endpoint: it has no
  curve and no weight, because REINVENT applies it to the whole score afterwards. A molecule that
  does not match has its score **halved**, not rejected — so it is a strong preference rather than
  a hard constraint. **Match chirality** decides whether the match respects stereochemistry.
- **Keep best** is how many molecules reach the table when the run ends, best score first; 0
  keeps every one that was sampled. A molecule generated more than once is kept once, at its best
  score. **Molecules** opens them in a new window or adds them to the table you started from.
- **Columns.** Every campaign gives a **Structure**, the overall **Score**, each endpoint's
  desirability and its raw value, REINVENT's three likelihoods (**Agent NLL**, **Prior NLL**,
  **Target NLL**) and the **Step** the molecule was generated at. Plotting Score against Step
  afterwards shows the whole run.
- **Stopping** a campaign keeps everything up to the last finished step — the molecules and
  REINVENT's checkpoint — unlike a canceled Generate run.

### The Campaign pane

Chemistry ▸ Design ▸ Campaign shows what a campaign is doing, or did: the generator, how far it got,
the last and best score, how many molecules were valid, and the score curve — each step's mean
score, with the best so far behind it. A run that has stopped improving shows it at a glance. Every
score there is a step's mean; the **best molecule** a finished run reached is named separately,
since a single molecule usually scores higher than any batch's average.

The campaigns belong to the document, not to the pane, so closing the pane does not stop a run,
reopening it picks the run back up, and saving the document keeps every campaign with its curve
and its objective. **Stop** ends a run this window started (the Log window's Jobs tab stops any
run). **Open Molecules** reads every molecule the run sampled back from its folder, best first,
ignoring the Keep best limit. **Remove** takes a finished campaign out of the document; the run's
folder in the cache is left alone.

**Continue** carries a finished or stopped campaign on from the checkpoint it left behind. It
opens Optimize with that campaign's generator, settings, objective and constraints already
filled in, so you can lengthen the run or tighten the objective before starting it; the
continuation gets its own folder and its own entry in the pane. The generator picks up where it
left off rather than at the prior, and the diversity filter remembers what the first run had
seen. The button is off when the checkpoint is not on this machine — the other machine's copy of
the document lists the campaign but holds none of its files.

### Fine-tune a generator

Chemistry ▸ Design ▸ Fine-tune teaches a generator the molecules you give it. The stock priors know
PubChem; a fine-tuned model knows your series, and Generate and Optimize can use it in the prior's
place. It needs the same set-up as Generate — REINVENT's interpreter and the priors under Edit ▸
Settings ▸ External — and a GPU is worth having here more than anywhere else in chemsuite.

- **Structures** and **Rows** are the molecules to train on; blank cells are skipped. Twenty is
  the fewest the dialog accepts: a generator taught five molecules only learns to copy them.
- **Generator** is De novo or Analogs, the two REINVENT itself documents for transfer learning.
  R-groups and Linker are not offered: both leave only part of the molecule free, and REINVENT
  advises against fine-tuning them. **Analogs is far slower**: it trains on *pairs* of
  the molecules you gave it, which on one machine took 96 seconds an epoch against De novo's 3.9.
- **Epochs** is how many times the training sees every molecule. Ten to fifty is usual; too many
  and the generator makes little but copies of the training set. **Batch** is how many molecules
  it trains on at a time.
- **More Options** holds **Hold back** — the share of the molecules kept out of the training to
  measure the loss on, 10% by default. That is what lets chemsuite keep the epoch that trained
  best rather than the last one, which is usually the most overfitted; 0 trains on all of them and
  keeps the last epoch. **Measure every** is how often the training is measured and a model
  written: each one is the size of the prior, so Automatic spreads about ten over the run.
  **Pair similarity** (Analogs only) is how alike two molecules have to be to be trained on as a
  pair. **Run on**, **Randomize** and **Standardize input SMILES** are the rest.
- **Name** is what the model is called in this document and in the two other dialogs.
- **Stopping** a fine-tune keeps the model it had reached, so stopping at epoch 12 of 50 gives you
  that model.

The model file is written into chemsuite's cache, and the document remembers where it is — it is
22 to 95 MB, far too big to live inside the document itself. Clearing the cache, or opening the
document on another computer, leaves the model listed but missing; **Save a Copy…** in the Models
pane is how one survives.

### The Models pane

Chemistry ▸ Design ▸ Models lists the models this document has fine-tuned: what each one was trained
on, how many epochs it ran, which epoch was kept and its loss, and how big it is. **Generate from
This…** opens Generate with the model already chosen, **Save a Copy…** writes the file somewhere of
your own, and **Remove** takes it out of the document — the file itself is left where it is, since a
run may be using it.

### Using a fine-tuned model

Generate and Optimize both have a **Model** row under the generator: *Prior (stock)*, any model
this document fine-tuned from that same generator, or **Browse…** for a model file from elsewhere.
Only models of the chosen generator are offered, because REINVENT reads a model's vocabulary from
the file — a model fine-tuned as Analogs cannot be sampled as De novo. A model whose file has gone
is refused before the run starts rather than halfway through it.

In Generate the model simply replaces the prior. In Optimize it becomes what the campaign
*trains*, while the stock prior stays the anchor the run is pulled back towards: that is what
keeps a campaign from drifting away from chemistry altogether.

---

## 12. Table and analysis tools

### Statistics

Data ▸ Table ▸ Statistics… opens a panel with five tabs. It works on the shown rows, all rows, or the
selected rows, and recalculates as the data, filters or selection change. Every tab's choices
are saved with the document. Hover over a method or test for what it does.

**Group by** splits the rows by a text or number column's values, such as a series or an
assay run. Summary, Outliers and Tests then work per group; Correlation and Curve Fit use
every row together. Groups are listed in natural order (Series 2 before Series 10), rows
with a blank group cell are left out, and a column with more than 40 values cannot be used.

**Plots.** Outliers, Curve Fit and the group tests draw a plot below their results: drag the
divider between them to share the height. A plot shows the rows chosen above (when grouped, the
rows in a group), with structure cards on hover, and selecting points selects their rows.
With a number column as Group by, the Curve Fit plot colors on a scale and draws one curve,
while its table still fits each group.

| Tab | What it gives |
|---|---|
| Summary | N, missing, mean, SD, min, 5%, Q1, median, Q3, 95%, max, skew, kurtosis for every number column, or for every column and group. |
| Correlation | Pearson r or Spearman ρ matrix, drawn as a heatmap from blue (−1) through white to red (+1), with r printed in the cells for up to 16 columns. **Cluster** orders the columns so the strongly correlated ones, rising or falling together, sit side by side. Hover a cell for r and the number of rows; double-click it to plot the pair. **Copy Table** copies the matrix as tab-separated text. On big tables it runs as a background job when you ask. |
| Outliers | IQR (Tukey fences), Z-score or modified Z (median and MAD), with a threshold; label rows by a column. Grouped, each value is judged against its own group's quartiles, mean or median. A box plot shows the column (per group). **Add Flag Column** adds "<column> Outlier": yes or no for each row judged, blank for a row without a number (or, grouped, without a group). |
| Curve Fit | Polynomial (choose the degree), exponential, logarithmic or power fit of Y on X; grouped, one fit per group. A table gives each fit's equation, N, R² and RMSE, above a scatter plot with the curves. **Add Fit Columns** adds "<Y> Fitted" (each row's value on its own group's curve) and "<Y> Residual" (Y minus it). |
| Tests | Welch t-test, paired t-test, Mann-Whitney U, one-sample t-test, Shapiro-Wilk normality. Grouped, also the group tests below, with a box plot per group. |

Each test reports how big the difference is, not only its p-value:

- **t-tests:** the difference (or the mean) with its 95% confidence interval, and Hedges' g,
  Cohen's d_z (paired) or Cohen's d (one sample).
- **Mann-Whitney U:** Cliff's δ.
- **Sizes in words:** each is labeled negligible, small, medium or large, by Cohen's (1988)
  conventions (Romano et al. 2006 for Cliff's δ).

The group tests compare one column across the groups:

| Test | Compares | Each pair by |
|---|---|---|
| Welch's ANOVA (the default) | Means, without assuming equal variances | Games-Howell |
| One-way ANOVA | Means, assuming equal variances (also gives ω²) | Tukey HSD |
| Kruskal-Wallis | Ranks: no assumption about the distributions (gives ε²) | Dunn, Holm-adjusted |
| Welch t-test, Mann-Whitney U (two groups) | The two groups you choose under **Group** and **vs** | — |

- **Who takes part.** Groups with fewer than 2 values are left out and named in the report.
- **The pairs table.** The ANOVAs and Kruskal-Wallis list every pair of groups below the
  report: the mean difference (median difference for Kruskal-Wallis), its 95% confidence
  interval (ANOVAs only) and the adjusted p-value.
- **Copy Table** copies the pairs table.

### MPO Score

Analyze ▸ Scoring ▸ MPO Score… combines several properties into one 0–1 score for **All**,
**Shown** or **Selected** rows. Add one row per property (**Add Property**), each with a weight
and one of these desirability shapes:

| Shape | Use it when |
|---|---|
| Higher is better | Larger values are always preferred. |
| Lower is better | Smaller values are always preferred. |
| Within a range, best at a target | There is an ideal value inside a range. |
| Near a center (bell curve) | Values should cluster around a center. |
| Higher is better (S-curve) | As above, but the limits should soften rather than cut. |
| Lower is better (S-curve) | The same, falling. |
| Within a range, soft edges | A band whose edges fade instead of stopping. |

**Low** and **High** mean the same thing for the straight shapes and the S-curves: for
**Higher is better**, 0 at **Low** rising to 1 at **High**. **Steepness** bends an S-curve
around its middle — above 1 it approaches a step, below 1 it spreads the slope out past the
two limits. **Within a range, soft edges** is half desirable at **Low** and at **High** and
best between them; at a low steepness its two slopes overlap, so its best score falls short
of 1, which the curve shows.

**The curve.** Click a row and the panel below the grid draws its curve over a histogram of
that column's values, with the share of them it scores (**mean**, and how many are **above
0.5**). Drag a point on the curve to change the number behind it, and the row follows; the
middle point of an S-curve bends it — up for a sharper edge, down for a gentler one. The arrow
keys nudge the point last touched, Shift for a larger step.

Then choose how the desirabilities combine:

- **Geometric mean.** One unacceptable property sinks the compound.
- **Arithmetic mean.** Properties trade off against each other.

Options:

- **Missing values: Score on the other properties.** Rows missing a property are scored on the
  rest (otherwise they get no score).
- **Desirability: A column per property.** Also adds each property's desirability.
- **Load…** and **Save…** keep a profile in a file to reuse.

### Selectivity

Analyze ▸ Scoring ▸ Selectivity… takes a primary assay and its off-target assays, and works out
log selectivity (1 = 10-fold).

- Tick the **Off-targets**, and say whether the values are **p-Values** (pIC50, pKi…; higher
  is more potent) or **Concentrations** (IC50, Ki… in one unit; lower is more potent).
- Choose **All**, **Shown** or **Selected** rows.
- It adds a selectivity column per off-target and a **Min logSel** column.
- **Narrow Window.** **Flag** adds a **Narrow window** column marking potent compounds (at
  least **Potent at**, or at most for concentrations) whose selectivity is below **Window
  below**.

### Dose-Response

Analyze ▸ Dose-Response ▸ Fit Curves… fits a curve to each compound's concentration–response
points and opens the results in a new document, one row per compound. The table it reads is
not changed.

- **Layout.** **Long**: one row per point, with **Compound**, **Concentration** and
  **Response** columns. Rows with the same compound are its points, replicates included.
  **Wide**: one row per compound and one column per concentration. Tick the **Responses**
  and give each one's concentration. It is filled in from the header when the header names
  one, such as "% inh 10 nM", converted to the **Unit**. Rows sharing a compound name are
  pooled as replicates.
- **Structure** copies each compound's first structure into the results.
- **Unit** is the unit of the concentrations (M to fM). Changing it converts the
  concentrations already given.
- Points with a blank response, a blank compound name, or a concentration not above 0 are
  skipped, and the status bar counts them.
- **Method.** **Potency** names the midpoint IC50 or EC50. **Responses are %** turns on the
  "top/bottom off" flag. **Top**, **Bottom** and **Hill** can each be **Fixed at** a value.
  A fixed Hill slope is positive when the response rises with concentration (% inhibition)
  and negative when it falls (% activity).
- **The model** is the four-parameter logistic, GraphPad Prism's "log(inhibitor) vs.
  response, variable slope": `y = Bottom + (Top − Bottom) / (1 + 10^((logIC50 − log c) ·
  Hill))`. It is fitted by least squares to every point, unweighted.
- **More Options** sets the flag thresholds: **Inactive below** (30, in response units),
  **Poor fit below R²** (0.8), **Shallow below |Hill|** (0.5), **Steep above |Hill|** (3) and
  **Wide CI above** (1 log unit, 10-fold).

The results have these columns:

- **ID** and **Structure**.
- **IC50 (µM)** with an **IC50 qualifier**. When the fitted IC50 lies outside the tested
  range, the column holds the highest or lowest concentration tested, marked ">" or "<". An
  inactive compound is reported as ">" the highest.
- **pIC50**, −log10 of the molar IC50. With a qualifier its direction is reversed: an IC50
  "> 30 µM" is a pIC50 below 4.52.
- **95% CI low** and **high**: the asymptotic interval on log IC50, turned back into
  concentrations. They are blank when the IC50 is qualified.
- **Hill**, **Top**, **Bottom**, **R²**, and **n** (the number of points fitted). The first
  four are blank for an inactive compound.
- **Flags**, joined with "; ":
  - **inactive**: the response changes less than the threshold.
  - **no fit**: too few points: a fit needs more points than free parameters, at two or more
    concentrations.
  - **extrapolated**: the IC50 is outside the tested range.
  - **incomplete**: fewer than two points on a plateau.
  - **shallow** and **steep**: the Hill slope.
  - **poor fit**: R² below the threshold.
  - **wide CI**: the interval is wider than the threshold or open.
  - **top/bottom off**: on % data, a free top outside 70–130 or a free bottom outside −30
    to 30.
- **Curve class**, after Inglese et al. (*PNAS* 2006, 103, 11473):
  - **1a**: complete, full response.
  - **1b**: complete, partial response.
  - **2a** and **2b**: incomplete; 2a has a full response and a good fit.
  - **3**: activity at the highest concentration only.
  - **4**: inactive.

  A "−" marks a curve whose response falls as the concentration rises.
- **Points (µM)**: the points as text, `0.01: 5.2; 0.03: 12`. A point marked `×` is left
  out of the fit.
- **Fixed**: the fixed parameters, such as `bottom=0; top=100`.

The new document keeps how its curves were fitted (unit, potency name, % data and
thresholds), so it saves and reopens with them. The **Dose-Response Review** pane opens beside
it.

**Review Curves** (Analyze ▸ Dose-Response ▸ Review Curves) shows the current row's curve. It
works in any document with a **Points (…)** column; without one, it is grayed out and its
tooltip says why.

- **The plot:** the points on a log concentration axis, the fitted curve, and the IC50 as a
  dashed line with its 95% CI as a band. A point left out of the fit is drawn hollow.
- **Under it:** the IC50, the 95% CI, Hill, Top, Bottom, R², n, the flags and the curve class.
  - The CI here is profile likelihood, GraphPad Prism's default. It can differ from the
    table's asymptotic CI.
  - "???" marks a side the data never closes, as in Prism.
- **Click a point** to leave it out of the fit, or click it again to bring it back.
- **Top**, **Bottom** and **Hill: Fixed at** holds a parameter at a value. While a parameter
  is free its box shows the fitted value, so ticking **Fixed at** holds the current one.
- **Each change refits the row** and rewrites its results, **Points** and **Fixed** cells as one
  step. **Edit ▸ Undo** puts them back.
- **Previous** and **Next** move through the shown rows. With **Flagged only** they skip curves
  without flags.
- **Errors:** a **Points** or **Fixed** cell edited by hand that cannot be read is named in the
  pane, and nothing is fitted until it is fixed.
- **Saving:** the pane is saved with the document and reopens with it.

**Plot ▸ Dose-Response** draws several compounds' curves together (section 9, Plots).

### Bin Values

Data ▸ Bin Values… groups a number column into bins.

- **Methods:** equal width, equal count, or custom edges.
- **Options:** a fixed width, from/to limits, and open-ended bins below the first edge and above
  the last.
- **Output:** a **range column** ("[5, 6)") and a **class column** with names you choose. Low /
  Medium / High is filled in for you.
- **Rows:** all, shown or selected rows; other rows stay blank.
- A live preview shows each bin's count.

---

### Calculator

Data ▸ Calculator… (Ctrl+Shift+=) adds a column worked out from a formula. The
formula is checked as you type, and **Preview** shows the result for the first shown rows.
**Insert ▸ Column** and **Insert ▸ Function** put a column name or function at the cursor.

- **Columns:** `[IC50 (nM)]` for any name, or a plain name such as `MW`. Case does not matter
  when the name is unambiguous.
- **Operators:** `+ − * /`, `^` or `**` for powers, `%` for the remainder, comparisons
  `= != <> < <= > >=`, and `and`, `or`, `not`. `+` joins text when either side is text.
- **Conditions:** `if(condition, then, else)`, e.g. `if([pIC50] >= 7, "Active", "Inactive")`.
- **Blanks:** a blank cell gives a blank result, and so do dividing by zero and the log of a
  negative number. Use `ifblank(x, 0)` to fill blanks and `isblank(x)` to test for them.

| Group | Functions |
|---|---|
| Math | `abs sqrt exp ln log log10 log2 floor ceil round(x, digits) sin cos tan`, `min(a, b, …)`, `max(a, b, …)`, `clip(x, low, high)`; constants `pi`, `e` |
| Logic | `if isblank ifblank` |
| Statistics (over the rows calculated) | `mean median std sum count percentile(x, p) rank(x, descending) zscore normalize`; `min(x)` and `max(x)` with one argument |
| Text | `len upper lower trim contains(t, part) concat(a, b, …) number(t) text(x)` |
| Chemistry | `MW ExactMW logP TPSA HBD HBA RotB Rings AromaticRings HeavyAtoms Fsp3 Charge QED SAScore Formula SMILES InChIKey Scaffold`, each taking a structure column, and `substructure(structure, "SMARTS")`, which counts the matches |

Examples: `9 - log10([IC50 (nM)])` gives pIC50 from an IC50 in nM;
`[pIC50] - logP([Structure])` gives lipophilic efficiency (LipE);
`1.37 * [pIC50] / HeavyAtoms([Structure])` gives ligand efficiency in kcal/mol per heavy atom;
and `substructure([Structure], "[NX3;H2]c")` counts primary anilines.

Choose the rows (All, Shown or Selected; other rows stay blank), the new column's name, and
whether to replace a column of that name. Comparisons give True / False text columns. The
column is one undoable step. Large tables are calculated in the background; canceling keeps
the rows already done, except for formulas with statistics, which need every row at once.
Formulas cannot run code, open files or reach outside the table.

### Standardize Values

**Data ▸ Standardize Values…** puts values given with a unit, such as assay potencies in one
column and nM, µM or mg/mL in the next, into one new column in a single unit. (Chemistry ▸
Standardize is a different tool: it cleans up structures.)

- **Input:** **Values** (a number column, or a text column with values such as `>10`),
  **Units** (a text column) and **All**, **Shown** or **Selected** rows. A column named like
  "IC50" or "Unit" is chosen at first.
- **Units read**, in any case: M, mM, µM (also uM, μM, mcM), nM, pM, fM, mol/L and the words
  (micromolar…); g/L, mg/mL, mg/L, µg/mL, µg/L, ng/mL, ng/L and pg/mL.
- **Method:** **Convert to** the unit you choose (nM at first). Molar units convert among
  themselves, and mass units among themselves, by powers of ten. Between molar and mass units
  each row uses its molecular weight, from the structure in **Molecular weight from** (as
  drawn, so a salt's counterion counts): g/L = mol/L × g/mol. That field is only active when
  the rows mix the two kinds.
- **Output:** a new number column, "<values> (<unit>)", in one undo step. A qualifier read
  with a value (`>`, `<`, `>=`, `<=`, `~`) goes in a column of its own, "<values> (<unit>)
  Qualifier", next to the number. Rows with no number, a unit that is not read, or no
  structure to weigh are left blank; the message says how many.
- **Canceling** keeps the rows already done.

### Random Numbers

Data ▸ Random ▸ Random Numbers… fills a column with random values:

| Distribution | Settings |
|---|---|
| Uniform | Low, high, decimals |
| Whole numbers | Low and high, both included (a dice roll is 1 to 6) |
| Normal | Mean, standard deviation, decimals; optionally kept within low and high |
| Log-normal | Median and spread factor (about two thirds of values fall between median ÷ factor and median × factor); optionally kept within low and high |
| Random order | 1 to the number of rows, each once: sort by it to shuffle the table |

A **seed** makes the draw repeatable: the same seed and settings give the same numbers again.
Leave it empty for a new draw each time.

### Random Rows

Data ▸ Random ▸ Random Rows… picks a random sample from all, the shown or the
selected rows, either a number of rows or a percentage. It then **selects them**, **adds them
to the selection**, or saves them as a **new list** (for example a test set). A seed picks the
same rows again.

### Notepad

Data ▸ Notepad opens a new note in a pane of its own, docked beside the table like a plot.
Open it again for another note: they are titled Notepad, Notepad 2, …, and double-clicking
the current tab renames it. The notes are saved with the document, so typing in one marks the
document as needing a save, and they reopen as you left them.

- **Toolbar:** Undo and Redo; font and size; **Bold** (Ctrl+B), *Italic* (Ctrl+I), Underline
  (Ctrl+U) and Strikethrough; Text Color and Highlight; align left, center, right or justify;
  Bullets and Numbering (pressed again, the paragraphs leave the list); Decrease and Increase
  Indent (a list item moves a level out or in); Clear Formatting.
- The buttons show the format where the cursor is. With text selected they change it;
  otherwise they change what you type next.
- Pasting keeps the text's formatting but leaves out pictures.
- Closing a note's pane (its ✕) deletes the note; when it has text, you are asked first.

## 13. Similarity

Diverse Subset and Cluster compare compounds either by **fingerprints** or by **number
columns** (scaled Euclidean distance), and Cluster also by **scaffold**; the four
[Similarity Search](#similarity-search) dialogs each use one method of their own. The
fingerprint options are:

| Fingerprint | Notes |
|---|---|
| Morgan r=2 (ECFP4), 2048 bits | The usual default. |
| Morgan r=3 (ECFP6), 2048 bits | |
| Feature Morgan r=2 (FCFP4) | Atoms by role (donor, acceptor, aromatic…); finds scaffold hops. |
| RDKit paths (up to 7 bonds) | |
| Atom pairs | Good for overall shape. |
| Topological torsions | |
| MACCS keys (166) | Small and interpretable. |

Similarity is Tanimoto by default; Dice and Cosine can be chosen instead. Fingerprints are
cached per column, so a second run on the same column is much faster.

### Similarity Search

Chemistry ▸ Similarity holds **one dialog per way of comparing compounds**. Each scores the
table's rows, or screens a library file, against one or more references, and each writes its
own score column:

| Menu entry | Settings | Score column | Score |
|---|---|---|---|
| **Fingerprint…** | Any fingerprint above, with Tanimoto, Dice, Cosine or **Tversky** | e.g. ECFP4 Tanimoto | 0–1 |
| **Pharmacophore ▸ Gobbi 2D…** | The same metrics | Pharmacophore 2D Tanimoto | 0–1 |
| **Pharmacophore ▸ 3D Screen…** | A 3D pharmacophore in place of references, and a table or a library file ([below](#3d-pharmacophore-screen)) | Pharmacophore Fit, Features Matched, Pharmacophore RMSD (Å) | 0–1 |
| **Substructure…** | Common Substructure (MCS), Same Scaffold, Same Generic Scaffold | MCS Tanimoto; Scaffold Match, Generic Scaffold Match | Atoms of the largest common substructure over the heavy atoms of the two molecules, 0–1; or 1 when the Bemis–Murcko scaffolds match, else 0 |
| **3D Shape…** | Shape, Shape + Features, Field + Shape | Shape Tanimoto, Shape + Features, Field Similarity | As in [Superpose](#superpose): 0–1, 0–2 and up to 1 |

Everything but the method is the same in the first four, and each dialog remembers its own last
run for the session. **3D Screen…** is the exception: it has no references at all, and is
described [below](#3d-pharmacophore-screen). To score one set of compounds several ways, run the dialogs one after another:
each run adds its own column and leaves the earlier ones alone.

**Search in:**

- **This Table:** **All**, **Shown** or **Selected** rows of a structure column. The scores
  are written as columns.
- **A File:** a library file (SDF, SMILES, CSV and the other formats File ▸ Open reads), such
  as a vendor catalog, screened without opening it. The hits open as a new document, best
  first.

**References** (**Compare with**):

- **Structures:** a list. Type or paste SMILES (or draw it with the pencil) and press **Add**.
  **Current Row** adds the table's current row, and **Ligand** adds a ligand of a protein in
  the Protein Viewer, in its bound pose; with the viewer closed, it offers to open it. The current row is added when the dialog opens. A listed
  row is compared with itself too, so it scores 1.000 on its own row.
- **Selected Rows:** every selected row, followed as the selection changes. A selected row is
  never compared with itself, so each row's score is to its nearest *other* selected compound.
- **Fuse references** (with several):
  - **None** (the default for 2–10 references) scores every reference on its own in the same
    run: the score column comes once per reference, named for it, e.g.
    "ECFP4 Tanimoto (aspirin)". Two references with the same name are numbered ("aspirin #2").
    It takes at most 10 references; with more selected rows, Best is the default.
  - **Best** scores a row by its best score against any of them, **Mean** by the mean over all
    of them. A **Nearest Reference** column names the one each row is most like.

**Method**, per dialog:

- **Tversky** (Fingerprint, Gobbi 2D) is asymmetric: **α** weighs the bits only the reference
  has, **β** those only the row has (More Options). α 1, β 0 asks how much of the reference a
  row contains.
- **3D Shape** superposes each row onto every reference as [Superpose](#superpose) does and
  scores the best fit. The references need 3D coordinates (a 3D structure column, or a
  protein's ligand); the dialog says so until they have them. A row with only 2D gets
  conformers first (**Conformers for 2D rows**, 30), and a row with 3D is fitted as stored.
- **Prefilter** (More Options, 500 by default) is offered by the two methods that take seconds
  a row, Common Substructure and 3D Shape: they score only the rows an ECFP4 fingerprint ranks
  best, and leave the rest blank. **Every row** turns it off. **MCS time limit** (2 s a row)
  keeps the best substructure found by then.

**Output** (a table):

- **Sort: Most similar first** sorts by the score column; with Fuse None, by the first
  reference's.
- **Select: At least** selects the rows scoring at least that much, by the same score, on a
  0–1 scale.
- **Keep aligned poses** (3D Shape) writes each row's best pose, fitted onto the reference it
  is most like (with Fuse None too), in a new structure column named in **Pose column**
  ("*column* superposed" if you leave it blank; a name the table already holds is numbered). As
  with Superpose, the [Browser](#browser) shows each pose with its reference, and
  **Pose ΔE (kcal/mol)** gives the pose conformer's energy above its molecule's lowest when the
  conformers carry energies.

**Output** (a file):

- **Keep:** the best this many compounds (1,000 by default; **Every hit** for all), ranked by
  the fingerprint while the file is read. The method then scores just those, and the
  prefilter applies to them as it does to a table.
- **At least:** keeps only compounds whose fingerprint similarity reaches this.
- While the file is read, Fuse None ranks a compound by its best score against any reference.
- The new document has the file's own columns, the score column and Nearest Reference (with
  Fuse None: each reference's columns, sorted by the first reference's).

Fingerprints of the table's rows are cached, so a second search is faster. Canceling keeps
the rows already scored. Canceling a file screen stops reading the file and opens the hits
found so far.


### 3D Pharmacophore Screen

Chemistry ▸ Similarity ▸ Pharmacophore ▸ **3D Screen…** asks which of the table's compounds can
present a given arrangement of features in space — donors, acceptors, hydrophobes, aromatic rings,
charges and halogen-bond donors at set places, with the pocket's walls as exclusion spheres. It is
the table's end of the pharmacophores the [Protein Viewer](#pharmacophores) builds.

Unlike the other searches it has **no references**: the pharmacophore itself is what rows are
compared against, and there is one of it a run.

**Pharmacophore** — **Take it from:**

- **From the Viewer:** **Choose…** lists every pharmacophore the open Protein Viewer keeps, under
  its protein's name and with what it holds ("9 features (5 hydrophobe, 2 donor, 1 acceptor,
  1 aromatic ring), 20 exclusion spheres"). With the viewer closed, the list offers to open it.
  The one chosen is used in its protein's frame, so the poses come back in the pocket.
- **A File:** a MOE `.ph4` or LigandScout `.pml`, the same files
  [Import Pharmacophore…](#pharmacophores) reads.

Either way the pharmacophore used is kept with the document, so a saved file still says what its
scores were measured against.

**Screen in:**

- **This Table:** the chosen rows of a structure column, scored as columns.
- **A File:** a library file (SDF, SMILES, CSV and the other formats File ▸ Open reads) screened
  without opening it, such as a vendor catalog. The hits open as a new document, best fit first,
  with the file's own columns beside the screen's. **Keep** takes the best this many (1,000 by
  default; **Every hit** for all) and **At least** drops hits below a fit. Compounds that cannot
  carry the pharmacophore's features are ruled out from their feature counts alone, before any
  conformer is made, which is what makes a catalog screenable: matching a compound costs about
  seventy times what counting one does, and the count can only ever rule a compound out, never a
  compound the matcher would hit. Progress runs through the file, since a catalog's length is not
  known until it has been read.

**Input:** the structure column and which rows. A row with 3D conformers is screened as it stands;
a row with only 2D gets conformers generated (**Conformers**, 30 by default, under More Options).
Every conformer is tried and the best-fitting one is kept — a pharmacophore is one rigid
arrangement, so how many conformers a flat row is given decides how much of a chance it has.
**Alignments tried** (20) is how many ways of placing each conformer the matcher attempts.

A compound being screened is read a little more generously than one a pharmacophore is *built*
from, so that a query from another program can be met at all. It offers a hydrophobe at the center
of every aromatic ring that has none, because LigandScout and CDPKit call a pyrimidine or an
imidazopyridine hydrophobic where chemsuite's own rules ask for carbon and halogen only. And a
donor with two or three hydrogens offers one direction along **each** of them rather than their
average, which points between the real bonds and so would miss a donor cone even in the compound's
crystal pose — an amide or an aniline NH₂ could otherwise never match. A hydroxyl, a thiol or an
ammonium keeps its single direction, since its hydrogens turn freely and where a generator put them
says nothing. None of this changes a pharmacophore chemsuite builds, only what is matched against
one.

**What a row gets:**

| Column | What it says |
|---|---|
| **Pharmacophore Fit** | 0–1, by how well the matched features sit where the pharmacophore wants them, their weights counted. Blank when the row did not match, could not be read, or would not embed in 3D. |
| **Features Matched** | How many of the pharmacophore's features the row met. |
| **Pharmacophore RMSD (Å)** | How far the matched features ended up from where they are wanted. |

A row matches only if it meets every feature the pharmacophore asks for — a pharmacophore may
mark features **optional** or ask for *n* of *m* (set in the viewer or carried in the file), and
then that many is enough. A row that clashes with an exclusion sphere never matches, whatever
else it meets.

**Features of one type at one place count once.** A pharmacophore built from a complex gives a
ligand atom one feature for each partner it reaches, so the same donor can appear two or three
times over, pointing different ways. Those are alternatives — no molecule has three donors in one
spot — so a screen reads them as one feature met by whichever direction fits. **Features Matched**
therefore counts places, and can be lower than the number of features an imported file lists.

**Output:**

- **Sort: Best fit first** sorts by the fit score.
- **Select: At least** selects the rows reaching that fit, on the 0–1 scale. A row that did not
  match is never selected.
- **Keep aligned poses** writes each hit's matching conformer, moved onto the pharmacophore, in a
  new structure column, with **Pose ΔE (kcal/mol)** where the conformers carry energies. The pose
  names the pharmacophore it was fitted to, as a superposed row names its reference, so browsing
  that column in 3D draws the pose inside the pharmacophore (see
  the [Browser](#browser)'s **Show Reference**).

Canceling keeps the rows already screened; canceling a file screen stops reading the file and
opens the hits found so far, which are never lost and never found twice.


### Diverse Subset

Chemistry ▸ Similarity ▸ Diverse Subset… picks *N* compounds that cover the chemistry, using MaxMin:
each pick is the compound farthest from all the earlier picks.

- **Pick from** all, shown or selected rows, and set **How many**.
- **Start from: Add to the selected rows** starts from the current selection, so the new picks
  complement compounds you have already chosen.
- The picks get a rank column, and **Select: The picked rows** selects them.
- Canceling keeps the picks made so far. Each of them is as diverse as a full run would make
  it.

### Cluster

Analyze ▸ Cluster… groups compounds. **Compare by** chooses what they are grouped on:
**Fingerprints**, **Number columns** or **Scaffolds**. Fingerprints and number columns are
never mixed; to see both at once, use a map (see
[Dimensionality Reduction](#dimensionality-reduction)).

**Fingerprints** offer seven methods. All but k-means compare by the chosen **Similarity**;
k-means works on the bits by Euclidean distance.

| Method | You set | What it does |
|---|---|---|
| Butina | Cutoff | The compound with the most neighbors at the cutoff founds a cluster with them; repeat (Butina, *JCICS* 1999). |
| Sphere exclusion | Cutoff | In table order, each compound not yet within the cutoff of a center becomes a center; every compound then joins its most similar center (Taylor, *JCICS* 1995; as RDKit's LeaderPicker). Memory stays flat, so it suits sets too large for Butina. |
| Jarvis-Patrick | Neighbors, Shared neighbors | Two compounds join when each is in the other's nearest-neighbor list and the lists share enough compounds (Jarvis and Patrick, *IEEE Trans. Comput.* 1973). A compound is its own first neighbor, and the shared count includes the two compounds themselves; the defaults, 16 and 10, are Daylight jarpat's. |
| DBSCAN | Cutoff, Min. neighbors | A compound with at least that many neighbors at the cutoff (itself included) is a core; cores within reach of each other form a cluster, and a compound next to a core joins it (Ester et al., *KDD* 1996). |
| HDBSCAN | Min. cluster size | Dense groups of any density, with no cutoff to choose (Campello et al., *PAKDD* 2013). |
| Hierarchical | Clusters, Linkage | A fixed number of clusters, merged step by step. |
| k-means | Clusters | A fixed number of clusters of similar size. |

**Number columns** (and fingerprints with **Counts** ticked, under More Options) are scaled
and compared by Euclidean distance, with **k-means**, **Hierarchical**, **DBSCAN** (a
**Radius** in scaled units instead of a cutoff) and **HDBSCAN**.

**Scaffolds** put compounds with the same scaffold in one cluster. **Scaffold** chooses which:

| Scaffold | What it keeps |
|---|---|
| Murcko | Rings, the linkers between them, and atoms double-bonded to them. |
| Generic Murcko | The Murcko scaffold with every atom carbon and every bond single. |
| Strict Murcko | Rings and linkers only, as Bemis and Murcko defined it (*J. Med. Chem.* 1996), so a ring C=O becomes CH2. |
| Strict Generic | The carbon skeleton of the strict scaffold. |

These are the same scaffolds as the Descriptors tool's scaffold columns. Compounds without a
ring share one cluster.

- **More Options** (folded) holds **Fingerprint size**, **Radius**, **Counts** and **Column
  scaling**, as in the maps.
- Clusters are numbered by size, so cluster 1 is the largest.
- The result is the cluster number, **… Size**, and **… Center**, which marks each cluster's
  representative compound:
  - Butina's founder, or the sphere-exclusion center;
  - the member with the most links (Jarvis-Patrick) or the most neighbors (DBSCAN on
    fingerprints);
  - the medoid on fingerprints (hierarchical, HDBSCAN), or the member nearest the mean on
    columns and nearest the k-means center;
  - for scaffolds, the member with the fewest heavy atoms.
- Fingerprint clustering adds **… Similarity to Center**: each compound's similarity to its
  cluster's center, which shows loose members.
- Scaffold clustering adds **… Scaffold**, a structure column, empty for compounds without a
  ring.
- A compound that fits no cluster becomes a cluster of one: Butina's leftovers, DBSCAN's
  and HDBSCAN's noise, and a compound Jarvis-Patrick links to nothing. Clusters of one are
  counted as singletons.
- Rows that cannot be clustered get no cluster. These are rows without a structure when
  fingerprints or scaffolds are used, and rows missing a value in a ticked column.
- Hierarchical clustering, and HDBSCAN on fingerprints, hold every distance at once, so they
  have a row limit. Ward linkage needs columns or counts, and Jarvis-Patrick's shared
  neighbors cannot be more than its neighbors. When one of these applies, the dialog says so
  above its buttons.
- Clustering again keeps the earlier clustering beside the new one ("Cluster (2)").

---

## 14. SAR and QSAR

### Fragments

Chemistry ▸ Decompose ▸ Fragments… cuts each compound into pieces a chemist could join
again.

- **Cut at.**
  - **BRICS** (Degen et al., *ChemMedChem* 2008) cuts 16 kinds of bond and labels each open
    end with the environment it came from (`[16*]`, `[1*]`), so the pieces can only be put
    back together where the rules allow. [Recombine Fragments](#recombine-fragments) needs
    those labels.
  - **RECAP** (Lewell et al., *J. Chem. Inf. Comput. Sci.* 1998) cuts 11 retrosynthetic bonds
    and writes every open end as a plain `*`. A compound with nothing to cut is its own
    fragment.
- **Smallest piece** leaves out fragments with fewer heavy atoms than the number given
  (3 by default). Attachment points are not counted. To recombine the fragments, set it to 1:
  BRICS cuts an amide into an acyl, an aryl and a one-atom linker (`[5*]N[5*]`), and without
  the linker no amide can be rebuilt.
- **Plain attachment points** writes every open end as `*` for both methods, so the same
  piece counts once however it was cut. Leave it off if you will recombine the fragments.
- **Output.** Either or both:
  - **Fragment columns**: `BRICS 1`, `BRICS 2`… (or `RECAP 1`…), largest fragment first, and
    a `BRICS Fragments` count column. A compound cut into more than 20 pieces writes only
    the largest 20.
  - **Fragment panel**: one row per distinct fragment, with how many compounds hold it and,
    when an **Activity** column is chosen, the mean and standard deviation of those
    compounds. **Select Compounds** selects the rows holding the fragments you pick, so you
    can see what a common piece does to activity. **Copy Fragments** copies the table.
- **Canceling** keeps the compounds already fragmented.

### Central Ring

Chemistry ▸ Decompose ▸ Central Ring… splits each compound around its own most central ring
system, so there is no core to enter.

- **How the core is chosen.** A ring's centrality is the mean bond-path distance from its
  atoms to every heavy atom; the lowest mean wins. Ties prefer the larger ring, then the ring
  holding the lowest canonical rank. Rings sharing an atom with the winner — fused, bridged
  or spiro — join it, so an indole stays whole; a ring joined only by a bond, such as
  biphenyl's second ring, becomes a substituent instead.
- **Output.** A **Core** column with the numbered attachment points (`c1cc([*:2])ccc1[*:1]`),
  then **R1**, **R2**… labeled as [R-Group Decomposition](#r-group-decomposition) labels
  them (`*Cl`, `*OC`). Positions are numbered in the core's canonical rank order, so the same
  scaffold numbers them the same way every time.
- **Each compound is decomposed on its own**, so two rows share an R number only when they
  share a core. Check the Core column before reading R1 across the whole table; to compare a
  series on one scaffold, use [R-Group Decomposition](#r-group-decomposition) instead.
- A compound with no ring, or a ring system of fewer than three atoms, gets an empty core and
  no R-groups.
- **Canceling** keeps the compounds already decomposed.

### R-Group Decomposition

Chemistry ▸ Decompose ▸ R-Group Decomposition… splits a series onto a common core.

- **Core.** Enter it as SMILES or SMARTS, or let the tool suggest one.
  - Label attachment points `[*:1]`, `[*:2]`… to fix which position is R1, R2.
  - Without labels, RDKit numbers every open position it finds.
- **Output.** A column per position (R1, R2…) and a match column.
  - Substituents are labeled by SMILES with `*` at the attachment (`*Cl`, `*OC`).
  - **H** means unsubstituted.
- **Suggest** fills in the core the selected compounds share (with fewer than two selected,
  the first rows shown).
- **Matching: Exhaustive** is slower; use it for symmetric cores.
- **Canceling** keeps the rows decomposed so far, but only with a numbered core. An unnumbered
  core must see every compound at once.

### SAR Matrix

Analyze ▸ SAR ▸ SAR Matrix… pivots activity on two substituent positions (R1 × R2). A third
position makes pages.

- Each cell holds the compounds with that pair of substituents.
- **Estimate empty cells (Free-Wilson)** fills combinations nobody has made with a prediction,
  when the additive model can estimate both groups.

### Free-Wilson

Analyze ▸ SAR ▸ Free-Wilson… fits activity as a sum of one contribution per substituent.

- **Min. occurrences** leaves out compounds carrying a substituent seen fewer times (a
  substituent seen once is fitted exactly). **Higher is better** sets which way the Best
  Unmade tab ranks.
- **Contributions** tab: each substituent's effect, both as Fujita-Ban (against a reference
  group) and as Free-Wilson (centered).
- **Best Unmade** tab: the highest-scoring combinations not yet made. Set whether higher activity
  is better, and the minimum number of occurrences a substituent needs.
- Substituents that always occur together cannot be separated by the data. They are reported,
  not given arbitrary values.

### Hansch Analysis

Analyze ▸ SAR ▸ Hansch… regresses activity on substituent constants:

    activity = a·π + b·π² + ρ·σ + c·(steric) + d

- **Constants.** Published constant tables are not shipped with chemsuite. Point the tool at
  your own CSV with these columns:

      smiles,pi,sigma_m,sigma_p,f,r,es,mr,upsilon,sigma_star

  `smiles` is `H` or an attachment SMILES such as `*Cl`. A blank means the constant is unknown,
  and rows needing it are left out. The header needs `smiles` and at least one of the constant
  names above (in any case and order); other columns, such as a name or a source, are ignored.
  A file whose header names no constant is refused rather than read as empty. The constants read
  from the file are listed at the right of the dialog.
- **Terms.** Choose the hydrophobic (π, π²), electronic (Hammett σ, which positions are meta)
  and steric terms.
- **Coefficients** are either **Summed** over positions (classical Hansch) or fitted **Per
  Position**.

### Matched Molecular Pairs

Analyze ▸ SAR ▸ Matched Pairs… finds pairs of compounds that differ by one small change
at one place. H → X changes are included.

- Set the **Largest change**, in heavy atoms, and **Min. pairs**, the number of pairs a
  transformation needs to be listed. **Activity** is optional: "(none)" lists the pairs
  without activity shifts.
- Transformations (A → B) are summarized over all their pairs, with the activity shift:
  **Pairs**, **Mean Δ**, **SD**, **Max |Δ|**, **t**, and how many pairs go **Up** and **Down**.
  Δ is the "to" compound's activity minus the "from" compound's.
- **Max |Δ|** is the largest shift the transformation gives in either direction, so sorting by
  it puts the single changes that moved activity most at the top. **t** is the mean shift
  against its own spread, mean / (SD / √Pairs): it ranks a change by how dependable it is, so a
  mean of 0.5 over forty consistent pairs outranks 0.8 over three scattered ones. Its sign
  follows the mean. It is blank for a transformation with one pair, and for one whose pairs all
  shift by exactly the same amount, since neither leaves a spread to measure the mean against.
- Without an activity column ("(none)"), the columns that need one — everything from **Mean Δ**
  on — are not shown.
- The panel draws each transformation's **From** and **To** groups, the attachment point as a
  wavy line. Every group is drawn the same way round: the attachment on the left, the bond
  from it pointing right, branches above the line. The **To** group is then laid out on its
  **From** group wherever the two share a shape, whatever the elements: H → Me puts the two
  atoms in the same place, and 3-chlorophenyl → 3-fluorophenyl puts the F where the Cl was.
  They sort, and **Copy Transformations** copies them, as SMILES (`*Cl`, `H`).
- Choosing a transformation (or several) lists its pairs below, both compounds drawn the same
  way round on the part they share, with the changed part highlighted (for H, the atom it sits
  on). Each pair shows its own **Δ** and **|Δ|**, so one sort finds the steepest pairs behind a
  transformation.
- Above the pairs, a strip shows one dot per pair on the Δ axis (green up, red down), with zero
  and the mean marked: a tight cluster is a consistent change, a wide spread is not. Click a dot
  to choose its pair. The strip is hidden when no activity column was chosen.
- Double-click a pair to go to one of its compounds in the table: its "from" columns go to the
  "from" compound, the others to the "to" compound.
- The pane's buttons are on its title bar: **Select Compounds** selects the compounds of the
  chosen pairs, or of the chosen transformations when no pair is chosen, and **Copy
  Transformations** copies every listed transformation. Both are also on a right click, where
  Copy copies the table you clicked.
- The gear beside them holds **Transformations ▸ Only the current compound's**: the list then
  shows only the transformations of the table's current row and follows it as you move through
  the table. It is saved with the document.
- The pane can be renamed, and keeps the name with the document. Reopening a document puts the
  pane back in place, with its buttons, while the pairs are found again.

### Scaffold Tree

Analyze ▸ SAR ▸ Scaffold Tree… shows which ring systems a set holds and how they nest, as the
scaffold tree of Schuffenhauer et al. (*J. Chem. Inf. Model.* 2007), the view Scaffold Hunter
draws.

- **How it is built.**
  - Each compound's Bemis–Murcko scaffold (its rings and the linkers between them, with
    their exocyclic and exolinker double bonds; stereo dropped) is pruned one ring at a time
    down to a single ring. The scaffolds and the pruned ones they lead to form the tree.
  - At each step the paper's prioritization rules choose which ring goes. Three-membered
    heterocycles go first (an epoxide fused to a ring leaves its alkene), and macrocycles of
    12 or more atoms stay as long as smaller rings can go. Next come fewer linker bonds, then
    bridged and spiro systems kept, then rings of 3, 5 or 6 atoms removed first. An aromatic
    system must not be left non-aromatic. Rings with the fewest heteroatoms go first (N kept
    before O before S), then the smallest rings, then aromatic rings before non-aromatic
    ones. The last tie-break is the parent whose SMILES sorts first. Hover a scaffold to
    see which rule decided the ring it loses on the way to its parent.
  - A fused ring that goes leaves its shared bond behind as it was: removing the benzene of
    a tetrahydroisoquinoline gives a tetrahydropyridine with one double bond.
  - A scaffold no ring can be removed from without breaking it apart stays at the top with
    several rings (adamantane, for one). Compounds with no ring, and blank or unreadable
    structures, are left out.
  - The rules follow ScaffoldGraph's implementation of the paper (Scott et al.,
    *Bioinformatics* 2020). On 2,612 scaffolds of approved drugs, 98.8% of the parent
    choices are the same. The rest are rings chemsuite can remove and ScaffoldGraph cannot,
    such as a ring fused at an aromatic bridgehead nitrogen. The aromatic-system rule is
    chemsuite's own reading of the paper, since ScaffoldGraph leaves it out.
  - Building takes about 25 seconds for 10,000 compounds.
- **The panel.**
  - Each row is a scaffold, drawn. **Compounds** counts every compound whose scaffold is this
    one or built on it (the whole branch); **Rings** is its ring count. Children are listed
    largest branch first; click a column header to sort.
  - **Show** summarizes a number column over each branch (**Mean**, **Median**, **Maximum** or
    **Minimum**), tinted from red (worst) to green (best); **Higher is better** sets which
    way. An activity column is chosen when the table has one.
  - **Min. compounds** hides branches with fewer compounds.
  - Clicking a scaffold selects its branch's compounds in the table.
  - The panel is saved with the document and rebuilt when it opens, with its settings and
    the scaffolds that were expanded.

---

### Auto QSAR

Analyze ▸ QSAR ▸ Auto QSAR… fits the best model it can for one column of measured values, and
chooses the features, the model and its settings itself. Give it the **Target** — the property
or activity to predict — and it does the rest.

- **Rows.** The compounds the model learns from. Rows with no value in the target column, or
  whose structure cannot be read, are left out; the dialog says so before you start if too few
  are left. **20 is the fewest** a model can be judged on.
- **Target.** A number to predict, or a column of labels to assign. **Predict** shows which it
  detected; change it to treat a numeric code (1, 2, 3) as classes rather than as a quantity.
- **Effort.** How many models to try.

  | | What it does |
  |---|---|
  | Quick | A few settings for each of the four cheapest model kinds. Use it to see whether the data supports a model at all. |
  | Standard | Every model kind, two dozen settings each. The default. |
  | Thorough | Eighty settings each, for the last fraction of accuracy once the data is worth it. |

- **Test on.** How the held-out compounds are chosen, which decides what the reported score
  means.

  | | What question it answers |
  |---|---|
  | Scaffolds | Can it predict a chemical series it has never seen? Whole Murcko scaffolds are held out together. The default, and the honest one. |
  | Clusters | The same question with Butina clusters instead of scaffolds, for sets where the scaffolds are all alike. |
  | Random | Can it predict a compound much like ones it has seen? Flattering, and the right choice only when the new compounds really will be close analogs. |
  | A column | Train on the early rows and test on the later ones, ordered by a column you choose — a date, a batch number. What the model will actually be asked to do. |

More Options holds the pool and the arithmetic:

- **Features from.** Descriptors, fingerprints (Morgan counts) and the table's own numeric
  columns. The target, and any column named after it, are never offered to the model.
- **Confidence** is how often the interval, or the set of classes, should contain the truth.
  It is *checked* on held-out compounds, not assumed.
- **Most features** caps what the model may end up using. A model on twenty features is one a
  chemist can argue with.
- **Seed.** The same seed, rows and settings give the same model. Change it to see how much
  the answer depends on where the folds fell.

#### What the columns mean

The columns a fit writes are **out of fold**: every number comes from a model fitted without
that row. The prediction beside a compound is therefore not what the finished model thinks of
a compound it learned from — it is what it would have said had it never seen it. That is the
only honest thing to put in the table, and it is why these numbers differ from
[Apply Model](#apply-model) run on the same rows.

| Column | What it holds |
|---|---|
| `<target> Predicted` | The prediction. For classes, the chosen label. |
| `<target> Confidence` | Classes only: the score for the label it chose. |
| `<target> Low`, `<target> High` | The ends of the interval, at the confidence asked for. |
| `<target> Possible` | Classes only: every label the model cannot rule out. Blank means it cannot place the compound at all at this confidence — a useful warning. |
| `<target> Residual` | Measured minus predicted. For classes, `<target> Correct` is Yes or No. |
| `<target> Distance` | How far the compound sits from the training set. |
| `<target> In Domain` | No when that distance is past the 95th percentile of the training set's own distances: the model is extrapolating, and its interval should not be trusted. |
| `<target> Fold` | Which held-out fold produced the row's numbers. |

#### The QSAR Models panel

A fit opens it, and Analyze ▸ QSAR ▸ QSAR Models reopens it. Models belong to the **document**:
they are saved with it and are there when you open it again.

| Tab | What it shows |
|---|---|
| Scores | Every metric, measured out of fold. R², Q², RMSE, MAE and Spearman for a number; ROC-AUC, PR-AUC, MCC, balanced accuracy and calibration error for classes. |
| Leaderboard | What else was tried and what it scored. A narrow win means the choice of model hardly matters and the features are doing the work. |
| Features | The features the model ended up using, and where each came from. |
| History | One line per fit or refit: the date, what was done, how many compounds, and the score. |

**Plot** opens Observed vs Predicted on a number model's out-of-fold predictions (its target on
X, **… Predicted** on Y), colored by its applicability domain (section 9, Plots).

**Save Model…** writes a `.csqm` file — arrays and text, never code — to use in another
document or send to a colleague. **A model file carries the compounds it was trained on**,
both their keys and their measured values, because that is what makes it refinable. Do not
pass one outside the project if the data is confidential.

**Export for Python…** writes the fitted scikit-learn object as a `.joblib` pickle for a
notebook, beside a manifest naming the versions it needs, the feature list, and a short script
showing how to build those features. It is offered for a model fitted in the current session,
since a reopened model is arrays rather than a scikit-learn object. chemsuite **never reads a
pickle back**: loading one runs whatever code it contains, so Apply Model… accepts `.csqm`
only.

### Apply Model

Analyze ▸ QSAR ▸ Apply Model… predicts with a model this document already holds, or with a
`.csqm` file (**Open…**). It writes the prediction, the interval and the domain columns for the
rows you choose, skips any whose structure cannot be read, and says how many came out outside
the model's domain.

The features are rebuilt from the model's own recipe, so the document needs a structure column
but nothing else prepared in advance.

### Refine Model

Analyze ▸ QSAR ▸ Refine Model… fits a model again once more data has been measured. The recipe is
kept — the same target, features and split — so the model's history stays comparable; only the
rows and the **Effort** change.

Compounds are matched by InChIKey. A row the model was already trained on **replaces** its old
value, a new compound is **added**, and a compound the model remembers that is no longer in the
table cannot be refitted, so it is left out and the count is recorded in the History tab.

Refining is a genuine refit, not a nudge: the fill values, the chosen features, the settings
and the calibration are all learned again from the larger set, and the new score is measured
the same way the first one was. **Replace the old model** is on by default; turn it off to keep
both and compare their scores before dropping one.


## 15. Chemical space

### Dimensionality Reduction

Plot ▸ Dimensionality Reduction ▸ **PCA…**, **UMAP…**, **t-SNE…** or **PaCMAP…** places
compounds on a 2D or 3D map by fingerprints, number columns, or both. Each dialog opens with
the settings it last ran with; **Defaults** sets every setting back.

**Input**

- **Fingerprint** (or **None**) and any ticked **Columns**: a fingerprint alone maps by its
  bits, columns alone by their scaled values, and a fingerprint with ticked columns uses the
  two together, for rows that have all of them (the fingerprints are reduced to their principal
  components, both blocks are brought to the same spread and weighted, and distances are
  Euclidean).
- **Rows**: the rows to map.
- **Fit on** (not t-SNE): **All rows**, **Shown rows**, **Selected rows** or a **List**. The map
  is made from those rows, and the other rows are then placed onto it, so you can fit on a
  reference set and see where new compounds fall in its space. The status bar says how many
  rows it was fitted on. Fit on at least 5 of the rows mapped.

**Method** and **More Options** (folded). The fingerprint and column settings are in More
Options for every method:

| Setting | What it does |
|---|---|
| **Fingerprint size** | 512, 1,024, 2,048 (the default) or 4,096 bits, for Morgan, FCFP, RDKit, atom-pair and torsion fingerprints |
| **Radius** | 1 to 4 bonds, for Morgan and FCFP (each starts from its own: 2 for ECFP4 and FCFP4, 3 for ECFP6) |
| **Counts** | How often each feature occurs, not only whether it does. Counts are compared by Euclidean-type distances, so bit distances (Jaccard and the like) are then not available |
| **Fingerprint weight** | With a fingerprint and columns: the fingerprints' share, 0 to 100% (default 50%); the columns get the rest |
| **Column scaling** | **Z-score** (the default: mean 0, standard deviation 1), **Min-max** (0 to 1), **Robust** (median 0, interquartile range 1, so outliers weigh less) or **None** |

| Method | Method section | More Options |
|---|---|---|
| PCA | **Dimensions**, **Components**: PC1 and PC2 (the default), PC1 and PC3, PC2 and PC3, or PC3 and PC4 | **Write components** (Plotted only, or 3 to 20: writes PC1 to PCn as columns), **Loadings** (number columns without a fingerprint: opens a PCA Loadings panel of each column's weight on each component) |
| UMAP | **Dimensions**, **Neighbors**, **Min. distance**, **Guide by** (None or a column), **Groups** (number guide, default 5), **Guide weight** (default 0.5) | **Distance** (Jaccard, the default, Dice, Rogers-Tanimoto, Hamming, Euclidean, Manhattan, Cosine, Correlation), **Spread**, **Epochs**, **Fit on up to** (default 50,000), **Start from** (Spectral, the default, PCA, Random), **densMAP**, **Density weight** (default 2), **Local connectivity**, **Repulsion**, **Negative samples**, **Learning rate**, **Seed** |
| t-SNE | **Dimensions**, **Perplexity** | **Learning rate** (Automatic or a number), **Iterations**, **Exaggeration**, **PCA dimensions** (default Off), **Distance** (Euclidean, Cosine, Manhattan, Chebyshev; for columns, counts or PCA dimensions), **Algorithm** (Exact, or Barnes-Hut when unticked), **Angle** (Barnes-Hut), **Start from** (Random, the default, or PCA), **Seed** |
| PaCMAP | **Dimensions**, **Neighbors** (default 10), **Variant** (PaCMAP or LocalMAP) | **Mid-near pairs** (default 0.5), **Further pairs** (default 2), **Distance** (Jaccard, the default, Hamming, Euclidean, Manhattan, Angular), **PCA dimensions** (default Off), **Local distance limit** (LocalMAP, default 10), **Learning rate**, **Iterations** (the three phases, 100, 100 and 250), **Start from** (PCA, the default, or Random), **Seed** |

**Output**

- **Color by** (the activity column when there is one, or None) and **Size by** (None or a
  number column): what the plot shows.
- **Plot**: untick **Open a plot** to only write the map's columns.

Notes:

- **Jaccard** (Tanimoto), **Dice**, **Rogers-Tanimoto** and **Hamming** compare fingerprint
  bits, so they need a fingerprint alone, with no columns ticked and **Counts** off (and, for
  PaCMAP, **PCA dimensions** Off). When they don't apply the distance switches to Euclidean,
  and back once they do. PaCMAP cannot place rows by a bit distance, so with **Fit on** choose
  another distance.
- **PCA dimensions** is Off by default, so t-SNE and PaCMAP map the features themselves.
  Setting a number first reduces the features to that many principal components, which is
  faster on large sets (bit distances are then not available).
- **Guide by** makes UMAP supervised: compounds with the same value of the column are pulled
  together. A text column's values are the groups; a number column is cut into **Groups** of
  about equal size. Rows without a value are placed by their features alone. **Guide weight**
  runs from 0 (the features alone shape the map) to 1 (the guide column does).
- **densMAP** keeps how dense each region is: tight groups stay small and loose ones spread
  out. It cannot place rows, so it needs **Fit on** set to all rows and at most **Fit on up
  to** rows.
- **LocalMAP** (Wang et al., 2025) sharpens PaCMAP's local groups by letting go of neighbor
  pairs that end up farther apart on the map than the **Local distance limit**.
- **Exact** t-SNE measures every pair and takes at most 5,000 rows; Barnes-Hut approximates far
  points, more accurately and more slowly at a lower **Angle**.
- **Min. distance** must not be larger than **Spread**.
- **Seed**: the same seed gives the same map every run (UMAP then runs on one processor core).
  Set it to **Random** for a faster map that differs each time.
- PCA's note in the status bar gives the share of the variance on each chosen component. With
  **Write components** the columns are named "PC1", "PC2", … and the plot uses the chosen
  pair. The PCA Loadings panel is saved with the document.
- **PaCMAP** (Wang et al., 2021) balances neighbor, mid-near and further pairs, so it keeps
  local groups like UMAP while distances between groups mean more. With Jaccard or Hamming its
  neighbors are found exactly on the fingerprint bits, which takes longer on very large sets
  than a few PCA dimensions do.
- t-SNE on very large sets (over 50,000 rows) can take many minutes; UMAP and PaCMAP are
  quicker there.
- The map is written to new columns named after the method: "UMAP 1", "UMAP 2" (and
  "UMAP 3" in 3D). A map never replaces a column: the next UMAP map writes "UMAP 1 (1)",
  "UMAP 2 (1)", the one after "(2)", and so on. Rename them in the table if you like.
- A map needs at least 3 rows.
- The job shows as "Calculating UMAP…" (or PCA / t-SNE / PaCMAP) in the status bar until
  the plot opens. UMAP, t-SNE and PaCMAP run in a separate process, so the window stays
  responsive on large sets.

### Self-Organizing Map

Plot ▸ Dimensionality Reduction ▸ Self-Organizing Map… trains a grid of cells. Similar
compounds land in the same or neighboring cells. Like the maps, it opens with the settings it
last ran with, and **Defaults** sets them back.

- **Input.** Compare by a fingerprint or by number columns; **Rows**; **Fit on** trains the map
  on those rows only and then places every row in its closest cell.
- **Grid.** Set rows × columns, or tick **Automatic** to let the size follow the number of
  compounds; **Cells** are **Square** or **Hexagonal** (six neighbors at the same distance, so
  groups spread more evenly); **Training passes** sets how long it trains.
- **More Options** (folded): the fingerprint settings above, **Neighborhood** (**Gaussian**, whose
  pull fades with distance, or **Bubble**, which pulls every cell within the radius alike),
  **Start radius** (Automatic: half the grid) and **End radius** (default 0.7) in cells,
  **Start from** (**PCA plane**, the default, or **Random compounds**), **Wrap edges** (the grid
  joins opposite edges like a torus, so nothing crowds into the corners) and **Seed**.
- **Output.** Each compound's cell is written to the "SOM Row" and "SOM Column" columns. A
  panel draws the grid as squares or hexagons, colored by the count or by any number column,
  with **Higher is better** for activity. Click a cell to select its compounds; hover over it
  for its count and value.

### Generative Topographic Map

Plot ▸ Dimensionality Reduction ▸ Generative Topographic Map… fits a smooth, square sheet of
nodes to the compounds (Bishop, Svensén and Williams, *Neural Comput.* 1998, 10, 215; used for
"chemography" by Gaspar et al., *J. Chem. Inf. Model.* 2015, 55, 84). Unlike the
Self-Organizing Map, each compound is spread over the nodes it fits, not put in one cell. That
gives smooth landscapes of a column over the map, and a measure of how well each compound fits
the map. The dialog opens with the settings it last ran with.

- **Input.** Compare by a fingerprint or by number columns, as for the maps above (reduced to
  at most 50 principal components); **Rows**; **Fit on** trains the map on those rows only
  and then places every row on it.
- **Method.** **Nodes** per side: tick **Automatic** for 10 below 300 compounds, 16 below
  3,000 and 25 above. **Basis functions** per side set how freely the sheet can bend (fewer is
  smoother; Automatic uses a quarter of the nodes, at least 3). **Iterations** is the most
  training passes (100); training stops sooner once the fit stops improving.
- **More Options** (folded): the fingerprint settings, **Basis width** (1.0, in spacings
  between basis functions; wider is smoother) and **Regularization** (0.1; higher keeps the
  sheet from folding into the data).
- **Output.** Three columns: "GTM X" and "GTM Y", each compound's place on the map (−1 to 1),
  and "GTM Log-likelihood", how well the map explains the compound, per dimension. A low
  value means the compound lies outside the space the map was trained on, which makes it a
  check for compounds placed with **Fit on**. The map itself is kept in the document, saved
  with it, and Undo removes it with the columns. A GTM Landscape plot opens on it.

**The GTM Landscape plot** (a plot kind; choose it from **Plot:** in the plot's settings once
a map exists) draws the map as a colored image, with each compound a point at its place.

- **Map.** Which trained map to draw, when the document has more than one (the newest is chosen).
- **Landscape.** **Density** shades where the compounds sit. A number column shows its
  mean over the compounds each node holds, weighted by how much of each compound the node
  holds (the training opens on an activity column when one is found). A text column shows the
  value most of each node's compounds have; mixed nodes are paler. Nodes with few compounds
  fade out, and empty ones are not drawn. **Colors** sets the color map; the landscape always
  spans its own range.
- **Color** and **Size** color and size the points as on a scatter plot. Click, box or lasso
  points to select their rows; hover over one for its values and log-likelihood.

---

## 16. Settings

The **Settings** menu (at the bottom of Edit) opens the Settings window at one of its pages:
**General…**, **Theme…** (Ctrl+,), **Hotkeys…** or **External…**; **Status Bar** follows them. The
pages are listed at the left of the window.
Changes preview immediately in every window. **OK** keeps the changes on
every page, **Cancel** puts everything back, and **Reset** returns the page showing to its
defaults. Below them in the menu is what used
to be the Help menu: **User Guide**, **Log Folder** and **About**.

| Page | Contents |
|---|---|
| Theme | Theme: Automatic (chemsuite's own look, light or dark as your computer is set, following it when it changes), Light and Dark (the same look, fixed), System (your computer's own buttons and fields, in its light or dark mode), Groovy (a random colorful palette) or a custom theme. Switching repaints every open window and panel in the new colors. Also the application and table fonts, text alignment and structure row height. |
| Hotkeys | Change any command's shortcut. |
| External | Paths to the optional programs this window runs, each with a **Test** button. In the table: AiZynthFinder (its Python and config), [REINVENT](#generate-molecules) (its Python, or one inside WSL, and its priors folder) and, on Windows, the WSL that runs it. In the Protein Viewer (its own **Settings** menu): [OpenMM](#setting-up-openmm) (its Python, or on Windows a Python inside WSL), [gnina](#setting-up-gnina) (its binary and its libraries folder, except on macOS, where it has no build) and, on Windows, WSL. Tools that need a missing program are grayed out, and their tooltip says why. |
| General | Whether to show the status bar, processor cores to use (0 = automatic: one per physical core but one, and fewer when the computer is short of memory, so the window and other programs stay responsive; a change applies the next time the workers start), 3D graphics (Automatic, Software on Windows and Linux, or Off; takes effect after a restart), recent files to keep, and whether a long job that finishes in the background posts a desktop notification. Background workers run at below-normal priority with one thread each. They close a minute after the last job ends, giving their memory back (the next job starts them again), and when chemsuite closes, even after a crash. |

Your IT department can fix some settings for everyone. Those are shown grayed out with a
padlock.

---

## 17. The log and reporting problems

- The **Messages** tab of the Log window (**Log**, at the right end of the menu bar; Window ▸
  Log on macOS) shows the session's log. The Protein Viewer and extractor each have a Log of their own. **Clear** empties it. Filter it by level and text. A job's messages
  (Show Messages on the Jobs tab) show with the job's name above the list; click it to show
  every message again. Double-click a message from a job to find the job on the Jobs tab.
- **Edit ▸ Settings ▸ Log Folder** opens the folder of log files to attach to a bug report. If
  chemsuite ever closes by itself, `crash.log` there says where it was at that moment. The Protein
  Viewer has its own files, `chemsuite-viewer.log` and `crash-viewer.log`; a second copy of either program open at the same
  time adds a number (`chemsuite-viewer-2.log`).
- **Edit ▸ Settings ▸ User Guide** opens this guide; **About** (in the chemsuite menu on macOS)
  shows the version and license.
- If chemsuite hits an unexpected error, it shows a report you can copy. The details are also
  written to the log.

---

## 18. Keyboard shortcuts

You can change any of these in Edit ▸ Settings ▸ Hotkeys.

| Action | Shortcut |
|---|---|
| New / Open / Save / Save As | Ctrl+N / Ctrl+O / Ctrl+S / Ctrl+Shift+S |
| Close (clear the document) | Ctrl+F4 |
| Undo / Redo | Ctrl+Z / Ctrl+Y |
| Copy / Paste | Ctrl+C / Ctrl+V |
| Search Rows | Ctrl+F |
| Find and Replace | Ctrl+H |
| Structure Search | Ctrl+Shift+M |
| Select All / Invert / Clear Selection | Ctrl+A / Ctrl+I / Ctrl+Shift+A |
| Delete Selection | Ctrl+Backspace |
| Add Selected to List | Ctrl+L |
| Calculate Descriptors | Ctrl+Shift+D |
| Scatter plot | Ctrl+Shift+P |
| Filters | Ctrl+Shift+F |
| Browser | Ctrl+Shift+B |
| Edit ▸ Settings ▸ Theme | Ctrl+, |
| Larger / Smaller Structures / Reset Structure Size | Ctrl+= / Ctrl+- / Ctrl+0 |

---

## 19. Extractor

Extractor is a program of its own for journal articles and US patents, started with the command
`chemsuite-extractor` (`chemsuite-extractor article.pdf` opens that file). It finds and reads the
structures in a document, with their compound numbers and the data in its tables, and puts scaffolds
and their R-groups together. You check and correct them, then export them or open them in the table.

- **File ▸ Open…** (Ctrl+O), or the button in the empty window, opens an article's PDF, a patent's
  zip as the USPTO publishes it, or an extraction saved before (`.csxt`). You can also drop a file on
  the window. A window holds one article or patent, so opening another takes its place; if jobs are
  running, it asks before stopping them. A file of another kind is refused, and the foot of the
  window says why.
- **File ▸ Open Recent ▸** lists the files last opened or saved here, apart from the other
  programs' lists.
- **File ▸ Save** (Ctrl+S) and **Save As…** (Ctrl+Shift+S) write a `.csxt` file. It holds the article
  or patent itself, the structures found in it and your review of them, so it opens without the
  original and as you left it. A file is open
  in one window at a time. Closing, or opening something else, asks about unsaved work.
- **Extract ▸ Find Structures** (Ctrl+Return), or the button under the document's name, searches
  every page of an article for drawings of molecules, reads the tables and the numbers by the
  drawings, then reads each drawing; in a patent it takes the
  drawings in its text. An article of ten pages takes two to three minutes; a patent
  with hundreds of drawings can take half an hour or more. **A drawing can be misread**, so each
  structure is there for you to check (see below). An open end marked by
  a wavy or dashed line becomes an attachment point (`*`). Stop the job in the Log and what it has
  is kept; Find Structures then goes on from there, and what you have reviewed stays reviewed.
- The first time, Find Structures asks to download the recognition models (695 MB), which are kept
  in chemsuite's cache folder. **Extract ▸ Install Models from Folder…** takes them from a folder
  instead, for a computer without the network. Nothing in your document is sent anywhere.
- **File ▸ New** (Ctrl+N) empties the window.

### Checking the structures

The window has three parts: the page with a box on each structure (blue: not reviewed yet, green:
accepted, red: rejected), the list of structures, and the current one, with its picture from the
document above the structure it was read as. Click a box or a line of the list to make it the current
one. Ctrl+scroll zooms the page and double-click fits its width again.

- **Accept** (A in the list, Ctrl+Shift+Return anywhere) keeps the structure as it is drawn, and
  **Reject** (R, Ctrl+Shift+Backspace) leaves it out. Both go on to the next one that is not
  reviewed. Nothing is accepted for you, and only a molecule can be accepted. Press the button that is
  down again, or **Review ▸ Clear Review** (Ctrl+Shift+U), to take it back. Select several in the list to
  reject them together; they are accepted one at a time.
- **To correct a structure**, edit it where it is drawn: it is the table's sketcher, with the same tools
  and keys. **Review ▸ Edit Structure** (E, Ctrl+E) goes there from the list. A structure you change
  after accepting it has to be accepted again.
- **Next Structure** and **Previous Structure** (Ctrl+Down, Ctrl+Up) go through the list.
- **Edit ▸ Undo** (Ctrl+Z) and **Redo** take back every step, reviews and corrections alike, and show
  the structure they are about.
- **⚠ says why to look**, the worst first:
  - **Attachment point**: an open end was marked. Check that the `*` is on the right atom.
  - **Unlike the patent’s file**: a patent's drawings come with the ChemDraw files they were made from,
    and this one's says something else, stereochemistry and R-group numbers aside. The file's structure
    is shown beside the picture, and **Use Patent’s** takes it. Either can be wrong.
  - **Not a molecule**: atoms with impossible bonds, circled in the drawing.
  - **Several molecules**: there is more than one, often a piece that was misread.
  - **Low confidence**: about half of these are wrong. Without this mark, about one in eleven still is.
  - **Perhaps not a structure**: a logo, a curve or a picture of a protein. Look, then reject it.
- **The boxes over the list** choose which to show (**All**, **Unreviewed**, **Flagged**, **Accepted**,
  **Rejected**, or **No Compound**: those without a number, rejected ones aside) and in which order (**Document Order**, or **Worst First**).

### Compound numbers and data

Beside the picture of the current structure are its **Compound** and what the document's tables say of
that compound, one line for each column of each table.

- **The number is a suggestion.** It comes from the row of the table the structure stands in, or else
  from what is printed under the drawing; in a patent, also from the heading over it, such as
  "Preparation of Compound 32". Numbers that a patent's scheme gives only within itself are left out.
  A drawing under an R, or with an attachment point, is listed as a part instead ("R³ of 14").
- **To link a structure to another compound**, type its number in **Compound** and press Enter; the
  values follow. Emptied, it is no compound. Capitals, spaces and hyphens make no difference.
- **Click a value** to see where it is printed in an article. A patent's tables have no place on a
  drawing, so nothing is shown for them; hold the mouse over a value for its table's title.
- **Double-click a value** to correct it. Values keep their `>`, `<`, `±` and units as they are
  printed. **⚠** marks one read from a picture with low confidence; compare it with the page.
- Click the structure in the list to go back to it on the page. Undo takes back links and corrections
  too, and both are saved.
- Tables of compounds are read when a column is headed Compound, Example, Entry or the like, or when
  the compounds stand along the top. A table that lists one compound's properties is not read, nor is
  one of cell lines or conditions. A letter O alone in a cell can be read as 0.

### Joined compounds

Many tables draw a scaffold once and give each compound by its R, X or fragment columns. Extractor
puts these together: **Joined**, the tab beside **Structures**, lists a whole structure for each such
row, with how many there are. The tabs are there only when a document has such a table.

Some articles do this in a figure instead of a table: the scaffold is drawn once at the top, the
part that varies is drawn under it for each compound with that compound's number beneath it, and
the data is in an ordinary table of the same page. These are joined too, and take their values from
that table. Each one says **Put together from the scaffold and the part drawn by its number**, so
you always know a structure was read this way rather than drawn whole. A page is read like this
only when one drawing and no other can be the scaffold: where two could be, or where the scaffold
has more than one open position, nothing is joined, since the wrong scaffold would not fail but
build a whole wrong molecule.

- The current compound shows its scaffold's picture, what stands at each **Position**, its data, and the
  whole structure. Click a position to see where it is printed.
- **A joined compound is corrected in what it is made of.** Double-click a text to correct it, or a
  drawn part (listed by its state, such as Unreviewed) to go to its drawing; **Edit Structure** (E)
  goes to the first drawing not accepted yet. Every compound made of it follows.
- **Accept** and **Reject** work as for structures. A compound can be accepted only once its scaffold and
  drawn parts are, and it has to be accepted again when one of them, or a text, changes what it is.
- **Groups given as text** can be abbreviations and formulas (Me, CF3, CH2OMe, CONHMe), names
  (2-methylpropyl, cyclopropylmethyl), substituted phenyls (4-F-Ph, 3,4-dichlorophenyl), what stands in
  a ring for an X (CH2, O, N-Me), and a chain over two columns that closes a ring (—CH2—CH2—). A 0 for
  an X is taken as O.
- **What is not clear is not joined**, and the line says why: a text that is not understood or could mean
  two things (C3H7), a position the row leaves empty, a drawn part without an open end, several scaffolds
  that fit, or a column (n) that repeats a part of the scaffold.
- **An R number that was misread** is put right when only one can be meant: a scaffold with R7 and R2 over
  a table with R1 and R2. **The scaffold's R7 was taken for R1** then says so on every row, until the
  scaffold is corrected.
- **⚠ says what to look at**: **The table says (2S,6S)** is an isomer named in words, which is not worked
  into the structure; **The same structure as 25** often means two isomers or a misread part; a text
  can also have been **read with low confidence**, and a drawn part **may have a carbon too many at its
  open end**, where the wavy line was read as a bond. A wrong part is not always marked, so compare
  every part, and the wedges of the scaffold, with the picture: a wedge that was not read is missing
  from every compound.
- **The box over the list** shows **All**, **Unreviewed**, **Flagged**, **Not Joined**, **Accepted** or
  **Rejected**.

### Exporting compounds

- **File ▸ Export…** (Ctrl+Shift+E) writes the compounds to an **SD File**, **CSV** or **Excel**
  workbook. An SD file keeps each structure as it is drawn, and lays out the joined ones; CSV and
  Excel have SMILES.
- **File ▸ Open in Table…** opens them in a new window of the table. They are a copy: what you
  change there does not come back, and the table is not saved until you save it.
- **Compounds**: **Accepted**, or **Not Rejected**, which adds those you have not reviewed. Many of
  those can be misread, and the **Review** column says which they are.
- **One row is one whole compound**, drawn or joined. Scaffolds, R-groups, other drawings with an open
  end (`*`) and what is not a molecule are left out. A compound found several times, with the same
  number and structure, is one row that lists its pages.
- **The columns** are the compound's number; its values from the document's tables, with your
  corrections, as they are printed (`>10`, `5 ± 1`); **Document**; **Page** (**Place** for a patent,
  whose drawings and tables are counted separately); **Origin** (Drawn or Joined); **Review**; and
  **Notes**.
- Where two tables have a column with the same heading, each keeps its own, with its table's name:
  **IC50 (nM) (Table 1)**. They need not be the same measurement. The parts of one table share theirs,
  and two values for one compound there are both given ("5; 6").
- **Notes** has what to be careful of: values read with low confidence that you have not corrected,
  another structure with the same number, an isomer that the table names in words, and why an
  unreviewed structure is flagged.
- In Excel, a value that is only a number is a number, with its decimals as printed; everything else is
  text.

### Settings and Log

- **Settings** has the **General** and **Theme** pages, and **Log** shows this program's own jobs and
  messages (Window ▸ Log on macOS). Its log files are `chemsuite-extractor.log` and
  `crash-extractor.log`.
