# chemsuite roadmap after the Data menu (2026-11-05)

`PLAN.md` covered the rebuild of MolManager's core: the table, files, descriptors, plots,
conformers and the Data menu. This roadmap covers what comes next:

- the infrastructure MolManager has and chemsuite still lacks (job queue, process log);
- improvements to the tools chemsuite already has, starting with search;
- the rest of MolManager's features, ranked by value and install cost.

Decisions so far: QSAR, Auto QSAR and CoMSIA (phase 7d), skipped at first, came back on the
roadmap on 2026-11-17 (§6 Tier 1); QSAR and Auto QSAR are built, CoMSIA is not. Metabolite prediction (BioTransformer: rule-based
metabolite structures from an external Java tool) is dropped from the plan; **ML site-of-metabolism
prediction, a different thing, is in since 2026-11-17** (§7.0f), with CYP inhibition after it.
Groovy and custom themes stay. External
tools (Gnina, AiZynthFinder…) will be integrated, so their paths are already in
Settings. Settings… sits in the app menu on macOS and the Edit menu elsewhere. Tool dialogs close on OK
and their jobs run in the background (§2). A robust drawing sketcher that works with the table
was decided to be needed (§6, tier 2) and is built.

---

## 1. Where things stand

**All four gaps this roadmap opened with are closed** (re-checked against the code 2026-12-02):
background work (§2: two lanes and the Jobs panel), logging (§3: the Logbook and the Log
window), search (§4: structure, advanced and quick search with saved filter sets) and Settings
(`ui/shell/settings_dialog.py`, `settings_hub.py`, `custom_theme_dialog.py`, with the
custom-theme editor). What is left is in §5 (the tools' remaining polish), §6 (the MolManager
features still missing) and §7/§7a (the phased features).

This roadmap tracks work already decided on. [GAPS.md](GAPS.md) asks the separate question of
what a chemist arriving from a commercial suite would reach for and not find (surveyed
2026-12-02): dose-response curve fitting, report export, external data, hERG and clearance,
pocket detection and torsion strain, with what is deliberately out of scope written down.

---

## 2. Job queue and Processes panel

**Goal:** long jobs no longer block the window. You can queue several, keep working, watch
progress, and cancel or clear them.

**Status (2026-11-05): built.** Two lanes, job records, the status-bar indicator, the Jobs
window (View ▸ Jobs), non-blocking failure reports, dropped results for replaced documents,
the close prompt and keeping the computer awake. Saving still shows a short modal progress
dialog, because the close prompt needs to know whether it worked. Done 2026-11-07: removing
ended jobs one by one (or several) in the window, and a desktop notification when a long job
ends unseen (osascript on macOS, notify-send on Linux, a tray balloon on Windows; Settings ▸
General can turn it off).

**Design**
- **Two lanes in `JobRunner`.**
  - The **queue** runs one heavy job at a time, in order. Heavy jobs are those that use the
    process pool or can take minutes: conformers, descriptors on big tables, MMP, UMAP and
    t-SNE, clustering, and later docking.
  - The **interactive lane** runs quick jobs in parallel: opening a small file, parsing,
    one-off similarity.
  - Each tool says which lane it uses, with a default by expected size (as the existing
    "warn above N rows" checks already do).
- **Job records.** Each job has:
  - an id, title, document, lane and state (queued, running, done, failed, cancelled);
  - progress, and the queued, start and finish times;
  - a one-line result ("3,374 pairs") or the error with its traceback.
- **No more modal progress.** A tool's dialog closes when you press OK, and the job shows in:
  - the **status bar**: one line. At the far left is the current job as text ("Generating
    conformers… (120/500) · 3 queued", or "Calculating UMAP…" when it has no count), then the
    latest message. The row and selection counts sit at the far right. There is no progress
    bar. Click the job text to open the panel.
  - a **Jobs panel** (View ▸ Jobs). It lists running, queued and finished jobs with elapsed
    time. You can cancel a job, remove a queued one, move a queued job up or down, clear
    finished jobs, and copy an error.
  - Results apply when the job finishes. `apply_results` already skips rows deleted in the
    meantime. Each tool's existing checks still run before a job is queued.
- **Cancelling.** Jobs stop within about a tenth of a second: work handed to worker processes
  is polled for a cancel instead of waited on, and in-thread work runs in small chunks. While
  it stops, the status bar says "Cancelling …". Tools that write per-row results keep the
  rows they finished: a cancel writes those and says "partial results kept". This covers
  conformers, descriptors, medchem-space descriptors, similarity search, R-group
  decomposition (with a numbered core) and diverse picking (the picks made so far). It is the
  rule for every new tool. Whole-dataset results (clustering, UMAP/t-SNE/PCA, SOM,
  Free-Wilson, Hansch, matched pairs, activity cliffs) mean nothing until complete, so they
  are discarded.
- **Document safety.** Closing a document cancels its queued jobs and asks about running ones.
  Quitting with jobs running asks first. Saving waits for a running job that writes to the same
  table.
- **Long jobs.**
  - The computer stays awake while queued jobs run, as in MolManager: `caffeinate` on macOS,
    `SetThreadExecutionState` on Windows, and `systemd-inhibit` where it exists on Linux.
  - When a job longer than 30 s finishes in the background, the window shows a notification.
- **Tests:** ordering, cancelling running and queued jobs, document close, quit, failure
  reporting, and the interactive lane not waiting behind the queue.

## 3. Process log

**Goal:** every job, warning and error is visible in the app. Support can ask for one log file.

**Status (2026-11-05): built.** Logbook, Log window (View ▸ Log), rotating log file with
Help ▸ Show Log Folder, policy `log_level`, crash handler with Copy Details, and the audit log
(policy `audit_log`: `true` or a file path) for start-up, open, save and export. Network and
external-tool runs will write audit records when those features arrive.

**Design**
- **`core/logbook.py`** (no Qt): a thread-safe ring buffer of 10,000 entries fed by a `logging`
  handler, plus structured job events (queued, started, finished with duration and row counts,
  failed with traceback).
- **Log panel** (View ▸ Log):
  - filter by level and by text, with colour per level;
  - follow mode, Copy, and Save As…;
  - a click on a job's entry jumps to it in the Jobs panel.
- **Log file:** a rotating file in the user's log folder (5 × 2 MB), with a Help ▸ Show Log
  Folder command. IT can set its level through the policy file.
- **Crash handler:** uncaught exceptions on the GUI thread or in jobs are logged in full. The
  dialog shows a short message with "Copy Details" instead of a raw traceback.
- **Audit log** (from `PLAN.md` §2.5): file opens, saves and exports, network use, and external
  tool runs. It is written only when the policy enables it.

## 4. Search and filtering

**Goal:** find compounds by structure, and by more than one condition, in one place.

**Status (2026-11-05): structure search (item 1) built.** Edit ▸ Structure Search… (Ctrl+Shift+M)
and a structure card in the Filters panel (the default card for a structure column). It covers
substructure from SMILES, SMARTS or a drawing, exact match with or without stereo, and similarity
above a threshold. The dialog closes on Search and the job runs in the background. Matches can be shown
alone (as a filter card), selected, or added to a list. Substructure matches are highlighted in the
table (Edit ▸ Clear Structure Highlighting). Speed: pattern fingerprints are cached per column, and
the bench (`tests/apps/table/analysis/test_bench_structure_search.py`) measures 0.5–0.9 s over 200k rows
once they are cached. The first search of a column computes them (about 8 s at 200k rows). Not
yet: nothing (structure filters are saved with the other filters, see item 4).

**Status (2026-11-05): advanced search (item 2) built.** Edit ▸ Advanced Search… opens a panel
docked with Filters. Each condition picks a column or "any column", an operator that fits the column
(text, number or structure), and a value. Each row has Not and match-case options, and the rows
combine with all or any. Results can be shown alone (one table filter, ANDed with the Filters
panel), selected, or added to a list. Text and number conditions follow edits as you make them.
Structure conditions (substructure or exact) run as background searches and run again when the
structure column changes. The search, whether it is showing, and the last 10 searches are
saved with the document. Show All Rows clears it. Core: `chemsuite/apps/table/model/table/criteria.py`.

**Status (2026-11-05): filters (item 4) built.** Filter cards are saved with the document,
including their settings and on/off state, and the Filters panel opens on load when there are
any. Named filter sets (Filters ▸ Sets) save the current cards under a name and switch between
sets. Data ▸ Copy Shown Rows to New Document opens the shown rows, in view order, as a new
unsaved document. Like the other view state, changing filters does not mark the document
modified.

1. ✅ **Structure search** (Edit ▸ Structure Search…, and a card in the Filters panel):
   - **Modes:**
     - *substructure*, from SMILES or SMARTS, drawn or pasted;
     - *exact match*, ignoring or respecting stereochemistry;
     - *similarity* above a threshold, which reuses the fingerprint cache.
   - **Speed:** RDKit pattern fingerprints screen out non-matches first, and the remaining
     matches run on the process pool. The target is under 2 s for a substructure search over
     200k rows.
   - **Highlighting:** matched atoms are highlighted in the table's structure drawings.
     `render_png` already takes `highlight_atoms`.
   - **What happens to the matches:** show only them, select them, or add them to a list.
2. ✅ **Advanced search** (Edit ▸ Advanced Search…, a panel):
   - **Rows of criteria.** Each row is a column (or "any column"), an operator and a value.
     - Text operators: contains, equals, starts with, regex, is blank.
     - Number operators: =, ≠, <, >, between.
     - Structure: substructure.
   - Rows combine with "all" or "any", and each row can be negated.
   - The result can show only matches, select them, or add them to a list.
   - Searches are saved with the document and kept in a recent-searches list.
3. ✅ **Quick search bar** (done 2026-11-07):
   - field syntax such as `ID:CPD-12`, `pIC50>7` or `"exact phrase"`;
   - a history dropdown, and a count of matches as you type.
4. ✅ **Filters** (all four done, see the status above): a substructure card, filters saved
   with the document, named filter sets, and Data ▸ Copy Shown Rows to New Document.
5. ✅ **Find and Replace** (done 2026-11-07): searching within the selection or within chosen
   columns, and replacing with regex groups.

## 5. Improving the other existing tools

- ✅ **Table** (done 2026-11-07)
  - Conditional cell colouring: colour by value or category, like MolManager's
    `column_color.py`.
  - Per-column number formats (fixed, thousands, scientific, significant figures, percent).
  - Frozen columns (the first columns, up to the one chosen).
  - Column statistics in the header tooltip.
- ✅ **Structures**
  - ✅ Align all drawings to a common core (MolManager's "Align to Substructure"), done
    2026-11-07.
  - ✅ Larger hover previews, done 2026-11-07.
  - ✅ "Copy as SMILES / image" (cell menu ▸ Copy As).
- **Plots** (checked against `apps/table/plots/spec.py` and `controls.py`, 2026-12-02)
  - ✅ Color-range controls (`color_range`, `size_range`, `point_sizes`, the color map and
    its reverse switch).
  - ✅ A density mode for 200k points (the **Density** kind, on `plotdata.data.density_grid`).
  - ✅ A radar plot for MPO profiles (the **Radar** kind, its axes in `spec.columns`).
  - Marker shapes, several Y columns and saved plot templates moved to §7.0j (plots to
    industry standard, 2026-12-10).
- ✅ **Desirability curves** (done 2026-12-03): the MPO dialog and the campaign's objective grid
  both draw the chosen row's curve under the grid (`apps/table/widgets/curve_view.py`), over a histogram
  of the values it scores, with the mean and the share above 0.5. Every point of the curve drags
  (the handle model is Qt-free, in `apps/table/analysis/mpo.py`). Three S-curve shapes came with it —
  `sigmoid`, `reversesigmoid` and `doublesigmoid`, with a `steepness` — parameterized so `low`
  and `high` keep the meaning they have for `maximize`; they are still computed in chemsuite, not
  handed to REINVENT (`docs/generate/phase2.md`).
- **Browser** (`apps/table/tools/browser/`, `apps/table/browser/panel.py`): it follows the table's current row, one
  compound at a time. Still to do: **sort options, a size slider, and pinning compounds to
  compare them side by side.**
- **SAR tools**
  - ✅ MMP neighborhood map and transform ledger (the Matched Pairs panel, `apps/table/sar/mmp.py`,
    `apps/table/sar/mmp_layout.py`, `apps/table/tools/sar/mmp_panel.py`).
  - ✅ An activity-cliff plot: Data ▸ SAR ▸ Activity Cliffs… draws DataWarrior's cliff map,
    and SALI has its SAS map (`apps/table/sar/sali.py`, `apps/table/sar/cliff_depiction.py`).
  - ✅ Free-Wilson proposals, added as rows ("Add Free-Wilson proposals",
    `apps/table/tools/sar/free_wilson_ui.py`); the design sheet MolManager's Design Studio implied is now
    the Design menu (§7.0i), so no separate sheet is planned.
- **Similarity and clustering:** Cluster… has Butina, k-means and hierarchical
  (`apps/table/analysis/clustering.py`), ✅ sphere exclusion, Jarvis-Patrick, DBSCAN and HDBSCAN
  (`apps/table/analysis/cluster_methods.py`), and ✅ scaffold clustering (`apps/table/analysis/scaffold_clusters.py`);
  Diverse Subset… picks by MaxMin (`apps/table/analysis/diversity.py`). Still to do: **a cluster
  browser** (representative compound plus members).

## 6. MolManager features not yet in chemsuite

Re-checked against the code 2026-12-02: most of Tier 1 and half of Tier 2 are built. Each row
says where it stands and, when it is built, where it lives.

**Tier 1: no new dependencies, high daily value**

| Feature | Notes |
|---|---|
| Calculator / formula columns | **Done.** Tools ▸ Calculator… (`apps/table/analysis/formula.py`, `apps/table/tools/utilities/calculator.py`): a safe expression language over columns, with math and chemistry functions, recomputed when its inputs change. |
| Potency standardization | **Done.** Tools ▸ Standardize Values… (`apps/table/tools/utilities/standardize_units.py`): IC50, Ki or EC50 in any units to pIC50 / pKi, with unit detection. |
| Structure preparation | **Done.** Chemistry ▸ Standardize… (`apps/table/analysis/standardize.py`, `apps/table/tools/standardize/`): metal disconnection, salt and solvent stripping to the largest organic fragment, neutralization, optional canonical tautomer (never one that loses drawn stereo), hydrogens. |
| Scaffolds | **Done.** Bemis–Murcko and generic scaffolds as columns (`apps/table/descriptors/scaffold.py`) and the scaffold tree (§7.0h, built 2026-11-25). |
| Decomposition and enumeration | **Done 2026-11-14:** Chemistry ▸ Decompose (R-Group Decomposition, Fragments by BRICS or RECAP, Central Ring) and Chemistry ▸ Enumerate (Reaction Products with 28 named templates, R-Groups on a Core, Recombine Fragments). **2026-11-15:** Prepare Reagents turns reagents into substituents (13 kinds, the leaving group replaced by an attachment point). |
| Documents | **Part done.** Notes is Tools ▸ Notepad (`apps/table/tools/notepad/`, a document part with fonts, colors and lists), and Data ▸ Copy Shown Rows to New Document sends the shown rows, in view order, to a new document. **Still to do: Duplicate Document** (the row menu's Duplicate copies rows, not the document). |
| Macros | **Done** ([MACRO_PLAN.md](MACRO_PLAN.md)). M0–M5, 2026-12-23: Data ▸ Macros records most tool dialogs of Chemistry and Analyze, column edits, sorting, filters, Delete Shown Rows, Append, Merge and Export, saves them, shares them as `.csmacro` files and runs them on another table, asking for columns it does not find; a ratchet holds that every new table dialog is recordable or listed with its reason. Manage Macros turns steps off, reorders, deletes and changes them. |
| Random utilities | **Done** for what is in the table: Tools ▸ Random ▸ Random Numbers… and Random Rows… (`apps/table/analysis/random_values.py`, `apps/table/tools/utilities/random_dialogs.py`). Random molecules from outside the table (ChEMBL, PubChem) belong to External data, Tier 2. |
| QSAR, Auto QSAR | **Done** (planned 2026-11-23 in [QSAR_PLAN.md](QSAR_PLAN.md), built as chemsuite's own engine, not a port of MolManager's `qsar_models.py` / `auto_qsar*.py`): `chemsuite/apps/table/qsar/` (`features`, `search`, `select`, `fit`, `zoo`, `conformal`, `neighbors`, `refine`, `splits`, `apply`, `export`) under Data ▸ QSAR ▸ Auto QSAR…, Apply Model…, Refine Model… and the QSAR Models panel (`apps/table/tools/qsar/`). Models are `.csqm` archives applied in numpy; the app never loads a pickle. |
| CoMSIA | **Not started.** MolManager's `comsia.py` (780 lines): 3D-QSAR fields on aligned conformers. Builds on Superpose for the alignment, and now on `chemsuite/apps/table/qsar` for the fit. |
| Sites of metabolism, CYP inhibition | **Sites of metabolism done 2026-11-18** (§7.0f, [SOM_PLAN.md](SOM_PLAN.md)): Chemistry ▸ Calculate ▸ Sites of Metabolism… on `chemsuite/apps/table/metabolism/` — a gradient boosting machine over 34 RDKit atom descriptors and a nine-wide isoform one-hot. **CYP inhibition is phase C and is next:** `scripts/cyp/{fetch,curate,benchmark}.py` exist, but nothing is in `chemsuite/apps/table/metabolism/` or the app yet. |
| Structural alerts | **Done 2026-11-25:** Chemistry ▸ Calculate ▸ Structural Alerts… matches RDKit's FilterCatalog sets (PAINS, Brenk, NIH, ZINC, Glaxo, Dundee, BMS, MLSMR, Inpharmatica, SureChEMBL, LINT) and writes a count and a names column per set (`apps/table/descriptors/alerts.py`, `apps/table/tools/alerts/`). |
| MMP neighborhood map and transform ledger | **Done 2026-11-18:** the Matched Pairs panel draws transformations and pairs with the change highlighted, and shows each transform with its count and mean activity change (`apps/table/sar/mmp.py`, `apps/table/sar/mmp_layout.py`, `apps/table/tools/sar/mmp_panel.py`). |

**Tier 2: external tools or network access (optional, controlled by policy)**

| Feature | Notes |
|---|---|
| Confab conformers | **Not started**, and no Open Babel code is in the tree. (CONFORGE is in: a Generator choice in Generate Conformers, from the optional `cdpkit` package.) |
| Superpose conformers | **Done 2026-11-16:** Chemistry ▸ 3D ▸ Superpose (`chemsuite/apps/table/superpose`) fits rows onto a row or a protein's ligand by MCS or a core, O3A, shape, shape + features (RDKit's `rdShapeAlign`) or field (our own Gaussian ESP overlap), keeps each row's best conformer and its scores, and the Browser shows the reference. Similarity Search carries the 3D methods beside the 2D ones (`apps/table/similarity/shape3d.py`). |
| 3D pharmacophore screen (the table side) | **Planned 2026-12-23 as H7–H11** ([PHARMACOPHORE_PLAN.md](PHARMACOPHORE_PLAN.md), "The screen: a pharmacophore applied to a table"): H7 (the engine becomes `chemsuite/chem/pharmacophore`, shared) and H9 (the table's rows, **Chemistry ▸ Similarity ▸ Pharmacophore ▸ 3D Screen…**) **done 2026-12-23**; H8 (the gates) measured the same day and **gates 2 and 3 are open with a measured gap** — ours agrees with CDPKit on 22–42% of its hits and enriches about half as hard ([h7-review.md](pharmacophore/h7-review.md)), which is the next piece of engine work. Then H10 (a library file) and H11 (the Browser draws it beside the pose, under Show Reference) **done 2026-12-23**. The engine, the store, the drawing, building and editing are done in the viewer (§7a 2, phases H0–H3); [PHARMACOPHORE_PLAN.md](PHARMACOPHORE_PLAN.md) names "the table and library screen" as **the next project**, deliberately outside H0–H6: screen the table or a library file by point alignment over each row's conformers, keeping the fit score and the aligned pose. The place has been waiting for it since 2026-12-21: **Chemistry ▸ Similarity ▸ Pharmacophore ▸**, which holds Gobbi 2D… beside it. H5 scores one ligand, a row's conformers or a docking run's poses inside the viewer; it is not the table screen. |
| External data: PubChem, ChEMBL, vendors, SureChEMBL patents, Open Reaction Database, SQL | **Not started.** Nothing in the tree talks to any of them. The SQL half has an approved plan — [DATABASE_PLAN.md](DATABASE_PLAN.md), File ▸ Import from Database, read-only DB-API 2.0, approved 2026-11-12 — and is the piece to build first. Network access stays off by default under policy; plain HTTPS REST calls, not MolManager's client libraries. |
| Retrosynthesis | **Done:** Chemistry ▸ Retrosynthesis… and the Routes panel on `chemsuite/apps/table/retro/` (`config`, `download`, `routes`, `runner`, `worker`), AiZynthFinder through its own interpreter with its path in Settings ([RETRO_PLAN.md](RETRO_PLAN.md)). |
| Sketcher | **Done** ([SKETCHER_PLAN.md](SKETCHER_PLAN.md)): `chemsuite/chem/sketch/` (layout, geometry, stereo, valence, abbreviations, templates, reactions, CTfile I/O) with `apps/table/sketcher/` and Tools ▸ Sketcher…, non-modal, editing a structure cell in place (a cell's Edit in Sketcher…), drawing a query for structure search, and adding compounds. Original code; Ketcher's rules as a cited reference only. |

**Tier 3: heavy add-ons (a separate optional install)**

| Feature | Notes |
|---|---|
| ~~hERG and metabolic clearance~~ | **Dropped from the project, 2026-12-21.** Built and shipped 2026-12-04 (`chemsuite/admet/`, Chemistry ▸ Calculate ▸ ADMET…), then removed at the user's decision: the package, its tool, its tests, its training scripts and `ADMET_PLAN.md` are gone from the repository and the two `.csqm` models no longer ship. The fitted models, the curation and training scripts and the plan are kept locally in `samples/admet/`, and everything is recoverable from git history. |
| ~~Permeability models~~ | **Dropped from the project, 2026-12-21**, with ADMET and for the same reason. Built and shipped 2026-11-25 (`chemsuite/permeability/`, Chemistry ▸ Calculate ▸ Permeability…); the package, its tool, its tests, its scripts and `PERMEABILITY_PLAN.md` are gone and the Caco-2 and MDCK models no longer ship. Kept locally in `samples/permeability/`. The Permeability endpoint kind went out of the Design ▸ Generate objective grid with it. |
| Protein viewer and editor, sequence alignment, docking, preparation, MD simulation | Phased in **§7a** below. Done: the viewer, editing's first pass, preparation (P0–P4, loops L0–L2), minimization (M0–M5a), alignment and MSA (A0–A6), docking's first pass, pharmacophores H0–H3, MD's engine (D0), runs in the app (D1), playing them (D2), restraints from a selection (D3), analyzing them (D4), checkpoints with the GPU per run (D5) and the measures a chemist picks (Trajectory Analysis T1, [MD_ANALYSIS_PLAN.md](MD_ANALYSIS_PLAN.md)). Still open: PLIF across poses, pocket detection and druggability, Gnina, covalent docking, the rest of editing, **the rest of MD (§7a 5, D6)** and **free energy (§7a 6)**. |

---

## 7. Proposed order

### 7.0 Done on Windows, owed a Mac check: graceful exit (added 2026-11-11, built 2026-11-15)

Closing the last document window shuts chemsuite down completely, whatever is in flight:
- **The prompt** counts every job the user started, from every window, and names the
  background tasks that stop with them; background work alone stops without asking
  (`ui/shell/quitting.py`). A window closed while others stay open asks only about its own
  document.
- **Windows:** once the last document window has closed, every other top-level window (Log,
  Sketcher, tool windows, error reports) closes and the event loop ends.
- **Work:** `JobRunner.shutdown` cancels every job, gives the threads 3 s in all, then ends the
  process pools' workers whatever they are doing (`parallel.stop_pool`: terminate, then kill)
  and every external program.
- **External programs** (Vina, the AiZynthFinder worker, the keep-awake helper) start through
  `core/jobs/children.start`: a process group of their own on macOS and Linux (SIGTERM, then
  SIGKILL), a kill-on-close Job Object on Windows, so whatever they start ends with them, even
  if chemsuite crashes. Programs chemsuite opens for the user (a browser, a file viewer) are
  left alone.
- **The last resort:** if a job's thread is stuck in a call that never looks at its cancel
  token, `main.run_app` logs a forced exit, writes the audit `exit` record and ends the process
  without waiting (saves are atomic, so nothing is half-written).

`tests/ui/shell/test_exit.py` starts a stuck job, a busy pool worker, an external program with
a child of its own, background work, the Log and a tool window, closes the last window and
checks that the app and every process it started are gone. It passes on Windows, and on
2026-11-19 a scripted run docked eight ligands with the bundled Vina (four `vina.exe` at once):
closing the window mid-run ended the app in 0.4 s with no Vina left, and killing the app
outright ended them too (the Job Object).

Still to do, on macOS only: run `tests/core/test_children.py`, `tests/core/test_parallel.py`
and `tests/ui/shell/test_exit.py` (the process-group path has not run yet); by hand, dock
several ligands, close the window mid-run and check Activity Monitor or `ps`; and check that
⌘Q from the application menu goes through the same prompt and shutdown.

### 7.0b Done (closed 2026-12-01): bioactive-quality conformers (added 2026-11-11)

Good drug-like conformers are essential to chemsuite: docking, 3D similarity, pharmacophores,
superposition and the protein work all start from them. Today Chemistry ▸ Generate
Conformers is RDKit's ETKDGv3 followed by MMFF94 (or UFF) optimisation
(`chemsuite/chem/conformers/etkdg.py`).

The goal is a generator that is **measurably better than that baseline at reproducing the
bioactive conformation**: the pose of a ligand crystallised in its protein.

- **Measure first.** Build a benchmark of protein-bound ligand structures from the PDB (a
  Platinum-style or PDBbind-style set with a licence that allows it). Score the best heavy-atom
  RMSD to the crystal pose at 10, 50, 100 and 300 conformers, the fraction of ligands within
  1.0 Å and 2.0 Å, ensemble size and time per molecule. ETKDGv3 + MMFF is the number to beat.
  The benchmark runs as its own `-m bench` set, not in the regular suite.
- **Then improve.** Candidate steps, each kept only if it improves the benchmark:
  - more and better-diversified ETKDG embeddings;
  - macrocycle-aware settings;
  - correct protonation and tautomer states;
  - torsion-library (CSD-derived) knowledge;
  - energy windows and RMSD pruning tuned for coverage rather than minimum energy;
  - solvent-aware or implicit-solvent minimisation instead of gas-phase MMFF, which collapses
    polar ligands;
  - an optional ML or semi-empirical rescoring add-on (e.g. xtb) if it pays for its install
    size.

  Compare against open generators (CONFORGE, OMEGA-like settings) where licences allow.
- **Status (2026-11-14):** CONFORGE is wired in as an optional Generator (`chem/conformers/conforge.py`,
  the `cdpkit` wheel; plan approved 2026-11-14). ETKDG stays the default until the benchmark
  (`scripts/review/conformer_bench.py`, `docs/conformers/bench.md`) is built and run. Wang et
  al. (JCIM 2023, 63, 6525) found ETKDG within 0.03–0.07 Å of OMEGA and ConfGenX at 1–250
  conformers, and force-field clean-up no help for bioactive poses, so the benchmark also scores
  ETKDG without MMFF, without the energy window, and at larger counts.
- **Bench run (2026-11-15, `docs/conformers/bench.md`):** CONFORGE is the most accurate
  generator measured, at every count. As the app ships it (`conforge`, energy window on) it
  gives AMR-R 0.837 / 0.622 Å at 10 / 250 conformers, against 0.985 / 0.725 Å for the ETKDG
  default; without the window (`conforge-wide`) it reaches 0.582 Å at 250, ahead of OMEGA
  (0.591) and ConfGenX (0.597) in Wang et al.'s table and behind only torsional diffusion
  (0.574). The ETKDG default's energy window and MMFF clean-up make it worse at 50 and 250;
  plain ETKDG gives 0.747 / 0.623 Å there. CONFORGE is now the default Generator, with
  `cdpkit` in the base install where it has wheels. Where ETKDG is the default (no cdpkit), its energy window starts off.
- **Shipped (checked 2026-11-19).** CONFORGE is the default behind the same tool, and ETKDG
  stays available. It keeps partial results on cancel and runs in the process pool. The user
  guide states the benchmark numbers.
- **Defaults moved to the benchmark's best (2026-12-01):** 50 conformers, energy window off,
  in one Qt-free place (`chem/conformers/defaults.py`) that Generate Conformers, shape alignment and
  docking all read. See the close-out below.

**Closed 2026-12-01.** The item asked for a generator measurably better than ETKDGv3 + MMFF94
at reproducing the bioactive pose, on a benchmark built first. Both halves are done: the
benchmark is `scripts/review/conformer_bench.py` over Wang et al.'s 3,354 crystal ligands
(`-m bench`, never in the regular suite), and the generator it chose ships as the default.
CONFORGE is ahead of the old default by 0.15 Å AMR-R at 10 conformers and by 0.10 Å at 250,
and it is faster per molecule, so the threshold is met with nothing left to trade off.

How each candidate step ended:

- **Torsion-library (CSD-derived) knowledge** — adopted, as CONFORGE's own fragment and torsion
  libraries. This is what won the benchmark, so it replaced the step rather than adding to it.
- **Energy windows and RMSD pruning tuned for coverage** — measured, and it moved the
  defaults (2026-12-01, the user's call). Generate Conformers now opens at **50 conformers
  with the energy window off**, by either generator: the window discards poses close to the
  crystal one (CONFORGE 0.661 against 0.677 Å at 50, 0.582 against 0.622 Å at 250), and for
  CONFORGE 50 conformers cost no more time than 10 (median 0.02 s a molecule either way), so
  the old 10-with-window default gave up 0.18 Å for nothing. ETKDG was already windowless
  where it is the default and goes from 0.985 Å at 10 to 0.773 Å at 50, but it pays about 2 s
  a molecule there against 0.5 s at 10. RMSD pruning stays at 0.5 Å: without it ETKDG returns
  duplicates, and with it the MMFF clean-up is the more accurate of the two windowless ETKDG
  variants (0.773 against 0.796 Å at 50).
- **Macrocycle-aware settings** — adopted (`chem/conformers/conforge.py`, `MACROCYCLE_SAMPLES = 200`,
  chosen on timing: CONFORGE's own 2,000 took 40–70 s on plain 13- and 18-membered rings, 200
  takes about 7 s). Not tuned for accuracy: Wang et al.'s Dataset I is drug-like and carries too
  few macrocycles to score them separately. A macrocycle benchmark of its own would be new work,
  not a loose end of this item.
- **Force-field clean-up (MMFF94/UFF)** — measured: it does not bring poses closer to the
  crystal on its own, as Wang et al. found. It stays on for ETKDG because, with pruning at
  0.5 Å, it is the more accurate windowless variant and its energies are what the ΔE and
  population columns report.
- **Correct protonation and tautomer states** — not pursued here. Standardize's Protonate and
  chemsuite pKa already set the state before conformers are generated, so this belongs to the
  pKa and standardizing work (`chemsuite/chem/ionization`), not to the generator.
- **Solvent-aware or implicit-solvent minimization** — not pursued. It was a fix for gas-phase
  MMFF collapsing polar ligands, and the benchmark removed the reason by dropping the
  minimization step.
- **ML or semi-empirical rescoring (xtb)** — not pursued. CONFORGE already reaches the published
  OMEGA and ConfGenX numbers; xtb's install size would buy at most the 0.008 Å that separates
  `conforge-wide` from torsional diffusion.

### 7.0f High priority: hundreds of conformers per molecule without slowing the app (added 2026-11-12)

Users want hundreds of conformers per molecule. At about 1,000 compounds × 100 conformers
(100,000 conformers) the whole app slows down. This is separate from 7.0b, which is about
conformer quality; this item is about scale.

- **Measure first.** Profile generation, storage, the table (cells, sorting, filtering,
  copy), document save and load, memory, and the 3D views, at 1k × 10, 100 and 300
  conformers. Find which parts cost time and memory, and which ones block the UI thread.
- **Then decide** how conformers are held. Options to weigh in the plan: a conformer store
  outside the table cells (compact coordinate arrays per molecule, loaded lazily); cells that
  show a count and the selected conformer only; background loading for save and load; limits
  and pruning by default.
- **Process:** plan mode first. The plan states the numbers to reach (UI response, memory,
  save and load times at 1k × 100 and 1k × 300) before any decision on storage.
- **Measured and fixed (2026-11-17,** [conformers/scale.md](conformers/scale.md)**):** at
  1k × 300 (190 conformers on average) every step the user waits on meets its target once
  three fixes were in: the molecule cache is limited by size (memory over the blobs 434 →
  238 MB), Overlay works out the bond graph once (559 → 51 ms), and exporting every
  conformer writes one molfile per molecule (114 → 37 s). **Done 2026-11-19:** 2D-only work
  on a 3D column loaded every conformer in the workers, 6–30× slower than on the 2D column;
  it now reads a cell's SMILES when the blob is over 4 KB (`StructureColumn.flat_inputs`,
  `ToolContext.flat_structure_inputs`): screen fingerprints 3.0 → 0.52 s, substructure search
  416 → 40 ms, MolWt + TPSA 1.7 → 0.14 s at 1k × 300. Parity tests found and fixed InChI
  reading undefined stereo from the first conformer. Conformers stay in the cells.

### 7.0d High priority: TMAP and Chemical Space Networks (added 2026-11-11)

**Done 2026-11-14:**
- both plots are built (Data ▸ Plot ▸ Chemical Space Network and TMAP), on chemsuite's own
  engine in `chemsuite/apps/table/analysis/graphs` (no `tmap` dependency);
- the user guide has a section for each.

**Done 2026-11-19** ([chemspace/bench.md](chemspace/bench.md)):
- **MHFP6 as a fingerprint choice** for TMAP (ECFP4 stays the default; the network stays on
  ECFP4): RDKit's encoder, 256 MinHash values put straight into the forest
  (`apps/table/analysis/graphs/mhfp.py`). Encoding is its cost: about a minute for 50,000 compounds.
- **Above 49k**, on ChEMBL 37: 250,000 compounds in 52 s (before the layout change below;
  about 63 s since) and 1.2 GB on ECFP4, 82 s (plus 152 s of encoding) and 1.5 GB on MHFP6;
  the forest's candidates went to int32 to get there.
- **Beside `tmap-silicon`** on the same MHFP6 values: chemsuite finds more of the true ten
  nearest (0.93 against 0.62–0.72), joins closer compounds and is 2–3× faster.

**Done 2026-11-24: the layout** ([chemspace/bench.md](chemspace/bench.md)). tmap-silicon's
(OGDF FM³) spread the tree with each branch apart; chemsuite's packed branches into clumps and
crossed them. Repulsion now reaches 16 edge lengths on the coarse levels and 8 on the finest
(it was 3), and each level starts its nodes toward their neighbors. On the 49k MHFP6 tree the
picture covers as much of the page as tmap-silicon's (0.31), crossings halved (0.059 to 0.026
per edge; tmap-silicon 0.020); layout takes about twice as long (27 s at 250,000).
Still open: at 250,000 the small separate trees are packed in a thin strip beside the giant one.

Two more chemical-space plots, next to the Constellation Plot. Both are big new features, so
each starts in plan mode. Their graph layout and drawing code may be shared, so plan them
together.

- **TMAP** (Probst and Reymond, *J. Cheminf.* 2020, 12, 12). A tree map of large sets: MinHash
  fingerprints, an LSH Forest k-nearest-neighbour graph, its minimum spanning tree, and a tree
  layout. Every compound is a point, and the tree's branches show near neighbours. It should
  reach hundreds of thousands of rows. Check the licences of `tmap` and its layout code before
  depending on them, or write our own (the MST and layout steps are standard).
- **Chemical Space Networks** (Maggiora and Bajorath, *J. Comput.-Aided Mol. Des.* 2014, 28,
  795; Zwierzyna et al., *J. Cheminf.* 2015, 7, 47). Compounds are nodes, and an edge joins
  each pair above a similarity threshold (Tanimoto) or each matched molecular pair. A force
  layout places the nodes, colouring them by activity, and edges can be coloured by the
  activity difference (cliffs). It is meant for hundreds to a few thousand compounds.
- Both are plot kinds in the Plot panel. They select rows like any plot, use the shared colour
  maps and ranges, and compute in the background like the Constellation Plot.

### 7.0h More chemical-space views: GTM, a scaffold tree, PCoA (added 2026-11-24)

Already built: PCA, UMAP, t-SNE, PaCMAP and LocalMAP (Data ▸ Dimensionality Reduction), SOM,
TMAP, Chemical Space Networks (with nearest-neighbor edges, as DataWarrior's activity-cliff map),
the Constellation Plot, SALI with its SAS map, and the 3D Landscape. Each item below shows something none of those does. GTM and the scaffold tree are big new features, so
each starts in plan mode.

1. **Generative Topographic Mapping (GTM).** Bishop, C. M., Svensén, M. and Williams, C. K. I.
   (1998). "GTM: The generative topographic mapping." *Neural Comput.* 10, 215–234; used as
   "chemography" on ChEMBL-scale sets by Varnek's group (Gaspar et al., *J. Chem. Inf. Model.*
   2015, 55, 84). A probabilistic cousin of the
   SOM: a grid of nodes bent into the descriptor space by EM, where each compound gets a
   responsibility over the nodes rather than one cell. That gives what no current view gives:
   - smooth property and activity landscapes (the responsibility-weighted mean per node), and
     class landscapes for a category column;
   - a per-compound log-likelihood as an applicability-domain measure, which Auto QSAR could
     reuse;
   - new compounds (another library, a design set) projected onto a saved map without
     refitting, so two sets can be compared on the same map.

   chemsuite's own code in numpy (EM with an RBF basis, as in the paper); no `ugtm` or other
   dependency. Input like the SOM's: fingerprints reduced by PCA, or number columns. Saved
   maps follow the `.csqm` rule: arrays plus a JSON manifest, never a pickle. The plan should
   settle the grid size, the RBF count and width, the regularization, and how far it scales
   (EM costs rows × nodes per step; 100k rows on a 25 × 25 grid is the first target).

   **Map and landscapes built 2026-11-25** (`apps/table/analysis/gtm.py`, `apps/table/tools/space/gtm_ui.py`, the
   GTM Landscape plot kind in `apps/table/plots/gtm.py`). Defaults: 10 / 16 / 25 nodes per side below
   300 / 3,000 / above, basis functions max(3, nodes/4) per side, width 1.0 × their spacing
   (Netlab), regularization 0.1 (ugtm), at most 100 EM iterations, stopping when the penalized
   log-likelihood per row and dimension gains < 1e-4. The map is a document asset (`gtm_map`,
   an `.npz` + JSON manifest, format 1) holding each row's largest responsibilities (99.9% of
   the mass, at most 64 nodes). Measured on the Windows PC (25 × 25, 50 dims): 10k rows 4 s,
   100k rows 61 s (17 iterations at 3.1 s, then 7.5 s placing), ~300 MB numpy peak; 10k
   BindingDB compounds on ECFP4, 26–73 s with the fingerprints and PCA. On those 10k (ECFP4,
   regularization 0.1) each compound keeps 9.6 nodes on average and 28% sit almost wholly
   (≥ 0.99) on one; 177 of the 625 nodes are some compound's best node. (Synthetic tight
   clusters put nearly every row on one node.)
   **Next:** projecting new compounds onto a saved map (format 2 must add the PCA mean and
   axes, the column scaling and the fingerprint weight), and the log-likelihood as Auto
   QSAR's applicability domain.
2. **Scaffold tree view** (the "scaffold tree" of §6's Scaffolds row). Schuffenhauer, A. et al.
   (2007). "The Scaffold Tree − visualization of the scaffold universe by hierarchical scaffold
   classification." *J. Chem. Inf. Model.* 47, 47–58, as Scaffold Hunter draws it. Each
   Bemis–Murcko scaffold is pruned one ring at a time by the paper's rules down to a single
   ring, and the scaffolds form a tree: which ring systems a set holds and how they nest. It is
   a hierarchy of substructures rather than of similarity, so TMAP and the maps cannot show it.
   - Each node shows its scaffold, its compound count and a summary of a chosen column (mean
     pIC50, say); clicking a node selects its compounds in the table, like any plot.
   - The pruning rules are reimplemented from the paper with tests (RDKit has no scaffold-tree
     builder; Scaffold Hunter's Java code is a reference only).
   - Builds on the scaffold columns that already exist (`apps/table/descriptors/scaffold.py`).
   **Built 2026-11-25** (Data ▸ SAR ▸ Scaffold Tree…; `apps/table/sar/scaffold_tree.py`,
   `apps/table/tools/sar/scaffold_tree_ui.py`): an expandable tree list whose counts and summaries
   cover each node's whole branch. The rules follow ScaffoldGraph's (MIT, reference only);
   rule 7, which it leaves out, is chemsuite's own reading. Cross-checked against
   ScaffoldGraph 1.1.2 (`use_scheme_4=True`) on the 2,612 multi-ring scaffolds of 3,024
   approved drugs: 98.8% identical parent choices. All 32 differences are scaffolds where
   ScaffoldGraph's fragmenter makes fewer candidate parents (it cannot remove a ring fused
   at an aromatic bridgehead N, and some macrocycles). One convention was taken from it: a
   removed ring atom double-bonded to the ring that stays is kept as `=CH2`. 10k BindingDB:
   5,683 nodes and 321 roots, 43 s in-process and about 15–25 s on the worker pool.
3. **Principal coordinates (PCoA, classical MDS) on Tanimoto distance**, low priority. Gower,
   J. C. (1966). *Biometrika* 53, 325–338. A linear map whose axes come from the true
   Tanimoto distances, not from PCA on the bits, with the variance each axis explains. It
   needs the full distance matrix (n²), so it is for sets up to a few thousand compounds; a
   fourth method in Data ▸ Dimensionality Reduction beside PCA rather than a tool of its own.

**Considered and not planned:**
- **TriMap** (Amid and Warmuth, 2019): PaCMAP was designed from an analysis of TriMap and UMAP
  and matches or beats it on global and local structure in its own benchmarks (Wang et al.,
  *J. Mach. Learn. Res.* 2021, 22, 1–73), and it is already built. TriMap would add the
  `trimap` package (annoy, numba) for a map that mostly repeats PaCMAP's, with weaker local
  detail.
- **PHATE**: made for continuous trajectories in single-cell data, rarely useful on compound
  sets.
- **Isomap and LLE**: superseded by UMAP and PaCMAP.

### 7.0c High priority: the Protein Viewer as the other half of chemsuite (added 2026-11-11)

chemsuite has two halves. The **data table** is where a medicinal chemist works up and
visualises data and generates chemical information. The **Protein Viewer** is where they
simulate, inspect binding modes, analyse protein–ligand interaction fingerprints (PLIF) and
align sequences (MSA, and global or local pairwise) and structures. The aim is an
industry-standard modelling and simulation suite inside chemsuite, and the Protein Viewer gets
the same polish as the table and the dockable plots and tools.

- **Done 2026-11-11:** Protein is its own menu in the main menu bar (between Data and Help), no
  longer an item under Chemistry.
- **Done 2026-11-11: Phase 1 finished and the polish pass.** Bond orders from the file's own
  component tables or the CCD (cached; guessed ones marked ⚠); ligand rows built off the GUI
  thread; NMR models with a player bar (the future trajectory player); surfaces, interactions,
  pocket skins and large cartoons built in the background; 16-bit mesh chunks; hydrogens and
  surface transparency; Focus with a pocket skin and depth fog; residue and atom labels;
  Around ▸; a row's own 3D pose shown in its pocket; Interactions to Table (the PLIF column
  set); Remove Protein; rows copied with their protein; Save Protein As and safe saves;
  light/dark, the viewer's own ⌘A/⌘C/F, a keyboard sequence cursor, selection shown in the
  proteins list. Benchmarks at 100,000 atoms: an 8 MB mmCIF read in under a second, a selection
  redrawn in 13 ms, 60 fps turning on Metal.
- **Surface options, done 2026-11-17** ([SURFACE_PLAN.md](SURFACE_PLAN.md)): Display ▸ Surface
  gives SES (the new default; older documents open as Gaussian), SAS, van der Waals and Gaussian
  surfaces with probe, quality and smoothing; Solid, Mesh and Dots; color by any scheme, one
  color or electrostatics (Amber charges by the hydrogens present, Gasteiger for ligands, the
  potential at eps 4r); transparency per surface and for the pocket skin; carving around the
  selection. SES of about 6,000 heavy atoms takes 3 s and its potential 5 s, both in the
  background.
- **Surfaces pane, done 2026-12-21:** any number of surfaces per protein, made and managed in a
  pane docked beside the viewer, as pharmacophores are (Display ▸ Surfaces); it replaces the
  Surface submenu, carving and the pocket skin. A pocket's surface is cut from the whole
  protein's, and Focus adds none by itself.
- **Finer, truer surfaces, in progress** ([SURFACE_DETAIL_PLAN.md](SURFACE_DETAIL_PLAN.md)): the
  exact molecular surface, finer grids, and hydrogens as an option. The benchmark is done
  (2026-12-22); the surfaces themselves have not changed yet.
- **Polished 2026-11-19:** faded structure between the eye and a focused ligand is cut away
  (a ghost-only near plane at the ligand's front, following the camera), so ribbons no longer
  cross it; a kept row whose protein was removed shows its Protein cell in red with a tooltip.
- **Workspace:** the viewer stays its own window with its own menus. Its Protein menu in the main
  window grows as the phases land (align, dock, prepare, simulate), each opening or driving the
  viewer.

### 7.0g High priority, parked: minimise after Prepare on an OpenMM worker (added 2026-11-15)

Prepared complexes should be simulation-ready: Prepare's last step becomes a restrained
minimisation in OpenMM's own interpreter, and that worker and its `SystemSpec` are the base for
MD, MM-GBSA/PBSA, solvent analysis and free energy (§7a 3, 5, 6). Plan approved 2026-11-15 in
[SIMULATE_PLAN.md](SIMULATE_PLAN.md): ff14SB + OpenFF Sage 2.3 (AshGC charges, no AmberTools) +
TIP3P by default, ff19SB + OPC offered; no in-app MMFF tier; the minimised coordinates are a new
model beside the prepared one; on by default when the worker is set; a native env with an
optional WSL interpreter. M0 (the feasibility gates) passed on 2026-11-15
([simulate/m0-review.md](simulate/m0-review.md)); M1 (the Prepare fixes and
`chemsuite/apps/viewer/simulate`'s spec, build and result) and M2 (the OpenMM worker, its runner and the
shared JSON-lines client) done the same day, as are M3 (the minimisation protocol and its
measured result) and M4 (Minimise in Prepare and Protein ▸ Minimise…, each result a new
protein). **M5, the benchmark,** splits: M5a is the minimization metrics on the
P0 sets, **done 2026-11-24, rerun 2026-12-01** (179 of 262 neutron entries minimized; RMSD
median 0.26 Å, clash score 28 → 2 per 1000 atoms, neutron marks unchanged; 2 entries fail for a
defect, listed in the plan; eight runs that had diverged silently are now refused, and their
cause, waters starting under 2 Å from another atom, removed by Prepare); M5b is the plan's short explicit-solvent MD gate.
Its engine was built with §7a 5's phase D0 on 2026-12-03 ([MD_PLAN.md](MD_PLAN.md)): solvation,
counter-ions, a thermostat, a barostat, a production loop, a DCD reader of our own and the
fitted measurements the gate needs, with `scripts/review/md_review.py` and
`tests/simulate/test_bench_md.py` to run and gate on it. **The review itself has not been run**,
so Prepare's Minimise stays off by default until it has.
A by-hand Prepare + Minimise run on 181L with the real env is still owed (see HANDOFF).
Loops built by Prepare ([LOOPS_PLAN.md](LOOPS_PLAN.md)) are relaxed here: their atoms are in
`Prepared.built`, so they move freely while the deposited atoms are held.

### 7.0e High priority: our own Uni-pKa (revised 2026-11-12)

Uni-pKa gives the free energy of each protonation microstate, so linked sites and tautomers
are handled together; MolGpKa treats each site on its own, and in protein preparation it
catches few ligand states (`docs/prepare/`). Its published weights cannot be used (licence),
so chemsuite trains its own on pKaHub's data from Uni-Mol's MIT backbone and runs them in numpy, with
no torch: [UNIPKA_PLAN.md](UNIPKA_PLAN.md). **Done 2026-11-18:** ligand states in preparation
(U4), then Predict pKa, Standardize and the descriptors (U5); MolGpKa is removed.

### 7.0f Sites of metabolism, then CYP inhibition (added 2026-11-17)

Nothing in chemsuite says anything about metabolic fate. Sites of metabolism comes first: a score
for every atom of a molecule for each of nine human P450 isoforms. FAME 3 and MetaQSAR are
academic-only, so chemsuite trains its own model on openly licensed data and ships the result.

**The model is a gradient boosting machine over 34 cheap RDKit atom descriptors plus a nine-wide
isoform one-hot** (decided 2026-11-18). The route there is worth recording: the plan began on
ATTNSOM's graph network (Kim et al., *Bioinformatics* 2026; MIT), which was trained and reproduced,
until the independent `som-benchmark` (MIT) was run under matched labels and showed a plain atom
feature GBM level with it — 0.601 against 0.618 top-1 on a ±0.047 seed spread, with the remaining
biases favoring the network. A tie on accuracy made the 8.5M-parameter numpy port, its `SAGPooling`
reimplementation and 17 MB of vendored weights impossible to justify against scikit-learn, which is
already a base dependency, and a model measured in kilobytes. The Hückel descriptors that first
motivated the switch were measured and dropped too. Full record in [SOM_PLAN.md](SOM_PLAN.md).

**The engine is in (2026-11-18).** `chemsuite/apps/table/metabolism` holds the features, the trees walked in
numpy and the batch driver, with a 250 KB `som_gbm.npz` vendored in-tree — no download, no consent
prompt, and no scikit-learn at run time (the export is refused unless the numpy path reproduces
scikit-learn's probabilities, measured at 1.1e-16). Molecule-grouped over ten seeds it reaches
top-1 0.592, top-2 0.727 and top-3 0.813, which is the tie the decision assumed.

**Done (2026-11-18).** Chemistry ▸ Calculate ▸ Sites of Metabolism… writes the ranked sites, the
top site, its score and an applicability value per isoform, and the sites are marked on the
structure column's drawings — the best site strongest, weaker scores fainter. **The Browser
carries the overlay since 2026-12-08** (its Sites of Metabolism button): the row browsed to is
scored as you reach it, every atom listed with its score and its own applicability, any of the
nine isoforms chosen without a second run, and the best few marked and named on the drawing —
what the columns cannot hold. 3D shades nothing yet; the list and the atom tooltips carry the
scores there. That last part is an
app feature rather than the tool's: a structure column can mark the atoms any column *names*
(`C7`, or `C7 0.81, N3 0.05`), through **Highlight Atoms ▸** in its header menu, with each name
checked against the molecule beside it. CYP inhibition (phase C) is next.

Accuracy is quoted on molecule-grouped splits against `PRIMARY_SOM` alone: counting the secondary
and tertiary annotation tiers as hits would add about 0.10 top-1 for nothing, so every figure in
the user guide names its label definition. CYP inhibition follows on the same package, trained on
OpenADMET's open pIC50 data and the Veith panel from PubChem.

**This is not the metabolite prediction that was dropped.** That item was BioTransformer, a
rule-based enumerator of metabolite *structures* run as an external Java tool. This is an ML model
that scores atoms on a graph: no external tool, no new runtime dependency, and no generated
structures — metabolite structure generation stays out of scope.

### 7.0d Permeability, in the base install (added 2026-11-25, dropped 2026-12-21)

Built and shipped as planned on 2026-11-25 — Chemistry ▸ Calculate ▸ Permeability… over Caco-2
log Papp and the MDR1-MDCK efflux ratio, each with a conformal interval and an
applicability-domain flag — and **dropped from the project on 2026-12-21** at the user's
decision, together with ADMET (Tier 3 above). `chemsuite/permeability/`, its tool, its tests,
its curation and training scripts and `PERMEABILITY_PLAN.md` are out of the repository, the two
`.csqm` archives no longer ship, and the shipped-endpoint machinery they alone used
(`chemsuite/apps/table/qsar/shipped.py`, `chemsuite/apps/table/tools/qsar/endpoint_dialog.py`) went with them. The
models, scripts and plan are kept locally in `samples/permeability/`; git history holds the
rest. What the work settled — that boosted trees over descriptors beat a D-MPNN at these set
sizes, so **torch stays out of the app** — still stands and is why no neural endpoint is
planned.

### 7.0i High priority: generative design with REINVENT4 (added 2026-11-30)

A **Design** menu: a chemist picks rows and asks for analogs, or marks a scaffold's attachment
points and asks for R-groups, and the generated molecules open as a new table that every
chemical-space view, model and plot in the app already applies to. Then chemsuite becomes the
*objective* a REINVENT run optimizes against. Full design, limitations, phases and the open
questions: [GENERATE_PLAN.md](GENERATE_PLAN.md).

**Its own interpreter, like OpenMM and AiZynthFinder.** REINVENT4 pins `torch==2.13.0` and its
priors are 534.6 MB, so it is never imported into the app: a path in Settings ▸ External and a
subprocess driven by a TOML chemsuite writes. REINVENT4 is Apache-2.0 and the Zenodo priors are
Apache-2.0 (© 2025 AstraZeneca) with per-file md5s, so they download and pin exactly as
AiZynthFinder's data does. The `openeye` extra (proprietary, ROCS) and the `isim` git extra
(licence unverified) are never installed.

**Why it fits this app rather than the reverse.** REINVENT has the generators (Mol2Mol,
LibInvent, LinkInvent, Pepinvent, de novo); chemsuite has the objectives — the `qsar` `.csqm`
zoo applied in numpy at ~13 ms a row, Uni-pKa, sites of metabolism, descriptors,
alerts, medchem filters, and Vina with meeko. REINVENT's `ExternalProcess` component takes
SMILES on stdin and JSON on stdout, so all of that scores an RL run **in chemsuite's own
interpreter**: torch stays out of the app, GPL code stays out of REINVENT's environment, and
one MPO profile renders twice — as the table column `apps/table/tools/mpo` already produces and as a
`[stage.scoring]` block. Generated molecules land as rows, so TMAP, GTM, SOM, PCoA, CSNs, the
scaffold tree, activity cliffs and Free-Wilson all apply untouched; an RL run projected onto
the training set's landscape answers whether it left the series.

**Scope agreed 2026-11-30:** phase 0, then phase 1 (sampling) and phase 2 (the scorer bridge) in
detail. Staged learning and transfer learning are sketched, not committed.

**Phase 0 done 2026-12-01 ([generate/phase0.md](generate/phase0.md)), REINVENT 4.9.34 in WSL
with CUDA.** The decision is **WSL + CUDA and no native Windows install** — everything both
phases need was verified there. Phase 1 offers **four** generators, each one sampled: Analogs
(Mol2Mol), R-groups (LibInvent), Linker (LinkInvent), de novo. **Phase 2 is proven end to end**
— a 25-step RL run scored entirely by chemsuite's own interpreter through `ExternalProcess`
(score 0.59 → 0.74), the bridge costing **0.32 s a step**, about 2.7 minutes over a 500-step
campaign. **No GPU is required**: warm, CUDA sampling is only ~2× faster than CPU on a job of
seconds, so the Mac runs phase 1 too; the first run after an install costs ~138 s of CUDA
warm-up and later runs ~5 s. A cancel keeps its molecules *and* its checkpoint, provided it
signals the Linux pid rather than terminating `wsl.exe`.

Five upstream defects were found and are worth reporting: `-d none` installs a REINVENT that
cannot start (scipy undeclared); the prior registry the README documents is unreachable dead
code, so configs must name absolute paths; the shipped example configs do not validate against
their own schema; a scalar key in an `ExternalProcess` payload crashes a run deep in a `zip`;
and every run logs `ERROR: … prior has invalid hash` for a file that matches its published md5
— so a runner must never decide failure by finding `ERROR` in the log.

**Phase 1 done 2026-12-01: Design ▸ Generate…** The **Design** menu exists, with Generate… in
it. The Qt-free `chemsuite/apps/table/generate` writes REINVENT's TOML and seed file, drives its command
line through a thin worker in REINVENT's own interpreter (`python -I -c`, through `wsl.exe -e`
when configured that way) and reads the molecules back from the run's CSV; `chemsuite/apps/table/tools/generate`
is the only part that knows both the table and REINVENT. The four generators are offered, native
and WSL interpreters are both supported with native preferred, and the priors download from
Zenodo with every file checked against its published md5 and a pinned SHA-256 before it is kept.
A cancel asks the worker to stop, which SIGTERMs REINVENT, and keeps nothing: the real install
showed that REINVENT opens its output file only once sampling has finished, so a cancelled
sampling run has no molecules to keep (`7366ab3`; phase 3's staged learning will, since its CSV
grows as it goes). **Checked against the real install on 2026-12-01**, all four generators
sampling through `chemsuite/apps/table/generate`, repeatable as `scripts/review/generate_check.py`.

**Phase 2 done 2026-12-01: chemsuite is the objective** ([generate/phase2.md](generate/phase2.md)).
`apps/table/generate/objective.py` computes an endpoint from a bare SMILES — any descriptor-catalog key, a
project's `.csqm` model, an alert set's count — and applies
`apps/table/analysis/mpo.py`'s own `Desirability` to it; `apps/table/generate/score.py` is the scorer REINVENT runs in
chemsuite's interpreter; `apps/table/generate/stage.py` writes the staged-learning config, with chemsuite as
**one ordinary `ExternalProcess` component** so REINVENT's own components can sit beside it. A
real 25-step campaign on the WSL install learns (mean score 0.595 → 0.842) scored entirely by
chemsuite, at **0.92 s a step of bridge** — about 7.7 minutes over a 500-step campaign — and
`scripts/review/generate_check.py --rl` repeats it.

Two findings reversed the plan. REINVENT has **no linear transform** (its registry is sigmoid,
reverse/double sigmoid, three steps, value mapping and two exponential decays), so our
`maximize`/`minimize` curves cannot be rendered in its config at all: each endpoint's desirability
is computed in chemsuite and REINVENT's block holds only the weights and the mean. And its CSV
reporter **raises if the header changes between steps**, so a batch that fails must still answer
with every key the objective names.

**Phase 3 done 2026-12-02: Design ▸ Optimize… and the Campaign pane**
([generate/phase3.md](generate/phase3.md)). A chemist builds an objective in the dialog's own grid
— one row per endpoint, a descriptor, a `.csqm` model or an alert set, each
with the MPO dialog's desirability curve and weight — picks a generator, steps and batch, and
watches the score climb in the **Campaign** pane. `apps/table/generate/learn.py` reads REINVENT's own
per-step log line (which the worker has forwarded since phase 1) for the curve and its summary CSV
for the molecules, best score first with duplicates collapsed; `runner.learn()` runs the campaign
with progress and `keep_partial=True`, since a stopped campaign keeps both its molecules and its
checkpoint. The campaigns are a **document part**, so closing the pane does not stop a run,
reopening it picks the run back up, and a campaign comes back with its curve when the document
does. `stage.py` gained `smiles_file`/`sample_strategy` for the three seeded generators and an
optional `[diversity_filter]`. Continuing a campaign from its checkpoint is deliberately left for
later. Checked against the real install with `scripts/review/generate_check.py --rl`, which now
drives the shipped `runner.learn()` instead of the worker by hand.

**Phase 4 done 2026-12-02: Design ▸ Fine-tune… and the Models pane**
([generate/phase4.md](generate/phase4.md)) — the last planned phase. A chemist picks rows, and the
generator learns them: `apps/table/generate/tune.py` writes the transfer-learning config and splits the
molecules (a tenth held back, seeded so the same rows split the same way), `runner.tune()` runs it
with progress by epoch and keeps **the epoch REINVENT called best**, renamed over `model.prior`,
deleting the other checkpoints — each is the size of the prior, and REINVENT writes one every save
epoch. The models are a **document part by path**, not in the document (22 MB for de novo, 77 for
Mol2Mol), listed in the **Models** pane with what each learned, and offered to Generate and
Optimize in a shared **Model** row — in a campaign as the *agent*, with the stock prior still the
anchor the KL term pulls against. There is no loss curve, deliberately: REINVENT's per-epoch loss
goes to TensorBoard or a `[responder]` URL and never to the console, so progress is epochs and the
verdict is its own closing line. Measured on the real install through
`scripts/review/generate_check.py --tune`: de novo 3.88 s an epoch, Analogs 96.45 s (it trains on
*pairs*), and both models sampled afterwards — the one check a fake cannot do. De novo and Analogs
only, on upstream's advice about LibInvent and LinkInvent.

**The GUI pass is done (2026-12-02), and the phases are closed.** Every dialog and pane of the
Design menu was driven against the WSL install on a real `MainWindow` by
`scripts/review/generate_gui_check.py`, the counterpart to `generate_check.py`: Settings ▸
External with both Tests passing, all four generators opening their molecules as a window, a
12-step campaign filling the Campaign pane and a second stopped from its Stop button with its
molecules kept, a de novo fine-tune listed in the Models pane and then sampled from in Generate,
and the document saved and reopened with its campaigns and model. It found two defects, both
fixed: the three dialogs' primary buttons never followed their own count or rows choice (the
tests had checked `verb()`, not the button), and the Campaign pane called two different numbers
"best" on one line (the summary now says "best molecule").

**Phases 5 and 6 (2026-12-04)** closed two of the four audit items below.

**Phase 5 — REINVENT's own scoring components** (`docs/generate/phase5.md`). A fifth Kind in the
objective grid names one of 45 of REINVENT's own components beside chemsuite's endpoints, and
More Options gained the **Must contain** penalty. The finding that made it possible: chemsuite's
desirability curves and REINVENT's transforms are the *same functions* for five of seven shapes
(max deviation 1.5e-7, or 1e-4 for the double sigmoid), measured against the install and again
against a rewrite of its formulas from source. The two with no counterpart — the soft linear
ramps and `gaussian` — are refused rather than approximated. A 25-step campaign ran five
endpoints across both sides at once, 5.02 s a step.

**Phase 6 — the rest of staged learning** (`docs/generate/phase6.md`). The **Strategy** combo,
all five diversity filters showing only the rows each reads, **inception** from the document's
own rows, and **Continue** in the Campaign pane, which carries a campaign on from its checkpoint.
Twelve new config shapes were validated by REINVENT's own pydantic model before any GPU time.
Two latent crashes fixed: a one-step campaign wrote `min_steps = 1, max_steps = 1`, which
REINVENT rejects after start-up (proved both ways against the install), and inception molecules
carrying REINVENT's markup killed a run inside start-up with `unknown token *`, so they are
refused in the dialog now. Measured: inception changed nothing over 24 steps (0.326 either way),
and `PenalizeSameSmiles` roughly halves the reported Score from the first step, so scores are not
comparable across filter choices.

**What of REINVENT4 is still not exposed** (audited 2026-12-02 against the 4.9.34 install; items
1 and 3 were done in phases 5 and 6, and what is left of them is listed here).

1. **Done in phase 5**, except: the **reaction filter** has a data model and no UI, because
   REINVENT's ReactionFilter wants *retro* reaction SMARTS (`product >> frag1.frag2`) while
   chemsuite's named Hartenfeller templates run forwards — a question for the user, not a
   conversion to invent. The components not offered, each with its reason, are in
   `apps/table/generate/components.py`'s `NOT_OFFERED`; SynthSense/CAZP against the AiZynthFinder
   environment chemsuite already configures is still open.
2. **Several stages in a campaign** (curriculum learning). `[[stage]]` is a list upstream and its
   own examples ship `stage1_scoring.toml`/`stage2_scoring.toml`: tighten the objective, or swap
   it, once the first goal is reached. chemsuite writes exactly one stage. The Campaign pane would
   have to draw a curve with the stage boundaries on it.
3. **Done in phase 6**, except the three `*_reinforce` learning strategies REINVENT accepts and
   `STRATEGIES` does not carry, and BitBirch's `recluster_*` settings. Neither is exposed, so
   neither can mislead a chemist.
4. **The two run types chemsuite drives not at all**: `scoring` (score a file of SMILES with
   REINVENT's components — largely redundant, since chemsuite scores a table better, and worth
   building only if (1) lands) and `enumeration` (peptide variants with Pepinvent, "a nicety" when
   the plan was written). **Pepinvent** itself, and the two `*_transformer_pubchem` priors for
   LibInvent and LinkInvent, are not offered as generators either: peptides are a different
   workflow, and those two priors write atom-map numbers into their SMILES that would have to be
   stripped. Also unwritten: REINVENT's top-level `seed`, which would make a run reproducible, and
   LibInvent/LinkInvent **fine-tuning**, which needs a two-column input file chemsuite does not
   build and which upstream advises against.

Also still open from the plan's own questions: **docking and route counts as endpoint kinds**, which
cost seconds a molecule and so need a budget rather than a place in the objective's list. The
**five upstream defects** phase 0 found are still worth reporting to MolecularAI.

### 7.0j Plots to industry standard (added 2026-12-10)

Measured against Spotfire, DataWarrior, Prism, JMP and StarDrop. chemsuite's chemistry plots
(Constellation, CSN, TMAP, GTM, the MedChem guides, SALI) are ahead of them; the gaps are
general settings that hold back every kind, and the standard kinds chemists leave the app for.
Done in this order. Each big phase (dose-response at least) starts in plan mode.

1. ✅ **Log axes** (done 2026-12-10): X and Y of Scatter, Line and Density, a number
   Histogram's X and a Box Plot's values, saved with the plot (`PlotSpec.log_x`/`log_y`,
   `spec.LOG_AXES`). The renderers draw log₁₀ values (`plotdata.data.xy`, `log_values`) and
   the axis only labels them (`apps/table/plots/log_axis.py`, decades as plain numbers); rows at or
   below zero are left out and counted. Not on Bar (no baseline on a log axis) or the MedChem
   kinds (fixed axes, already logs).
2. ✅ **Dose-response curves** (done 2026-12-11): a four-parameter Hill fit per compound on a log concentration
   axis, with IC50/EC50 and its confidence interval, Hill slope, top and bottom, written back
   as columns. Prism's core job; nothing in chemsuite fits one today. **Plan approved
   2026-12-10: [DOSE_PLAN.md](DOSE_PLAN.md)**, phases E0–E4; E0 and E1 (the engine) are
   done, E2 (Analyze ▸ Dose-Response ▸ Fit Curves…), E3 (Review Curves) and E4
   (Plot ▸ Dose-Response, which follows the current row when nothing is selected) are done.
3. ✅ **Heatmap kind** (done 2026-12-11): rows × columns of values (compounds × assays,
   selectivity panels), optionally clustered with dendrograms (Plot ▸ Heatmap,
   `apps/table/plotdata/heatmap.py`, `apps/table/plots/heatmap.py`); the Statistics correlation matrix is drawn
   as one, ordered by 1 − |r| on request (`apps/table/tools/statistics/matrix_plot.py`).
4. ✅ **Observed vs predicted** (done 2026-12-11): the y = x line, ±0.5 and ±1 log-unit
   bands, n, R², RMSE and MAE, colored by applicability domain; Plot ▸ Observed vs Predicted
   and the QSAR Models panel's Plot (`apps/table/plots/obspred.py`, `apps/table/analysis/agreement.py`).
5. **Small multiples (trellis)**: any 2D plot split into a grid by a text column, axes shared.
6. **Error bars on Scatter and Line** (SD, SEM or 95% CI from replicates, or from a column);
   **several Y columns and a second Y axis**; **marker shapes** by a column (the last two
   moved here from §5).
7. **The rest of the shared settings**: point labels from a column, placed without overlap;
   reference lines and bands with text notes, and a confidence band on fits; axis control
   (fixed range, reversed, number format); export to PDF with size and DPI, and copy to the
   clipboard; saved plot templates (from §5).
8. **The high-value kinds**: points over the Box Plot (violin, strip, swarm); the scatter
   matrix as a kind (`apps/table/plots/pair_scatter.py` exists, not offered as one); parallel
   coordinates, brushed and selectable.
9. **The expected kinds**: waterfall; cumulative distribution and Q-Q; ROC, precision-recall
   and enrichment curves; residuals and Bland-Altman; contour and 2D density surfaces; pie or
   donut; stacked and grouped bars.
10. **The distinctive ones**: plate maps (96/384/1536) and assay QC charts (Z′ per plate,
    Levey-Jennings); UpSet plots; dendrograms from Cluster…'s hierarchical clustering; a 2D
    property plot shaded by the MPO desirability.

### 7.0k Torsion Explorer: torsions checked against crystal statistics (added 2026-12-10)

Each rotatable bond of a 3D structure gets a green, amber or red collar, from chemsuite's own
torsion library mined from the Crystallography Open Database (CC0). It is a torsion mode in the
Browser's 3D view, with each bond's histogram, a drag-to-rotate what-if, a conformer-ensemble
view and Fix Bad Torsions, plus Chemistry ▸ 3D ▸ Torsion Strain… for strain columns.
Plan: [TORSION_PLAN.md](TORSION_PLAN.md), phases Q0–Q6, Q0's benchmark and licenses first.
Q0–Q4 done (2026-12-11); the same collars on ligands in the Macromolecule Viewer done
(View ▸ Torsions, 2026-12-12). **Q5, Fix Bad Torsions, done 2026-12-16. Q6, the strain profile
beside the crystal histogram, done 2026-12-21** in the Browser's pane, with three of its gates
missed and accepted by the user on 2026-12-22 ([torsions/q6-review.md](torsions/q6-review.md)):
the curve only informs, so nothing is graded or computed from it. **Q6c, the same curve in the Macromolecule
Viewer's torsion pane, done 2026-12-22: all planned phases are built.** Later, optional:
PDB-bound ligand histograms as a second set of statistics.

### 7.0l chemsuite as a suite: the table and the viewer split apart (added 2026-12-22)

Decided with the user: chemsuite is a suite of tools, today the **table** and the **viewer**, and
later **litextractor**. The aim is applications with no dependency on each other at all, and a
bridge that only passes information back and forth.

- **Done 2026-12-22: the viewer's own jobs, status bar and Log.** A `JobRunner` per application
  so docking and a table job never queue behind each other; the viewer has a jobs indicator in its status bar and a Log
  button right of Sequence. A further application needs its own runner origin and a front.
  Each runner has its own worker processes, so both at full load share the processor cores.
- **Nothing ties them together in code** since S7: neither application loads a module of the
  other's, and the table's classes are in `apps/table/model/table`.
- **Decided 2026-12-22** (the plan approved by the user):
  - *Files:* the viewer's document is the `.cspx` session file. A `.csd` holds no proteins; its
    rows keep the protein's name and a link to the session.
  - *Processes:* separate programs. The table's Protein button starts the viewer or brings it
    forward.
  - *Undo:* each side undoes only its own changes, so deleting a protein with its rows becomes
    a step in each window.
  - *Shared code:* the Qt basics and the chemistry stay one library in this repository; the
    table and the viewer never import each other.
- **Phases,** each shipping working on `dev`:
  - **S1, done 2026-12-22: the viewer's own host.** Its commands work through a `ViewerContext`
    and know the table only as a `Bridge` of plain values (ARCHITECTURE, Rules). Nothing changed
    for the user.
  - **S2, done 2026-12-22: the viewer's own document** (`ViewerDocument`): proteins and the
    workspace in a `.cspx` with its own undo, New, Open, Save, title and save prompt; still one
    process. A `.csd` saves only the path. Where the panels sit is still saved with the table's
    document, so a `.cspx` opened by itself does not bring its panels back: for S5.
  - **S3: dropped 2026-12-22.** No reading of proteins in old `.csd` files: chemsuite has no users
    yet, so old session formats need no support (the user's decision).
  - **S4, done 2026-12-22: messages.** Everything that crosses the bridge, either way, is a
    versioned message (`messages.py`, `link.py`, `remote.py`): no pickles, sizes and types checked
    on arrival. The app passes them within its one program; `local_socket.py` carries them between
    two of this user's programs, tested with a real second process, and is not opened by the app
    before S5. Nothing changed for the user. Not messages yet, for S5: opening the linked session,
    its save question and its file's path (`LinkedSession`), starting the other program, saying
    that it has gone, coming back to it, and closing the socket when the table's document closes
    (a closed document only refuses each call now).
  - **S5: two programs,** in two stages.
    - *Stage 1, done 2026-12-22: the viewer's program beside the one-program path.*
      `chemsuite-viewer` runs with no table (`apps/viewer/main.py`, `viewer_host.py`;
      the window is `apps/viewer/ui/program.py`), with its own jobs, Settings, log files and
      close prompt, and its panels saved in the `.cspx`. Settings are merged between programs
      and a session file is locked while open (`core/locks.py`). `meeting.py`: a viewer with no
      table waits for one, and a table starts a viewer or comes back to the one with its session
      open; tested with the real program, not used by the app yet.
    - *Memory, measured on Windows with 1ATP open,* working set (counts shared library pages in
      each program) and private (counts some that is reserved and unused): one program 470 and
      722 MB; two programs 693 (viewer 335, table 358) and 1,225 MB (671 and 554).
    - *Stage 2, done 2026-12-22: the table uses it.* The Protein button starts the viewer's program
      or brings it forward; `LinkedSession` keeps the path and a `Companion`; Similarity and
      Superpose take their ligands from the program; a command that needs a table offers to start
      one; the one-program path is gone. CI was skipped at the user's choice: macOS and Linux are
      untested. By hand: that each window comes to the front when the other asks.
  - **S6, done 2026-12-22: the suite's folders** (the layout agreed with the user): `apps/table`,
    `apps/viewer`, later `apps/litextractor`; `bridge`; `ui` (shared Qt); `chem` (shared chemistry
    without Qt); `core`. Apps never import each other, shared code never imports an app, and code is
    shared only when two apps use it; `tests/test_import_boundaries.py` holds all three. Each app
    has a short manifest in a fixed list (`core/suite.py`): no dynamic plugins, no separate
    packages. One change for the user: each program's Settings ▸ External lists only the programs
    it runs (the viewer: OpenMM; the table: AiZynthFinder and REINVENT). Most chemistry packages
    turned out to be the table's alone, and `pharmacophore` the viewer's: each moves to `chem` when
    the other app comes to use it. **The pharmacophore's turn came on 2026-12-23** (§6 Tier 2's
    screen, H7): `model`, `perceive`, `match`, `score`, `formats` and `data` are
    `chemsuite/chem/pharmacophore`, while `receptor` and `annotate`, which read a `Structure`, stayed
    in the viewer.
  - **S7: the shared chemistry gives plain data,** not a `Table`, so that the viewer stops loading
    the table's classes. ✅ Done 2026-12-22: the readers yield `Structures` and `Reactions` cells,
    the table is built and written in `apps/table/model` (`load.py`, `save.py`), `core/table` is
    `apps/table/model/table`, and `ToolContext.add_window`, which only the viewer used, is gone.
    With it `plotting` became `plotdata`, `tools/viewer` `tools/browser` and `model/document.py`
    `model/csd.py`, and `analysis` no longer depends on `sar` nor plot data on `qsar`. Later:
    `analysis` (34 files) split into `statistics`, `chemspace` and `reactions`.

### 7a. Proteins: from viewer to medicinal-chemistry workspace (revised 2026-11-11)

Proteins are stored in the document; ligands are table rows linked to their protein by a
`Protein` column, so plots, filters and SAR work on them. **Results worked out in the Protein
Viewer stay in the viewer** (decided 2026-11-15, reversing "poses as table rows"): the
preparation report, the Inspect review and the docking runs dock beside the pocket in the
viewer's window and are kept with the document; poses reach the table only through **Copy to
Table**. Each phase is usable on its own and starts in plan mode.

**Dependencies, decided:** preparation is our own Qt-free code in the base install (hydrogens
from CCD templates: the benchmark found gemmi's `prepare_topology` misses entries without CCP4
monomers; PDBFixer and pdb2pqr are dropped). `propka` and `meeko` stay light pip dependencies (licences checked first).
OpenMM and openfe run in an interpreter of their own, set in Settings ▸ External Tools and
driven as a JSON-lines worker (the `apps/table/retro/runner.py` pattern); there is no `chemsuite[protein]`
pip extra.

0. **Viewer and selection.** Done (see §7.0c).
1. **Alignment and correspondence** (base install: gemmi and numpy). Pairwise global
   (Needleman–Wunsch) and local (Smith–Waterman) alignment with chosen matrices and gap
   penalties; MSA by chemsuite's own progressive aligner, structure-aware when coordinates
   exist, gated on accuracy and speed against MAFFT L-INS-i (decided 2026-11-26: MAFFT is not
   bundled); conservation shading in the sequence strip; structural superposition on a whole
   chain or a pocket, with the linked ligand rows moving in the same undo step; predicted
   models (AlphaFold DB, PDB-REDO) fetched by accession. First because everything later needs
   residue correspondence: ensembles, PLIF across proteins, FEP mapping. **Plan approved
   2026-11-26** in [ALIGN_PLAN.md](ALIGN_PLAN.md), phases A0–A6. **A0–A5 done (2026-11-30):**
   the aligner meets its gates against MAFFT L-INS-i; Tools ▸ Align Sequences… and Superpose
   Proteins… (one undo step moves the protein, its runs and its rows' ligands); kept
   alignments in the Sequence window with a conservation row; Color ▸ By Conservation.
   **A6 done (2026-12-01):** File ▸ Fetch Structure… from RCSB, PDB-REDO or AlphaFold DB;
   AlphaFold models open colored by Confidence (pLDDT).
2. **Docking and PLIF.** AutoDock Vina as an external program on every platform, Gnina optional
   (Linux, Windows through WSL); the box from a ligand or a selection; Meeko for PDBQT; one
   process per ligand with progress, cancel and finished rows kept; poses kept in the viewer's
   Poses panel, every run side by side (pose rank, Vina score, CNN score, parent), shown in the
   pocket by the pose display and copied to table rows on request; covalent and
   flexible-side-chain docking; ensemble and consensus scoring; pocket detection and
   druggability, with the pocket's surface drawn and coloured by property (MolManager's Pocket
   Surface); interaction fingerprints across poses, building on Interactions to Table;
   **protein pharmacophores** (added 2026-11-17, from MolManager): feature points and excluded
   volumes from a pocket and its ligand's interactions, or from the empty site, drawn in the
   viewer and used by the 3D pharmacophore screen (§6 Tier 2). **Plan approved 2026-12-01** in
   [PHARMACOPHORE_PLAN.md](PHARMACOPHORE_PLAN.md), phases H0–H6: chemsuite's own Qt-free engine
   (CDPKit is the benchmark comparator, never the engine), Phase's six feature types plus
   exclusion spheres, kept with the document and drawn in the pocket, exported as MOE `.ph4` and
   LigandScout `.pml` (clean-room, no vendor round trip verified), and matched against ligands
   and docked poses. **H0 done 2026-12-01** ([pharmacophore/h0-review.md](pharmacophore/h0-review.md)):
   the gates and their margins, `scripts/review/pharm_bench.py`, and the comparator measured —
   CDPKit keeps a ligand's whole feature set, ours is interaction-only, so gate 2 compares hit
   sets rather than hypotheses. **H1 done 2026-12-01**
   ([pharmacophore/h1-review.md](pharmacophore/h1-review.md)): the Qt-free
   `chemsuite/apps/viewer/pharmacophore` is the model (`model.py`, versioned JSON), SMARTS perception adapted
   from RDKit's fdef (`perceive.py`, `data/features.json` with RDKit's BSD-3 licence), the
   receptor-based generator (`receptor.py`, a hypothesis in 0.05–0.08 s against CDPKit's
   0.15–0.92 s), G3PS's matcher (`match.py`) and the fit score with ROC-AUC, EF and BEDROC
   (`score.py`). **Gate 1 passes at RMSD 0.000 Å** on fourteen complexes and the matcher puts a
   moved pose back to 1e-4 Å; gate 4 is 34–184 conformers a second on one core. Gates 2 and 3
   wait on a CDPKit-matcher screen and the DUD-E download. **H2 done 2026-12-02:** a
   pharmacophore is kept with the document in its protein's frame
   (`apps/viewer/workspace/pharmacophores.py`, saved under `pharmacophores`, remapped by
   session files and moved with its protein by Superpose in the same undo step), drawn in the
   pocket as its own translucent layer (`apps/viewer/look/pharmacophore.py`, with an
   icosphere and a cone in `look/mesh.py`) and listed in **Tools ▸ Pharmacophores**
   (`apps/viewer/ui/pharmacophores.py`, shown or hidden per hypothesis and per feature, the
   selection lit in 3D). No tree branch: the structure tree's children are selectable parts
   with include boxes, and a pharmacophore is neither. **H3 done 2026-12-02:** **Tools ▸
   Pharmacophore…** (`apps/viewer/commands/pharmacophore/pharmacophore_dialog.py`) builds one from the ligand
   the pocket is showing — the focused ligand or the current row's pose — as the interactions it
   makes there (with exclusion volumes, their radius and reach now parameters), everything it
   could do, or only the part of it picked in the viewer; and every feature is edited in the
   panel (name, type, tolerance, weight, optional, direction on or off, added where the
   selection is, removed), with a direction switched off rather than dropped
   (`ANY_DIRECTION`). **H4 done 2026-12-08:** a pharmacophore travels — **File ▸ Export
   Pharmacophore ▸ <name>** writes a MOE `.ph4` or a LigandScout `.pml` and **Import
   Pharmacophore…** reads either back onto the protein in hand
   (`apps/viewer/pharmacophore/formats/`, `apps/viewer/ui/pharmacophore_files.py`). The grammars were
   researched and written down first ([pharmacophore/h4-formats.md](pharmacophore/h4-formats.md),
   every claim graded), each format drops the one type it has no name for (`.ph4` the halogen
   bond, `.pml` the metal) and says so, and **no vendor has read one of our files**: the
   independent check is CDPKit reading our `.pml` (`pharm_bench.py formats`).
   **Placing by hand, 2026-12-08:** **Tools ▸ Pharmacophores** opens the panel with
   clickable annotation points on every visible ligand (projected ones included), MOE-style
   abbreviations, and the build dialog behind **Build…**
   ([PHARMACOPHORE_PLAN.md](PHARMACOPHORE_PLAN.md), "Placing features by hand").
   **H7 done 2026-12-23:** the Qt-free engine is shared chemistry, `chemsuite/chem/pharmacophore`,
   so the table can screen by a hypothesis (§6 Tier 2); `receptor.py` and `annotate.py`, which read
   a `Structure`, stayed in `apps/viewer/pharmacophore`. **H9 done 2026-12-23:** the table screens
   its rows by one (**Chemistry ▸ Similarity ▸ Pharmacophore ▸ 3D Screen…**), taking the hypothesis
   from the open viewer over the bridge (read-only, `pharmacophore_refs`/`pharmacophore`) or from a
   `.ph4`/`.pml`, and keeping it with the document as an asset the poses name. **H10 done the same
   day:** a library file is screened without opening it, the counts prefilter cutting it down
   first. **H11 done the same day:** the Browser draws the pharmacophore beside each kept pose, as
   see-through spheres in the viewer's own colors, under Show Reference. **H5 (matching in
   the pocket) and H6 (ligand-based elucidation) are still open**, and **H8's
   gates 2 and 3 are open with a measured gap** ([h7-review.md](pharmacophore/h7-review.md)).
   The
   receptor is prepared by `apps/viewer/prepare` (phase 3's P1 is enough for docking).
   - **Progress (2026-11-14):** Stage A is Prepare (phase 3's P4). Stage B: AutoDock Vina 1.2.7
     bundled for Windows, macOS and Linux with its licence and pinned hashes
     (`apps/viewer/dock/bin`, `scripts/fetch_vina.py`); the Qt-free engine `apps/viewer/dock/` (box,
     Meeko PDBQT, the Vina binary, many ligands with progress, cancel and finished ligands
     kept); **Protein ▸ Dock…** and **Rescore Poses…** (`apps/viewer/commands/dock/dock.py`,
     `dock_dialog.py`). Redocking 80U into 5GNK puts the top pose 1.13 Å from the crystal's.
     **2026-11-15:** poses moved out of the table into the viewer's Poses panel (Copy to Table
     on request); every run kept and numbered with its scoring function, a rescore a run
     beside the dock it scored, runs removable. Not yet tried by hand in the app.
     **2026-12-06:** **Ligands from** takes a pasted SMILES block or any molecule file
     chemsuite opens, as well as a table column; neither becomes a row, and the file is read
     inside the job so a long library does not hold up the dialog (`dock.LigandSource`).
     **2026-12-06: flexible side chains.** The bundled Vina already takes `--flex` and Meeko
     already writes the flexible half of the receptor, which `pdbqt.receptor` had been
     discarding; `flexres=` now names the residues (by index, kept with the run by label as
     `PreparedRecord` does), the side chains go to Vina as their own PDBQT, and each pose
     carries where they ended up. Chosen in the Dock dialog from the viewer's selection, from
     the side chains reaching into the box (Gnina's `--flexdist`, capped at 8), or typed as
     `A/MET 790` (`apps/viewer/commands/dock/flexres.py`). Measured on 5GNK: the EGFR gatekeepers
     M790/M793/C797 move 2.9 Å from the crystal and 3.1 Å between poses. A pose is drawn with
     its side chains where Vina turned them; AutoDock merges a side chain's non-polar
     hydrogens away, so those are hidden rather than left behind. Pose JSON moved from a
     positional list of six to named keys (the old form still reads), and the focus/pose
     builders moved out of `workspace/session.py` into `workspace/focus.py` to stay inside the
     1,000-line ratchet.
     **Covalent docking is not Vina's to give:** 1.2.x has no covalent mode and its FAQ lists
     it as planned, so it waits for Gnina (1.3 has `--covalent_*`), agreed with the user
     2026-12-06.
     **Gnina, G0 and G1 done 2026-12-22** ([dock/g0-review.md](dock/g0-review.md)): the gates
     frozen against the real `gnina v1.3.3` (never bundled — one Linux-only CUDA file of
     1.9 GiB — so it is an optional external program, run through WSL on Windows, natively on
     Linux and not at all on macOS, and it needs its CUDA libraries named as well as its path).
     It redocks 80U into 5GNK at **0.66 Å against the bundled Vina's 1.11 Å**, for the same
     time on a GPU and 1.34× without one, and its network reorders the poses by `CNNscore`
     rather than energy. G1 is the Qt-free engine `apps/viewer/dock/gnina.py` (`Program`,
     `Options`, `dock_one`, `score_only`), poses read back as SDF so Meeko is out of that path,
     and `vina.Pose` grew `cnn_score` and `cnn_affinity` for both engines to share. Gnina has
     **no `--energy_range`**: `Options.min_rmsd` replaces it.
     Next: G2 (the two settings entries), G3 (one worker on a GPU), G4 (the Engine row and the
     CNN columns), G5 (covalent docking), then ensembles, pocket detection, PLIF across poses.
3. **Native preparation** (base install, high priority; plan approved 2026-11-11 in
   `docs/PREPARE_PLAN.md`).
   - **Progress:** P0 (benchmark) and P1 (repair, hydrogens, flips, His states, rotors;
     `pipeline.prepare`) done 2026-11-12, at Reduce's accuracy or better
     (`docs/prepare/p1-review.md`). P2 (titration: Asp/Glu/His/Lys/Tyr/Cys/N-terminus states
     at a pH, pKa values and populations) done 2026-11-12 at PROPKA's accuracy on PKAD-R, off
     by default (`docs/prepare/p2-review.md`). P3 (ligand protomers and tautomers, pocket
     waters, metal coordination) done 2026-11-13. **P4, the UI, done 2026-11-14: Protein ▸
     Prepare… and its report panel**, applied as one undoable edit and saved with the document.
     **2026-11-15: Protein ▸ Inspect…**, the same preparation laid out to review before it is
     applied: each repair can be left undone, each site's state, alternate location and
     crystal water overruled (`Decisions`, pinned states re-solved around), Re-survey, Apply as
     one edit, and the report records what was chosen by hand. The ⚠ rule is one function
     (`pipeline.warns`) for the report and the review. A one-click "use the other choice" on a
     report line was planned and dropped: Inspect is the route.
     **2026-11-19: titration judged on states, not pKa values**
     ([`prepare/p5-review.md`](prepare/p5-review.md)). On the neutron set, with a benchmark of
     states (`scripts/review/prepare_states.py`), titration still does not beat titration off:
     0.884 against 0.893 on the test half. That holds even with PROPKA-style determinants and a
     per-type threshold a group must pass to leave its form in water. So titration **stays off
     by default**. A titrating His now keeps P1's hard clash on its neutral states.
     **Kept options**, each to be run through that benchmark as a benchmark-only tool before
     anything is built:
     - Poisson–Boltzmann titration;
     - an ML protein-pKa model;
     - constant-pH MD for the sites marked ⚠ (in the OpenMM worker).

     Also next: the receptor export for docking (phase 2).
   - **Repair:** missing heavy atoms and caps from the CCD templates; a residue missing alone
     built (done 2026-11-15). **Loops of 2 to N residues closed** by CCD on Ramachandran-sampled
     backbones, with side chains from the templates and relaxed by Minimize (plan approved
     2026-11-19 in [LOOPS_PLAN.md](LOOPS_PLAN.md): L0 a benchmark of cut loops against
     PDBFixer, L1 the Qt-free closure, L2 Prepare, Inspect and the dialog, L3 measured before
     it is on by default; N set by L3, about 8–12). **L0–L2 done 2026-11-25**: on by default up
     to 8 residues ([loops/l0-review.md](loops/l0-review.md)); L3's run by hand in the app is
     left. Longer gaps and missing terminal tails stay
     capped and marked ⚠.
   - **Hydrogens and states, protein and ligand together:** one coupled site graph covers His
     tautomers, Asn/Gln/His flips, titratable residues, OH/SH/NH₃ rotors, pocket waters, metal
     sites and the ligand's protomers and tautomers. Ligand states come from chemsuite pKa (U4).
     Desolvation, Coulomb and hydrogen-bond terms act across the interface, so each side's state
     depends on the other's. It is solved exactly per cluster, with populations; near-ties are
     marked ⚠ and become receptor ensembles for docking or separate runs for MD.
   - **Measured first:** benchmarked against neutron structures, PKAD-2, Reduce, PROPKA3,
     Protoss (public PDB IDs through ProteinsPlus) and, optionally, MOE Protonate3D before it
     becomes the default. propka stays as a cross-check.
   - **Relax after preparation** is now §7.0g, planned in [SIMULATE_PLAN.md](SIMULATE_PLAN.md):
     a staged, restrained minimisation of the whole complex in OpenMM's own interpreter (ff14SB +
     Sage 2.3 in GBn2), on by default when the worker is set; no in-app MMFF tier.
4. **Editing** (every edit one undoable step). *Done 2026-11-12, ahead of the rest: delete,
   element and charge, rename and renumber, with the Sequence window's kind rows to pick out
   waters and ions.* **The Editor pane, 2026-12-21:** elements, charges, 26 functional groups
   placed in an atom's stead (their geometry RDKit-embedded once, turned about the new bond for
   room) and bond orders picked by clicking a bond's collar in the view, which takes turns with
   Ligand ▸ Torsions for the view's one collar layer. Still to do: waters beyond X Å;
   move and rotate a ligand; collapse alternate locations; split and merge;
   protonation states and flips by hand; mutations from a rotamer library (licence checked)
   with the fewest clashes; Edit in Sketcher with an MCS-constrained re-embed back into the
   pocket.
5. **MD** (OpenMM in its own interpreter). Phased in [MD_PLAN.md](MD_PLAN.md) (approved
   2026-12-02); **D0, the engine and the M5b gate, built 2026-12-03** — explicit solvent and
   counter-ions, minimise/heat/equilibrate/produce with a Langevin thermostat and a Monte Carlo
   barostat, DCD frames read back by a numpy reader of our own so a saved run opens without an
   OpenMM environment, and the fitted measurements a gate needs; the M5b gate passed on
   2026-12-06. **D1, the run in the app, built 2026-12-07**: Tools ▸ Simulate… in the viewer and
   a Simulations pane, each run's record kept with the document and its frames in the cache
   folder, on a job lane of its own beside the queue. **D2, playing a run, built 2026-12-07**:
   its frames step on the protein in the models bar, fitted on Cα, growing while the run goes.
   **D4, analysis, built 2026-12-07**: Analyze… gives a frames table (RMSDs, interactions per
   frame) with a line plot, colors by RMSF and adds the ligand's pose clusters as rows.
   **Trajectory Analysis T1, built 2026-12-10** ([MD_ANALYSIS_PLAN.md](MD_ANALYSIS_PLAN.md)):
   a pane of measures each protein keeps with the document — RMSD with its own fit atoms and
   reference, RMSF, distances, angles and dihedrals between atoms or centroids, D4's analysis as
   the Overview — on atoms typed in the selection language or taken from the viewer, matching
   cpptraj within 1e-4 Å; T2 (interaction occupancy) and T3 (stability and structure) followed, and
   **T4 (PCA, cross-correlation and playing a component; several runs of one protein; selections
   read on every frame), built 2026-12-12**; Build System S6 (rectangular and hexagonal boxes,
   edges for every shape, Align to Box, padding to the face) built 2026-12-13. **D3,
   restraints from a selection, built 2026-12-07**: holds, freezes and distances kept on the
   protein, drawn in the view and on for the whole of every run. **D5, checkpoints and the GPU
   per run, built 2026-12-08**: Resume and Extend… from a portable checkpoint, and a Platform
   choice per run down to the GPU. **The System Builder (S1–S5), built 2026-12-10**: every
   condition of a run a choice (ensemble and pressure, heating, each restraint and its
   release, the integrator, the nonbonded settings), four water models and five cations,
   Tools ▸ Build System… with its systems kept with the document, and the periodic box and
   its solvent drawn over the protein, before a run and while one plays. D6 is a bonded
   metal model. The rest of this entry is what
   those phases cover: system setup (amber14 or CHARMM36 with GAFF2 or
   OpenFF; explicit or implicit solvent; ions); **restraints from any selection** (positional
   with a force constant, distances between picked atoms, frozen atoms), saved with the setup
   and drawn in the view; minimise, heat, equilibrate and produce, resuming from checkpoints and
   using the GPU when present. Results: the trajectory in the models bar, RMSD, RMSF per residue
   (cartoon coloured by it), ligand RMSD and interaction occupancy as rows for the line plots,
   and clustered representative frames as rows. Trajectories live beside the document.
   **Metal sites need a real force-field model** (added 2026-11-24): minimization holds each
   transition metal's contacts at the distances Prepare left them and keeps its other
   neighbors from closing in, because a bare nonbonded Zn²⁺ pulls an anion and its neighbors
   in (the carbonic anhydrase sulfonamides, SIMULATE_PLAN M5a). Restraints are enough for a
   minimization but not for MD: a bonded model (MCPB.py-style parameters for each site) or a
   cationic dummy-atom model, chosen per metal, measured on the P0 metal entries.
6. **Binding free energy.** MM-GBSA/PBSA rescoring of poses and trajectories first; then
   relative binding free energy (openfe) with an atom mapper, network setup and convergence
   checks that refuse to report a number that has not converged.
   **The end-point half is planned 2026-12-11** in [GBSA_PLAN.md](GBSA_PLAN.md), phases G0–G4:
   GBn2 in the app's own OpenMM worker (no AmberTools), **no entropy term** and the number
   labeled ΔE rather than ΔG, scoring **docked poses first** (G2, on the Poses pane's existing
   rescore machinery) and an **MD run's frames next** (G3). G0 (sources, the comparator and the
   proposed gates) is done: [gbsa/g0-review.md](gbsa/g0-review.md), measured against
   AmberTools' `MMPBSA.py` with both sides reading the same Amber topologies — the MM terms
   agree to 0.001 kcal/mol and GB to 0.11, and the one real difference is the nonpolar model,
   so G1 uses our own Shrake–Rupley areas at Amber's surface tension instead of OpenMM's ACE.
   **Its gates are not yet approved.** The alchemical half gets its own plan.
7. **Optional add-ons, if the team asks:** local folding (Boltz or ESMFold: multi-GB weights and
   a GPU), ML charge models to avoid AmberTools' conda-only AM1-BCC, metadynamics.
8. **Annotate** (added 2026-12-08 as Family Regions, renamed 2026-12-21). The
   structure is recognized as a family member and its landmarks are found and colored: for
   kinases the P-loop, β3 Lys, αC helix and Glu, gatekeeper, hinge, HRD, DFG, activation loop
   and APE. It works offline, by aligning each
   chain to a profile from chemsuite's own shipped seed data. The regions are listed under their
   chain in the Structures list and kept with the document. Kinase conformation (Modi & Dunbrack) comes next,
   then GPCRs, nuclear receptors and proteases. **Plan approved 2026-12-08** in
   [FAMILY_PLAN.md](FAMILY_PLAN.md), phases F0–F6; F0 (licences and benchmark), F1 (the Qt-free kinase
   engine), F2 (Structure ▸ Annotate: kept, colored, listed) and F3 (kinase conformation,
   Modi & Dunbrack) are done (2026-12-10), and F4 (class A GPCRs, Ballesteros–Weinstein
   numbering; 2026-12-21, [families/f4-review.md](families/f4-review.md)), F5 (nuclear
   receptors, [families/f5-review.md](families/f5-review.md)) and F6 (trypsin-, papain- and
   pepsin-like proteases, [families/f6-review.md](families/f6-review.md)), both 2026-12-21, and
   F7 (GPCR classes B1, B2 and C, [families/f7-review.md](families/f7-review.md)), F8 (class F,
   [families/f8-review.md](families/f8-review.md)), F9 (class C's Venus flytrap,
   [families/f9-review.md](families/f9-review.md)) and F10 (Ras-like small GTPases,
   [families/f10-review.md](families/f10-review.md)), 2026-12-21.
9. **Density maps** (added 2026-12-09, from [GAPS.md](GAPS.md) §6). Electron density and cryo-EM
   maps over a structure: fetched from PDBe or EMDB, or opened from a local CCP4/MRC file,
   contoured as a wire frame or a surface, carved around the selection, kept with the document by
   path, and moved with the protein on a superpose; then real-space correlation per ligand, as
   a column. gemmi, already a dependency, reads the maps. **Plan approved 2026-12-09** in
   [DENSITY_PLAN.md](DENSITY_PLAN.md), phases V0–V5; V0 (sources, measurements and proposed
   gates) is done, its gates approved 2026-12-10 in [density/v0-review.md](density/v0-review.md);
   V1, the Qt-free engine (`chemsuite/apps/viewer/density/`), is done and meets them;
   V2 and V3 (File ▸ Open Map… and Fetch Map…, Display ▸ Density, kept with the document) are
   done (2026-12-10); V4 (real-space correlation per ligand) is next.


**Done (2026-11-10): 3D plots on QRhi.** The 3D scatter and landscape plots moved off
pyqtgraph.opengl onto Qt's RHI, as the Structure Viewer's 3D view already was, and PyOpenGL
left the dependencies. Each system now draws with its own graphics API: Direct3D 11 on
Windows (with WARP, its built-in software renderer, behind it, so it draws on any PC,
virtual desktops included), Metal on macOS, and OpenGL on Linux. A start-up check greys 3D out
with the reason where the graphics cannot start.

**The order, rewritten against the code 2026-12-02.** Steps 1–3 and 5–6 of the original list
are done: Settings (window and custom-theme editor), jobs and the log (§2–3), search and
filters (§4), and the table power tools and SAR work of §5 and §6 Tier 1, bar the items each
section still marks open. **Packaging was step 4 and is still untouched** — no PyInstaller,
Briefcase or Nuitka anywhere in the tree — so it has slipped behind a year's worth of features
and is now the oldest unstarted thing on this roadmap.

What is left, in the order it is worth doing:

0. **Plots to industry standard** (§7.0j, added and started 2026-12-10): log axes first, then
   dose-response curves, the heatmap and observed vs predicted.
1. **CYP inhibition** (§6 Tier 1, §7.0f phase C): the scripts are written, the model and the
   tool are not. It finishes a feature already half in the user's hands.
2. **The pharmacophore work in flight** (§7a 2): H4 (`.ph4` and `.pml`), H5 (matching in the
   pocket), H6 (ligand-based elucidation, gated), then **the table and library screen** that
   closes §6 Tier 2.
3. **Packaging and a pilot build** (phase 8 of `PLAN.md`). Everything below benefits from real
   feedback, and nothing below blocks it.
4. **Import from Database** (§6 Tier 2, [DATABASE_PLAN.md](DATABASE_PLAN.md), approved
   2026-11-12 and not started), then the rest of External data.
5. **MD** (§7a 5), which also unblocks §7.0g's M5b gate and so Prepare's Minimize being on by
   default, and then **free energy** (§7a 6). The largest piece left by far. Phase **D0 (the
   engine, no UI) is built** (2026-12-03, [MD_PLAN.md](MD_PLAN.md)), its gate passed
   (2026-12-06), and **D1 (Tools ▸ Simulate… and the Simulations pane), D2 (playing a run),
   D3 (restraints from a selection) and D4 (analysis) are built** (2026-12-07), and **D5
   (checkpoints and the GPU per run)** (2026-12-08). D6 (a bonded metal model) follows.
6. **Docking's second half** (§7a 2: Gnina, ensembles and consensus, covalent docking with it,
   pocket detection and druggability, PLIF across poses) and **the rest of
   protein editing** (§7a 4). Flexible side chains are done (2026-12-06).
7. **The remaining small polish**: the Browser's sort, size and pinning, the cluster browser, Jarvis-Patrick and sphere
   exclusion; §6's Duplicate Document and Macros; §7.0h's PCoA; CoMSIA; Confab.
   **Chrome done 2026-12-06:** every resizable gap is one width (`ui/shell/metrics.py`, a
   ratchet holds it: a splitter's handle was 4 px and a dock separator 6), and the workbench has
   its own two-zone status strip (`apps/viewer/ui/status_strip.py`) — a protein's news at the left,
   the hovered atom at the right — with `tool.say()` routing a protein's news there and the
   table's to the window.
8. **What REINVENT4 still does not expose** (§7.0i's audit of 2026-12-02), as the team asks for
   it.

## 8. Open questions

- Which tier 2 and 3 features does the team use most? This decides how far up the order
  External data and the optional add-ons belong.
- **Branch protection on `main`** (changes only through a pull request with green CI): noted
  2026-11-10, not turned on yet. Revisit with the pilot build.
- **When does packaging happen?** It was step 4 of the old order and never started, while the
  table power tools it was meant to wait for are now done. It is step 3 above; the question is
  whether it goes ahead of the pharmacophore work instead.
