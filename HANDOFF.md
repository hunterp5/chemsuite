# Handoff: open work (updated 2026-12-23, on the Mac)

The rules live in `CLAUDE.md`. This file holds only what is open, so the next session on the other
machine can pick it up; an item leaves when it is done. What was built, measured and found is in
[docs/HISTORY.md](docs/HISTORY.md) (the handoff as it stood on 2026-12-23) and in each plan. Items
older than December were carried over from there and not all rechecked.

## Next, by area

- **Suite structure** (reviewed 2026-12-23). Agreed as the order of work, after the rules, docs and
  American spelling:
  1. the viewer's `density` ↔ `look` import cycle (move `density/contour.py` into `look`), and a layer
     test for the viewer's engine like `TABLE_LAYERS`;
  2. renames: `table/document/tools.py` → `tool_api.py`, `table/document/workspace.py` →
     `open_document.py`, `viewer/chem` → `viewer/ligands`, and `viewer/commands/tool.py` split into
     `window.py`, `open_panes.py` and `structures.py`;
  3. `table/analysis` split into `statistics`, `chemspace`, `reactions`, `structures` and `column_math`,
     with `fingerprints.py` to `descriptors`.
  Later: group the 46 files of `viewer/ui`. Nothing in the app imports `viewer/prepare/fixes.py`: it is
  the engine of `docs/INSPECT_PLAN.md`, to be finished or removed (the user's call).
- **3D pharmacophores** (`docs/PHARMACOPHORE_PLAN.md`): gates 2 and 3 are open with a measured gap,
  CDPKit enriching about twice as hard; `docs/pharmacophore/h7-review.md` names where to look first.
  H5 (matching in the pocket) and H6 (elucidation) are not started.
- **Gnina docking** (`docs/dock/g0-review.md`): G0 and G1 done; next G2, two `external_tools.py`
  entries (the binary and its libraries folder), then G3 (one worker on the GPU), G4 (the Engine row,
  CNN columns) and G5 (covalent). Check every flag taken from Vina against the real binary: gnina has
  no `--energy_range`.
- **Protein surfaces** (`docs/SURFACE_DETAIL_PLAN.md`): phase 1 of 6 done. Phase 2, the exact surface,
  starts with a defect: `look/surface.py::_signed_distance` rounds centers to the grid, which makes
  false bubbles inside the protein.
- **MM/GBSA** (`docs/GBSA_PLAN.md`): G2 is built; G3 (the average over a run's frames), scoring a table
  column and the pre-score minimization are not. `GbsaSpec.minimize` exists but does nothing yet.
- **Density maps** (`docs/DENSITY_PLAN.md`): V4, real-space correlation per ligand.
- **Sketcher** (`docs/SKETCHER_PLAN.md` §9): K5, the chemist's aids. From K4: hashes in pictures are
  spaced by whole gaps and have round ends; exporting in a journal's style forgets the Custom sizes.
- **MD** (`docs/MD_PLAN.md`): D6, a bonded metal model (Phase C, its own plan). 4N3M, 6NAF and 6FFT
  still lose their ligand in equilibration; 4N3M waits on the biological assembly
  (`docs/prepare/holistic-review.md`).
- **Preparation:** length-1 gaps are not benchmarked; Minimize fails on 1I1J's partial N-terminal Met.
  The P2 mark fails (`test_chemsuite_pka_values_match_propka`, `-m bench`: RMSE 1.48 against PROPKA's
  1.33); refitting with `pkad_review.py fit` is the likely fix. Titration stays off by default.
- **Sites of metabolism, Phase C** (`docs/SOM_PLAN.md`): CYP inhibition has data and a baseline. 3D
  shading in the Browser is not built: decide first whose atom numbering governs in 3D.
- **TMAP:** at 250k compounds the small separate trees sit in a thin strip beside the giant one
  (`pack`).
- **SQL import** (`docs/DATABASE_PLAN.md`): approved 2026-11-12, no code yet.

## Waiting on the user

- Surfaces: the proposed targets, and the go-ahead for phase 2.
- The hydrophobicity colors (purple to green) changed for atoms and cartoons too, not only surfaces.
- Sketcher: where text and colors are saved (K6), and the ChemDraw hotkey list.
- CYP inhibition: whether to ship 3A4 only, as the plan recommends.
- REINVENT's reaction filter: a box for retro SMARTS, a second template set, or leave it out.
- Torsion profile: a ligand whose bond orders were guessed gets its curve, marked as guessed.
- 2D-only work on a 3D column: `docs/conformers/scale.md`'s two options.
- OpenMM 8.4.0 with the PC's present driver, or 8.6 with a newer one.

## Owed by hand, in the app

- **The two programs:** press Protein, close the table, open it again and press Protein (it comes back
  to the same viewer); each window comes to the front when the other asks.
- **Pharmacophores:** build one for 80U in 5GNK, screen a few rows with poses kept, see it in the
  Browser; export both formats and read them back.
- **Docking:** a run on an ensemble column (one conformer each by default), flexible side chains, and
  Rescore with MM/GBSA on a prepared protein: panel, tooltip, clipboard and Copy to Table.
- **MD on 5GNK:** 1 ns, played while it runs, stopped near 0.4 ns and resumed, extended by 0.5 ns;
  chemsuite closed mid-run and Resume; restraints (hinge, a distance, a frozen loop); Analyze….
- **Trajectory Analysis on 4UJ1:** Ligand Interactions, the Stability preset, PCA and DCCM, play PC1,
  two runs ticked, a count of waters near the ligand.
- **System Builder:** each new box shape built, drawn and simulated for a few ps.
- **Preparation:** Prepare, Inspect, and Prepare + Minimize on an 8-residue gap and on 181L.
- **Alignment:** fetch 1ATP and AlphaFold's P17612, align, superpose on the pocket with a docked run and
  linked rows, undo, save and reopen.
- **Torsions:** the profile in the viewer's pane; Fix Bad Torsions in the Browser and on a column.
- **Surfaces pane** and **Open Recent** in the viewer: not tried yet.
- **Table tools:** the four Similarity dialogs; Generate's objective grid without Permeability; Prepare
  Reagents from a file into R-Groups on a Core; a similarity file screen with 3D on, canceled midway
  (known gap: its second stage does not stop on cancel).
- **Conformers:** a 1k × 300 document, and conformer energies with 3D drawing.
- **Viewer basics:** 1D3Z's NMR models, labels, moving a pose from the sketcher, removing a protein then
  undo, WARP over RDP.
- **ChemDraw:** open what K2 writes (`samples/chemdraw-check`, on the PC) in a real ChemDraw.

## The two machines

- **After pulling the suite's folders (S6):** run `pip install -e .[dev]` again, and delete leftover
  `chemsuite/{simulate,protein}` and `tests/{simulate,protein}` folders. They hold only `__pycache__`
  but still import as empty packages.
- **Untested on macOS and Linux:** the two programs (S5) and the new folders (S6) have had no CI run.
- **Owed on the Mac:** `tests/core/test_children.py`, `tests/core/test_parallel.py` and
  `tests/ui/shell/test_exit.py` (process groups); `tests/apps/table/retro`; the focused-pocket cut on
  Metal; save and reopen of a window layout; gate 1 of the simulation plan (the osx-arm64 env).
- **On the Mac:** `pharm_bench.py fetch` fails with `CERTIFICATE_VERIFY_FAILED`; `curl` the file into
  `samples/pharmacophore/download/` first.
- **On the PC:** gnina is in WSL at `/usr/local/bin/gnina` and needs
  `/home/hp/miniconda3/envs/gnina-cuda/lib` on `LD_LIBRARY_PATH`. OpenMM is
  `C:/Users/hunte/miniforge3/envs/cs-sim-m0/python.exe` (`CHEMSUITE_OPENMM_PYTHON`). REINVENT is the WSL
  env `reinvent4`, its priors in `~/reinvent/priors`.

## Known failures

None is investigated again unless the user asks. Details are in `docs/HISTORY.md`.

- **Intermittent, all systems:** `test_jobs.py::test_idle_worker_processes_end_and_come_back` and
  `test_plot_tool.py::test_a_canceled_network_is_never_docked`.
- **Windows, `pytest -n`:** workers sometimes die with an access violation in shared GUI teardown
  (`tests/gui.py`), in `theme.py` `_set_style`, or in the viewer's `commands/md` and `commands/dock`
  tests, and the run may hang at 99%. Rerun the files that matter with `-n 0`.
- **macOS, intermittent:** a test process dies with a segmentation fault in shiboken's
  `mainThreadDeletionHandler`, in a main window's event (seen twice on 2026-12-23, one of them in
  `commands/md/test_minimize_ui.py`). PySide deletes there what another thread let go of.
- **macOS CI:** `test_sites.py::test_the_shipped_model_reproduces_the_golden_scores` differed by 0.0066
  on arm64. It passes on this Mac (2026-12-23).

## Found, not fixed

- `scripts/screenshot.py` stops at `window.edit_current_structure()`, which no longer exists.
- Edit ▸ Select All after clicking a column header stays in column mode: Delete Selection does nothing.
- The Layout and Log buttons keep white text after switching to the light theme while running.
- With ~50,000 scattered rows selected, scrolling a page takes ~110 ms and a Ctrl+click ~0.5 s.
- A run's cluster row keeps its frame's index, not its time, so after an early stop of a very long run
  the jump can land on the wrong frame.
- An NMR model whose atoms differ from the first is dropped with only a log line.
- Save Protein As (mmCIF) drops the file's `_chem_comp_*` tables, so an unknown ligand reopened offline
  has its bond orders guessed.
