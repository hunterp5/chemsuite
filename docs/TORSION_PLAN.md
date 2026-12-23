# Torsion Explorer: each rotatable bond checked against crystal statistics

Planned 2026-12-10. Q0 done 2026-12-11 ([torsions/q0-review.md](torsions/q0-review.md)), its gates
frozen; Q1 done 2026-12-11 ([torsions/q1-review.md](torsions/q1-review.md)), every gate passing;
Q2, Q3 and Q4 done 2026-12-11. Q5 is next.

## Context

A tool in the spirit of DataWarrior's Torsion Explorer. It takes a 3D structure and, bond by
bond, compares each torsion with what crystal structures show for that kind of bond. Each bond
gets a colored marker: green (common), amber (rare) or red (almost never seen).
The 2026-12-02 survey of what chemsuite lacked named torsion strain as "a cheap, high-value screen that catches physically
implausible docked poses". Nothing in the tree reports per-bond results: CONFORGE uses its own
torsion library inside conformer generation, but only there.

Decided with the user (2026-12-10):
- **Data: our own library, mined from COD.** DataWarrior's statistics come from the CSD, which
  can't ship. The Hamburg Torsion Library 3.0 is in an ACS supplement that states no license. The
  Crystallography Open Database is CC0, and its molecule collection (molecules.crystallography.net)
  provides one 3D SDF with bonds per entry, so no bond perception is needed. The original
  authors are credited in a NOTICE, as with Pfam and UniProt.
- **Home:** a torsion mode in Data ▸ Browser's 3D view, plus Chemistry ▸ 3D ▸ Torsion Strain…, which
  writes columns to the table.
- **Extras, all in:** strain columns for sorting and filtering, a drag-to-rotate what-if, a
  conformer-ensemble view, and Fix Bad Torsions.

## Approach

### The engine: new Qt-free package `chemsuite/chem/torsions/`
- `bonds.py`: rotatable bonds. These are acyclic single bonds between two heavy atoms that each
  have another heavy neighbor. Amides are kept, so a cis amide is flagged. Symmetric terminal
  rotors (CH3, CF3, tBu) are dropped. Each bond's reference atoms are picked from canonical ranks
  within its fragment. Each bond also gets a symmetry fold: 360°, 180° or 120°, depending on
  whether the side groups are equivalent.
- `keys.py`: an environment key for each bond, built from canonical atom types of the bond atoms
  plus one or two shells of neighbors. Keys are generated automatically, the way DataWarrior does,
  so there are no hand-curated SMARTS whose license would need checking. The key has three levels,
  most specific first: two shells, one shell, then a generic hybridization pair (sp3–sp3,
  sp2–sp3, and so on). A level is used only if it has enough observations (n ≥ 50, tuned in Q0).
- `library.py`: loads `torsions/data/torsions.npz` (smoothed 5° histograms) and `manifest.json`
  with `allow_pickle=False`. Given a key, it returns the histogram plus the level used and n.
  `weights.py` pins the files by size and SHA-256, the same pattern as the Uni-pKa weights.
- `score.py`: for each bond, the angle, the histogram value p(θ) relative to the highest peak,
  and a class. Green means p(θ)/peak is at or above a set level, amber means it is lower, and red
  means it is near zero. The levels are calibrated in Q0, not guessed. Each bond also gets a
  statistical strain of −RT·ln(p/peak), and the molecule's strain is the sum. That is labeled
  "statistical", never kcal/mol of real energy. A bond whose key matches nothing is gray
  ("no data"). It works for one conformer or for every conformer of a cell.
- `fix.py`: sets a red torsion to its nearest peak (`rdMolTransforms.SetDihedralDeg` on the
  smaller side). It then minimizes with MMFF94 while that torsion is held
  (`MMFFAddTorsionConstraint`), using UFF where MMFF has no parameters as `chem/conformers/etkdg.py`
  does. The fix is accepted only if no other bond turns red.

### The library build: `scripts/build_torsion_library.py`
- Reads COD's SDFs from local shards (`samples/torsions/cod/`), which are never committed.
- Keeps entries COD marks valid with no issues, and their organic components of 4 to 100
  heavy atoms. An R-factor filter (0.05 or less) waits on COD's metadata (see the Q0 review).
- Mines torsions by key and smooths them with a von Mises kernel. It then writes the npz and
  manifest, plus a `NOTICE.txt` that credits COD (CC0) and the original authors. Target size is
  under about 10 MB.
- A held-out 10% of COD entries are never mined; Q0 uses them for calibration. They stay out
  of the shipped library (decided 2026-12-11), so they remain a test set.

### Browser torsion mode
`apps/table/browser/panel.py` is at 889 lines, close to the 1,000-line ratchet, so the mode goes in new
modules with small hooks in `panel.py`, `controls.py` and `scene3d.py`.
- `app/viewer/torsion_scene.py`: a colored **collar** on each rotatable bond. It is a wider, short
  cylinder over the middle of the bond, so atoms and bond orders stay visible. It is added as an
  extra part through the existing cylinder rows (`chem/molview/geometry.py` `_cylinders`, which takes a
  color for each half). The picked bond's collar is drawn thicker.
- `app/viewer/torsion_pane.py`: a docked pane next to the 3D view.
  - A list of the bonds, worst first: atoms, angle, class, strain, which key level matched, and n.
  - The picked bond's histogram (polar or linear, depending on the 360° or folded range), with
    a marker at the current angle.
  - **What-if:** drag the marker along the histogram to rotate that bond live in 3D, on a copy
    of the conformer. The collar's color updates as you drag, and Reset puts the angle back.
    Clicking a bond in 3D picks it, using the existing atom picking in `chem/molview/pick.py`.
  - **Ensemble:** when the row has several conformers, each conformer's angle is drawn as a tick
    under the histogram, along with the share of conformers that land in green.
  - **Fix Bad Torsions:** applies `fix.py` and appends the result as a new conformer in the cell,
    through `ToolContext`.
- `state()` and `restore` save whether the mode is on and which bond is picked, so documents
  reopen exactly as saved.

### Table tool: Chemistry ▸ 3D ▸ Torsion Strain… (`chemsuite/apps/table/tools/torsions/`)
- A kit `ToolDialog` with these sections:
  - Input: the 3D column and the rows.
  - Method: score the first conformer, or every conformer (and report the best or the mean).
  - Output: the columns to write.
- Columns written: Torsion Strain (statistical), Red Bonds, Amber Bonds, and Worst Bond (for
  example "C7–N8 152°").
- It runs per row through `ctx.run` in the process pool. If cancelled, finished rows are kept
  (`Cancelled(partial)`, `keep_partial=True`).
- Each conformer's strain is also stored as a conformer property, so the Browser's conformer list
  (`apps/table/browser/conformer_list.py`) can show it next to the energy.

### What is reused
- Cylinder rows, scene parts and picking: `chem/molview/geometry.py`, `chem/molview/pick.py`, and
  `apps/table/browser/scene3d.py` (`scene_parts`, `Look`).
- Measuring dihedrals: `chem/molview/measure.py`.
- The MMFF/UFF fallback pattern: `chem/conformers/etkdg.py`.
- The dialog kit: `ui/widgets/dialogs/kit.py`. The tool pattern follows `apps/table/tools/conformers/`.
- Pinning shipped data: `chem/ionization/unipka/weights.py`.

## Phases

- **Q0: benchmark and licenses first.**
  - Confirm that COD's molecule collection is CC0 and what its credit line asks for.
  - Build a first library and write `docs/torsions/q0-review.md`.
  - **Done 2026-12-11.** The measurements, the proposed gates and what changed from the draft
    below are in [torsions/q0-review.md](torsions/q0-review.md). The draft's random-turn
    distortion gate became two physics-based ones (eclipsed sp3 C–C, amide turned 90°).
    `scripts/review/torsion_bench.py` is a script, like the conformer bench, not a pytest set.
    COD's SDFs are synced into WSL and packed as shards in `samples/torsions/cod/`.
  - Draft gates, superseded by the review's:
    - Held-out COD bonds: at least 95% not red.
    - Wang et al.'s 3,354 PDB crystal ligands (already used by the conformer bench), checked
      for measurement only: at least 85% of bonds green, under 3% red.
    - Distorted poses (one bond rotated 60–120° off) are flagged red or amber.
    - Coverage: at least 90% of drug-like rotatable bonds match a non-generic key level.
    - Speed: 1,000 molecules scored in under 2 s.
- **Q1:** the engine (`bonds`, `keys`, `library`, `score`) and the shipped data, with tests.
  Coverage is Q1 work (the user's call, 2026-12-11): at least 90% of Wang's ligand bonds read
  with their neighbors (one or two shells), against 74.6% in Q0. Candidates: a level between one
  shell and the bond atoms (neighbors typed by element and aromaticity only), pooling counts
  across levels, PDB-bound ligand statistics. Also in Q1: a wider kernel or per-level threshold
  for sp3–sp3 keys (the red CH2–CH2 bonds), one more try at COD's R-factor metadata, and the
  Wang half split in `scripts/review/torsion_bench.py`. Every frozen gate is measured again
  after these changes.
  **Done 2026-12-11:** a coarse-neighbor key level took coverage to 94.2%, κ = 20 eased the
  sp3 chains, and every gate passes on Wang half B; COD's R-factor metadata is still
  unreachable ([torsions/q1-review.md](torsions/q1-review.md)).
- **Q2:** Browser torsion mode: collars, the pane, the histogram, picking.
  **Done 2026-12-11.** `apps/table/browser/torsions.py` (`TorsionBar`, `TorsionPlot`), collars from
  `chem/molview/collars.py` through a `decorate` hook in `scene3d.scene_parts`, so they are built
  from the molecule exactly as drawn. Clicking an atom picks the rotatable bond through it,
  stepping on with each click. Found while building: PDB ligands' carboxylic acids can read red
  because which O carries the H is arbitrary there; a fold for resonance-equivalent atoms is a
  later fix.
- **Q3:** the table tool, the strain columns, and conformer properties.
  **Done 2026-12-11.** `chem/torsions/batch.py` grades cells in one thread (about 1 s per 1,000
  ligands read from cells), first conformer or least strained; `apps/table/tools/torsions` writes Torsion
  Strain, Red Bonds, Amber Bonds, Worst Bond (only when red or amber) and Least-Strained
  Conformer, keeping finished rows on cancel. Changed from the plan: each conformer's strain is
  not stored as a conformer property but computed live for the Browser's conformer list
  (`score.conformer_strains`, every conformer in one numpy pass: 3 ms for 300), so nothing is
  written into the structures.
- **Q4:** the what-if drag and the ensemble view.
  **Done 2026-12-11.** Dragging across the histogram turns the picked bond on a copy drawn in
  place of the row's (`chem/torsions/rotate.py` `turned`: a rigid turn of the smaller side, set on
  the quadruple the score reads, so the angle shown is the angle dragged to), through an
  `adjust` hook in `scene3d.scene_parts` applied after aligning. Reset Angle, another bond,
  conformer or row puts it back; the turn is saved with the document. The ensemble is a rug of
  ticks under the grade band, colored by grade, with "k / n green" (`rotate.ensemble`). The plot
  moved to `app/viewer/torsion_plot.py` (now `ui/widgets/torsion_plot.py`, shared with the
  Macromolecule Viewer); `panel.py` grew by 3 lines (918).
  **Redesigned 2026-12-11 (the user):** no bond list and no side pane. The pane sits under the
  view: one line with the totals, and once a bond is picked its details (angle, grade, strain,
  basis, seen, conformers green) and its histogram. Bonds are picked by clicking them
  (`chem/molview/pick.segment_hit`, through `MolRenderer.click_claimer`) or one of their atoms.
- **Q5:** Fix Bad Torsions.
  **Done 2026-12-16.** `chem/torsions/fix.py`: each red bond, worst first, is turned to the peak of
  its own histogram nearest its angle (`peaks` finds the maxima that reach the green threshold
  and refines each between bin centers with a parabola), then the conformer is relaxed with
  MMFF94 — UFF where MMFF has no parameters — while every bond turned so far is held with a
  torsion constraint. A turn is kept only if it leaves fewer red bonds and turns no other bond
  red; the rest are reported as `refused`.
  - Two surfaces, decided with the user before building: **Fix Bad Torsions** in the Browser's
    torsion pane, which draws the fixed conformer in place of the row's through the Q4 what-if
    hook (the table is never changed, as Q4 settled, and Reset Angle puts it back), and
    **Chemistry ▸ 3D ▸ Fix Bad Torsions…** (`apps/table/tools/torsions/fix_dialog.py`, `batch.fix_cells`),
    which fixes every conformer of every row into a new 3D column or back into the source,
    with an optional Bonds Fixed count. The plan's older line about appending a conformer to
    the cell from the Browser was dropped for this reason.
  - Changed from the plan: the Browser's fix is saved with the document as a flag and re-run on
    the conformer drawn when the document reopens, since it is deterministic; a fix made once
    per molecule drawn is cached, so redrawing costs nothing.
  - Found while building: with a non-empty histogram there is always a peak at its highest
    point, so a red bond is only ever refused by the acceptance check — the "no peak" path is
    reached only by a histogram with nothing in it.
- **Q6: the strain profile beside the crystal histogram.** The crystal histogram says how often
  this *kind* of bond is seen at an angle; it cannot see that in *this* molecule the common angle
  puts two substituents into each other. A second curve on the same plot gives the molecule's own
  energy as the bond is turned: a relaxed scan (`chemsuite/chem/torsions/energy.py`), the torsion held
  at each of 36 angles, from two starts, while the rest of the molecule is minimized with MMFF94 (UFF
  where MMFF has no parameters), walked both ways around the circle from the pose and the lower
  energy kept. Read as Boltzmann weights it shares the histogram's 0-1 axis, and its -RT ln is the
  statistical strain the pane already reports. Grades, collars and columns stay crystal-based:
  this phase only shows. Q6a measures and freezes the gates
  ([torsions/q6-review.md](torsions/q6-review.md), `torsion_bench.py energy`); Q6b draws it in
  the Browser's pane and the Macromolecule Viewer's.
  **Q6a and Q6b done 2026-12-21; the gates were measured on half B and three of them miss,
  accepted by the user on 2026-12-22** rather than relaxed or bought back with a slower scan:
  start-dependence p90 (5.44 against 5) and both speed gates (2.69 s median against 2, 8.79 s
  p90 against 6, re-measured on a quiet machine, with half A re-run the same day as the control).
  Half B's ligands are the larger ones and the thresholds were frozen on half A; that is the
  likeliest reason, not a measured one. What makes the
  misses acceptable is that the curve only informs: no grade, collar or column is computed from
  it, it is scanned in the background on pick, and it is cached per conformer and bond.
  **Q6c done 2026-12-22**: the same curve in the Macromolecule Viewer's torsion pane.
  `LigandGrades` now keeps the molecule its grades were read from (`grade_ligand` built one
  through `ligands.to_mol` and let it go), so every graded torsion indexes straight into it;
  `panel.py` hands `LigandTorsions` the same `run` it hands `SurfaceLayers` and `DensityLayers`.
  - **Only a pick starts a scan.** `draw()` runs on every scene change and a playing run regrades
    each frame, so scanning from there would start a scan a frame and finish none.
  - **The grades are the whole invalidation scheme.** A profile is kept with the `LigandGrades`
    it was scanned on; the pane already keeps those per ligand against its structure, model,
    active atoms and pose SMILES, so a regraded ligand drops its curve with its grades and a scan
    that lands late is thrown away. Playing a trajectory therefore drops the curve each frame,
    which the user guide says.
  - A panel built without a runner shows the histogram and no curve, rather than scanning on the
    window's thread: the workbench always has a runner, so that case is a test.
  - A ligand with guessed bond orders gets its curve, with the same **Bond orders guessed** on
    its line (the user's call was not recorded; this is the recommendation it was started on).
- Later, optional: PDB-bound ligand histograms as a second set of statistics (bioactive poses as
  opposed to small-molecule crystals).
- **Collars in the Macromolecule Viewer. Done 2026-12-12.** View ▸ Torsions grades every ligand
  drawn, poses included, where it sits: `apps/viewer/ligands/torsions.py` (Qt-free, read through
  `ligands.to_mol`, a pose with its own SMILES), capped collars in `apps/viewer/look/collars.py`,
  and `apps/viewer/ui/torsions.py` for hover, click and the pane, with a read-only
  `TorsionPlot`. Changed from the plan: no bridge was needed, since the viewer reads the
  structure itself; atoms are named by the structure's atom names, as the viewer names them
  everywhere; guessed bond orders are graded and marked. `chem/torsions/graded.py` now holds what both
  views share.

## Constraints to respect
- `chemsuite/chem/torsions` is Qt-free: add it to the boundary test's Qt-free set.
- Tools work only through `ToolContext`.
- No helper text. Explanations of the classes and levels go in tooltips.
- American English everywhere.
- 3D is drawn with QRhi only, through existing cylinder rows. No new shader unless the collars
  need transparency (if so, it's rebuilt with `scripts/build_shaders.py`).
- `docs/USER_GUIDE.md` is updated in each phase's commit. All planned phases are built (Q0–Q6, 2026-12-22); what is optional and left is in [ROADMAP_VIEWER.md](ROADMAP_VIEWER.md).

## Verification
- Unit tests mirrored under `tests/chem/torsions/`. They cover:
  - Bond perception and symmetry folding on known molecules (biphenyl, amides, esters, tBu).
  - Key fallback.
  - A distorted conformer turning red.
  - The pinned SHA-256 of the data.
  - `fix.py` turning a red torsion green without creating another red one.
- GUI tests in `tests/apps/table/browser/` and `tests/apps/table/tools/torsions/`:
  - Collars match the classes.
  - The dragged angle changes the color.
  - State round-trips.
  - Cancel keeps partial results.
- Q0's bench numbers go into the review doc and the user guide.
- Each phase runs only its mirrored tests, plus a run of the app to take screenshots.
