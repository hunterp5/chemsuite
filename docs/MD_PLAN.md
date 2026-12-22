# MD plan: explicit-solvent dynamics on the simulation worker (approved 2026-12-02)

## Context

ROADMAP §7a 5 is the largest unbuilt piece of the protein workbench, and one debt makes it
urgent. [SIMULATE_PLAN.md](SIMULATE_PLAN.md)'s acceptance gate **M5b** — "a short
explicit-solvent MD (100 ps–1 ns) on each benchmark complex runs without instability and keeps
the ligand in the pocket" — has never been run, so **Prepare's Minimize is still off by
default** even though M5a's minimization metrics passed (2026-11-24, rerun 2026-12-01). M5b was
deferred in these words: it "needs solvation, ions, a thermostat and a production loop that
`chemsuite/apps/viewer/simulate` does not have yet, so it is planned with §7a 5".

The first phase here therefore pays both debts with one engine: it gives `chemsuite/apps/viewer/simulate`
the pieces every later MD feature needs, and it runs the gate that lets Prepare minimize by
default.

What this builds on, all of it already in the tree:

- `simulate/spec.py`: `SystemSpec` (atoms, bonds, each residue's Amber form, ligand molblocks
  with their stored charges), `ForceFieldSpec` — whose `EXPLICIT` solvent constant nothing
  honors yet — and `Stage`, whose restraint classes (`backbone`, `side_chains`, `ligands`,
  `waters`, `ions`) equilibration reuses rather than inventing a second scheme.
- `simulate/worker.py`: the script run with `python -I -c`, answering `hello`, `charges`,
  `build` (every residue templated by name, each residue's force-field charge checked against
  Prepare's formal charge) and `minimise` (staged, with metal restraints, event lines and a
  cooperative stop). `_build` refuses explicit solvent today, in as many words.
- `core/jobs/lines.py`: `LineWorker`, with events interleaved before a reply and a cooperative
  stop — what a run of hours needs.
- `simulate/minimise.py`: `diverged`, `metal_contacts`/`metal_shell`, and `measure` (RMSD
  overall / pocket / ligand, closest contact, residues that moved most).
- `scripts/review/minimise_review.py` with `tests/simulate/test_bench_minimise.py` (`-m bench`,
  reading the run's JSON): the shape every gate in this plan copies.
- `envs/openmm-*.yml`: OpenMM 8.4.0, openmmforcefields, OpenFF. Solvation needs **no new
  package** — `app.Modeller.addSolvent` places the waters and ions.

## Decisions (with the user, 2026-12-02)

1. **Phases, gates first, D0 before any UI.** D0 is the engine and the measurement, with no
   dialog at all; D0 *is* M5b.
2. **Trajectories live in the cache folder and are referred to by path**, exactly as
   `apps/table/tools/generate/models.py` keeps fine-tuned models (each the size of its prior): the document
   keeps the path and enough of the run to say what it is, and the pane says so when the file has
   gone. A trajectory is the one thing besides a tuned model that cannot sit inside a `.csd`.
3. **The worker writes DCD, and chemsuite reads it itself** — a Qt-free numpy reader in
   `simulate/trajectory.py`, no new dependency and no mdtraj. A saved trajectory must open on a
   machine with **no OpenMM environment configured**, because documents reopen as saved and the
   project moves between two machines.
4. **A metalloprotein runs with its metal sites held, and says so** (revised 2026-12-04, the
   user's call; it was refused until then). A bare nonbonded ion overbinds: carboxylates and
   waters crowd in and the coordination changes. Until a real model exists (D6, stage 2), each
   transition metal keeps the force field's nonbonded ion and is **held by its contacts**:
   - every N, O or S within 2.9 Å after minimization (`minimise.metal_contacts`, over
     `spec.TRANSITION_METALS`) is kept within 0.2 Å of its length by a flat-bottom restraint
     (500 kcal/mol/Å²), all run long. At 50, the first full run's Zn, Ni and Co contacts came
     0.3 to 1.0 Å in, carboxylate O to 1.65 Å, pulled by the ion's own charge
     (`test_worker`: a water held at 2.8 Å came to 1.81 Å; at 500, to 2.48 Å);
   - every other N, O or S, solvent waters included, is kept beyond 2.9 Å by a wall stiff enough
     (1000 kcal/mol/Å²) to win against a +2 ion's pull on a water. Off, a second water comes to
     1.8 Å of a lone Zn²⁺ within picoseconds (`test_worker`).

   The geometry is imposed, not simulated. Every result lists each site held, and names any
   ligand held to a metal, whose movement is then not its own (`MdResult.warnings`). The review
   keeps such ligands out of the pocket-stability numbers. `MdSpec.metals = "refuse"` restores
   the refusal, and a metal with no contact to hold is still refused by name.

   **Each site is held or modeled, and says which** (D6, stage 2, the user's calls of
   2026-12-06). With `MdSpec.metals = "model"`, a site is simulated with `MdSpec.metal_model`
   only when its element is validated for that model (`spec.VALIDATED_METALS`), the model has
   the ion at its charge, and no ligand is among its contacts; every other site is held as
   above, so every metalloprotein still runs. A ligand-bound site stays held because no
   published model covers a ligand on a metal. `VALIDATED_METALS` is empty until the gate's
   numbers fill it, so `metals` stays `"restrain"` by default.
5. **Frames keep the whole box by default, with a choice to strip** them to the complex. This
   shapes the data model: a solvated system's atoms are **not** the `Structure`'s atoms, so a
   trajectory carries its own atom count and an explicit map from its atom indices to
   `Structure` uids, with added solvent having none. Everything downstream (the player, RMSF,
   occupancy, later GIST or WaterMap-style solvent analysis) reads frames through that map.

## D0 — solvation, ions, a thermostat, a production loop, and the M5b gate

No UI. Qt-free app code, the worker's new ops, a review script and a bench test.

- `simulate/solvate.py` — `SolvationSpec`: water model, padding or an explicit box, the ion pair
  (Na⁺/Cl⁻ by default), ionic strength, and whether the net charge is neutralized. A frozen
  dataclass with `to_json`/`from_json`, validating in `__post_init__`, like every spec here. It
  places nothing itself: OpenMM's `Modeller` must do that, so the waters match the force field's
  own water model.
- `simulate/dynamics.py` — `MdSpec`: the stages (minimize → heat → equilibrate under restraints
  → produce), temperature, the barostat and its pressure, timestep, hydrogen-mass
  repartitioning, friction, report and frame intervals, the seed, and `strip`. `MdResult`: the
  frames written, the trajectory's path, per-stage energies and temperatures with their
  drift, the wall time, and the stability verdict.
- `simulate/trajectory.py` — `Trajectory` (path, atom count, the atom→uid map, frame count and
  interval, whether stripped, the box) and `frames()`, reading the DCD that
  `openmm/app/dcdfile.py` writes: little-endian, 4-byte record markers, `CORD`, 20 header words,
  two 80-byte titles, and per frame the optional 48-byte unit cell (a, cos γ, b, cos β, cos α, c
  in Å) then three float32 blocks of x, y, z in Å. A file still being written is read as far as
  its last complete frame, so D1 can watch a run.
- `simulate/worker_md.py` — the MD half of the embedded script, a second `SCRIPT` string that
  `worker.command()` concatenates. `worker.py` is 616 of its 1,000 lines and this would take it
  over; CLAUDE.md forbids raising a budget, so the script is split. New ops:
  - `solvate` → the solvated `SystemSpec`, its positions, the box, and what was added. Added
    residues are the `WATER` and `ION` kinds `build` already templates by name, so the solvated
    spec goes back through the same `build` with no new template logic.
  - `md` → the stages, with `{stage, step, time_ps, energy, temperature}` events, a stop honored
    between reporter calls, DCD written at the frame interval, and `MdResult`'s numbers back.
    A transition metal is held by the `metal_contacts` sent with the request, or refused by
    name (decision 4).
- `simulate/runner.py` — `Simulator.solvate()` and `md()` beside `minimise`, with the same
  `_ok`/`BuildError` handling. An MD run gets **its own `Simulator`**, not the warm one, so
  `charges` and `minimise` stay answerable while it runs for hours.
- `scripts/review/md_review.py` (`run`, `score`) — on M5a's 179 minimized P0 neutron entries and
  the eight named cases: solvate, run the short MD, write `samples/prepare/out/md/<ID>.json`.
  Metal entries run with their sites held, and `score` reports them as their own group.
- `tests/simulate/test_bench_md.py` (`-m bench`) — M5b's wording as thresholds: no run diverges
  (no NaN or infinite energy, no temperature blow-up, `minimise.diverged`'s force test on the
  last frame), the ligand stays in the pocket, the protein does not unfold, and the thermostat
  holds its set temperature. The thresholds are **set from the run's own numbers** and written
  here with the distribution behind them; none is quoted before it is measured.
- Ordinary tests: `test_solvate.py`, `test_dynamics.py` (round trips and `from_json` refusing
  malformed input, as `test_spec.py` does), `test_trajectory.py` (a DCD built byte by byte in the
  test, and one written by real OpenMM behind the `openmm` marker — a reader checked only
  against a writer that shares its assumptions proves nothing), and `test_runner.py` extended
  with the two new ops against the stand-in worker.

**What D0 settles when it is run:** whether Prepare's Minimize goes on by default, which is
written back into `SIMULATE_PLAN.md` M5b and ROADMAP §7.0g.

## D0 as built (2026-12-03)

Everything above is in the tree and its tests pass, the gate itself excepted: **the review has
not been run yet**, so M5b is not settled, Prepare's Minimize stays off by default, and the
bench test's thresholds are provisional — reasoned rather than measured, to be set from the
review's own distribution. What the
building changed or added beyond the plan:

- **The script no longer travels in `-c`.** With the MD half the assembled script passed 40,000
  characters (45,440 on the day it was built) and Windows caps a whole command line at 32,767
  (`WinError 206`). `worker.command()` now
  passes a one-line bootstrap — `exec(base64.b64decode(sys.stdin.readline()))` — and the script
  itself goes as `LineWorker`'s new `preamble`, the first line the worker is sent. This is
  exactly the escape hatch the old test's own docstring prescribed.
- **`SystemSpec` gained an optional `box`** (Å, the periodic edge lengths). Without it a
  solvated system could not be rebuilt or reopened: PME needs a periodic box and the spec is
  what a document saves. It is written into the JSON **only when there is one**, so the
  `digest()` of every system saved before it existed is unchanged and a document's minimization
  does not look stale.
- **`simulate/analyse.py` is new**, and D4 will build on it. The gate's RMSDs have to superpose
  first: production is unrestrained and frames are unwrapped, so a complex translates and
  tumbles freely, and an unfitted RMSD measures Brownian motion. Each frame is fitted with
  `superpose.kabsch` — the protein on its α-carbons, the pocket on those, and **the ligand on
  the pocket, never on itself**, since a ligand that has left the site still superposes on
  itself perfectly.
- **Frames are written unwrapped** (`enforcePeriodicBox=False`). Wrapped, a molecule is cut at
  the boundary and the whole complex jumps a box length the moment it crosses one: the first
  run measured 96 Å of movement in 8 ps, which is one box length in two axes. Each frame keeps
  its box vectors, so a viewer can wrap for drawing if it wants to.
- **The equilibration restraint uses `periodicdistance`, not `(x-x0)²`.** This was a real bug
  and it only ever showed on the GPU: the CUDA platform wraps coordinates as it runs, so a plain
  difference reads a whole box length the moment a restrained atom crosses a boundary, kicks it
  at thousands of kJ/mol/nm, and the run is NaN a few hundred steps later. On the CPU platform
  the same run was perfectly stable to 141 K, which is why no run-based test would have caught
  it. `worker_md.RESTRAINT_ENERGY` is therefore a named constant the app and the worker share,
  and `test_worker.py` measures what OpenMM does with that expression: an atom one box length
  from its reference must have an energy of zero, and a 0.1 nm displacement must not.
- **The box is kept as its three vectors, not its edge lengths** (fixed 2026-12-04, after the
  first review run). Solvation's default is a rhombic dodecahedron, whose third vector is
  (d/2, d/2, d/√2); the first build kept only each vector's diagonal and rebuilt the cell with
  `setUnitCellDimensions`, a rectangle d × d × 0.71 d with the same volume and the wrong
  periodic images. Nothing in a phase's numbers showed it, and the by-hand 3HTB run used a cube.
  A protein longer than 0.71 d along z overlapped its own image: 21FE and 2R24 went to NaN,
  and the 18 entries that "ran" did so in the wrong cell, so the first 32 rows of the review
  (18 ran, 2 failed, 12 refused at a metal) were thrown away. `SystemSpec.box` is now `((ax, 0, 0), (bx, by, 0), (cx, cy, cz))` in Å
  (OpenMM's reduced form); three saved lengths still read as a rectangle.
  `test_a_dodecahedral_box_is_run_as_a_dodecahedron` checks the DCD's cell angles after a run.
  A failed run's row now also keeps the last progress report (`last_report`), naming the stage.
- **The ligand the gate measures is the structure's ligands, not every small molecule**
  (2026-12-04). A `SystemSpec` files a ligand and a crystallization additive alike as a
  `molecule`, and the first rerun of 1LZN read a "ligand" RMSD of 7.3 Å that was five nitrates
  drifting into the water. `analyse.motion` (and `ligand_heavy`, `pocket_heavy`) take an
  optional set of residue labels; the review passes those the structure classifies as `LIGAND`
  and records them as `ligand_labels`.
- **Open, found 2026-12-04: phosphate cofactors reach MD neutral.** A ligand with more than
  `unipka.ranges.MAX_MICROSTATES` (48) microstates is kept as its CCD component draws it
  ("Kept as drawn: 94 protonation states" for 21FE's ADP, 97 for 2R24's NADP), and CCD draws
  every phosphate OH protonated: ADP at net 0 at pH 7.5. In 2R24 the hydrogen on NADP's O2A
  (Sage gives a polar H almost no Lennard-Jones radius) was watched collapsing onto the
  geminal oxygen — 80,000 kJ/mol/nm, then NaN — 27 ps into equilibration. 21FE is likely the
  same (a neutral ADP beside a Mg²⁺) but was not caught in the act: its blow-up is
  intermittent on CUDA. M5a minimized these entries with the same neutral cofactors. The
  review now records every "Kept as drawn" finding (`kept_as_drawn`), so the entries a fix
  changes can be rerun with `--only`. **Settled 2026-12-04/05:** Prepare ionizes every
  phosphorus OH and every sulfonyl OH by rule (`prepare/acids.py`). With one OH per phosphorus
  (6cf5f4d) the 27 entries it changes were rerun: six of the seven failures ran, 129 of 179 in
  all, none diverged. 9MBE did not: the model left one of its two 8-oxo-dGTP with a terminal
  phosphate OH, and a same-seed run went NaN with it and was stable with it ionized, so the
  terminal phosphate's second OH goes by rule too (the user's call). That run also showed the
  model protonating the 8-oxoguanine's exocyclic N2, so no ligand form protonates an amine on
  a ring with a ring nitrogen (`ligand_sites.ring_amines`).
- **The review's second run (2026-12-04, both fixes in, 100 ps each, CUDA, ~5 h).** 179
  entries: 123 ran, 49 refused at a metal site by design, 7 failed. Of the 123: no NaN, every
  thermostat at 300 K, no force over 1e5 left; Cα RMSD mean 0.87 Å (95th 1.30, worst 1.63),
  pocket 0.97 Å (95th 1.55), ligand 1.22 Å (95th 2.03, worst 3.05, 6NAF); 54 of 57 ligands
  within 2 Å, all within 5 Å; 203 ns/day mean. **All 7 failures are NaN from ligands carrying
  phosphate OH hydrogens**: six kept as drawn over the cap (21FE, 7F4X ADP; 2R24 NADP; 9MBF
  6U4; 9V6B, 9V6C FAD), and 9MBE's 8-oxo-dGTP (8DG), which went through the model under the cap
  and still came out with two triphosphate OH hydrogens. The bench test fails on those 7 and on
  its provisional 80%-reached floor (123/179 = 69%, because 49 metal entries are refused by
  design; 123/130 = 95% of those not refused). Scores in `samples/prepare/md-scores.md`.
- **Stability is judged on NaN and leftover force, not on drift.** `Phase` carries `max_force`
  and `MdResult.warnings()` reports a non-finite energy anywhere and a force over
  `spec.DIVERGED` at the end. It deliberately says nothing about energy drift: with a thermostat
  and a barostat the potential energy is not conserved, and a box still settling (331 → 315 nm³
  in the first test run) shows a drift that means nothing.
- **`DIVERGED` moved to `spec.py`**, so minimization and dynamics judge divergence by one
  number; `POCKET` moved to `analyse.py` for the same reason, so both reports mean the same
  thing by "pocket".
- The run records **which OpenMM produced it** (`MdResult.versions`), since a trajectory in a
  document should say what made it.

Measured by hand on T4 lysozyme (3HTB, PO4 and BME left out), on CUDA with OpenMM 8.4.0:
2,642 atoms → 31,463 solvated (9,587 waters, 26 Na⁺, 34 Cl⁻, a 69 Å cube), net charge +8 → 0;
minimize, 2 ps heat, 2 ps equilibrate and 4 ps production in 26 s at ~275 ns/day; the DCD reads
back as 4 frames 1 ps apart, and the complex's heavy-atom RMSD to the solvated start is 1.03 Å.

## The phases after D0

- **D1 — the run in the app.** Tools ▸ Simulate…, the run kept as a document part by path
  (decision 2), a Runs pane listing each with its status, and progress as it goes. Follows the
  Campaign pane (`apps/table/tools/generate/campaign.py`) for a long run watched from a panel.

  **D1 as built (2026-12-07).** The user's calls: a run gets a job lane of its own and a
  worker process of its own, so a run of hours holds up neither the queue nor the warm worker
  Minimize and Prepare use; and production opens at 10 ns, equilibration at the gated 1 ns.
  - `simulate/pipeline.py` is the chain `md_review._one` ran, Qt-free: minimize (GBn2), solvate
    (TIP3P), hold the metal sites, run. `run_complex` writes `trajectory.dcd`, `system.json`
    (the solvated spec), `start.npy` (its positions, float32) and `run.json` (`MdRun`) into one
    folder, fills `Trajectory.protein`, reports progress on the whole run's ps (each step's own
    `time_ps` restarts at zero), and a stop raises `Cancelled(MdRun)` with what was written.
    **`md_review` still runs its own copy:** it times each step and names the step that failed,
    and the gate's bench test reads those numbers, so moving it onto the pipeline is left for
    the next time the gate is rerun.
  - `ui/shell/jobs.py` has a third lane, `LONG`: one at a time, never behind `QUEUE`, keeping
    the computer awake; a queued job moves only within its own lane. `runner.dedicated(where)`
    is a worker closed when the run ends. `Simulator.md` now sends the trajectory's path as WSL
    sees it (`/mnt/c/…`) to a WSL interpreter; it sent the Windows path before, which nothing
    caught because the gate ran a native one.
  - `apps/viewer/workspace/md_runs.py`: `MdRunRecord` (plain JSON, so the workspace does not
    import the engine) and `MdRuns`, saved under `md_runs`; a run saved running reads back as
    stopped, and the record leaves the trajectory's per-atom uids in the folder's `run.json`.
  - Tools ▸ Simulate… (`apps/viewer/commands/md/simulate_dialog.py`, `simulate.py`) on a prepared
    protein, the parts left out and the model shown as Minimize takes them; the metal sites
    held (`metals="restrain"`). Folders are `cache/md/runs/<key>`.
  - The Simulations pane (`apps/viewer/ui/md_runs.py`): the runs newest first with a live
    status (step, ns of ns, K, ns/day) and progress bar, the chosen run's details, Stop, Show
    Folder and Forget (which leaves the files). The bridge keeps each job by run key, so a pane
    opened later can still stop it.
  - Checked by `tests/simulate/test_pipeline.py` (a stand-in worker, and one real run of
    crambin under `-m openmm`), `tests/ui/shell/test_jobs.py`,
    `tests/apps/viewer/workspace/test_md_runs.py` and
    `tests/apps/viewer/commands/md/test_simulate_ui.py` (the fake worker, and under `-m openmm` a
    real run through the app: cache folder, own worker, record, pane).
- **D2 — playing it.** The models bar steps a trajectory's frames; its docstring already says
  "trajectory frames later". This is where decision 5's map earns its place, since the frames
  hold solvent the protein does not.

  **D2 as built (2026-12-07).** The user's calls: frames play **on the protein**, not as an
  entry of their own; the run's solvent is **not drawn** (waters near the ligand wait for D4);
  a run still going **plays and grows**.
  - **Frames sit beside the structure, never in it.** `Display.frames` (k, n, 3) is in the
    structure's atom order; `Display.structure` stays the document's, because edits and
    `reload()` build assets from it and a trajectory baked in would be saved in the `.csd`.
    `Display.xyz` and `positioned()` give the frame shown, and `_work` builds every part from
    `positioned()`. Selection (`session.evaluate`) and Focus Ligand read `positioned()`; the
    tools that act on the structure (Minimize, Dock, Simulate, Pharmacophore, Superpose,
    Align) keep `structure` and `model`, so none runs on a frame. `carry()` takes no frames,
    so an edit stops playing. A frame step never moves a docking pose.
  - `apps/viewer/workspace/played.py` holds the session side as free functions (session.py
    is at 907 of 1,000 lines). `apps/viewer/commands/md/played.py` reads the frames: the atom map
    from `system.json`'s uids (written before the dynamics, so a live run plays; `run.json`
    is written only at the end), the solvent's `ADDED` atoms left out, structure atoms the run
    lacked kept where they are, each frame fitted on Cα (`analyse.fitted`), and every s-th
    frame kept past `MEMORY` (512 MB). A run whose uids are not all in the structure is
    refused. The load is a queue job; growth reads the new frames on each production report
    and once more when the run ends. A live run's stride is set from the frames its protocol
    will write, so growing keeps within `MEMORY`. A saved run stays wanted (and saved) until
    its frames are read or found missing, so a save while they load keeps it.
  - **Checked against a real run** (`-m openmm`, crambin, 2026-12-07): the reader takes the
    worker's own `system.json` and DCD, the header's frame time is 2 ps as asked, and frame 0's
    Cα lie within 2 Å of the structure.
  - The models bar steps frames when its protein plays a run ("Frame", the time beside the
    count, ✕ Stop Playing); the Simulations pane has Play / Stop Playing. The run and frame are
    saved in the display's state (`played`) and played again when the viewer opens; frames
    that are not on the machine are let go with a sentence.
  - Checked by `tests/apps/viewer/look/test_display_frames.py`,
    `tests/apps/viewer/workspace/test_played.py`, `tests/apps/viewer/commands/md/test_played.py`
    (DCDs written with `trajectory.write_dcd`) and a pane-and-bar test in
    `test_simulate_ui.py`. **Not yet done by hand in the app** (with D1's 5GNK run).
- **D3 — restraints from a selection, built 2026-12-07.**
  - Kept on the protein in the document (`workspace/md_restraints.py`, saved as
    `md_restraints`, by atom uid), listed in the Restraints pane (`ui/restraints.py`, Tools ▸
    Restraints) and drawn by the viewer's overlay.
  - Hold (10 kcal/mol/Å² by default), Freeze (100, a firm hold rather than zero mass, so the
    barostat, HMR at 4 fs and constraints stay) and Distance (flat within a tolerance,
    harmonic beyond). 100 kcal/mol/Å² is the limit, for a 4 fs step.
  - On for the whole run, never released: `worker_md` adds a `CustomExternalForce` (periodic
    distance, as the equilibration restraint) and a `CustomBondForce` in force group 1. The
    reference is the start of the dynamics. `simulate/restraints.py` maps uids onto the solvated
    system (`for_run`).
  - Simulate refuses a restraint naming an atom the run lacks; the run's record keeps them
    (`spec["restraints"]`).
  - Verified with a real crambin run: a 100 kcal/mol/Å² distance and a frozen residue both
    stayed within 0.4 Å over production.
  - One list for every protein (a Protein column) rather than one protein at a time: a
    selection across two proteins adds a restraint to each.
- **D4 — analysis, built 2026-12-07** (taken before D3, the user's pick). The user's calls:
  the per-frame numbers go to **a new table window** with a line plot; each cluster's
  representative becomes **a ligand row of the document's table**, like a docked pose.
  - `simulate/frames_analysis.py` (Qt-free) measures the frames as the player reads them — in
    the structure's atom order, fitted on Cα (`played.Reader`), so nothing is read twice and
    every measure is named by the structure's own residues. RMSD against the first frame kept,
    as `analyse.py` measures the gate (protein Cα on Cα; pocket on Cα; ligand on the pocket);
    Cα RMSF; the ligand's interactions per frame through `chem.interactions.find`, keyed by
    kind and partner residue, so occupancy is a column's mean; GROMOS clusters (Daura 1999) of
    the ligand's heavy-atom poses fitted on the pocket, an even subset of 2,000 past that and
    the rest joining their nearest center.
  - `tools/macromolecule/md/md_analysis.py` and `md_analysis_dialog.py` (Analyze… in the pane;
    since 2026-12-10 the Overview measure of Trajectory Analysis, [MD_ANALYSIS_PLAN.md](MD_ANALYSIS_PLAN.md)):
    Skip First, Cluster Cutoff (More Options, 2 Å), and the three outputs. RMSF colors go
    through `session.select` + `session.colour` as conservation's do, in fixed grades (0.75,
    1.25, 2, 3 Å) so runs compare. Cluster rows reuse `rows.ligand_rows` on the frame's
    coordinates, with `MD Run` and `MD Frame` (in `rows.py`, so `follow.py` needs no engine;
    every MD column is prefixed, since the Cluster tool writes a plain `Cluster`): a
    current cluster row sets the frame and focuses the ligand while the protein plays that run,
    and draws as a pose otherwise.
  - Atoms the run lacked (parts left out of it) are taken out of `active`, since they stand
    still in every frame and would read as rigid. The interaction loop reports progress and
    honors Stop (about 16 s per 1,000 frames of 1ATP's 3,070 atoms). Skip First past the frames
    on disk is the dialog's problem; a protein edited while it runs gets the table but no
    colors or rows.
  - The run's own waters are not in the played frames, so bridges through them are not counted
    (D2's choice); solvent analysis is still to come with the whole-box frames.
  - Checked by `tests/simulate/test_frames_analysis.py`, `tests/apps/viewer/commands/
    test_md_analysis.py` (1ATP with two ATP poses: table columns, plot spec, RMSF colors, two
    cluster rows, the frame jump) and the `-m openmm` crambin run analyzed in
    `test_simulate_ui.py`.
- **D3 — restraints from any selection** (built 2026-12-07, above). Positional with a force constant, distances between
  picked atoms, frozen atoms; saved with the setup and drawn in the view.
- **D4 — analysis.** RMSD, RMSF per residue coloring the cartoon, ligand RMSD and interaction
  occupancy as rows for the line plots, clustered representative frames as rows.
- **D5 — checkpoints and resuming, and the GPU chosen per run** (built 2026-12-08). The user's
  calls: Resume (a stopped run goes on to what it asked for) and Extend (more production for a
  done run), the frames joining the same trajectory; a portable checkpoint (OpenMM's State as
  XML, so a run can go on on another device or machine, statistically the same run); one run
  at a time whatever device each chose.
  - *Checkpoints* (`worker_md._Dynamics.save`): `checkpoint.xml` (positions, velocities,
    parameters, box) and `checkpoint.json` (`frames`, `step`, `time_ps`), each written to a
    `.tmp` and `os.replace`d; at the start of production, every `CHECKPOINT_S` (300 s) right
    after a frame (so the count matches the DCD), on Stop and at the end.
  - *Resume*: the `md` request with `resume: {frames, step}` builds the system as before
    (restraint references from `start.npy`), `setState`s the XML, skips heating and
    equilibration, and appends with `DCDFile(append=True)` from the checkpoint's frame and step.
    `pipeline.run_complex` writes `request.json` (force field, protocol, complex atoms, metal
    contacts, user restraints, and the run at solvation for a run whose `run.json` was never
    written); `pipeline.resume_run` truncates the DCD to the checkpoint's frames
    (`trajectory.truncate`, which also drops a half-written frame), runs, and joins the new
    Production phase onto the old result.
  - *Devices*: `worker.platforms()` probes `DeviceIndex` 0–7 on CUDA and OpenCL;
    `runner.Platform.devices`, `runner.devices_seen`; the Simulate dialog's Platform row (Auto,
    each platform, one entry per GPU where there are several), recorded in the run's spec; the
    result keeps the device used.
  - *App*: Stop toggles to Resume, Extend… (`apps/viewer/commands/md/extend_dialog.py`), the
    shared job plumbing in `simulate._launch`; playing stops before a resume truncates.
  - Checked by `test_trajectory` (truncate), `test_runner` (request, devices, an older
    platform list), `test_pipeline` (request.json, resumable, resume and extend, no run.json)
    and its `-m openmm` crambin run (stopped after about 2 of 5 frames, resumed to 5 with the
    join as smooth as any other pair of frames, extended to 7), and `test_resume_ui`.
- **D6 — metals.** **Stage 1 (built 2026-12-04):** the held sites of decision 4, gated on the
  P0 metal entries (`test_bench_md.test_the_metal_sites_run_held`: 90% run, every contact within
  0.5 Å of its length, no other N, O or S within 2.6 Å).
  **Stage 2 (measure first, the user's call, 2026-12-06).** The gate's 49 metal entries hold 76
  sites: Mn 19, Zn 16, Cu 15, Fe 11, Ni 10, Cd 3, Co 2. 11 of the 16 zincs have 4 contacts, most
  Mn 5–6, and 13 sites hold a ligand.
  - *Phase A, built:* each site's treatment is decided in the worker (`worker_metals`), and
    every site's first shell is watched at each report with the solvent included, which the
    stripped frames lack: coordination number (N, O, S within 2.9 Å), nearest other donor,
    and each starting contact's length. `md_review run --metals plain --out md-metal-plain`
    models every site with the force field's plain 12-6 ion (the CM set in `amber14/tip3p.xml`)
    to measure what nothing-holding-it does; `score` tabulates the sites by element and
    coordination (`md_review.site_shell`).
  - *Phase B, built:* Li and Merz's 12-6-4 ion (JCTC 2014, 10, 289), `metal_model = "1264"`.
    The metal's 12-6 size and depth are set to the model's, and a `CustomNonbondedForce`
    adds −C4·α/α_water/r⁴ between it and every atom, with the nonbonded cutoff and
    exclusions. The numbers are typed from the publications, no AmberTools or ParmEd file copied
    (the user's call): Table 2's Rmin/2, ε and κ for Zn, Ni, Co, Cu, Fe²⁺, Mn and Cd with C4 by
    the paper's eq. 4 (all seven match ParmEd's own table, a test), and polarizabilities from
    Miller 1990, Applequist 1972 and Sangster and Atwood 1978, the sources Amber's table cites.
    A lone Zn²⁺ holds six waters at 2.09 Å, the paper's fit. Fe³⁺ (Prepare's FE) has no
    divalent parameters here and is held.
  - *Validation:* an element joins `VALIDATED_METALS` when every one of its sites keeps its
    shell unrestrained (`test_bench_md.test_the_modeled_metals_hold`): the crystal CN in 90% of
    the samples, no contact 0.5 Å past its length in 10% of them, contact RMSD under 0.3 Å, and
    nothing else within 2.6 Å at the end. Elements with three sites or fewer (Cd, Co) are
    reported, not validated. The tables go to the user before any element is validated.
  - *Measured (2026-12-06), every site modeled, 49 entries each, `md_review score --out
    md-metal-plain` and `--out md-metal-1264`:*

    | | Zn | Cu | Ni | Mn | Fe | Cd | Co | ligand on it |
    |---|---|---|---|---|---|---|---|---|
    | sites | 16 | 15 | 10 | 19 | 11 | 3 | 2 | 13 |
    | pass, plain 12-6 | 0 | 0 | 0 | 3 | 11 | 1 | 0 | 2 |
    | pass, 12-6-4 | 0 | 0 | 0 | 2 | held | 0 | 0 | 0 |
    | contact RMSD Å (median), plain | 0.58 | 1.43 | 1.33 | 0.15 | 0.13 | 0.27 | 1.62 | 0.52 |
    | contact RMSD Å (median), 12-6-4 | 0.24 | 0.33 | 1.20 | 0.15 | held | 0.16 | 1.04 | 0.33 |

    12-6-4 keeps the contacts far better than the plain ion (copper's RMSD 1.43 → 0.33 Å,
    zinc's 0.58 → 0.24 Å; the nearest non-contact donor rises from about 1.6–1.8 Å to about
    2.0 Å), but it does what Volkenandt and Imhof reported: every tetrahedral zinc (0 of 15)
    takes 2–3 waters within equilibration and sits at 6, and copper does the same. No element
    validates under either model, so `VALIDATED_METALS` stays empty. The 11 irons are all one
    site, Fe³⁺ with four cysteines (rubredoxins), and hold under the plain ion; they stay
    unvalidated because one kind of site cannot speak for iron (the user's call, 2026-12-06),
    and 12-6-4 has no Fe³⁺. 12-6-4 failing tetrahedral zinc is Phase C's condition.
  - *Phase C, replanned 2026-12-09 (12-6-4 failed tetrahedral zinc).* The gate's 4-coordinate
    zincs are all carbonic anhydrase II's His3 site, so by the iron rule they cannot validate
    zinc. Research also weakened the agreed route:
    - ZAFF is "copyrighted by authors", with no licence, and covers 4-coordinate sites only.
    - MCPB.py is GPL, but it reads Gaussian or GAMESS-US output, and neither program is open
      source.

    The user's calls:
    - **C0:** a structural-zinc set of its own ([simulate/c0-zinc.md](simulate/c0-zinc.md):
      19 entries, Cys4 to His3Asp, 9 outside the model's training set), run with
      `--set zinc`.
    - **C1:** Macchiagodena et al.'s polarized residues as the first model, `metal_model =
      "polarized"`. The Zn²⁺ is held only by van der Waals and Coulomb terms. Its four protein
      ligands take RESP charges fitted around a bound zinc: CYZ, HDZ and HEZ from Tables 2–4
      of JCIM 2019, 59, 3803; GLZ and ASZ from Tables 3–4 of ACS Omega 2020, 5, 15301. The
      donors' σ is raised by 0.1 Å, and the zinc's σ and ε are the 2019 paper's. All numbers
      are typed from the papers, no file is copied, and each residue keeps its form's total
      (a test).
    - A site is the model's only when its four contacts are a CYM SG, HID NE2, HIE ND1 or a
      monodentate Glu/Asp O, each on a residue of its own. A water or a ligand on the zinc
      keeps the site held, so CA II stays held.
    - Zinc joins `VALIDATED_METALS["polarized"]` only after the user sees the C0 tables, under
      `test_bench_md.test_the_zinc_set_keeps_its_shells_under_the_polarized_model`'s criteria
      (the stage-2 four).
    - *Later, its own plan:* a bonded model of our own for His3 + water and ligand sites:
      Seminario (1996) in numpy on a Hessian, with RESP charges, from pyscf in WSL. ZAFF and
      MCPB.py are measurement comparators at most.
  - *Later:* ligand-bound sites (C4 polarizabilities for a ligand's donors, its charge state),
    Mn(III), Cu(I) and tyrosinate sites.

Then MM-GBSA/PBSA (§7a 6) runs in the same worker, GBn2 needing no AmberTools; MM-PBSA, GIST and
openfe RBFE are the pieces that need the WSL or Linux interpreter.

## System Builder (S1–S5, approved 2026-12-10)

The user asked for full control of a run's conditions, the box and the added solvent drawn in
the viewer before a run and while playing one, and a separate System Builder: build and inspect
the solvated system, then simulate exactly that. **This reverses D2's "the run's solvent is not
drawn"**: the user's decision of 2026-12-10. Phases, each one commit:

- **S1, the engine (done 2026-12-10).** `MdSpec` takes the heating's start (`heat_from`, 50 K),
  the barostat's interval (`barostat_every`, 25 steps), the equilibration release schedule
  (`release`, which was `worker_md.RELEASE`) and a `NonbondedSpec` (`simulate/nonbonded.py`: the
  cutoff, 10 Å; PME's Ewald tolerance, 5e-4; the constraints, bonds to H; rigid water). A run
  saved before any of these read as what it ran with. `run_complex` takes the run's
  `ForceFieldSpec`: the protein force field, the small-molecule one and the water, with the
  minimization before solvation run in the same force fields in implicit solvent.
  - **Water models, measured in `cs-sim-m0` (OpenMM 8.4).** Every Amber water file places and
    steps: TIP3P, TIP3P-FB, SPC/E and OPC3 (three sites) and TIP4P-Ew, TIP4P-FB and OPC (four,
    OPC placed as TIP4P-Ew's box). TIP5P has no Amber ion parameters. **S1 offers the
    three-site models only** (`spec.EXPLICIT_WATERS`), placed as TIP3P's or SPC/E's box
    (`worker_md.PLACED_AS`, OpenMM's own advice). The four-site ones wait for **S1b**: a crystal
    water kept by Prepare would need its virtual site inserted inside the complex, which shifts
    every later atom's index, and the uid map, `complex_atoms`, the metal contacts and the
    stripped frames all count on those indices. Placing TIP3P-FB as TIP3P's box went to NaN in
    the first steps: the run now applies the model's constraints (`context.applyConstraints`)
    before minimizing, which SETTLE does exactly.
  - **No I⁻.** No Amber water file has an iodide template, so `solvate.NEGATIVE` no longer offers
    it; a run that asked for it could never have been built.
  - The 12-6-4 metal model is refused in any water but TIP3P (`MdSpec.water_problem`).
  - Tests: `test_nonbonded.py`, `test_dynamics.py`, `test_pipeline.py`, and
    `test_worker_conditions.py` with an OpenMM interpreter (each water with each ion builds,
    and a run under non-default conditions steps; the nonbonded settings reach the System).
- **S2, built systems (done 2026-12-10).** `pipeline.build_system` minimizes the complex in
  implicit solvent (optional) and solvates it into `md/systems/<key>/`: `system.json`,
  `start.npy` and `build.json` (`BuiltSystem`: the force fields, the box asked for, what was
  added, the metal contacts). `run_built` copies those into a run's folder and runs it;
  `run_complex` is now the two in one folder, writing what it always did plus `build.json`.
  The workspace keeps `md_systems` (`workspace/md_systems.py`) beside `md_runs`, both on a
  generic `Records` store; a system saved while building reads back as failed, and each
  record fingerprints the structure it was built from, so Simulate refuses one built before
  the protein changed. The bridge is `apps/viewer/commands/md/system.py` (`BuildSettings`,
  `build_system` on the warm worker) and `simulate.simulate_system`, whose run records the
  system's key and force fields. No menu reaches it until S5.
- **S3, drawing (done 2026-12-10).** `simulate/solvent.py` turns a system's added atoms
  (uid `ADDED`) into a structure of waters and ions, a four-site water's charge site left out,
  and places it: a Kabsch fit of the complex's atoms (α-carbons where there are three) onto
  the protein shown gives the transform, and `simulate/periodic.nearest_images` moves each
  molecule whole to its image nearest the complex's center. `look/cell.py` draws the box as
  the lattice's Wigner-Seitz cell, not the reduced brick: the cube, rhombic dodecahedron or
  truncated octahedron itself (12, 24 or 36 edges, the box's volume), which is exactly the
  region the wrapped solvent fills; its edges are solid tubes (`mesh.tubes`) owning no atom.
  The session holds `solvation` (`workspace/solvent.py`), each protein's `Shown`: the solvent
  display, the cell, and whether each is drawn. The solvent is in `all_displays` but never
  selected, measured, listed or fitted to; the panel draws the cells as a `cell` layer. The
  Systems pane (`ui/md_systems.py`, Tools ▸ Systems, a document part) lists the systems with
  Show Box, Show Solvent, Simulate…, Show Folder and Forget. Nothing shown is saved.
- **S4, playback (done 2026-12-10).** The playback reader (`apps/viewer/commands/md/played.py`)
  fits each frame with `kabsch.fit` and keeps the transform, the complex's center and the
  frame's box (`periodic.box_vectors` from the DCD's `a, cos γ, b, cos β, cos α, c`, which
  OpenMM writes as `sin(π/2 − angle)`), every frame read so far on the reader (`cells`), so
  Show Box draws the box as it breathes. Read with `solvent=True`, a run whose frames hold
  its whole system also yields the solvent, each molecule wrapped in its frame's box about
  the complex and moved by the frame's fit; the stride counts those atoms. The solvent is
  read only when first asked for (the frames are read again from the frame shown). The
  session's `Shown` is marked `played`, so a run's box and water are drawn only while that
  run plays over the protein, however it stopped. The Simulations pane has Show Box and Show
  Solvent beside Play.
- **S5, the dialogs (done 2026-12-10).** Tools ▸ Build System… (`md/build_dialog.py`): the
  box's shape, its size by padding or by edges (edges make a rectangular box, as OpenMM's
  `boxSize` does whatever the shape), the ions, the salt and neutralizing, the protein force
  field and water, and in More Options the implicit-solvent minimization and its platform. A
  built system is shown over its protein with box and water, and listed in the Systems pane.
  Simulate… (`md/simulate_dialog.py`, its fields in `md/simulate_fields.py`) chooses a system
  of the protein or Build with Defaults (`BuildSettings()`, the gate's box, so one click runs
  as before), and exposes every condition of `MdSpec`: ensemble and pressure, heating and its
  start, equilibration, the four restraint strengths (kcal/mol/Å² in the dialog, kJ/mol/nm²
  in the spec), the release steps (an editor of rows), the friction and barostat interval,
  the in-box minimization, and the nonbonded settings. **The nonbonded settings moved from
  Build to Simulate**: `NonbondedSpec` is part of `MdSpec`, the System is made when the run
  starts, and the 4 fs check needs the timestep and the constraints together. Padding and salt
  left Simulate for the builder. The Systems pane's Simulate… opens the dialog on that system.
  `SimulateFields` is a QObject child of its dialog: a test that built the fields in a
  parentless dialog left to pytest-qt crashed a later test's setup under xdist (the test now
  destroys its dialog itself, `tests.gui.destroy_now`).
- **S6, more shapes and sizes (planned 2026-12-12).** The user asked for a Solvate tool; since
  Build System already solvates, they chose to extend it rather than add a second tool.
  - Two shapes: **Rectangular** (each axis's extent plus twice the padding) and **Hexagonal
    Prism** (a = b = the xy bounding circle's diameter plus twice the padding, c the z extent
    plus twice the padding, γ = 120°).
  - **Size by edges for every shape**: the edge of a cube, the lattice length d of a
    dodecahedron or octahedron, a, b and c of a rectangular box, a and c of a hexagonal prism.
    Today Edges makes a rectangular box whatever the shape, so an old system's `box` reads as
    Rectangular, which is what it was built as.
  - `periodic.box_for` gives the reduced box vectors, passed as `addSolvent(boxVectors=…)` for
    the new shapes and edge sizes; the padded cube, dodecahedron and octahedron keep OpenMM's
    own `padding` and `boxShape`.
  - **Align to Box** (More Options; rectangular and hexagonal only) turns the complex's
    principal axes onto x, y and z before solvation, the longest on z for the prism. S3 places
    the solvent by a Kabsch fit and runs are fitted on Cα, so nothing downstream assumes the
    protein's own frame; a built, shown and run aligned system checks it.
  - The **nearest image** distance (the complex to its closest periodic copy) is kept in
    `build.json` and shown in the Systems pane.
  - No sphere or droplet (not periodic, so no PME); four-site waters stay S1b. `look/cell.py`
    draws any lattice's Wigner-Seitz cell, so the new shapes draw unchanged.
  - Gates (frozen by the user 2026-12-12): each shape's volume matches its formula; every complex
    atom is at least the padding from every face, aligned or not; water density within 2% of the
    cube's at the same padding; each shape builds and steps 100 steps under `-m openmm` without NaN.
  - **Built 2026-12-13.** `solvate.py` (RECTANGULAR, HEXAGONAL, `EDGES`, `align`, a box of
    edges now the shape's own, marked `box_of_shape` in JSON so an older `box` reads as
    Rectangular), `periodic.py` (`shape_vectors`, `padded_edges`, `box_for`, `aligning`,
    `nearest_image_distance`, `volume`), the pipeline aligning and sending `vectors`, the worker
    using `addSolvent(boxVectors=…)` for every new system, `BuiltSystem.nearest_image`, the
    dialog (Edges for every shape, Align to Box) and the Systems pane.
    - **Padding changed meaning, decided by the user 2026-12-13.** OpenMM sizes a padded box as
      2 × radius + padding, so its padding is the distance to the nearest image and only half of
      it lies at each face, while the guide promised the water around the complex. The user
      chose padding to the face for every shape: chemsuite sizes the cube, dodecahedron and
      octahedron as OpenMM would with twice the padding. New default boxes are larger.
    - Gates, measured 2026-12-13:
      - Volume: each shape's determinant equals its formula to 1e-12 (`test_periodic.py`).
      - Padding: on crambin stretched into a slanted rod, every atom is at least 10 Å from
        every face of the cell about the bounding-box center for all five shapes, aligned or
        not; the rectangular box exactly 10 Å.
      - Water density (`test_worker_conditions.py`, `-m openmm`, crambin, 8 Å padding):
        measured as oxygens per Å³ more than 3.5 Å from the complex and its images (the region's
        volume sampled). The first measure, subtracting the complex at 1.21 Å³/Da, failed by up
        to 5.8% (water keeps further off a protein than that, which weighs more in a small
        box) and was replaced; the user accepted the bulk measure as the gate on 2026-12-16. Bulk density against the cube's 0.03222: dodecahedron −0.1%,
        octahedron +0.4%, rectangular +0.3%, rectangular aligned −1.8%, prism −0.4%, prism
        aligned −0.7%. Every shape, the cube too, has OpenMM's seam clashes (O–O down to
        1.8 Å), which minimization removes.
      - Each shape (the new two aligned) builds, minimizes and runs 120 steps on CPU without NaN.
    - The cost of the padding decision: 4UJ1's default 10 Å dodecahedron is 541,000 Å³, against
      382,000 Å³ as OpenMM sized it (1.42× the water). Align to Box is principal axes, not the
      smallest box: 4UJ1's rectangular box grows 7% aligned (459,000 against 429,000 Å³), the
      prism shrinks 7%; the guide and tooltip say so.

## Verification

- `pytest tests/simulate tests/test_architecture.py tests/test_import_boundaries.py`. The
  ratchets bite here: the `getattr`/`hasattr` budget is full at 53, no blind excepts, and every
  file stays under 1,000 lines — the regexes scan the embedded scripts' text too.
- `pytest -m openmm tests/simulate` with `CHEMSUITE_OPENMM_PYTHON` set: the only tests that prove
  solvation and the loop actually run.
- `python scripts/review/md_review.py run`, then `score`, then
  `pytest -m bench tests/simulate/test_bench_md.py`. Hours; it is the gate, run once.
- `ruff check` / `ruff format` on the touched paths.
- By hand on 5GNK: solvate, run 100 ps, read the DCD back with `trajectory.frames` and check the
  frame count, the box, and that the first frame is the minimized coordinates.
- Docs in the same commits: this file, `SIMULATE_PLAN.md` M5b, ROADMAP §7a 5 and §7.0g, and
  `docs/USER_GUIDE.md` only if something a chemist sees changes — in D0 nothing does.
