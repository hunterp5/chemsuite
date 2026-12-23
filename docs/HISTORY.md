# History: the handoff as it stood on 2026-12-23

The record of finished work, kept word for word when `HANDOFF.md` was cut to open work: what was
built, measured and found, and what to know before changing it. It is not kept current: later
entries overrule earlier ones, and paths may have moved. What is open now is in `HANDOFF.md`.

The rules live in `CLAUDE.md`; this file is only what is in flight, so the next session on the
other machine can pick it up. Update it at the end of a session that leaves work open.

## Known failures

- **Some tests fail intermittently; the first two did so before 2026-12-21's merge to `main`** (the full CI
  run on `f475e1f`: Linux and macOS red, Windows green).
  - `tests/ui/shell/test_jobs.py::test_idle_worker_processes_end_and_come_back` — the runner is
    still busy when the test asks for its idle workers to end. The test says in a comment that it
    is intermittent on the macOS and Windows runners; it is now intermittent on Linux too.
  - `tests/apps/table/tools/plot/test_plot_tool.py::test_a_cancelled_network_is_never_docked` — the cancelled
    panel is not destroyed within 30 s. Measured on this PC at `e6742c5`, before any of that day's
    commits: it passes, then fails on a second run of the same test, so it is neither new nor
    caused by the merge.
  - `tests/apps/table/widgets/test_structure_clipboard.py` crashed its worker once on Windows (full CI
    run 51114456832 on `20fed8f`; the run before it was green there): `FilterPanel.changeEvent`
    ran on a panel Qt had already deleted, then an access violation during garbage collection as
    the next test's window was built. Not reproduced or diagnosed. The same kind of crash (garbage
    collected on a worker thread, reading a document in
    `test_log_ui.py::test_window_log_menu_and_open_failure`) took one mixed run of `tests/ui` on
    2026-12-22; eight runs after it, on the commits before and after, were clean.
  - The viewer's `commands/md` and `commands/dock` tests sometimes crash their process on Windows
    (an access violation while the `opened` fixture pumps events). Seen 2026-12-22 once in a quick
    broad check after S6, and once in four runs of the same tests on `529b1e7`, before S6; four runs
    after S6 were clean. With `-n 8` the run then stalls at 99% instead of ending: xdist does not
    recover from the lost worker.
  None is investigated again unless the user asks.

## In progress

- **The 3D pharmacophore screen (the table side), planned 2026-12-23 as H7–H11**
  (`docs/PHARMACOPHORE_PLAN.md`, "The screen: a pharmacophore applied to a table"). On the Mac.
  **H7 and H9 are done and their tests pass; H8's gates 2 and 3 are measured and open.**
  - **H7 done: the engine is shared chemistry.** `model`, `perceive`, `match`, `score`, `formats`
    and `data` are now `chemsuite/chem/pharmacophore` (`scripts/move_modules.py`); `receptor.py`
    and `annotate.py` stayed in `apps/viewer/pharmacophore` because they read a `Structure`. Tests
    moved to `tests/chem/pharmacophore` and take the complex fixtures from the viewer's conftest.
  - **H9 done: the table screens by a pharmacophore.** **Chemistry ▸ Similarity ▸ Pharmacophore ▸
    3D Screen…** (`apps/table/tools/similarity/pharm3d.py`, engine
    `apps/table/similarity/pharm3d.py`): the hypothesis comes from the open viewer over two new
    read-only bridge calls (`pharmacophore_refs`, `pharmacophore`, answered by
    `apps/viewer/commands/viewer_pharmacophores.py`) or from a `.ph4`/`.pml`, and is kept with the
    document as a `pharmacophore` asset the poses name. Columns: Pharmacophore Fit, Features
    Matched, Pharmacophore RMSD (Å), optional poses and Pose ΔE. Cancel keeps finished rows.
    `tests/test_architecture.py`'s `SHARED_TOOL_MODULES` gained
    `tools.protein.pharmacophore_refs` beside `ligand_refs` (**the user's call, 2026-12-23**: the
    viewer session is the protein tool's document part, so a tool that screens by a pharmacophore
    must reach it there).
  - **Perception, settled 2026-12-23 (the user's call):** a molecule being matched offers a
    hydrophobe on every aromatic ring that has none (`perceive.probe` against
    `perceive.perceive`), because the RDKit fdef calls only an all-carbon ring hydrophobic while
    CDPKit and LigandScout put hydrophobes over heteroaromatics. Without it an imported `.ph4` or
    `.pml` found nothing. `perceive.counts` counts what `probe` offers.
  - **H8: gates 5 and 6 met, gates 2 and 3 open with a measured gap**
    (`docs/pharmacophore/h7-review.md`, all numbers in it). 100 actives, 1,000 decoys, 50
    conformers, CDPKit's interaction pharmacophore trimmed to 4 features, 3 required:
    **CDK2 ours 100 hits against CDPKit's 131, 22% shared; THRB ours 177 against 223, 42%
    shared.** Both enrich over the 9.1% base rate (ours ~13% actives among hits, CDPKit's ~22%),
    so ours is not returning noise, but **CDPKit enriches about twice as hard** (ROC-AUC 0.524 and
    0.547 against 0.597 and 0.679). **This is the next piece of engine work**; the review names
    where to look first (the fit score's weighting against `PharmacophoreFitScreeningScore`, 20
    guesses on a small query, direction handling on donors).
  - **Two harness faults were fixed to get there, and both had hidden the result.**
    `_cdpkit_screen`'s hit callback returned `False`, which CDPKit reads as *stop searching*, so
    every earlier CDPKit number (1 hit a target, ROC-AUC 0.505) was that bug. And `_trimmed` first
    picked THRB's query as four donors, three at the same point — CDPKit's generator puts several
    directed donors on one atom — which our matcher cannot fit at all; it now keeps only places
    0.5 Å apart. **The second was also an app bug, and it is fixed:** CDPKit's unmodified THRB
    pharmacophore asks for eleven features at nine distinct places, which nothing can satisfy.
    `match._merged` now reads features of one type within 0.5 Å as one place met by whichever of
    its directions fits, and a hypothesis asking for more than it has places asks for every place.
    Costs 2% of throughput; three tests hold it.
  - **DUD-E on this Mac:** `pharm_bench.py fetch` fails with `CERTIFICATE_VERIFY_FAILED` (this
    framework Python has no root certificates and certifi is not installed); `curl` into
    `samples/pharmacophore/download/<target>.tar.gz` first, then `fetch` unpacks it. CDK2 and THRB
    are fetched. CDPKit 1.2.3 imports here.
  - **Owed, by hand:** open `samples/5GNK.cif` in the viewer, build the 80U hypothesis, screen a
    few table rows by it with poses kept, and check the Browser shows the pose.
  - **H10 done: a library file is screened without opening it.**
    `apps/table/similarity/pharmscreen.py`, and the dialog's **Screen in: This Table · A File**
    with **Keep** and **At least**. One pass, not two: a pharmacophore has no cheap way to *rank*
    a compound (the fit score is the answer), only a cheap way to *rule one out*, so each batch is
    filtered by feature counts, the survivors are matched, and a heap keeps the best while the
    rest are dropped as they go by. `PharmHits` reports how many the counts let through and how
    many matched. 11 engine tests and 3 dialog tests.
  - **H11 done 2026-12-23** (the Browser draws the pharmacophore beside the pose). The plan
    expected a module move first; it was not needed — the Browser draws through
    `chem/molview/geometry.py` (spheres and cylinders), not the viewer's meshes, so the drawing
    is made again in `apps/table/browser/pharmacophore.py`, sharing the chemistry and `COLORS`.
    `Scene` gained a `translucent` count (see-through spheres, last), the renderer a blended
    sphere pass, and `tools/browser/tool.py` a `pharmacophore_finder` beside `reference_finder`.
    **Show Reference governs both** — "draw what the row was fitted to". 12 tests, two on the GPU
    in a subprocess (one proves the blend really blends; it fails with blending off).

- **Gnina docking (ROADMAP §7a 2): G0 and G1 done 2026-12-22 (Windows), G2–G5 to come.**
  Gates frozen in `docs/dock/g0-review.md`, measured against the real binary.
  - **Gnina is installed on this PC, inside WSL**: `gnina v1.3.3 master:6fe1ce2` at
    `/usr/local/bin/gnina` (1.9 GiB), with the RTX 4070 visible to WSL. It is **never bundled
    and never a dependency** — the releases are one Linux-only CUDA file of that size.
  - **It does not start from a path alone**: this build dies on a missing `libcudnn.so.9`
    until `/home/hp/miniconda3/envs/gnina-cuda/lib` is on `LD_LIBRARY_PATH` (the `gnina-cuda`
    conda env carries cuDNN 9.14). That is why `Program` has a `libraries` field and why G2
    will configure two things, not one. The login profile does not set it, so
    `wsl -e bash -lc` alone is not enough either.
  - **Measured**: gnina puts the top 80U pose **0.66 Å** from the crystal against the bundled
    Vina's **1.11 Å** on the same prepared receptor, box and seed, and costs the same time on
    the GPU (70.2 s against 68.9 s); CPU-only is 92.2 s, 1.34×. `--score_only` is 1.5 s a
    pose, so CNN *rescoring* a library is cheap and CNN *docking* one is not.
  - **Gnina has no `--energy_range`.** Vina does; gnina parse-errors on it and prints its
    usage instead of docking. Found only by giving the real binary the command the engine
    builds — the mocked tests passed throughout. `Options.min_rmsd` (`--min_rmsd_filter`, Å)
    takes its place and a test holds the flag is never sent. **Check any other flag taken from
    Vina against the real binary before trusting it.**
  - **G1 is `chemsuite/apps/viewer/dock/gnina.py`**: `Program` (through `wsl.exe` on Windows,
    directly on Linux, nothing on macOS — there is no build), `Options`, `dock_one`,
    `score_only`, `version`. Poses come back as **SDF**, not PDBQT, so gnina's own bond orders
    are kept and Meeko is not in the read path; gnina tags its SDF 2D, which the engine
    corrects. `vina.Pose` grew `cnn_score` and `cnn_affinity` (`None` for a Vina pose) so both
    engines reach the Poses panel as one kind of thing.
  - **Next is G2**, the two `external_tools.py` entries (the binary and the libraries folder),
    then G3 (one worker when gnina has the GPU), G4 (the Engine row, the CNN columns, the
    non-blocking warning for a CPU-only library) and G5 (covalent docking) last.
  - **Owed by hand:** nothing yet — no UI exists, so there is nothing to click. The engine has
    not been run on Linux natively.
  - Tests: `tests/apps/viewer/dock/test_gnina.py` (17, none of which runs gnina). Green with
    `tests/apps/viewer/dock`, `tests/apps/viewer/workspace/test_poses.py`,
    `tests/test_architecture.py` and `tests/test_import_boundaries.py` (95 + 16 passed).

- **Finer, truer protein surfaces (`docs/SURFACE_DETAIL_PLAN.md`): phase 1 of 6 done 2026-12-22,
  the app's surfaces not changed yet.** `scripts/review/surface_bench.py` scores a surface against
  the exact SES (`check`, `shapes`, `pockets [1atp …]`, `proteins [1atp …]`; all pockets take over
  two minutes, one about 40 s; every pocket but 1ATP's needs its file in `samples/`, git-ignored).
  - **Waiting on the user:** the targets proposed in the plan, and the go-ahead for phase 2.
  - **Next, phase 2, the exact surface.** First a defect in today's code:
    `look/surface.py::_signed_distance` takes each grid point's nearest atom from centers rounded
    to the grid, so some buried points count as solvent and false bubbles appear inside the
    protein. Then each vertex moves to its nearest point of the SAS less the probe radius; the
    method is `Exact` and `Truth.on_it` in the benchmark. A throwaway trial on two pockets took
    the RMS error at 0.25 Å from 0.08-0.09 to 0.002-0.004 Å. Not checked in it: triangles folding
    over at creases.
  - Decided with the user: pockets first; new pocket surfaces start at Very Fine (0.25 Å), whole
    proteins stay at Normal; an Include Hydrogens option, off by default; hydrophobicity by atom
    left out for now.
- **Viewer, 2026-12-22: File ▸ Open Recent, and hydrophobicity from purple (polar) to green.** Done,
  not yet tried by hand. The viewer has a list of its own (`files.viewer_recent`; the menu is
  `ui/shell/recent.py`, the table's too). The colors are the scheme's, so atoms and cartoons
  change as well as surfaces, though the user asked about surfaces: told, not yet answered.

- **Sketcher, second plan (`docs/SKETCHER_PLAN.md` §9): K0 and K1 done, K2 (ChemDraw exchange)
  built 2026-12-22 but not signed off: what it writes has not been opened in a real ChemDraw.**
  Owed by the user: that check, and where text and colors are saved (K6). K3 (ChemDraw's keys,
  arrow keys, shortcut sheet) and K4 (journal styles, Export Image, colors, align) done
  2026-12-22; next is K5, the chemist's aids. Small K4 leftovers: hashes in pictures are spaced
  only about as the style says (`render._hashes` rounds to whole gaps; ACS gives 2.9 pt, not 2.5)
  and have round ends; exporting in a journal's style forgets the Custom sizes. The files for the
  ChemDraw check are in `samples/chemdraw-check` (git-ignored, on the PC; 9 has the colors, whose
  numbering is inferred), and sample pictures in `samples/image-check`.

- **Splitting the table and the viewer (ROADMAP §7.0l): S1, S2 and S4 to S7 done 2026-12-22,
  S3 dropped.** **On the other
  machine, run `pip install -e .[dev]` again after pulling S6:** the `chemsuite` and
  `chemsuite-viewer` launchers point at modules that have moved. No CI was run for S5 or S6, so two
  programs and the new folders are untested on macOS and Linux. The branch `viewer-app` is an
  earlier attempt that S1–S5 look to have replaced; ask the user before deleting it. Owed by
  hand: press Protein, close the table, open it again and press Protein (it comes back to the same
  viewer), and see that each window comes to the front.

- **Permeability and ADMET dropped, and Similarity Search split into one dialog per method
  (2026-12-21, Windows).** Decided with the user; nothing here is left half-done, but two
  things are owed by hand.
  - **Dropped:** `chemsuite/permeability/`, `chemsuite/admet/`, their tool packages, tests,
    `scripts/{permeability,admet}/`, `docs/{PERMEABILITY,ADMET}_PLAN.md`, and the machinery
    they alone used — `chemsuite/apps/table/qsar/shipped.py` and `chemsuite/apps/table/tools/qsar/endpoint_dialog.py`
    with its test. The two Chemistry ▸ Calculate entries are gone, the four `.csqm` models no
    longer ship (29 MB and 5 MB), and `pyproject.toml` no longer packages their data. The
    **Permeability endpoint kind left the Design ▸ Generate objective grid** with them, so a
    saved objective naming `"permeability"` now fails to load with "unknown endpoint kind";
    none was shipped, but a chemist's own file could hold one.
  - **Kept locally, never committed** (`samples/` is gitignored): the fitted models and their
    NOTICEs in `samples/{permeability,admet}/shipped/`, and a copy of every deleted file —
    package, tool, tests, scripts, plan — under `samples/<name>/dropped-from-repo/`. Git
    history holds the same, from `d5640ff` backwards.
  - `TOOL_CROSS_IMPORTS` in `tests/test_architecture.py` is now **empty**: the only two entries
    were the dropped dialogs. It is a ratchet, so nothing goes back into it.
  - **Similarity Search is four dialogs** under Chemistry ▸ Similarity — Fingerprint…,
    Pharmacophore ▸ Gobbi 2D…, Substructure…, 3D Shape… — in place of the one Search… entry
    (ids `similarity_fingerprint`, `similarity_pharm2d`, `similarity_substructure`,
    `similarity_shape`; the `similarity` id is gone). `apps/table/tools/similarity/methods.py` is now one
    `MethodPanel` per method (`MetricPanel` for the two fingerprint ones) and `search.py` is a
    shared `SearchDialog` with four thin subclasses. **The engine is untouched**: it still runs
    several methods and their consensus in one call, and the file screen, the references, the
    fusion and the poses all work as before. A one-method dialog has no Combine row and writes
    no Consensus column; each dialog remembers its own last run.
  - **3D pharmacophore searching is not built** — it is still ROADMAP §6 Tier 2's unplanned
    "table side" project — but the Pharmacophore submenu now exists for it to join.
  - **Owed by hand:** open the four dialogs in the real app and look at them (the offscreen
    renderer has no fonts here, so the shots show boxes), and check Design ▸ Generate's
    objective grid still builds a run now that Permeability is not one of its kinds.
  - **Pre-existing break found, not caused here:** `scripts/screenshot.py` dies at
    `window.edit_current_structure()`, which `MainWindow` no longer has, after writing the
    menu and main-window shots but before any tool dialog.

- **MM/GBSA (2026-12-11, Windows): G0 and G1 done; G2 (the Poses pane) next.**
  - **The gates were approved and frozen by the user on 2026-12-11**, and G1 (the Qt-free
    engine) is built: `simulate/gbsa.py`, `simulate/worker_gbsa.py` (joined by
    `worker.source()`), `SystemSpec.subset` and `Simulator.gbsa`. Tests:
    `tests/apps/viewer/simulate/test_gbsa.py` (12 unit, one real complex under `-m openmm`)
    and `test_bench_gbsa.py` (gates 1-6 against the saved comparator run, `-m bench`). All pass,
    as do the ratchets; no budget was raised (`difference` is written out rather than looping
    over `getattr`, since that budget is full).
  - T4 lysozyme L99A with JZ4 scores ΔE = -16.4 kcal/mol (vdW -15.3, elec -9.6, GB +11.5,
    SA -2.9), bonded terms cancelling to under 1e-6. Run it with
    `CHEMSUITE_OPENMM_PYTHON="C:/Users/hunte/miniforge3/envs/cs-sim-m0/python.exe"`.
  - **Contexts are cached, not just systems**: a `CustomGBForce`'s kernels compile when its
    Context is made, so the first pose of a complex costs 4.6 s and the rest 0.62 s (2,642
    atoms, CPU). Caching systems alone, as the plan first said, would have failed gate 7.
  - **Gate 8 was revised with the user on 2026-12-11** and the review says so: the repeat
    tolerance is **1e-2 kcal/mol on the CPU platform** and stays **1e-6 on Reference**. Both
    clauses are asserted on the real complex in `test_gbsa.py`. The cause of the CPU wobble is
    OpenMM summing `CustomGBForce` over its threads in single precision, in completion order —
    the GB term alone moves, by 3.4e-4; no chemsuite code is nondeterministic.
  - **G2 (Rescore with MM/GBSA in the Poses panel) is wired up and passes its own tests
    (2026-12-21), but has never been run against OpenMM by hand.** Ligand ▸ Rescore Poses…
    offers MM/GBSA beside Vina and Vinardo, greyed out with the reason as its tooltip until the
    protein is prepared and OpenMM is set up; choosing it takes away the Table Column source,
    since it scores poses kept with the protein. Each pose is put back into the prepared protein
    as a non-polymer `LIG` residue carrying its own bonds and formal charges, with its SMILES
    handed to `build.system_spec` so the builder fits the docked protomer rather than guessing
    bond orders from the geometry; the poses of one ligand share one call to the charge model
    (`gbsa.graph_key`). The run is a third `scoring`, `mmgbsa`, ranked by ΔE with the four terms
    and any GBn2 caveat in each pose's tooltip. `insert_residue` grew a `polymer=False` so a
    ligand at the end of a chain of protein is still a ligand (it was read as a 21st amino acid).
    Tests: `tests/apps/viewer/commands/dock/test_gbsa.py` (11, one of them building a real force
    field over crambin + phenol) and three more in `tests/apps/viewer/workspace/test_poses.py`.
    - **Owed, by hand:** one real run — dock into a prepared protein, rescore with MM/GBSA, and
      check the panel, the tooltip, the clipboard and Copy to Table against the engine's own
      numbers (`CHEMSUITE_OPENMM_PYTHON="C:/Users/hunte/miniforge3/envs/cs-sim-m0/python.exe"`).
      Nothing below the dialog has been exercised against OpenMM itself.
    - **Left out on purpose:** `GbsaSpec.minimize` is not offered. The engine has the field but
      `Simulator.gbsa` does not act on it, so a check box would do nothing; the plan's optional
      pre-score minimization is still to be built, and G0 could not measure whether it helps.
    - Also not done: scoring a **Table Column** with MM/GBSA (a column's rows are not poses),
      and G3's per-frame average.
  - **Not offered, deliberately:** the pre-score minimization the plan sketched. G0 could not
    measure whether it helps the ranking and the engine does not implement it, so there is no
    checkbox for it; `GbsaSpec.minimize` exists but is not acted on yet.

- **MM/GBSA G0 (for reference): the comparator and the frozen gates.**
  - Plan: `docs/GBSA_PLAN.md` (phases G0–G4, ROADMAP §7a item 6's end-point half). Decided with
    the user before any code: **poses first** (G2, on the Poses pane's existing rescore
    machinery), trajectory frames next (G3); **no entropy term**, the number labeled **ΔE** and
    never ΔG; **GBn2 only**, in the app's own OpenMM worker, no AmberTools.
  - Measurements and the proposed gates: `docs/gbsa/g0-review.md`, from
    `scripts/review/gbsa_bench.py fetch | split | amber | radii | ours | score tyk2 samples/gbsa`.
    The comparator is AmberTools 26's `MMPBSA.py` in the existing WSL env `AmberTools26`; the
    OpenMM side runs in `cs-sim-m0`. **Both sides read the same Amber topologies**, so the
    comparison is of implementation only: ΔE_vdW and ΔE_elec agree to 0.001 kcal/mol, ΔE_GB to
    0.11, every bonded term cancels to 1e-11, and all 4,689 GB radii match tleap's mbondi3.
  - Three things G0 changed: the nonpolar term is **ours** (T3's Shrake–Rupley kernel at Amber's
    0.0072 kcal/mol/Å²), not OpenMM's ACE, which differs by 2 kcal/mol; **GBn2 has no Cl/Br/I
    parameters**, so a halogenated ligand is scored **with a note**, never silently (this also
    answers the caveat M0 gate 3 deferred); **PDBbind/CASF is out** (terms not established,
    nothing downloaded) and the openff `protein-ligand-benchmark` is in (**data CC BY 4.0**,
    code MIT, fetched to `samples/gbsa/` only).
  - **All 13 ligands are measured** (2026-12-11): `MMPBSA.py`'s own Spearman ρ against the
    measured affinities is **0.769** (95 % bootstrap 0.29–0.98), so gate 6 asks for ρ ≥ 0.75 on
    the same poses rather than an accuracy claim. Our side with ACE gives 0.797 and ranks the
    series the same way (ρ = 0.989 against the comparator's ΔE), because the nonpolar difference
    is a near-constant −1.85 ± 0.23 kcal/mol — so gate 4, not gate 6, is what guards the
    nonpolar term. `amber` and `ours` now take `--batch N` and keep what they have measured, so
    a stopped run resumes (the first attempt was killed when the machine ran low on memory).
  - **Owed: gate 7's speed figure**, the one gate with a target rather than a measurement. G0
    ran on OpenMM's Reference platform (63 s a complex), which says nothing about the CPU
    platform the app will use; G1 reports the real number.

- **Trajectory Analysis (2026-12-13, Windows): T0-T4 done (all planned phases).**
  - Plan approved: `docs/MD_ANALYSIS_PLAN.md` (phases T0–T4: T1 measures, T2 interaction
    occupancy between any two selections with water bridges, T3 stability and structure — Rg,
    SASA, secondary structure, φ/ψ/χ1, H-bond counts, equilibration — T4 PCA/DCCM, later).
  - T1 built: the `md_measures` part, `simulate/analysis/` (engine, batched Kabsch, geometry),
    the Trajectory Analysis pane (`ui/md_analysis.py`, opened by Analyze… in Simulations) and the
    bridge `apps/viewer/commands/md/analysis/`. D4's analysis is the Overview measure.
  - Gates 1-3 and 8 pass against cpptraj (WSL env `AmberTools26`):
    `scripts/review/md_analysis_bench.py RUN_FOLDER OUT_FOLDER` on a cached run (4UJ1 used).
    T3 needs a `cs-md-bench` env with MDTraj and pymbar for SASA and equilibration.
  - T2 built: Contacts measures (`simulate/analysis/contacts.py`), water bridges through a
    whole-box run's own waters, the contacts table and occupancy colors, the Ligand
    Interactions preset. 21 s per 1,000 frames of 4UJ1 (27 s with water). Owed by hand in the
    app: Ligand Interactions on a whole-box run of 4UJ1, its table, plot and colors.
  - T3 built: Rg, SASA, secondary structure, backbone and ligand torsions, and the stability
    summary (equilibration, SE, drift) on every series; gates 4-7 pass
    (`md_analysis_bench.py --t3`, WSL env `cs-md-bench` with MDTraj and pymbar). SASA misses
    its 30 ms/frame speed target (50.6 ms on 4UJ1). Owed by hand: the Stability preset on 4UJ1
    in the app.
  - T4 built (2026-12-12; gates 9-12 frozen by the user and met, `md_analysis_bench.py --t4`):
    T4a PCA and DCCM against cpptraj, Play Mode (a PC played in the models bar); T4b several
    runs of one protein ticked together (Run column, one joint PCA, colors averaged); T4c
    selections read on every frame (Each Frame), the Count measure, Distance Between Nearest
    Atoms, against MDTraj (`scripts/review/md_dynamic_bench.py`). Owed by hand on 4UJ1: PCA and
    DCCM, play PC1, two runs ticked, a Count of waters within 3.5 Å of the ligand.
  - System Builder S6 built (2026-12-13, `docs/MD_PLAN.md`): rectangular and hexagonal boxes,
    edges for every shape, Align to Box, the nearest image in the Systems pane. Padding now
    means the least water to any face for every shape (the user's decision), so the cube,
    dodecahedron and octahedron are as big as OpenMM's with twice the padding; chemsuite
    computes the box vectors (`simulate/periodic.py`) and the worker passes them to
    `addSolvent(boxVectors=…)`. Gates run under `-m openmm` (`test_worker_conditions.py`).
    Owed by hand: Build System with each new shape, the box drawn, a few ps simulated.

- **Torsion Explorer (2026-12-22, Windows): Q6 settled and Q6c built, so every planned phase is
  done.**
  - **Q6c (2026-12-22): the strain profile in the Macromolecule Viewer's torsion pane.**
    `LigandGrades` keeps the molecule its grades were read from, `panel.py` hands
    `LigandTorsions` the same `run` as `SurfaceLayers`, and the pane draws the curve over the
    picked bond's histogram. Only a pick scans (a redraw never does, so a playing run does not
    start a scan a frame); a profile lives with the `LigandGrades` it was scanned on, so a
    regraded ligand drops its curve and a late scan is thrown away; a panel with no runner shows
    the histogram and no curve. Tests: 5 more in
    `tests/apps/viewer/ui/test_ligand_torsions.py` (a held fake lane, the engine stubbed), 10
    in the file, 271 pass across `tests/apps/viewer/ui`, `tests/apps/viewer/chem`,
    `tests/apps/table/browser/test_torsion_mode.py` and the ratchets.
    - **Decided without the user, and worth confirming:** a ligand whose bond orders were guessed
      from geometry gets its curve, marked by the **Bond orders guessed** its line already
      carries, rather than no curve. The plan asked the question and the answer was "start the
      plan".
    - **Owed by hand in the app:** pick a bond on a ligand in the viewer and watch the curve
      arrive, then play a trajectory frame or two and confirm the curve goes and comes back on a
      fresh pick.
  - **Q6 (the strain profile) is built and its gates are closed.** The engine
    (`chemsuite/chem/torsions/energy.py`), the bench (`torsion_bench.py energy`) and the Browser's
    second curve are in `d5640ff`; the half-B measurements and the bench fix are in `8ee719f`.
  - **Three gates miss and the user accepted all three on 2026-12-22**
    ([torsions/q6-review.md](docs/torsions/q6-review.md)): start-dependence p90 5.44 against 5,
    and both speed gates, 2.69 s median against 2 and 8.79 s p90 against 6. The first speed run
    was taken while another session held six workers on this machine, so it was re-measured
    quiet; **contention inflated the numbers but was not the cause** (half A re-run the same day
    as a control reads 1.511 s and 4.184 s, against the 1.595 s and 4.775 s it was frozen at).
    Half B's ligands are the larger ones and the thresholds were frozen on half A, which is the
    likeliest reason rather than a measured one: no per-bond correlation against size was run. The misses are
    acceptable because the curve only informs: no grade, collar or column comes from it, it is
    scanned in the background on pick and cached per conformer and bond. **Do not re-litigate
    these or quietly relax them.**
  - The review's half-A column was refreshed from one clean run at the shipped settings, since it
    had been assembled from runs before and after 36 points became the default (the pose figure
    reads 0.887 now, not 1.609, and green-but-strained 17.1%, not 20%; both pass either way).
  - **A speed lead, measured by nobody yet:** `energy.py`'s `_minimize` rebuilds the force field
    on every 200-step pass and once more to read the energy, so a slow bond builds eleven fields
    an angle over 36 angles and four sweeps. Worth a measurement before anyone tries anything
    cleverer.
  - **Q6c, the same profile in the Macromolecule Viewer's torsion pane, is next and not built.**
    The pane keeps `LigandGrades`, which does not hold the RDKit molecule a scan needs
    (`grade_ligand` builds one through `ligands.to_mol` and lets it go). The review's other
    reason, "no runner", was wrong: `panel.py` already hands a `run` to `SurfaceLayers` and
    `DensityLayers`, and `apps/viewer/ui/density.py` is the pattern, down to dropping a result
    whose request is no longer the newest. To settle before coding: where the molecule comes from
    on pick, the cache's lifetime across structure edits and model or pose changes, and what a
    ligand with guessed bond orders shows.
  - **A Q6b bug found and fixed on 2026-12-22**: the Browser kept its running scans keyed on the
    bond alone, so stepping to another conformer while a scan ran left that conformer with no
    profile at all — the new scan was refused as a duplicate and the old one's result thrown away
    for the wrong conformer. The key is now the bond and the conformer
    (`tests/apps/table/browser/test_torsion_mode.py`, a scan held mid-flight; it times out without the
    fix). Stale scans are still not cancelled, which is cheap only because the quick lane is a
    three-thread pool rather than a queue (`ui/shell/jobs.py`), so a scan never holds up the
    Browser's 3D structures. Q6c must not copy the unkeyed version.
  - Note `chemsuite/apps/viewer/ui/torsions.py` had another session's uncommitted edits on
    2026-12-21; re-read it before starting Q6c.

- **Torsion Explorer (2026-12-16, Windows): Q5 done, so every planned phase through Q5 is built.**
  - Q5 is Fix Bad Torsions, in two places, decided with the user before building:
    `chemsuite/chem/torsions/fix.py` (Qt-free: each red bond turned to the nearest peak of its own
    histogram, then MMFF94 — UFF where MMFF has no parameters — with every bond turned so far
    held by a torsion constraint; a turn kept only if it leaves fewer red bonds and turns no
    other bond red), the **Fix Bad Torsions** button in the Browser's torsion pane (drawn in
    place of the row's conformer through Q4's what-if hook, Reset Angle puts it back, the table
    is never changed), and **Chemistry ▸ 3D ▸ Fix Bad Torsions…**
    (`apps/table/tools/torsions/fix_dialog.py` on `batch.fix_cells`), which fixes every conformer of every
    row into a new 3D column or back into the source, with an optional Bonds Fixed count.
  - The plan's older line about the Browser appending a fixed conformer to the cell was
    dropped: Q4 settled that the Browser never writes to the table, and it has no `ToolContext`.
    `apps/table/tools/torsions/tool.py` now exports `TOOLS = (STRAIN, FIX)` rather than `TOOL`.
  - Tests: `tests/chem/torsions/test_fix.py` (12), the fix half of `tests/chem/torsions/test_batch.py`,
    `tests/apps/table/tools/torsions/test_fix_torsions_ui.py` and five more in
    `tests/apps/table/browser/test_torsion_mode.py`. 137 pass across `tests/apps/table/browser`,
    `tests/chem/torsions` and `tests/apps/table/tools/torsions`; the ratchets pass with no budget raised.
  - **Owed by hand in the app:** Fix Bad Torsions in the Browser on a red bond (the button
    appears only while one is red, the line under the view updates, Reset Angle puts it back),
    and the table tool on a column of docked poses.
  - What building it found, in `docs/TORSION_PLAN.md` under Q5: with a non-empty histogram
    there is always a peak, so a red bond is only ever refused by the acceptance check.

- **Density maps (2026-12-10, Windows): V0-V3 done; V4 next.**
  - Plan approved: `docs/DENSITY_PLAN.md` (phases V0–V5, ROADMAP §7a item 9). Measurements and
    the proposed gates and size cap (1 GiB): `docs/density/v0-review.md`, made by
    `scripts/review/density_bench.py fetch | synth | measure | score` into `samples/density/`.
  - V0 overturned five things the plan was approved with, all folded into the plan (the review's
    first table): gemmi reads every MRC2014 mode (its docstring says mode 2 only); PDBe answers
    404 for an entry with no map, not HTML under a 200; ISPG 2–230 always wraps and only ISPG 1
    is decided by the structure's method, never edge-extended; the cap is on the larger of N and
    M, since `setup()` expands to M; mrcfile and scikit-image are not needed.
  - V1 done: `chemsuite/apps/viewer/density/` (`read`, `grid`, `contour`) meets gates 1-8;
    results and what building it found are in `DENSITY_PLAN.md` under V1. `look/surface.py`'s
    `surface_nets` is public; `structure/io.py`'s `_meta` keeps `cell` and `spacegroup`.
  - V2 and V3 done as one phase: File ▸ Open Map… / Fetch Map… (`apps/viewer/commands/maps.py`),
    Display ▸ Density, a layer per map (`ui/density.py`), kept with the document and session
    files (`workspace/maps.py`), moved by superpose (`superpose.MoveMaps`, by key). What was
    built and found is in `DENSITY_PLAN.md` under V2.
  - Next: V4, real-space correlation per ligand (`gemmi.DensityCalculatorX`), as a column.
  - `docs/GAPS.md` §6 was added the same day: what stands between chemsuite and the leading
    suites (distribution, validation, physics depth, automation, density maps).

- **Surfaces pane (2026-12-21, Windows): done, not yet tried by the user.** The records are in
  `workspace/surfaces.py` (owned by the session, saved as `surfaces`), one surface's geometry
  and look in `look/skin.py`, building and drawing in `ui/surface_layers.py`, the pane in
  `ui/surfaces.py`. Older documents are converted on opening (`surfaces.adopt`, `adopt_pocket`).
- **Intermittent (2026-12-21 and 2026-12-22, Windows):** a test worker died with an access violation
  in `theme.py` `_set_style`, called while `test_quitting.py` read the settings, in a run of the
  190 selected files on 8 workers. The file passes alone, and so do `tests/ui` and
  `tests/ui/shell`.
  Again on 2026-12-22, same stack, on an untouched copy of `8ca2191` (3 workers over mixed
  folders); that run then hung instead of failing. `test_quitting.py` alone passed 18 of 18.
- **Annotate (Family Regions until 2026-12-21; 2026-12-10, Windows): F4–F10 done.**
  - Structure ▸ Annotate searches and colors the kinase landmarks (the ribbon only). They are
    listed under their chain in the Structures list, with a swatch to switch each color
    (`ui/regions.py`, in one list since 2026-12-21).
  - Each domain row shows its Modi & Dunbrack conformation, read from the current coordinates.
    Every F3 gate passes on the test half (`docs/families/f3-review.md`).
  - `scripts/review/conformation_bench.py` measures against the paper's Dataset S1 (in
    `samples/families/zenodo/si/`, not committed).
  - F4, class A GPCRs (2026-12-21): the profile is built from GPCRdb's tables, the test half held
    out. All TM1–7 residues 94.7% (gate 95%) and the PIF triad 96.4% (gate 97%), both misses
    accepted by the user (`docs/families/f4-review.md`). H8 left out.
  - A chain keeps one record per family found (`FamilyRegions.in_chain`), and overlapping regions
    are read top down (`painting.read`).
  - F5 and F6 (2026-12-21): nuclear receptor DBD and LBD, trypsin-, papain- and pepsin-like
    proteases (`docs/families/f5-review.md`, `f6-review.md`). Membership and active sites pass;
    the all-residues gate is missed for the LBD (84.6%), trypsin-like (94.2%) and papain-like
    (94.0%), and the LBD's charge clamp is 90.5%; accepted by the user.
  - The LBD's and trypsin-like profiles are computed from superposed AlphaFold models (CC BY 4.0,
    credited; no model ships).
  - F7 (2026-12-21): GPCR classes B1, B2 and C, measured by cross-validation
    (`docs/families/f7-review.md`, `scripts/review/gpcr_cv.py`). B1 passes every gate; B2 misses
    x.50 (96.97%), W6.53 (31/33) and all residues (94.2%), C misses x.50 (96.8%) and all residues
    (93.2%); accepted.
  - F8 (2026-12-21): GPCR class F (Frizzled, Smoothened), every gate passes
    (`docs/families/f8-review.md`).
  - F9 (2026-12-21): class C's Venus flytrap, from AlphaFold models superposed lobe by lobe on 3LMK
    (`docs/families/f9-review.md`, `scripts/review/vft_bench.py`). Held out, GABA-B2 is missed
    (14/15), GUC2F passes (1/22) and all residues are 85.4% (gate 95%); accepted by the user.
  - F10 (2026-12-21): Ras-like small GTPases in KRAS numbering (`docs/families/f10-review.md`,
    `scripts/review/domain_bench.py`). Members found is 63/64 on the test half (gate 99%),
    accepted by the user. Every other gate passes.
  - No phase is planned after F10.

- **Sites of metabolism in the Browser (2026-12-08, Windows).** The overlay the user asked for
  as "a SoM browser" went into the existing Browser rather than a panel of its own. The first
  plan was a new panel; the reasons given for it did not survive checking — `app/` already
  imports science packages (`apps/table/browser` runs ETKDG itself, `scene3d.py`), `ConformerBar.beside`
  is the side-pane pattern a scores list needs, 3D already has atom picking and tooltips, and
  two panels would both follow the current row and both want `ctx.mark_row`. The only real cost
  was `apps/table/browser/panel.py` sitting at its 1,013-line budget, which is a reason to split, not to
  build elsewhere.
  - **The split came first**: `apps/table/browser/controls.py` (the options popup, the toolbar, the row
    strip, `restyle`) as functions that hang their widgets on the panel — deliberately not a
    widget-owning class, which would have renamed ~25 attributes across the panel and its
    tests. `panel.py` 1,013 → 852 and **out of `LONG_FILES` entirely** (not lowered: deleted).
    Browser tests passed unchanged, and the window was driven offscreen to see it.
  - **`apps/table/model/depict.py`** gained `scored_colors` (continuous score ramp; `graded_colors` steps
    one notch per rank and bottoms out after three, which greys a 20-atom list), `drawn_notes`
    and `atom_notes=` on `render_png`. `drawn_highlight` takes a `shade=` function, so the two
    shadings share one path. **The note path copies the molecule first**: `depiction_mol`
    returns a 2D molecule *as it is*, so writing `atomNote` would have stuck labels on the
    table's cached mol — the test fails without the copy.
  - **`apps/table/browser/metabolism.py`** (`SitesBar`): toggle and isoform box on the toolbar, the
    ranked list under the view, scores kept per row (`REMEMBERED = 64`, all nine isoforms in
    one pass, so the isoform box is instant). Marks at most 5 atoms and only those scoring
    ≥ 10% of the best (`FLOOR`), each labeled with its name — the shading says the score, the
    list says it exactly, and the name is what the drawing alone cannot say. Atom names are
    0-based, as the tool's columns are.
  - **Known wart:** the 3D tooltip numbers atoms from 1 (`describe_atom`), the overlay and the
    columns from 0, so one panel says both. Agreed with the user to match the columns and leave
    `describe_atom` alone; changing it is two lines if it grates.
  - **Not done: 3D shading** (the planned step 4). It needs `atom_colors=` in
    `chem/molview/geometry.py:155` (today only all-carbons-at-once), which is small — but the row
    drawn in 3D may be an ETKDG conformer made for it or a file structure with explicit
    hydrogens, while the scores are read from the table's molecule, so the indices can
    disagree with no `_depictSourceAtom` tags to catch it. **This is the M5 question again**
    (see below, "The index shift is real"): decide whose numbering governs in 3D before
    building it.
  - Tests: `tests/apps/table/browser/test_sites_overlay.py` (9) and two in `tests/apps/table/model/test_depict.py`;
    the floor, the cache and the copy were each checked to fail without their code.

- **Package layout tidied (2026-12-08, Windows), on `dev` and `main`.** Moved with
  `scripts/move_modules.py`; no `pip install` needed:
  - `chemsuite/simulate` → **`chemsuite/apps/viewer/simulate`** (tests:
    `tests/apps/viewer/simulate`). Saved names did not change (the `"simulate"` command key,
    the Settings keys, `docs/simulate/`). The logger is now `chemsuite.apps.viewer.simulate`.
  - The bridge `apps/viewer/commands` is in **feature folders**: `md/` (simulate, extend,
    minimise, restraints, md_analysis, played), `dock/`, `pharmacophore/`, `prepare/`
    (prepare, inspect, ligand_pka) and `align/` (align, superpose). The shared bridge files
    stay at the top (`tool`, `rows`, `follow`, `ligand_refs`, `to_table`, `dialogs`,
    `session_files`). Tests mirror it under `tests/apps/viewer/commands/<folder>/`.
  - The M0 spikes moved from `docs/simulate/` to `scripts/review/md_m0_spike.py` and
    `md_m0_wsl.py`.
  - **After pulling on the Mac:** delete the leftover `chemsuite/simulate` and `tests/simulate`
    folders (only `__pycache__` is left in them, and `chemsuite.simulate` would still import as
    an empty namespace package).
  - **For the `viewer-app` branch (standalone viewer, S1, not merged):** it was written
    against the flat bridge. Git's rename detection should carry its edits to the moved files;
    its new `host.py`, `common.py` and `document_host.py` belong at the top as shared bridge
    modules; its `HOST_COMMANDS` list in `tests/test_import_boundaries.py` names modules by
    basename and needs the subfolder paths (`prepare/prepare_dialog`, `align/superpose`, ...).
    Any import of `chemsuite.simulate` or a moved bridge module there needs the new path.

- **Known failure: `tests/apps/table/document/test_session.py::test_every_tool_panel_is_saved_with_the_document`**
  (seen 2026-12-11). `chemsuite/apps/table/tools/sar/mmp_ui.py` (126c6af, Matched Pairs) adds a panel and
  defines `def restore(...)`, but the test looks for `tool_id` or `restore=` in the file.

- **Known failure, Windows only: `pytest -n` kills its workers on GUI files** (seen 2026-12-06).
  The selected set run as CLAUDE.md prescribes (`-n 8 --dist loadfile`) ends with workers dying
  — `Windows fatal exception: access violation`, `[gw4] node down: Not properly terminated`,
  sometimes `INTERNALERROR ... KeyError: <WorkerController gw9>` so no summary is printed. The
  one stack that names a location is `tests/gui.py:194 delete_leftover_windows`, in a
  yield-fixture teardown. **The `F` markers in that run are the crashes, not assertion
  failures:** `-n 4` over `tests/apps/table/grid tests/apps/table/plots tests/ui/widgets` alone reproduces
  it, and those files have nothing to do with whatever is being changed. So a dirty `-n` run on
  this PC is not evidence of a regression — rerun the files that matter with `-n 0`, which is
  green. Not investigated further; reopen only if it starts happening on Linux CI too.


- **Docking was ~70x more work than it needed to be, fixed 2026-12-08 (Windows), not yet tried
  by hand in the app.** The user reported 10 ligands carrying 354 conformers between them
  taking far too long, and that it behaved "like it is docking each conformer individually" —
  which it was: `_dock_job` flattened every ensemble into the job list, so each conformer was
  its own Vina search at exhaustiveness 16, and `_merged` then threw all but the asked-for
  poses away. Three changes, all measured on this PC (6 physical / 12 logical cores, 32 GB):
  - **At most `Method ▸ Conformers` conformers of a ligand are docked, and that now defaults
    to 1** (`dockable`/`dockable_many` take a `cap`; `DEFAULT_CONFORMERS` 4 → 1). Vina turns
    the rotatable bonds itself, so an ensemble's conformers largely repeat one search. A
    rescore passes `cap=0` (no cap) — there each pose is its own thing to score.
  - **`Options.exhaustiveness` 16 → 8**, Vina's own default; the dialog still raises it.
  - **The receptor is written once a run, not once a ligand** (`vina.written`, a `Written` the
    `Job` carries; `dock_one`/`score_only` take `files=`), and the pool is sized by a new
    `parallel.child_workers()` — one per hardware thread but one, budgeted at `CHILD_MB = 600`,
    rather than `default_workers()`' one per physical core but one at 250 MB.
  - **Measurements** (Vina 1.2.7, 5GNK pocket fixture, exhaustiveness 8, 22x17x17 Å box, the
    bench script was scratch and is not kept): one ligand alone 58.8–85.6 s with a **561 MB
    peak working set** — well over `WORKER_MB` — and a receptor PDBQT of 0.11 MB. 12 ligands at
    5 workers ran 3.2–3.6 a minute, at 11 workers 4.2–4.9, at 12 once 6.5; so the old sizing
    left half of a 12-thread machine idle. The per-ligand time rises as the count does (68 s to
    110 s), which is expected — it is throughput that matters for a library.
  - **The user turned down** defaulting the Dock dialog's Column to a 3D structure column
    (tried, then reverted at their request: since Vina rotates bonds itself it does not
    matter). `ToolContext` has no `three_d_structure_column`; don't add one back without asking.
  - Tests: `tests/apps/viewer/dock/test_run.py` (+2, the receptor written once and the rigid
    case), `tests/core/test_machine.py` (+1 parametrized over `child_workers`),
    `tests/apps/viewer/commands/dock/test_dock_ui.py` (+1 that a run costs its ligands and not their
    conformers, and three updated for the cap). Green, with `tests/apps/viewer/dock`,
    `tests/core`, `tests/test_architecture.py` and `tests/test_import_boundaries.py`.

- **Flexible-receptor docking, done 2026-12-06 (Windows), not yet tried by hand in the app.**
  The bundled Vina 1.2.7 already takes `--flex` and Meeko already writes the flexible half of
  the receptor — `pdbqt.receptor` was discarding it at the `rigid, _flexible = ...` line. Now
  `pdbqt.receptor(s, flexres=[...])` turns the named side chains, `Receptor.flexible` goes to
  Vina as its own PDBQT, and each `Pose` carries `sidechains`, the pose's own `BEGIN_RES`
  blocks. Chosen in the Dock dialog three ways (`apps/viewer/commands/dock/flexres.py`): the
  viewer's selection, the side chains reaching into the search box (Gnina's `--flexdist`,
  `NEAR = 3 Å`, capped at `MAX_FLEXIBLE = 8`), or typed as `A/MET 790`.
  - **Found on the way, and worth knowing:** `Polymer.flexibilize_sidechain` wants a Meeko
    monomer key, `"A:797"`, not an index (`pdbqt.monomer_key`). The side-chain molecules
    `RDKitMolCreate` rebuilds **carry no atom names at all** (a serine comes back as bare
    `CCO`), so the output PDBQT text is parsed instead — the names there match the structure's
    exactly, which is what lets `with_side_chains` put the coordinates back.
    `has_flexible_residues` is a method, not a property.
  - **Hydrogens:** Meeko merges a side chain's non-polar hydrogens into the heavy atoms, so
    Vina never reports where they went. After a 2.9 Å move they are stale, so
    `with_side_chains` returns them as a `stale` mask and the pose display hides them;
    polar ones (`HG`, `HG1`) are reported and do move. `prepare/templates.py` could re-place
    them later if it proves worth it.
  - **Measured on 5GNK** (the docking tests' own fixture): M790/M793/C797 move 2.9 Å from the
    crystal and 3.1 Å between poses, so the effect is real.
  - **Two things changed shape.** Pose JSON went from a positional list of six to named keys
    (`from_json` still reads the old list, and a test holds that), because the old
    `len(saved) != 6` check would have shut out every saved document. And the focus/pose
    builders left `workspace/session.py` for a new `workspace/focus.py` as free functions
    taking the session (as `inspected.look_at` does, no mixins) — session.py was 997 of 1,000
    lines, so the ratchet left no room. `FOCUS_SITE`, `FOCUS_NEAR` and `POSE` moved with them.
  - **Covalent docking is deliberately absent.** Vina 1.2.x has no covalent mode: its FAQ
    lists it as planned, and the binary has no flag for it. Agreed with the user to let it
    ride with Gnina, which has `--covalent_bond_order` / `--covalent_optimize_lig` in 1.3.
    Gnina itself cannot be bundled — the releases are a single Linux-only asset of
    1.36–1.96 GB, CUDA-built, GPL-2 via OpenBabel — so it stays an optional external engine.
  - Tests: `tests/apps/viewer/dock/test_pdbqt.py` (+9), `test_vina.py` (+4, two `slow` using
    the real binary), `tests/apps/viewer/workspace/test_poses.py` (+3) and a new
    `tests/apps/viewer/commands/dock/test_flexres.py` (7). `tests/apps/viewer/` and
    `tests/apps/viewer/commands/` are green (878 passed).

- **Architecture review done** (2026-12-05, Windows; rules in `docs/ARCHITECTURE.md`). Every
  package but `app` and `tools` is Qt-free by default; cross-tool code lives in `apps/table/tools/shared`
  and `test_tools_import_no_other_tools_internals` holds it; `app/` subpackages are layered
  (`test_the_app_layers_point_down`); 23 unused definitions removed. **On the Mac:** the
  launcher moved to `chemsuite.apps.table.main`, so rerun `pip install -e .`. **Owed:** move
  `tools/qsar/endpoint_dialog.py` to `apps/table/tools/shared` — the ADMET/permeability work it waited on
  was committed 2026-12-08, so this is unblocked — then empty `TOOL_CROSS_IMPORTS`. **`apps/viewer/workspace/session.py` is split**
  (2026-12-06, see the flexible-docking entry): the focus and pose builders moved to
  `workspace/focus.py` and it is now 907 lines. **Next to split:** `apps/table/model/table/table.py` (~990).

- **ADMET: hERG ships as a class, and the fit is done** (2026-12-07, Windows;
  [docs/ADMET_PLAN.md](docs/ADMET_PLAN.md), ROADMAP tier 3). `chemsuite/admet/` with
  Chemistry ▸ Calculate ▸ ADMET…. Both endpoints ship and are pinned. **hERG is a
  classification** (Clear / Blocker, cut *strictly above* pIC50 5.0) in the code, tests, docs
  **and now the archive**: the `--ship descriptors --endpoint herg --budget quick` run was made
  and `chemsuite/admet/data/herg.csqm` is the class fit (random forest on the 103-column
  descriptor pool, 21,313 rows, 28,501,249 bytes, pinned by size and SHA-256 in
  `chemsuite/admet/models.py`). Out of fold: **ROC-AUC 0.853, PR-AUC 0.842, MCC 0.542,
  balanced accuracy 0.769, calibration 0.06**.

  `pytest tests/admet tests/apps/table/qsar tests/permeability tests/apps/table/tools/admet tests/apps/table/tools/qsar` is
  **312 passed, 2 skipped** (2026-12-08). The four tests an earlier version of this entry
  listed as failing on the stale archive all pass, and so does
  `tests/apps/table/document/test_tools.py::test_tools_fill_slots_among_menu_commands`, which the same
  entry reported broken by Chemistry ▸ Calculate ▸ ADMET… being added without the test's
  `calculate` list being extended.

  **What is still owed** (docs only, no compute): the out-of-domain table and the
  "out-of-domain numbers are the result worth keeping" paragraph in `docs/ADMET_PLAN.md` still
  describe the **regression** and say the class model's external numbers are not yet measured.
  The `--ship` run did score the external sets, but it printed those numbers rather than
  storing them — the archive's `_meta.npy` holds the out-of-fold scores and the reliability
  block, no external ones — so they have to come from that run's output if it was kept, or from
  scoring the two Tanimoto-capped sets again against the shipped archive. The textbook-cases
  paragraph **is** updated (it now lists class probabilities: terfenadine 0.904, astemizole
  0.968, cisapride 0.885, dofetilide 0.808), and no `ADMET_HERG_EXTERNAL` placeholder is left
  in `docs/USER_GUIDE.md`.

  The shipped-model machinery and the dialog live once in `chemsuite/apps/table/qsar/shipped.py` and
  `chemsuite/apps/table/tools/qsar/endpoint_dialog.py`, with permeability moved onto them (its goldens
  unchanged, which is what made that safe). One checkbox covers both shapes of answer:
  `interval_label()` calls it **Confidence** when every endpoint is a class, **Interval** when
  any is a regression, so ADMET never offers a chemist an interval it does not write.
  **What a reader should know before touching it:**
  - **The `descriptors` pool ships for both** — the 2,048-column fingerprint block earned
    nothing on either endpoint, as it earned nothing for permeability. On hERG the two arms tie
    (0.438 vs 0.442 log MAE, a gap one fifteenth of the shipping margin); on clearance the
    narrow pool wins outright and a different estimator wins with it. **The pool was not
    re-compared once hERG became a class** — only `descriptors` was refitted, on the strength of
    that tie and of clearance's verdict. A `plain` class arm is one command if anyone wants it.
    A different estimator does win as a class, though: random forest, not the regression's
    gradient boosting.
  - **hERG stays at `quick` and the budget question is CLOSED** (2026-12-06, the user's call,
    written up in the plan). The `standard` trial started detached on 2026-12-04 at 16:19
    **died**: `samples/admet/standard-trial/run.log` stops one minute in, right after the pool
    was built, and no archive was written. Nothing was corrupted, because `--into` pointed it
    at `samples/` on purpose. It is not being retried: `quick` on this pool measured 653.5 min,
    so `standard`'s 2,489 fits are days rather than an overnight, and the endpoint's ceiling is
    the data, not the search — which is the same reason the regression was dropped.
  - **The class fit took 653.5 min against the regression's 72.9, on the same pool, budget and
    seed, and that is unexplained.** Recorded in the plan rather than diagnosed. The two likely
    causes, neither measured: an RBF `SVC` needing far more iterations than the `SVR` (`quick`
    takes four candidates per task and a kernel machine is in both sets), or contention — it
    shared the PC overnight with the MD benchmark. Worth knowing before costing another fit.
  - **`standard` bought nothing measurable on clearance** (ROC-AUC 0.812 against `quick`'s
    0.832, same winning estimator, inside the scatter at 3,086 rows) — the opposite of what
    permeability found at a similar size. Don't assume a budget transfers between endpoints.
  - **A shipped archive whose task is not its endpoint's is now refused** by
    `shipped.task_mismatch()`, called once per chunk in `predict_chunk` (so permeability gets it
    too). This was found by doing exactly what this refit does: the pin checks only size and
    SHA-256, so the *previous* archive passes it, and the mismatch used to end as
    `TypeError: len() of unsized object` inside `apps/table/model/table/columns.py` instead of a sentence
    saying refit and repin. Two tests in `tests/apps/table/qsar/test_shipped.py` hold it.
  - **The admet and golden tests are silent until a model is built** (they skip when the archive
    is missing), so a green suite on a machine without `chemsuite/admet/data/*.csqm` says much
    less than it looks like it does. That is how the first shipped clearance archive got as far
    as being pinned with its classes stored as `0` and `1`: `CLASS_NAMES` in `train.py` now
    names them **Stable** and **Cleared** and refuses an unnamed classification endpoint.
  - `chemsuite/admet/data` is **29 MB** in the repository (hERG alone is 28.5 MB, because a
    `.csqm` carries the keys and values of all 21,313 training compounds), on top of
    permeability's 12 MB.

- **REINVENT4 phases 5 and 6 done** (2026-12-04, Windows; `docs/generate/phase5.md`,
  `phase6.md`): REINVENT's own scoring components as a fifth objective Kind with the Must-contain
  penalty, and the rest of staged learning — Strategy, all five diversity filters, inception, and
  Continue in the Campaign pane. Verified against the WSL install. **Owed, the user's call:** the
  reaction filter has a data model and no UI, because REINVENT wants retro reaction SMARTS
  (`product >> a.b`) and chemsuite's named templates run forwards — a text box for retro SMARTS,
  a second template set, or leave it out. Nothing else of phases 5 and 6 is open.

- **MD D1 built: Tools ▸ Simulate… and the Simulations pane (2026-12-07, Windows; "D1 as
  built" in `docs/MD_PLAN.md`, the user guide's Simulate).** A run of a prepared protein goes on
  a new job lane (`LONG`, beside the queue) in a worker of its own. Its record is kept with
  the document (`md_runs` in the protein workspace), and its files are in `cache/md/runs/<key>`
  (`simulate/pipeline.py` writes them). Local tests pass: `test_pipeline` (including one real
  crambin run under `-m openmm`), `test_jobs*`, `test_md_runs`, `test_simulate_ui` (including
  a real run through the app path under `-m openmm`), `test_runner`, `test_protein_tool`,
  `test_minimise_ui`, and the architecture and import ratchets. Fixed on the way: a WSL
  interpreter was sent the trajectory's Windows path. **Not done yet:** a run by hand in the app
  on 5GNK (descriptors computed while it goes, Stop, save and reopen). `md_review` still runs its own copy of the chain (see MD_PLAN).
- **MD D2 built: a run plays on its protein (2026-12-07, Windows; "D2 as built" in
  `docs/MD_PLAN.md`).** Play in the Simulations pane; the models bar steps the frames (time
  beside the count, ✕ Stop Playing), fitted on Cα, solvent not drawn, a live run growing as it
  writes. Frames live on `Display.frames`, never in `Display.structure` (an edit would save them
  into the `.csd`). The atom map comes from `system.json`, since `run.json` is written only at
  the end. Tests: `test_display_frames`, workspace and tools `test_played`, `test_simulate_ui`,
  `test_protein_ui`, `test_protein_tool`, ratchets: green. **Owed by hand in the app on 5GNK,
  with D1's check:** play while running, scrub, Focus Ligand at a late frame, save/reopen,
  edit → stops.
- **MD D5 built: checkpoints, Resume, Extend and the GPU per run (2026-12-08, Windows; "D5"
  in `docs/MD_PLAN.md`).** The user's calls: Resume and Extend, the frames joining the same
  trajectory; a portable checkpoint (OpenMM State XML); one run at a time. Worker
  `worker_md` (checkpoints, resume), `worker.platforms` (devices), runner, `pipeline.resume_run`,
  `trajectory.truncate`; app: Platform row, Stop→Resume, `extend_dialog.py`. Tests:
  `test_trajectory`, `test_runner`, `test_pipeline` (with a `-m openmm` crambin stop, resume
  and extend), `test_resume_ui`: green. **Owed by hand on 5GNK** with D1–D4's checks: a 1 ns
  run on the CUDA entry, stopped near 0.4 ns and resumed (no jump at the join when played),
  extended by 0.5 ns; close chemsuite mid-run, reopen, Resume.
  **Next:** D6 (a bonded metal model).
- **MD D3 built: restraints from a selection (2026-12-07, Windows; "D3" in
  `docs/MD_PLAN.md`).** The user's calls: kept on the protein and managed in a pane; Freeze is
  a 100 kcal/mol/Å² hold, not zero mass; on for the whole run. Store
  `workspace/md_restraints.py`, pane `ui/restraints.py`, bridge `apps/viewer/commands/
  restraints.py`, engine `simulate/restraints.py` and two forces in `worker_md` (`_hold_user`).
  Tests: `test_restraints` (engine), `test_md_restraints`, `test_restraints_ui`, the worker's
  expression test and a `-m openmm` crambin run held by a distance and a freeze: green.
  **Owed by hand on 5GNK** with D1/D2/D4's checks: hold the hinge, a distance on its H-bond,
  freeze a far loop, run 1 ns, play it, and Analyze… (the frozen loop's RMSF near 0).
- **MD D4 built: Analyze… (2026-12-07, Windows; "D4 as built" in `docs/MD_PLAN.md`).** The
  user's calls: per-frame numbers in a new table window with a line plot; cluster
  representatives as ligand rows in the document's table. Engine `simulate/frames_analysis.py`
  (RMSD, RMSF, interaction occupancy, GROMOS clusters) on the player's fitted frames; bridge
  `tools/macromolecule/md/md_analysis.py` and its dialog; a cluster row shows its frame while the
  run plays (`follow.py`). Tests: `test_frames_analysis`, `test_md_analysis`, `test_simulate_ui`
  (and its `-m openmm` real run), ratchets: green. **Owed by hand on 5GNK** with D1/D2's
  checks: Analyze… a 1 ns run, the window and plot, RMSF colors, cluster rows and the jump.
  **Known edge, not fixed:** a cluster row keeps its frame's *index* in the player's strided
  list. A run over the 512 MB cap played while running (stride from the protocol), stopped
  early and analyzed (stride from what was written) has two strides, and the jump lands on the
  wrong frame. Rare at today's sizes (5GNK at 10 ps is ~1,000 frames); keeping the frame's time
  instead of its index would fix it.
- **MD gate passed; Minimize on by default (2026-12-06, Windows; details in `docs/MD_PLAN.md`).**
  - **The protocol (set B):** 4 fs with hydrogen mass 3, restraints released in stages, 1 ns
    equilibration. Metals are held by their contacts (D6 stage 1, labeled in every result):
    contacts within 0.2 Å at 500 kcal/mol/Å², a wall at 2.9 Å for every other N, O or S.
  - **The run:** the full `md_review run --redo` (`samples/prepare/out/md-setB`), then the 49
    metal entries and three others rerun at the stiffer hold (`md-run-metals500.log`). 179 of
    179 ran, no NaN, 509 ns/day. All 49 metal entries ran held, none drifted or crowded.
    `pytest -m bench tests/simulate/test_bench_md.py`: 10 passed. Scores in
    `samples/prepare/md-scores.md`.
  - **Phosphates (the user's call, 2026-12-05):** Prepare ionizes every phosphorus OH and
    every sulfonyl OH. No ligand form protonates an amine on a ring with a ring nitrogen.
  - **Ligands that leave, still open:** 4N3M (16.9 Å), 6NAF (10.8) and 6FFT (6.3) leave
    during the 1 ns equilibration. 6NAF and 6FFT leave at 2 fs without HMR too. 4N3M left in
    one of three seeds with HMR and none of three without. A third of its pocket is a symmetry
    mate's, so it waits on the biological assembly (holistic review item 5). The review counts
    a ligand only with 4 heavy atoms or more (D3O, peroxide and nitrite are not ligands), and
    measures a ligand held to a metal apart.
  - **Later: D6 stage 2, Phase C's decision (MD_PLAN's D6).** Phases A and B are built, and both
    measurements ran on the 49 metal entries (`samples/prepare/out/md-metal-plain/` and
    `md-metal-1264/`, the tables in MD_PLAN). No element validates: 12-6-4 keeps contacts far
    better than the plain ion but every tetrahedral zinc takes 2–3 waters and sits at 6, so
    `VALIDATED_METALS` stays empty and a chemist's run is unchanged. Iron (11 rubredoxin
    Fe(Cys)4 sites, all passing under the plain ion) stays unvalidated, the user's call.
    Phase C (bonded zinc: fetched ZAFF, then MCPB.py in WSL) needs its own plan and the
    user's go-ahead. Ligand-bound sites stay held.
  - **After that:** the biological assembly and the other items of
    `docs/prepare/holistic-review.md`.

- **Workspace layout reworked** (2026-12-02, Windows; plan in the session, rules in
  `docs/ARCHITECTURE.md`): one `DockHost` (`app/document/dock_host.py`) for the table window
  (`DocumentPanels`) and the viewer's `PanelWindow`, with `PanePolicy` for Filters (pinned) and
  Advanced Search (float-only); arrangements are saved as a Qt-free `core/layout.py` tree keyed
  by dock uid (`"tree"` under the `layout` key; a panel entry keeps its `uid`; a `PanelWindow`
  entry its `layout`). Old documents' `"docks"` (Qt `saveState`, `Panel{i}` names) still open.
  This fixed the viewer's panels reopening tabbed and its Arrange menu tabbing on split. Owed:
  a Mac check of save/reopen. Possible next steps: fold the Sequence window and the viewer's
  inner splitter into the tree; named layouts per user.

- **3D pharmacophores: H0, H1, H2 and H3 done** (H2 and H3 on 2026-12-02, Windows; ROADMAP §7a 2,
  [docs/PHARMACOPHORE_PLAN.md](docs/PHARMACOPHORE_PLAN.md), phases H0–H6). H0 landed the plan, the
  licence decisions in CLAUDE.md, the gates with their margins, `scripts/review/pharm_bench.py`
  and the hypothesis measurements in
  [docs/pharmacophore/h0-review.md](docs/pharmacophore/h0-review.md). **H1 is the whole Qt-free
  engine** — `model.py`, `perceive.py` + `data/features.json`, `receptor.py`, `match.py` (G3PS)
  and `score.py` — with 49 tests in `tests/apps/viewer/pharmacophore`, and everything measured in
  [docs/pharmacophore/h1-review.md](docs/pharmacophore/h1-review.md).

  **H2 put it in the app, as far as keeping and drawing goes** (2026-12-02): the store
  (`apps/viewer/workspace/pharmacophores.py`: `Kept` = id, protein, hypothesis, visible,
  hidden features; saved under `pharmacophores` of the protein workspace, remapped by session
  files, moved with its protein by Superpose in the same undo step), the layer
  (`apps/viewer/look/pharmacophore.py`, on new `spheres`/`cones` in `look/mesh.py`) and
  **Tools ▸ Pharmacophores** (`apps/viewer/ui/pharmacophores.py`, the bridge in
  `apps/viewer/commands/pharmacophore/pharmacophore.py`), 31 tests. Where it differs from the plan's H2
  bullets is listed at the top of `docs/PHARMACOPHORE_PLAN.md` — worth reading before H3, in
  particular: the store's event is the collection's own `changed`, so `workspace/session.py`
  (997 of 1,000 lines) was not touched; `look` takes a `Shown`, not the store's `Kept`, to keep
  the layering one-way; every vertex owns no atom (`NO_OWNER`) so hover cannot light a feature;
  there is **no `ui/tree.py` branch** (its children are selectable parts with include boxes).
  One thing to keep in mind: the panel's own tick calls the store, which answers with
  `changed`, so `fill()` refuses to rebuild while a box is being ticked (Qt is still inside the
  item), and an edit updates the row's cells in place rather than refilling.

  **H3 made it buildable and editable** (2026-12-02): **Tools ▸ Pharmacophore…**
  (`apps/viewer/commands/pharmacophore/pharmacophore_dialog.py`, the engine calls beside it in
  `pharmacophore.py`) builds from the one ligand the viewer has in hand — the focused one, or
  the pose of the current row, through `session.focused_ligand()` — with **From** choosing what
  is made of it: **Pocket** (receptor-based, the only source with exclusion volumes, whose
  radius and reach are now parameters of `receptor.from_complex`), **Ligand**
  (`perceive.hypothesis`) or **Selection** (`perceive.within`, the features wholly inside the
  picked atoms). The dialog follows the session, since `show_dialog` is non-modal, and unhooks
  in `done()` because the window keeps a closed dialog alive. In the panel every feature is
  edited through a `QStyledItemDelegate` on the first four columns, with Optional and Direction
  as their own check boxes, plus Add Feature (a menu of the eight types, put where the
  selection is) and Remove taking features as well as whole hypotheses. A direction is switched
  off, not dropped: `ANY_DIRECTION = 180` is **added** to the angle, a cone that holds
  everything, so the matcher asks nothing of it and the view draws no cone while the vector and
  the cone it had both stay (adding, not setting: `perceive` gives a hydroxyl's hydrogen 90°,
  so setting 180 and back would narrow it to 50°). **H4's `.ph4`/`.pml` writers must read
  `Feature.directed`, not `direction is not None`,** or a switched-off direction exports as a
  cone. A ligand is also in hand when only its atoms are picked, with nothing focused.
  28 tests (13 in `tests/apps/viewer/commands/pharmacophore/test_pharmacophore_build.py`, 8 more in
  `test_pharmacophore_ui.py`, 3 in the store's, 3 in the engine's and 1 in the look's), and the
  differences from the plan are listed under "H3 as built" in `docs/PHARMACOPHORE_PLAN.md`:
  **From** is Pocket · Ligand · Selection on one ligand, not the three sources the plan named.
  Feature edits and removals change the store, which is saved with the document, but they are
  **not undoable** — as alignments and docking runs are not. **H5 (matching in the pocket) is
  next.**

  **H4 done (2026-12-08, Windows): a pharmacophore travels.** The grammars were researched and
  written down first — [docs/pharmacophore/h4-formats.md](docs/pharmacophore/h4-formats.md)
  grades every claim (primary / second-hand / our inference / Pharmit-only) and lists what stays
  a guess. **Read it before touching the writers**, because the plan's own table was wrong in
  four places: `.ph4`'s scheme line has no `#` and is `tag type value` triples, its records
  carry `color`, `ebits`, `gbits` and (since 2014) `m` as well, **records wrap mid-line** in real
  MOE output, and `.pml`'s real root is `ElementContainer`, not `pharmacophore`.
  - **The engine** is `chemsuite/chem/pharmacophore/formats/` (`ph4.py`, `pml.py`, and an
    `__init__.py` that dispatches on the suffix, holds the dialog filters and writes LF-only
    through `io.formats.atomic_write` — the viewer's own `protein_io.write_text` has no
    `newline=` and writes CRLF on Windows). 34 tests in `tests/chem/pharmacophore/test_formats.py`.
  - **The UI is viewer-local**: `apps/viewer/ui/pharmacophore_files.py` and two entries in
    `menubar.py`'s `_file()`. **No bridge function and no new command key** — the viewer already
    holds the store and may import the Qt-free engine, so `apps/viewer/commands` is untouched and
    Import reuses the existing `PHARMACOPHORES` command to open the panel. Both functions take
    an explicit `path` so a test skips the dialog, as `save_structures` does.
  - **The user's calls (2026-12-08):** export is a submenu listing each hypothesis by name;
    an import lands on the protein in hand with the file's own coordinates; the `.pml` is
    written with LigandScout's native nesting (the reader takes the bare root too); and the
    CDPKit read-back check is in (`scripts/review/pharm_bench.py formats`).
  - **Three fidelity facts worth knowing:** each format drops the one type it has no name for
    (`.ph4` the halogen bond, `.pml` the metal) and the writer returns a note the status line
    shows; a `.ph4` title cannot hold a space, so a name comes back underscored; and **Phase
    turns an `Aro` with no `PiN` row after it into a hydrophobe**, which is why a directed ring
    writes its normal as a projected point.
  - **Measured, and better than expected:** `pharm_bench.py formats` ran on all five sample
    complexes and **CDPKit read every feature and every exclusion volume of every `.pml`**, its
    per-type counts identical to ours (the table is in `h4-formats.md` §4; 5GNK's halogen bond
    arrived as its `HALOGEN_BOND_DONOR`). So the user guide claims an independent reader, not a
    vendor. Watch the call: `Pharm.PharmacophoreReader(str(path), "pml")` — the
    `FileIOStream` overload needs a format argument and fails with a C++ signature dump.
  - **Still owed:** the by-hand pass in the app on 5GNK (build from the pocket, export both,
    read both back through the File menu).
  - Tests: `tests/chem/pharmacophore/test_formats.py` (34) and 6 more in
    `tests/apps/viewer/commands/pharmacophore/test_pharmacophore_ui.py`; `test_protein_tool.py`'s File-menu
    list grew the two entries. `tests/apps/viewer`, `tests/apps/viewer/commands`,
    `tests/apps/viewer/pharmacophore`, the architecture and import ratchets: green (927 passed, `-n 0`).

  **Gate 1 (self-match) passes:** RMSD **0.000 Å** and the identity transform on five sample
  complexes and nine committed test ones; a pose moved anywhere comes back to 1e-4 Å; 0.2 Å of
  noise on every atom still matches, 0.5 Å does not. **Gate 4** is 34–184 conformers a second on
  one core (5–29 ms each, plus 1.4–2.7 ms to perceive one). **Gates 2 and 3 are open** and need
  work, not a rerun: a screen in `pharm_bench.py` that drives **CDPKit's** matcher
  (`Pharm.PharmacophoreAlignment`) with the hypothesis ours is given, and then the ten DUD-E
  targets (`pharm_bench.py fetch`, ~20 MB each, **not on this PC**).

  **Four things to know before touching the engine.**
  1. **A hypothesis sits on the ligand's own perceived features, not on its atoms**
     (`receptor._own_features`). The first cut put features on contact atoms and *nothing*
     self-matched, because perception lumps a phenyl into one hydrophobe at the ring's center.
     Changing one half means changing the other.
  2. **A feature perception cannot produce is kept but `optional`**, with the reason in its
     `origin`; otherwise the hypothesis is unsatisfiable even by the crystal pose. Five such
     features over nine complexes (carbons RDKit calls polar, a metal contact on an aromatic N).
  3. **A direction is a constraint, not a gradient** (`score.fit` grades distance only). Grading
     the angle put ATP's crystal pose at 0.68 instead of 1.00, because a receptor-derived vector
     points at the partner and a ligand's own points along its lone pair. Cones: 50° (PLIP's
     bisector cut-off), 90° on a polar atom with one heavy neighbor.
  4. **numba was measured and not needed** — a match is 2–29 ms and the Kabsch fits are a small
     part of it — so `match.py` is numpy, against what the plan assumed. Look again if gate 3's
     screen turns out to be the hot path.

- **REINVENT4 phase 0 done** (2026-12-01, Windows; ROADMAP §7.0i,
  [docs/generate/phase0.md](docs/generate/phase0.md)). Measurement only — **no app code written
  yet**, so phase 1 starts from a clean tree. Decision: **WSL + CUDA, no native Windows
  install**; all three of the plan's open questions are answered in that file, and its §7 lists
  the ten things phase 1 must do that the plan as written did not know.

  **On this PC, not in the repo** (so the Mac must redo it): conda env `reinvent4` (Python 3.11,
  **7.0 GB**) at `~/miniconda3/envs/reinvent4` in WSL; the clone at `~/reinvent/REINVENT4`
  (commit `0f075b3`, REINVENT 4.9.34); the 7 Zenodo priors (510 MB) at `~/reinvent/priors`, each
  md5-verified, with our SHA-256s recorded in phase0.md §2a; runs under `~/reinvent/runs/`.
  Install is `python install.py cu126 -d none` **plus an explicit `pip install scipy`** — `-d`
  must never be omitted (its default pulls the forbidden `openeye` and `isim`) and `-d none`
  alone leaves REINVENT unable to start.

  Headline numbers: four generators sample (Analogs/Mol2Mol, R-groups/LibInvent,
  Linker/LinkInvent, de novo); phase 2's bridge is **proven end to end** at **0.32 s a step**
  with chemsuite's own `.venv` interpreter scoring an RL run from inside WSL; **no GPU needed**
  for sampling (warm CUDA 4.8 s vs CPU 9.5 s per 1,000 molecules, but **138 s for the
  first-ever run** — CUDA PTX warm-up); a cancel keeps molecules *and* checkpoint only if it
  signals the Linux pid instead of terminating `wsl.exe`.

- **REINVENT4 phase 1 done** (2026-12-01, Windows; ROADMAP §7.0i). **Design ▸ Generate…**
  ships: the Qt-free `chemsuite/apps/table/generate` (config, priors, download, worker, runner, result) and
  the bridge `chemsuite/apps/table/tools/generate` (tool, dialog, table), a new **Design** menu, the three
  `generate_*` entries in `core/external_tools.py` with a **Test** button and a priors
  **Download…** in Settings ▸ External, and `envs/reinvent-linux-64.yml`. User guide §11 is new.

  **Two things to know before changing it.** `chemsuite/apps/table/generate/worker.py` is listed in
  `tests/test_architecture.py`'s `POPEN_MODULES`, agreed with the user on 2026-12-01: its
  `Popen` is inside the `SCRIPT` that runs in REINVENT's interpreter, which cannot import
  `core.jobs.children`; the worker reaps REINVENT on SIGTERM, SIGINT and stdin EOF, and a
  SIGKILL of the worker is the one orphan case left. And an event line **must carry the
  request's `id`** — `core/jobs/lines.py:225` drops a line whose id does not match *before* it
  looks at the event, so an id-less event is silently discarded and never resets the silence
  timer; the worker also beats every 10 s so a quiet run is not called hung.

  `tests/apps/table/generate/fake.py` builds a **real throwaway venv** with a stub `reinvent` package in
  it, rather than retro's `/bin/sh` shim, so the worker suite (including both cancel paths)
  runs on Windows as well as Linux. It runs chemsuite's own `worker.SCRIPT`, never a copy.

  **The engine half of the manual pass is done** (2026-12-01): `chemsuite/apps/table/generate` drove the
  real install in WSL and all four generators sampled — Analogs 14, R-groups 20, Linker 18,
  de novo 17 of 20 asked, 4.3–7.0 s each — with the Test button reporting
  `REINVENT 4.9.34 … PyTorch 2.13.0+cu126` in 8.9 s. It is repeatable as
  `scripts/review/generate_check.py` (`CHEMSUITE_REINVENT_PYTHON`,
  `CHEMSUITE_REINVENT_PRIORS`, `--wsl`), which is the by-hand check phase 0 §3a asked for when
  the supported REINVENT version moves. A priors folder may be a UNC path into WSL
  (`\\wsl.localhost\Ubuntu\home\hp\reinvent\priors`): `windows_to_wsl` turns it back into a
  Linux path.

  **It found one wrong claim, now fixed** (`7366ab3`): a cancelled *sampling* run keeps
  nothing, because REINVENT opens its output file only when sampling has finished
  (`run_sampling.py`) — a 300,000-molecule de novo run cancelled at 12 s left no CSV at all.
  The dialog no longer passes `keep_partial`, and the user guide no longer promises the
  molecules already generated. Phase 3's staged-learning runs do grow their CSV as they go, so
  the runner still reads whatever is there.

  **The GUI half is done too** (2026-12-02): Settings ▸ External took the WSL interpreter and
  the priors folder, both Tests passed, and all four generators ran from Design ▸ Generate… with
  their molecules opening as a new window (analogs 15 of 20 in 7.2 s, R-groups 19 in 4.6 s,
  linker 19 in 4.7 s, de novo 20 in 4.3 s). Repeatable as `scripts/review/generate_gui_check.py`.

- **REINVENT4 phase 2 done** (2026-12-01, Windows; ROADMAP §7.0i,
  [docs/generate/phase2.md](docs/generate/phase2.md)). New and Qt-free:
  `chemsuite/apps/table/generate/objective.py` (an endpoint computed from a bare SMILES — a descriptor key, a
  `.csqm` model, a shipped permeability model, an alert count — with `apps/table/analysis/mpo.py`'s own
  `Desirability` applied unchanged), `score.py` (the scorer REINVENT runs in chemsuite's own
  interpreter) and `stage.py` (the staged-learning TOML, chemsuite as one `ExternalProcess`
  component). `scripts/review/generate_check.py` gained `--rl`. **No UI**, by agreement: phase 3's
  Design ▸ Optimize… is where a chemist meets it.

  **Verified against the real install** (WSL, CUDA, REINVENT 4.9.34): a 25-step campaign scored
  entirely by chemsuite learns, 0.595 → 0.842, at 2.48 s a step against 1.55 s for REINVENT's own
  QED component — **0.92 s a step is the bridge**, ~7.7 min over 500 steps. A batch of 64 costs
  0.69 s for QED + PAINS and 1.5–2.2 s once a `.csqm` is in the objective (the archive is read
  once a step).

  **Four things to know before changing it.** REINVENT's transform registry has **no linear
  ramp**, which is why desirabilities are computed our side (the plan said otherwise). Its CSV
  reporter **raises if the header changes between steps**, so a failed batch must still answer
  with every key the objective names — `blank_payload` — while a failure *before* any molecule is
  scored deliberately sends `{}` so the run stops at step 1. A metadata column is named
  `<our key> (<the component's first endpoint>)`, which is why the value column is `<name> value`
  and not `<name> (raw)`: REINVENT writes its own `(raw)` column. And `shlex.split` of
  `params.args` is POSIX even on Windows, so the spec path is `shlex.quote`d (single quotes are
  the only POSIX quoting that keeps a Windows path's backslashes) while
  `params.executable` is the app's python as *REINVENT* sees it (`/mnt/c/…/python.exe`) — the
  asymmetry phase 0 §6a measured.

  Phase 3 built all of that; the check script now drives `runner.learn()` instead of the worker.

- **REINVENT4 phase 3 done** (2026-12-02, Windows; ROADMAP §7.0i,
  [docs/generate/phase3.md](docs/generate/phase3.md)). **Design ▸ Optimize…** and the **Campaign**
  pane ship. New: `apps/table/generate/learn.py` (REINVENT's per-step log line, and the summary CSV read back
  best-first with duplicates collapsed), `runner.learn()`, `stage.py`'s `smiles_file` /
  `sample_strategy` / `[diversity_filter]` / `limit`, `objective.choices_for`, and in
  `apps/table/tools/generate`: `campaign.py` (the document part), `optimize_dialog.py`, `objective_grid.py`,
  `campaign_panel.py`, `curve.py`. User guide §11 has two new sections.

  **Four things to know before changing it.**
  1. **The curve is the log, not the CSV.** REINVENT logs
     `Score: 0.59 Agent NLL: 36.17 Valid:  98% Step: 1` once a step and the worker has forwarded
     it since phase 1 (`_notable` matches `Step:`), so nothing polls a file another process is
     writing. A sampling run logs `Step:` lines without a score, which is why `step_of` needs
     both.
  2. **A step reaches the pane through the part, not the panel.** The job's `emit_partial` →
     `job.partial` hop puts it on the GUI thread, the dialog writes it into the `Campaigns`
     document part, and the pane follows the part's `changed` signal — so a pane opened mid-run
     picks the run up, and closing it does not stop anything. **Stop** works only for a run this
     window started (a job belongs to a window); the Jobs tab stops any.
  3. **`keep_partial=True` here, unlike sampling.** A stopped campaign's CSV is complete to its
     last finished step and its checkpoint is written (phase 0 §5).
  4. **The fake's checkpoint is written each step**, not on the signal as REINVENT's is, because
     Windows cannot deliver a signal to a handler and the cancel path is the one most worth
     testing on both machines (`FAKE_REINVENT_LEARN` is its knob: `""`, `fail`, `wait`).

  **The GUI half is done too** (2026-12-02, `generate_gui_check.py --only optimize`): a 12-step
  campaign ran from the dialog and its curve filled the pane step by step (21.4 s, best step mean
  0.830, 380 molecules of 384); a second was stopped from the pane's Stop at step 2 of 240 and
  kept its 64 molecules; the document saved and reopened with both campaigns and the pane back on
  the one it was showing. Continuing a campaign from its checkpoint is a later item by agreement.

- **REINVENT4 phase 4 done — the last planned phase** (2026-12-02, Windows; ROADMAP §7.0i,
  [docs/generate/phase4.md](docs/generate/phase4.md)). **Design ▸ Fine-tune…**, the **Models**
  pane, and a **Model** row in Generate and Optimize. New: `apps/table/generate/tune.py` (the
  transfer-learning config, the seeded split, `epoch_of`/`best_epoch_of`), `runner.tune()` +
  `TuneResult`, a `model` field on `SampleOptions` and `LearnOptions` (with `config.model_in`),
  and in `apps/table/tools/generate`: `models.py` (the document part), `tune_dialog.py`, `models_panel.py`,
  `model_row.py`. `generate_check.py` gained `--tune`; user guide §11 has three new sections.

  **Five things to know before changing it.**
  1. **The model is kept by path, never in the document** — 22 MB for de novo, 77 for Mol2Mol.
     A cleared cache or the other machine leaves it listed and `(missing)`, which
     `ModelChoice.problem()` refuses before a run rather than halfway through one.
  2. **The epoch kept is REINVENT's "best validation loss" epoch**, not the last: its checkpoint
     is renamed over `model.prior` and the others are deleted, because REINVENT writes one every
     save epoch *and* samples a batch for its own report there. That is why `save_every` spreads
     about ten over the run instead of saving every epoch.
  3. **There is no loss curve, by agreement.** The per-epoch loss reaches only TensorBoard or a
     `[responder]` URL REINVENT POSTs JSON to; progress is epochs, read from tqdm's own bar
     (`Epoch 3|…`, which arrives as a line because the worker reads its child in text mode) or
     CUDA's per-epoch memory line.
  4. **In a campaign the fine-tuned model is the `agent_file`**; `prior_file` stays the stock
     prior, since that is what the KL term pulls against.
  5. **The 20-structure floor is chemsuite's judgment**, not REINVENT's: the real install trains
     on two molecules in 7 s (phase 4 §3). `FAKE_REINVENT_TUNE` is the fake's knob (`""`, `fail`,
     `wait`).

  Measured on the install: de novo **3.88 s an epoch**, Analogs **96.45 s** (Mol2Mol trains on
  *pairs*), both models sampled afterwards.

  **The GUI half is done too** (2026-12-02, `generate_gui_check.py --only tune`): Design ▸
  Fine-tune… trained de novo on a 40-molecule series (6 epochs in 12.9 s, 36 trained, 4 held back,
  epoch 6 kept at loss 23.114, 22 MB), the Models pane opened on it, Generate sampled 20 molecules
  from that model, and the document saved and reopened with the model still found on disk.

  **What the GUI pass found and fixed** (2026-12-02, all four phases driven through
  `scripts/review/generate_gui_check.py` against the WSL install): the primary button of all three
  Design dialogs never followed its own count — Molecules, Steps and Epochs were not connected to
  `refresh()`, so a chemist who typed 500 still read "Generate 100 Molecules" and the ⚠ problem
  appeared only when something else changed (`RowsChoice` was unconnected too). `verb()` was right
  all along, which is why the tests missed it: they called the method, not the button. The new
  tests read `dialog.primary.text()`. And the Campaign pane put two different numbers both called
  "best" on one line — the best step mean from the curve and the best single molecule from the
  CSV; `learn.summary` now says "best molecule".

  **What of REINVENT is still not exposed** was audited on 2026-12-02 and written up as four
  numbered items at the end of ROADMAP §7.0i — REINVENT's own scoring components in the objective
  (the one worth doing first), several stages in a campaign, the rest of staged learning's options
  (inception, `use_checkpoint`, the three remaining diversity filters, the learning strategy
  combo), and the `scoring`/`enumeration` run types with Pepinvent. Each generator is now labeled
  with REINVENT's own name for its model (`Generator.engine`, so the combos read
  **Analogs (Mol2Mol)**), which is what makes that list readable against REINVENT's documentation.

- **Permeability** (2026-11-25, Windows, committed to `dev` as `647054e`; ROADMAP §7.0d, plan
  approved in-session). **Done and shipping:** two models at Chemistry ▸ Calculate ▸
  Permeability…, MDR1-MDCK ER (0.360 MAE, R² 0.512, SVR) and Caco-2 (0.354 MAE, R² 0.655,
  random forest), both out of fold on scaffold splits, fitted by `chemsuite/apps/table/qsar` and applied
  in numpy at ~13 ms a row. `chemsuite/permeability/data/*.csqm` (12 MB total) is pinned by
  size and SHA-256 in `models.PINS`, with Biogen's MIT licence and a NOTICE beside it, and
  `pyproject.toml` has the `package-data` entry they need to reach a wheel. Full suite green.
  Everything measured is in `docs/PERMEABILITY_PLAN.md`.

  **Tabled deliberately — four open items, none blocking:**
  1. **The `pka` arm has no accuracy number.** It was abandoned on measured cost, about 60
     CPU-seconds a molecule on two independent sets (MDCK ~67,000 CPU-s in 2 h, Caco-2
     ~50,000 in 1 h, neither finishing its pool), against ~13 ms a row for what ships. The
     same pass would run at predict time, so cost alone closes it as a *default* — but the
     user's call during planning was that the bake-off decides on accuracy, so this reverses
     that on different grounds and the accuracy question is genuinely still open. To settle
     it: `train.py --arm pka --endpoint caco2` (the smaller endpoint) overnight. If it clears
     +0.05 log MAE the answer is a second, slower, optional model, which is new scope.
  2. **`train.py` does not pass a `progress` callback into `features.build`**, so pool
     progress is invisible and the two runs above had to be killed blind. Fix this first, and
     run an expensive arm on the smallest endpoint first.
  3. **`certifi` is in `.venv` but not in `pyproject.toml`.** Python's HTTPS to
     `dataverse.harvard.edu` fails on this PC without it, so `scripts/permeability/fetch.py`
     needs it on a fresh venv. Whether it belongs in the dependencies is undecided.
  4. **Caco-2 is data-limited**, not model-limited: three feature pools and three different
     winning estimators give the same score. The lever is the Esaki 2024 ChEMBL curation
     (+1,661 entries, with its exclusions applied), not more tuning.

  **PAMPA was fitted and held back** (ROC-AUC 0.740 but balanced accuracy 0.570 on data that
  is 85% permeable). It is still curated and trainable, and restoring it is one entry in
  `ENDPOINTS` plus a pin; the classification column path stays covered by a test.

  `samples/` is gitignored, so the pinned snapshot and curated CSVs are local to this PC —
  `scripts/permeability/fetch.py` reproduces them by digest on the Mac.

- **Scaffold Tree** (2026-11-25, Windows, merged to `main`; ROADMAP §7.0h item 2, plan
  approved in-session). New: `apps/table/sar/scaffold_tree.py` (the engine; rules after ScaffoldGraph,
  rule 7 chemsuite's own), `apps/table/tools/sar/scaffold_tree_ui.py` (Data ▸ SAR ▸ Scaffold Tree…, a
  `QTreeView` panel), `TreeTableModel` in `apps/table/widgets/result_table.py` (a tree model base:
  tools cannot call `index.column()` under the `.column(` ratchet), tests
  `tests/apps/table/sar/test_scaffold_tree.py`, `tests/apps/table/tools/sar/test_scaffold_tree_ui.py`. Targeted
  tests pass; the full suite passed before the merge (with GTM).
- **GTM, map + landscapes** (2026-11-25, Windows, merged to `main`; ROADMAP §7.0h item 1, plan
  approved in-session). New: `apps/table/analysis/gtm.py`, `apps/table/tools/space/gtm_ui.py` (Data ▸
  Dimensionality Reduction ▸ Generative Topographic Map…), `apps/table/plots/gtm.py` (the GTM
  Landscape plot kind), tests `tests/apps/table/analysis/test_gtm.py`, `tests/apps/table/tools/space/test_gtm_ui.py`;
  edits to `apps/table/plots/{spec,controls,panel}.py`, `tools/{space,plot}/tool.py`, the guide and
  ROADMAP. The full suite passed before the merge (every plot's saved
  state gained `gtm_map`/`gtm_value`, and documents gained the `gtm_map` asset kind). Found,
  not fixed:
  `np.linalg.eigh` of 2048 × 2048 takes ~30 s on this PC, which is most of a fingerprint
  SOM/PCA/GTM's time (PCA in `embedding.pca_axes`).

- **Memory and CPU deep dive** (2026-11-24, Windows, 6 physical cores / 12 threads / 32 GB;
  uncommitted). Symptom on the work PC (16 threads, 16 GB): pKa and MMP slow the whole
  machine, and Python's memory (Task Manager's default column, the private working set) stays
  high while idle. Harness in `scripts/review/` (`memlib.py`, `pka_pool_mem.py`,
  `mmp_mem.py`; `.venv` python, args `SDF N [workers]`). Done:
  - **pKa model shared** (`chem/ionisation/unipka/mapped.py`, `core/folders.py`): the weights are
    written once as float32 to `<cache>/derived/` and memory-mapped read-only by every
    worker. 11 pKa workers: ~3 GB private → 0.57 GB (52 MB each) plus one shared 182 MB;
    predictions bit-identical, same speed.
  - **Idle workers end** (`JobRunner.end_idle_workers`): the shared pool after 60 s with no
    job running or queued, the wide worker after 300 s; the next job starts new ones.
  - **Worker count scales with the machine** (`core/jobs/machine.py`, `default_workers`):
    physical cores − 1, and no more than 25% of RAM (or 50% of free RAM) at 250 MB per
    worker. Cost measured here: 5 workers instead of 11, MMP 50k rows 66 s → 118 s.
  - Picture cache per result table capped at 32 MB as well as 400 pictures; `Pair` uses
    slots and MMP keeps one copy of each fragment SMILES (50k rows peak 371 → 317 MB).
  - Not done: the app process's BLAS threads (they reserve ~30 MB commit each, not in the
    Memory column; now follow `default_workers`, so fewer).
- **Table responsiveness at 100k rows** (2026-11-24, uncommitted; bench
  `scripts/review/table_ops_bench.py samples/bindingdb_100k.csd [--profile STEP]`, a real
  offscreen window, each step timed until idle). Fixed in `apps/table/grid/view_selection.py`:
  - Replacing a scattered selection used `ClearAndSelect`, which compares old and new ranges
    pairwise: every other row 11.7 s, inverting it 22 s → 0.4 / 0.7 s (clear, then Select).
  - Select All mirrored every column into the header's selection model, so each header
    repaint (any hover) asked about every row: 2.7 s per repaint → instant. The mirror is now
    filled only during a Ctrl+press on a column header (`TableView.header_press`).
  - `selected_column_names` (header menu) read from the ranges, not `isColumnSelected`.
  - Left: with ~50k scattered rows selected, a page of scrolling ~110 ms and a Ctrl/Shift+click
    ~0.5 s (Qt scans every range per painted cell / merge). Removing it means drawing row
    selections from the store instead of Qt's selection model: a bigger change to plan.
  - Found, not fixed: Edit ▸ Select All from the menu after a column-header click stays in
    column mode, so the store gets no rows (Delete Selection then deletes nothing).

- **Macromolecule Viewer** (2026-11-16, plan approved; Claude's plan file on the Windows PC,
  `whimsical-growing-ripple.md`). The Protein Viewer is renamed in the code and on screen:
  `chemsuite/protein` → `chemsuite/apps/viewer`, `apps/table/tools/protein` → `apps/viewer/commands`
  (tests follow). **After pulling, run `pip install -e .` once, and delete any leftover
  `chemsuite/protein`, `tests/protein` and `tests/apps/table/tools/protein` folders** (only
  `__pycache__` is left in them, and Python can import them as namespace packages). Saved
  names are unchanged (asset kind `protein`, the `protein_workspace` part, tool ids), so every
  document opens as before.
  - Done: session files (`.cspx`, `apps/viewer/workspace/file.py`; Open, Save Session,
    Replace or Add with ids renamed); File ▸ Save (every shown structure in one file);
    Clear Session; the list's Rename / Duplicate / Delete; the Ligand and Window menus folded
    into View and Tools; Sequence pinned at the right (a corner `QMenuBar`).
  - Deferred: opening a `.cspx` from the table window's File ▸ Open (the app cannot call a
    tool until the tool hooks of Phase E); the standalone viewer (Phase D.2–3).
  - Undo of Clear Session brings the structures back with their looks, not the focus, saved
    selections, labels or measurements (the guide says so).
  - Found: a style sheet on a menu-bar corner `QToolButton` keeps the palette it was polished
    with, so the table window's **Layout** and **Log** buttons draw white text after a switch
    to the Fusion light theme at run time (Preferences). Not fixed yet.
  - Hierarchy deep dive (2026-11-16, against PyMOL 2 and ChimeraX 1.12 on the Windows PC):
    a chain is everything with that author chain id (polymer, ligands, ions, waters) in all
    three; the list's chain entries are polymer-only, as ChimeraX's chains; NMR models are
    PyMOL's states; sequence gaps come from the entity sequence (PyMOL adds coordinate-less
    CA atoms instead). Fixed: chain names over four characters merged (`AA-10`/`AA-11` in
    assembly files); a blank chain could not be selected (`chain ''` now, PyMOL's spelling);
    two residues modelled at one place (1EJG PRO/SER 22) were both shown and both kept by
    Prepare (now one group, one letter). Open, not fixed (the user's call):
    - Segment ids: done (2026-11-16). `Structure.chain_segment`, one per chain; a chain whose
      residues change segment is cut into one chain per run (`io._split_segments`, every
      model, before the entities); `segi`/`segment` select; labels `PROB/THR 1`; PDB writes
      them back, mmCIF does not (no standard field). Still keyed by chain name alone, as
      before: `ligands.py` ligand ids and `simulate/build.py` residues.
    - A model whose atoms differ from the first is dropped with only a log line (PyMOL and
      ChimeraX keep it).
    - Kinds differ by design: a glycan-only chain (2RH1 B) is listed under Glycans, not as a
      chain; PO4/SO4 are additives (PyMOL inorganic, ChimeraX ions or ligand); lipids
      (CLR, PLM) are ligands.
    - The Sequence Viewer shows the first residue at a shared place even when the other is
      picked (ChimeraX does the same).
- **Architecture refactor** (plan approved 2026-11-11; a copy is in Claude's plan file on the
  Windows PC, summarised here). The Protein Viewer becomes a subproject: a Qt-free engine and
  workspace (`chemsuite/apps/viewer`, with its own `.cspx` session format), a Qt workbench UI
  (`chemsuite/apps/viewer/ui`), and one bridge to the table (`chemsuite/apps/viewer/commands`). The app
  around it gets a shared shell.
  - Phase A, done: protein-only documents ask to save; reopened proteins keep their look;
    custom colours saved; `ToolPanel` base and `DocumentPanels`; `JobHost`; layering tests
    (`core` imports no domain package except `core.io` → `sketch`, and `app` never imports a
    tool).
  - Phase B, done 2026-11-11: `app/{shell,widgets,render3d,document,table}`;
    `protein/{structure,chem,look,ui}` (`ui` was `app/protein`, with its own shaders); the
    bridge in `apps/viewer/commands` (`rows.py`, `follow.py` with the workbench's `LinkedRow`,
    `to_table.py`); `core/io` → `chemsuite/chem/io`; tests mirror the code. Moves are done by
    `scripts/move_modules.py`. The launcher moved to `chemsuite.apps.table.main`: after
    pulling, run `pip install -e .` once on each machine (until then `chemsuite` will not
    start).
  - Not moved in Phase B: `apps/viewer/workspace` (Phase C creates it), and the plan's shared
    choosers (`tools/*/common` widgets into `ui/widgets`), which merge code rather than move
    files (Phase E).
  - Phase C, done 2026-11-12: `core/history.py`, `core/assets.py` (`AssetStore`, `AssetHost`),
    `core/container.py`; the Qt-free `apps/viewer/workspace` session with `SessionSignals` in the
    UI; the workspace saved as a document part (`ToolContext.document_part`) with the viewer
    closed, old documents migrated. `Workspace` moved to `apps/table/document/workspace.py`.
  - Next, Phase D (`.cspx`, the shared start-up, scoped commands, standalone
    `chemsuite --protein`), and Phase E (ToolContext helpers, one 3D stack, tool hooks and
    external workers, splitting long files). After that, viewer Phases 3–5 (presets and views,
    look undo, analysis).
  - Several tables in one window was considered and set aside (2026-11-11).
- **Plots** (2026-11-12): colour maps, colour and size ranges and point sizes in every plot's
  options (`apps/table/plots/controls.py` holds the controls, `spec.py` the `PlotSpec`); the
  Constellation Plot (`apps/table/sar/constellation.py`, the CCR method with a pruned RECAP search;
  `apps/table/plots/constellation.py`, the renderer and the background `CoreFinder`).
- **Plots, 2026-11-14:** a selection made in a plot scrolls the table to its first new row
  (`apps/table/grid/snap.py`). **TMAP and Chemical Space Networks** (ROADMAP §7.0d, plan approved
  2026-11-14) are done:
  - The Qt-free `apps/table/analysis/graphs` package holds:
    - `knn.py`: exact neighbours up to 10k rows; above that, MinHash over the Morgan bits, a
      prefix forest and one neighbour-of-neighbour pass, reranked by exact Tanimoto;
    - `trees.py`;
    - `layout.py`: a seeded multilevel force layout (Walshaw), with packing;
    - `tmap.py` and `csn.py`.
  - `apps/table/plots/finder.py` is the shared background `Finder`, and `CoreFinder` now builds on it.
  - `apps/table/plots/graph.py` holds `GraphFinder` and `GraphRenderer`; `GraphRenderer` is a
    `ScatterRenderer` whose points come from the layout.
  - Bench: `scripts/review/chemspace_bench.py` (`smiles`, `knn`, `tmap`, `csn`; it caches under
    `samples/chemspace`).
    - Measured on 49k BindingDB compounds: recall@10 0.89; TMAP in 15 s.
    - A 5k-compound network at 0.65: 1.6 s.
  - Not done from the plan:
    - `tmap-silicon` as a side-by-side reference (no bench venv yet);
    - TMAP above 49k rows (no larger set in `samples/`);
    - the redraw benchmark at 100k points.
  - Open: a few branch crossings in big TMAPs (more fine force steps may help); MHFP6 as a
    fingerprint choice.
- **Protein editing and the Sequence window** (2026-11-11/12, before Phase C, at the user's
  request): a click selects an atom (double-click the residue, Alt-click the chain); Edit ▸
  Delete, Element, Charge, Rename Residue/Chain, Renumber, Undo/Redo, each one table step
  (`apps/viewer/structure/edit.py`, `ProteinSession.edit`, the look carried by uid in
  `Display.carry`); a ligand's linked rows are relabelled in the same step
  (`LinkedRow.relabel`, `ToolContext.cell_ops`). The sequence strip moved into its own window
  (the Sequence menu, last), with a row each for ligands, glycans, additives, ions and waters.
  Phase C moves the session's edit code into `apps/viewer/workspace` with the rest.
- **CI** was red from RDKit 2026.9.2 (fixed 2026-11-12): cocaine's wedges (the sketcher now
  keeps the layout whose stereo survives nudges), Murcko scaffolds on macOS ("bad any cast":
  `apps/table/descriptors/scaffold.py` stands in, equal to RDKit's on 26,048 molecules), a protein-tree
  use-after-free on Linux, and job callbacks reaching a closed window.
- **By-hand check of Protein Viewer Phase 1 on Windows** (ROADMAP §7.0c).
  Done 2026-11-11 by script:
  - 5GNK: 80U's bond orders come from the file's own component table, and from the CCD when
    the file has none (the acrylamide's C=C intact, no ⚠); geometry alone loses the C=C, so
    the ⚠ there is right. 1ATP's ATP from the file. `samples/5GNK.cif` is a local copy.
  - Direct3D and WARP draw the same, light and dark. Fixed: ghosted (focus) and selected
    cartoons drew as yellow speckle on Direct3D, which interpolates the flag 4.0 as 3.9999.
  - Fixed (found by hand): closing the viewer window left its deleted session listening to
    the table, so the next Remove, Fetch or row change raised and the table view missed it.

  Still by hand:
  - Play 1D3Z's NMR models.
  - Focus Ligand: check the pocket skin and the fog.
  - Label residues. Step through ligand rows. Move a pose in the sketcher and confirm it
    overlays in the pocket.
  - Run Interactions to Table and cancel it part-way: the finished rows must stay.
  - Remove a protein, then undo.
  - Copy Shown Rows to a new document and confirm the protein travels with them.
  - Save, reopen, and confirm everything comes back.
  - WARP over RDP or with the GPU disabled (forced WARP is checked; the automatic fallback is
    not).
- **Known issues:**
  - When a pocket is focused, the faded ribbons in front of it can cross the ligand.
  - A kept row whose protein was removed is not yet marked in the table.
  - Save Protein As (mmCIF) drops the file's `_chem_comp_*` tables, so a ligand with no CCD
    entry reopened offline falls back to a geometry guess. Document saves keep them.

- **Protein preparation** (plan approved 2026-11-11, `docs/PREPARE_PLAN.md`): a coupled
  protein–ligand protonation and hydrogen model in `chemsuite/apps/viewer/prepare/`.
  - **P0 done 2026-11-12**: [`docs/prepare/p0-review.md`](docs/prepare/p0-review.md)
    has the licences, the 262-entry neutron set, the scores and the acceptance thresholds for
    P1–P3. The harness is `scripts/review/prepare_truth.py` and `prepare_review.py`, with the
    bench test `tests/apps/viewer/test_bench_prepare.py`.
  - The data live under `samples/prepare` (not committed) and are rebuilt by
    `prepare_review.py`'s steps: inputs, reduce (in WSL), propka and gemmi (in a bench venv),
    protoss and score.
  - **MOE** is optional (2026-11-12: its outputs are hard to get, so P1 goes ahead without
    them). If they ever come: Protonate3D on `samples/prepare/inputs/<ID>.pdb` at the pH in
    `samples/prepare/moe/entries.csv`, saved as `samples/prepare/out/moe/<ID>.pdb`, then
    re-run `score` and add the column to the review.
  - **P1 in progress** (plan approved 2026-11-12; Claude's plan file on the Windows PC,
    summarised here). Done: `structure/edit.add_atoms` (new atoms into residues, uids kept);
    `CcdCache.block`; `apps/viewer/prepare/templates.py` (CCD ideal geometry, internal
    coordinates and rotors for every hydrogen; 51 residues bundled in `prepare/data`, rebuilt
    by `scripts/build_prepare_templates.py`). Facts found: the CCD draws Lys, Arg and His
    charged and the termini neutral; NME's hydrogen is placed from the residue before it.
  - **`hydrogens.py` done 2026-11-12** (`add_hydrogens` → `Protonated`: structure, `states`
    such as HID/HIE/CYM, `Rotor`s by uid, `Note`s). Templates where every reference atom is
    present; otherwise VSEPR from the real neighbours, other residues included (the amide H
    in the peptide plane). His is HIE unless NE2 binds a metal or another residue; a soft
    metal (Zn, Fe, Cu…) within 2.9 Å takes a proton's place. Ligands: `to_mol` +
    `AddHs(addCoords=True)`, CCD hydrogen names where known. On ubiquitin's NMR hydrogens
    the fixed ones land 0.03 Å from the deposit. `prepare_review.py chemsuite` (~1.5 min)
    gives the no-flip baseline: orientation 50/48/51%, His tautomer 48%, Asp/Glu/Lys/Tyr/Cys
    the textbook numbers, ligand H count 96%. Fixed on the way: `Template.with_hydrogen`
    dropped `charges`; the harness read every 1.34 Å S–H as absent (Cys rows of
    p0-review.md re-scored, 356 Cys now).
  - **Flips, His states and rotors done 2026-11-12** (`sites.py`, `energy.py`, `solve.py`;
    `solve.optimise(protonated, ph)` → structure and `Choice`s with gaps). Weights fitted by
    `prepare_review.py fit` (training half by CRC32 of the ID) and set as the
    `energy.Weights` defaults. All 262: Asn 86.2, Gln 80.4, His orientation 89.6, His
    tautomer 63.9% (Reduce 85/79/88/62); the test half also beats or matches Reduce. Details
    and what is open (His charge, HID read as HIE) in
    [`docs/prepare/p1-review.md`](docs/prepare/p1-review.md); the bench test holds the
    marks. Iterating: build the tables once and pickle them (the fit takes ~3 min
    otherwise); re-run `chemsuite --redo` before `score`.
  - **P1 done 2026-11-12**: `inspect.py` (report rows), `repair.py` (one location; missing
    side chains and OXT from templates), `pipeline.prepare` (repair → waters → hydrogens →
    optimise; report with ⚠ for near-ties). The benchmark runs the pipeline: Asn 86.2, Gln
    80.4, His orientation 89.6, His tautomer 63.6%, ligand H 96.0%, all 262 entries.
  - **P2 done 2026-11-12** ([`docs/prepare/p2-review.md`](docs/prepare/p2-review.md)):
    titration forms in `sites` (with `titrate=True`), pH-linear tables and new terms in
    `energy`, `populations.py` (mean field, Monte Carlo as the check), `pipeline`
    `Options.titrate`, `Prepared.pka` and `population`. On PKAD-R's test half the RMSE is 1.32
    against PROPKA's 1.33; neither beats the null model (1.15). With titration on, the neutron
    His and Asp/Glu marks drop, so it is **off by default**. P1 reproduces byte for byte with it
    off. Data: `samples/prepare/pkad` (PKAD-R CSV saved by hand; `pkad_review.py fetch`,
    `propka`, `tables`, `fit`, `chemsuite`, `score`).
  - **P3 done 2026-11-13**: ligand protomers and tautomers (`ligand_sites.py`), pocket waters
    (`waters.py`), metal coordination; the named cases in `tests/apps/viewer/prepare/test_named_cases.py`.
  - **P4 done 2026-11-14** (the docking plan's Stage A): **Protein ▸ Prepare…**
    (`apps/viewer/commands/prepare/prepare_dialog.py`) — protein, pH, waters, repair, optimise, and Titrate
    (Off / Pocket / All) folded away — run as a background job and applied with
    `session.edit` as one undo step; the report panel (`apps/viewer/ui/report.py`), whose lines
    select their residue, kept with the document (`apps/viewer/workspace/reports.py`, saved under
    the protein workspace's `reports`; older documents load unchanged). On the way: `titrate=POCKET`
    now actually titrates the pocket (`pipeline._pocket`), and rotor rows are reported only when
    the orientation makes a hydrogen bond *and* a different one was nearly as good
    (`pipeline.BONDED`, `DEGENERATE`), the free ones counted in one line as the waters are —
    crambin's report went from 14 ⚠ of 17 rows to 7 of 11.
  - **Stage B of the docking plan, 2026-11-14 (committed and merged, not yet tried by hand):** the
    bundled Vina 1.2.7 binaries with their licence, NOTICE and pinned hashes
    (`apps/viewer/dock/bin`, `scripts/fetch_vina.py`); the Qt-free engine `apps/viewer/dock/`
    (`box.py`, `pdbqt.py` the Meeko boundary, `vina.py` the binary, `run.py` many ligands with
    progress, cancel and finished ligands kept); the bridge `apps/viewer/commands/dock/dock.py` and
    `dock_dialog.py` (Protein ▸ Dock… and Rescore Poses…, also in the viewer's Tools menu);
    `meeko>=0.8` a core dependency; package data and `.gitattributes` for the binaries.
    Tests: `tests/apps/viewer/dock/` (27, one real dock at exhaustiveness 1 ≈ 11 s, the redocking
    accuracy check behind `-m bench` ≈ 75 s) and `tests/apps/viewer/commands/dock/test_dock_ui.py` (7).
    Found on the way: **Meeko downloads a CCD component for any residue name it does not
    know**, so `pdbqt.receptor` keeps only `known_residues()` (polymer, waters, ions, glycans)
    and names the rest in `Receptor.dropped`; `--score_only` still needs a box, so
    `score_only` passes `--autobox` when given none. Redocking 80U into 5GNK puts the top pose
    1.13 Å from the crystal one.
    **Still to do:** the by-hand run in the app (plan's step 4).
  - **Results in the viewer, Inspect, hydrogen-aware H-bonds (2026-11-15, on `dev`):**
    - The viewer's window holds docks (`app/document/panel_window.py`: `PanelWindow`,
      `WindowPanels`; `ToolContext.add_panel(..., beside=)`). The Prepare report, the Inspect
      panel and the Poses panel dock there, falling back to the main window.
    - Poses stay in the viewer (`apps/viewer/workspace/poses.py`, `apps/viewer/ui/poses.py`): every
      run kept and numbered with its scoring function, a rescore a run of its own, Remove Run,
      Copy to Table on request. Saved as a list per protein (an older single run reads as run 1).
    - **Protein ▸ Inspect…** (`apps/viewer/prepare/review.py`, `apps/viewer/ui/inspector.py`,
      `apps/viewer/commands/prepare/inspect_dialog.py`): `pipeline.Decisions` (repairs, waters, alternate
      locations, pinned states; residues named by label so edits elsewhere cannot move them),
      Re-survey, Apply as one edit, a report that records what was chosen by hand, the review
      saved with the document. One ⚠ rule, `pipeline.warns`, for the report and the review.
      ASH/GLH/LYN/CYM/TYM can be chosen only with titration on (documented; His can always
      be HIP).
    - H-bonds use the hydrogen where there is one (H···A ≤ 2.5 Å, D–H···A ≥ 100°), except a
      hydroxyl/thiol/ammonium whose H points elsewhere, judged on heavy atoms.
    - Ligands draw as purple sticks; ions amber; metal-contact lines light gold.
    - Not done: the PanelWindow's dock arrangement is not saved; nothing tried by hand yet.
  - **Done (protein): surface options**, 2026-11-17, [`docs/SURFACE_PLAN.md`](docs/SURFACE_PLAN.md)
    (commits fc40672 to the phase 5 docs). `look/surface.py` builds SES/SAS/vdW/Gaussian from
    `SurfaceOptions`; a `Display` holds the options, style, colors, transparencies and carve
    points (saved; older documents open as Gaussian; `carry` keeps them); `look/electrostatics.py`
    and the deferred `potential` part color By Electrostatics; `ui/surface_menu.py` fills
    Display ▸ Surface and View ▸ Ligand ▸ Pocket Surface ▸. Tried by hand on 1ATP (SES,
    Gaussian, Mesh, Dots, electrostatics, carving): all draw. SES of about 6,000 heavy atoms
    takes about 3 s (the target was 2 s; it is in the background) and its potential 5.5 s.
    Open: a whole-protein Mesh at Normal quality is dense (Coarse thins it); ligands without
    hydrogens take their template's charges, which can be neutral (ATP).
  - **Next (protein):** try Prepare, Inspect and docking by hand in the app.
  - **Titration, second round, done 2026-11-19** ([`docs/prepare/p5-review.md`](docs/prepare/p5-review.md)):
    - Judged on states with `scripts/review/prepare_states.py` (`build --jobs 6`, about
      2.5 min; `score --fast`, seconds). Its pickled cases live in
      `samples/prepare/state_cases.pkl`.
    - Titration still loses to titration off (test half 0.884 against 0.893), so it stays off.
    - Next: run Poisson–Boltzmann and ML pKa tools through that benchmark (licences checked
      first) before building either. Constant-pH MD is the MD-side option.
  - **Research for the next round, 2026-11-19** ([`docs/prepare/p6-research.md`](docs/prepare/p6-research.md)):
    licenses checked; KaML-CBtree and pKAI+ (MIT) first, MCCE4 + NextGenPB next, PypKa only if
    DelPhi's registration suits the user; pKa-ANI and KaML-ESM excluded. Proposed first step:
    a per-site-pKa hook in `prepare_states.py`, with PROPKA scored through it as the bar.
    Done the same day (p6 §5): `score --tools propka`; PROPKA scores 0.864 on the test half
    against P1's 0.893 (cases rebuilt with site keys; the old pickle is beside it as
    `state_cases.before-keys.pkl`).
    **External pKa tools done 2026-11-24 (p6 §6–8): none beats P1, so titration stays off.**
    `scripts/review/pka_tools.py` runs pKAI+ and KaML-CBtree in the WSL conda env `pka-bench`.
    Test-half objectives: P1 0.893, pKAI+ 0.874, PROPKA 0.866 (its CSVs had dropped about 5% of
    sites; fixed), KaML 0.779, or 0.851 with margins. Leaving out KaML's training proteins changes
    nothing. KaML's published `bbh_dis` has a bug (`x1 - y1`), which the runner corrects.
    Every tool loses on His. The bench tools are `prepare_states.py coverage`, `score --skip`
    and `margin --jobs N`; score with `--fast`, since the full run takes 3.5 h.
    MCCE4 + NextGenPB (step 4) is not worth starting unless the user wants PB checked anyway.
  - **Loop modeler** ([`docs/LOOPS_PLAN.md`](docs/LOOPS_PLAN.md); ROADMAP §7a.3): gaps of 2 to
    N residues closed by CCD in the Qt-free `prepare/loops.py`, relaxed by Minimize. **L0 and
    L1 done 2026-11-25:** `loops.py`, `prepare/data/ramachandran.json`
    (`scripts/build_ramachandran.py`, train half only), `tests/apps/viewer/prepare/test_loops.py`
    (8), `scripts/review/loop_bench.py` (+ `loop_bench_fixer.py`, PDBFixer in the OpenMM env).
    Results in [`docs/loops/l0-review.md`](docs/loops/l0-review.md): on the 285 test cuts, ours
    + Minimize has median RMSD 0.22–2.4 Å at lengths 2–8 against PDBFixer's 1.7–4.8 Å, and it
    passes every L3 gate up to 8 (length 10 fails on one clash), so `loop_max` defaults to 8.
    **L2 done 2026-11-25, merged to `main`:**
    - `pipeline.Options.loop_max` (More Options ▸ Longest Loop, 1 = Off) and
      `Decisions.capped`;
    - `Prepared.gaps_built`, and a ⚠ "Loop of n residues built" line per loop;
    - a tick box per built gap in Inspect (`review.Issue.buildable`);
    - a per-gap memo in `loops.py`.

    Next: L3's run by hand in the app (Prepare + Minimize on an 8-residue gap). Open:
    length-1 gaps (not benchmarked); a Minimize failure on 1I1J's partial N-terminal Met.
  - **Relax after preparation** (optional minimisation) is on the roadmap (§7a 3) and gets its
    own plan after P1.

- **chemsuite pKa, U2 training** (`docs/UNIPKA_PLAN.md`; Windows PC only, WSL
  `~/bench/unipka`). The PC hard-reset (Kernel-Power 41) on 2026-11-12 with pKaHub
  preprocessing and the reference fold training at once; `resume.sh` now runs one heavy job
  at a time (log `logs/resume.log`): pKaHub lmdb by `scripts/unipka/prep_lmdb.py` (upstream's
  conformers with 180 s per row: rifampicin-like macrocycles hung upstream's script; dropped
  rows in `train.lmdb.dropped.tsv`, 22 of 22,132) → reference fold 0 on dwar-iBond, resumed
  from epoch 6 (`reference/`; folds 1–4 skipped unless fold 0 is off from the paper) →
  the 5 shipped pKaHub folds (`shipped/`, `shipped10.sh`, log `logs/shipped10.log`) at **10
  epochs** (a pKaHub epoch is 553 updates, 2.7 × dwar's; 20 epochs would be ~25–30 h).
  Reference fold 0 done (valid RMSE 0.94), converted to `samples/unipka/weights/reference_f0.npz`
  (`convert_weights.py` now stores each fold's training-split mean, `fold_means`, and
  `thermo.common_mean` puts the folds on their average). `evaluate.py` runs in WSL in
  `~/bench/unipka/evalenv` (the app's RDKit 2026.09.2, `PYTHONPATH` = the repo; on Windows it
  ran out of memory beside training). Paper's Table 1 RMSE (5 folds, after a ChEMBL pretraining
  stage we do not have): Novartis acid 1.061, base 0.653, SAMPL6 0.716, SAMPL7 0.735, SAMPL8
  0.878; MolGpKa there 1.287 / 1.064 / 0.773 / 0.98 / 1.150.
  **Done 2026-11-14:** the 5 shipped folds (valid RMSE mean 0.753, every best epoch the 10th)
  converted to `samples/unipka/weights/shipped.npz` (440 MB, not committed). External tests
  (`samples/unipka/shipped.eval.txt`): 10 conformers, 5 folds RMSE 0.83 overall, MolGpKa 1.02;
  3 conformers 0.84, 2D only 0.98. The training report and the novice's guide are Claude Docs,
  exported to `samples/*.docx`.
  **2026-11-14, later:** enumerated evaluation done (results table in `docs/UNIPKA_PLAN.md`
  U2): the full Uni-pKa site templates are now bundled (failures 24 → 2 of 356; RMSE 0.82 with
  3 conformers × 5 folds, 0.84 with 1 fold; Uni-pKa's paper 0.83). pKaHub is aqueous (its
  paper), now a CLAUDE.md rule.
  **2026-11-15:** fold 0 at 20 epochs (`e20_fold0.sh`, 2.1 h) beat the shipped fold 0: 0.81
  against 0.84 (enumerated, 3 conformers + 2D), as good as the five 10-epoch folds (results in
  `docs/UNIPKA_PLAN.md` U2; archives `samples/unipka/weights/e20_f0.npz`, `s10_f0.npz`).
  Folds 1–4 at 20 epochs are training (`~/bench/unipka/e20_rest.sh`, log `logs/e20_rest.log`,
  about 8.5 h; nothing else heavy meanwhile). `~/bench/unipka/e20_after.sh` waits for it, then
  converts all five folds to `samples/unipka/weights/e20.npz` and writes
  `samples/unipka/e20.eval.txt` and `e20.enum.eval.txt` (log `logs/e20_after.log`, ends
  `E20_AFTER_DONE`). Both run detached from Claude Code. Then: pick the app's conformer/fold
  count, U4. The PC hard-reset again under training (Kernel-Power 41, bugcheck 0) on
  2026-11-15 at 19:54 in fold 1's epoch 19; both jobs restarted 2026-11-16 08:35 (rerunning
  `e20_rest.sh` resumes a fold from its `checkpoint_last.pt`).
  **Done 2026-11-17:** folds 1–4 at 20 epochs finished (11:22) and `e20_after.sh` (14:38):
  `samples/unipka/weights/e20.npz`; enumerated, 3 conformers + 2D: 5 folds 0.80, 1 fold 0.81
  (10 epochs: 0.82 / 0.84; table in `docs/UNIPKA_PLAN.md` U2). U2 is done.
  **U4 built 2026-11-17** (details and benchmark in `docs/UNIPKA_PLAN.md` U4):
  - Prepare and Inspect take ligand states from chemsuite pKa: fold 0 of e20, 3 conformers.
  - The weights are published as GitHub release `pka-weights-1` (GPL-3.0-or-later, with
    Uni-Mol's MIT license). Since U5 the same file ships in the package.
  - Ligand-H benchmark: tied with MolGpKa on the test half (94.7%).
  **U5 built 2026-11-18** (details in `docs/UNIPKA_PLAN.md` U5): Predict pKa, Standardize's
  Protonate and the pKa descriptors run on chemsuite pKa (`chem/ionisation/profile.py`); MolGpKa is
  removed. The weights ship in the package (`ionisation/unipka/data/chemsuite-pka-1.npz`,
  88 MB, committed to git): no download, prompt or cache. About 5 s per drug-sized molecule
  (3 conformers + 2D).
- **CONFORGE conformers** (§7.0b, plan approved 2026-11-14; the item was **closed 2026-12-01**,
  close-out in the roadmap): the default Generator in Generate
  Conformers since 2026-11-15 (`chem/conformers/conforge.py`); `cdpkit` is a base dependency with
  platform markers (no wheel on Windows 3.11/3.13 or Intel Macs: ETKDG there).
  Benchmark: `scripts/review/conformer_bench.py` on Wang et al.'s 3,354 crystal ligands
  (`samples/conformers/wang`, fetched; ids from their SI xlsx). CONFORGE's two variants are done
  (3,354 ligands each). The ETKDG run crashed on 2026-11-14 after 339 `etkdg-raw` ligands:
  RDKit 2026.09 answers a failed random-coordinates embedding with id `-1` and no conformer
  (platensimycin, 3i8p_840), now dropped in `etkdg._embed` ("could not embed in 3D"). The
  four ETKDG variants were restarted after the fix (they resume; log
  `samples/conformers/wang/out/bench.log`); scored in `docs/conformers/bench.md` (2026-11-15).
  CONFORGE's macrocycle sampling is capped at 200, chosen on timing (the benchmark's drug-like
  set has too few macrocycles to score the cap on accuracy). Committed and merged.
- **Decomposition and enumeration** (done 2026-11-14, ROADMAP §6): Chemistry ▸ Decompose
  (R-Group Decomposition, Fragments, Central Ring), Chemistry ▸ Enumerate (Reaction
  Products with 28 named templates in `apps/table/analysis/reaction_templates.py`, R-Groups on a Core,
  Recombine Fragments); Standardize keeps stripped salts in a `Salts` column and can form
  salts (`apps/table/analysis/salts.py`). The Structure Viewer is now Data ▸ Browser (bottom section,
  Ctrl+Shift+B); Ctrl+Shift+3 is gone. Merged to `main` 2026-11-14 (full suite green).
- **Prepare Reagents, and R-groups from a file** (done 2026-11-15, at the user's request; the
  plan is in Claude's plan file on the Windows PC). Chemistry ▸ Enumerate ▸ **Prepare
  Reagents…** turns reagents into substituents: `chemsuite/apps/table/analysis/reagents.py` holds 13 kinds
  (acyl chloride, carboxylic acid, sulfonyl chloride, chloroformate, isocyanate, aryl halide,
  boronic, alkyl halide, aldehyde, alkyne, amine, alcohol, thiol), each a one-reactant
  transform whose product carries a plain `*`, in **tiers** so an aryl halide loses iodide
  before bromide before triflate before chloride. Output is a new window (one row per
  fragment: `Fragment`, `Reagent`, `Sites Found`) or columns. **R-Groups on a Core** gained
  **From a File…** per position (`apps/table/tools/fragments/rgroups_library.py`), reading the file in the
  job, so the count is unknown until the run.
  - **The user's choice:** *every* matching site is prepared (identical fragments collapse, so
    a symmetric diacid gives one). A fragment from a bifunctional reagent therefore carries the
    other group live, which `Sites Found` is there to expose; the design review would have
    skipped those instead.
  - Found and fixed on the way: a **delimited file's structure column is recognised by its
    header**, so a saved `Fragment` column loads as text and `load_blocks` saw no structure
    column — it now takes a predicate and looks past structure columns, which also lets it pick
    the fragments out of a set that lists reagents beside them. And the **Core field's Draw…**
    ran every drawing through `drawn_query_text` (right for a search, wrong for a core), so a
    drawn R1 lost its number; `rgroup_library.core_from_drawing` fixes it and `ReactionText`
    takes the converter from the field.
  - **Still to do:** the by-hand run in the app (prepare a reagent column, save it, build
    amides from a drawn core with it). Not yet tried outside the tests.
- **Unified Similarity Search** (done 2026-11-17, all five phases of `docs/SIMILARITY_PLAN.md`):
  the engine is `chemsuite/apps/table/similarity`, the dialog `apps/table/tools/similarity/search.py` with
  `references.py` and `methods.py`; Superpose's pose writing is shared in
  `tools/superpose/poses.py`. **Still to do:** the by-hand run in the app (plan §Verification:
  ECFP4 + 3D Shape against two references with Keep Aligned Poses; an SDF from `samples/`
  screened with 3D on; cancel midway). Known gap: a file screen's second stage (every method
  over the kept hits) does not stop on cancel, so a cancel with 3D on still runs 3D on them.

- **Merged to `main` 2026-11-24 (Windows): `fe1361a`.** Six commits — Auto QSAR, the ligands
  Kekule fix, the metal-site restraints, CYP phase C, this file, and the GPL headers. Two
  sessions were editing the repo at once, so `docs/ROADMAP.md` and `docs/USER_GUIDE.md` were
  split hunk by hunk across the commits they belong to. The full suite passed on Windows
  (3361 passed, 48 skipped, 2 xfailed, 15:11).
  - **CI's macOS job is red and was red before this work**, on
    `tests/apps/table/metabolism/test_sites.py::test_the_shipped_model_reproduces_the_golden_scores`:
    paracetamol on 1A2, 2 of 11 atoms off by 0.0066 (0.0412 against the golden 0.0347), far
    outside the 5e-07 the test allows. Windows and Ubuntu pass, so it is a macOS arm64
    numeric divergence in the shipped GBM, not a wrong model. Whoever picks up the SoM work
    should decide whether the golden scores get a platform tolerance or the export is made
    bit-stable; until then a red CI on macOS means nothing new.
  - **Known intermittent CI failure (2026-12-01):**
    `tests/ui/shell/test_jobs.py::test_idle_worker_processes_end_and_come_back`. It has
    failed on macOS and Windows (`088ebe7` made it say which condition held the wide worker),
    and on Linux (run 46583992794, on `b3c490a`) at the earlier step:
    `end_idle_workers(start + POOL_IDLE_S)` returned `[]`, so the runner still counted itself
    busy just after `job.done`. It passed 5 of 5 times locally on Windows; a red CI on this
    test alone means nothing new until someone looks at the job runner's bookkeeping.
  - **Known intermittent CI failure (2026-12-01):**
    `tests/apps/table/tools/plot/test_plot_tool.py::test_a_cancelled_network_is_never_docked` (added in
    `4aa5af0`) on macOS, run 46617607079 on `8a8f35b`: the cancelled network's panel was still
    alive after the 30 s `waitUntil`. It passed on macOS the run before, and locally the panel
    closes 0.45 s after the cancel, so it is not a slow test: something in how a cancelled
    calculated plot closes can miss. Not investigated further. **It is not macOS-only**
    (2026-12-02): it failed on macOS again in run 46777189779 (`aa5b303`) and then on **Linux**
    in run 46852514951 (`99e6587`), the same run in which macOS passed. So it is the test or the
    teardown, not a platform.
  - **Known intermittent local crash (2026-12-01):** a parallel worker can die in Qt window
    teardown instead of failing a test — `Fatal Python error: Aborted` with
    `Windows fatal exception: access violation` inside `tests/gui.py`'s
    `delete_leftover_windows`, which then takes xdist down with an INTERNALERROR (a KeyError on
    another worker) and prints no test id, since the session dies before the `-rfE` summary.
    Seen once on the Windows PC on a 184-file targeted run; the identical rerun passed (1,864
    passed, 40 skipped). It is in shared GUI teardown, not in any one feature. If it recurs,
    take the test id from the console output rather than the summary.
  - CI's `lint` job had also been failing for several pushes: six files had no GPL header.
    `scripts/check_gpl_headers.py --fix` writes CRLF, so run `ruff format` or convert to LF
    before committing on Windows.

## Next

- **Open items on finished features, closed 2026-11-19 on Windows** (ROADMAP §7.0b–f; plan in
  Claude's plan file on the Windows PC, `hashed-tickling-liskov.md`): kept rows whose protein
  was removed show a red Protein cell; faded structure in front of a focused ligand is cut (the
  three `pro_*.frag` shaders rebuilt with qsb from a scratch PySide6-Addons 6.12.0); MHFP6 for
  TMAP; TMAP measured to 250k on ChEMBL 37 and beside tmap-silicon
  ([docs/chemspace/bench.md](docs/chemspace/bench.md)); 2D work on a 3D column reads the
  cell's SMILES, and 2D descriptors no longer read InChI stereo from the first conformer.
  - **On the Mac:** run `tests/core/test_children.py`, `tests/core/test_parallel.py` and
    `tests/ui/shell/test_exit.py` (§7.0's process-group path has never run), and check the
    focused-pocket cut on Metal (Focus a ligand, turn the view: no ribbon in front of it).
  - **TMAP's layout fixed 2026-11-24** (ROADMAP §7.0d, bench notes): repulsion reaches 16 edge
    lengths on coarse levels and 8 on the finest; crossings halved, coverage matches
    tmap-silicon; layout about 2× slower (27 s at 250k). Open: the small separate trees at
    250k sit in a thin strip beside the giant one (`pack`).
  - **Next chemical-space views** are on the roadmap (§7.0h): GTM, a scaffold tree view, PCoA;
    TriMap, PHATE and Isomap considered and not planned.
  - **Found, not fixed:** British spellings the user sees: Prepare's "Optimise" option, TMAP's
    "Neighbours" row, Settings "New Colours", the custom theme's "Colours"/"Choose Colour",
    plot tooltips with "colour/coloured", MPO's "Near a centre", Standardize's "stereocentre".
    Saved keys keep their spelling.
  - `samples/chembl/chembl_37_chemreps.txt.gz` (2,897,819 compounds, Windows PC only, not
    committed) feeds the benches above 49k; copy it to the Mac to rerun them there.

- **In progress: sites of metabolism** (ROADMAP §7.0f, plan and the whole record in
  [`docs/SOM_PLAN.md`](docs/SOM_PLAN.md); Claude's plan file on the Windows PC,
  `polished-wandering-candle.md`). **M0, M1 and M2 are done** (2026-11-18). The route went through
  ATTNSOM (reproduced, then found to be measured on a leaking split) to an independent benchmark
  that showed a plain atom-feature GBM ties it; the plan's own sections hold that history, and the
  **decision with the user on 2026-11-18 was the GBM, `PRIMARY_SOM` labels only**.
  - **`chemsuite/apps/table/metabolism/` ships**: `features.py` (43 columns, ported from `som-benchmark`,
    MIT, and checked identical to it), `trees.py` (the exported trees walked in numpy),
    `sites.py` (`predict_sites`, `top_site`, ties broken by lowest atom index),
    `predict.py` (chunked, cancellable), `data/som_gbm.npz` (**250 KB**, vendored, no download,
    no consent prompt) and `data/LICENSE-SOMBENCH.txt`. Added to `QT_FREE`; 35 tests in
    `tests/apps/table/metabolism/`.
  - **Training is in the app's venv now**, not WSL: `scripts/som/train_gbm.py` (measure and fit),
    `export_gbm.py` (sklearn → `.npz`, refusing to write if the numpy path disagrees by more than
    1e-9; measured 1.1e-16) and `golden.py` (`tests/apps/table/metabolism/som_golden.json`). The whole run is
    **24 seconds** on the Windows PC. **It needs the curated table**, which the WSL
    `som-benchmark` clone produces (`scripts/01_download.py`, `02_curate.py`) and which is copied
    to `samples/som/instances.csv` — local test data, not committed, and the Zaretzki labels never
    ship.
  - **The numbers to quote** (molecule-grouped, `PRIMARY_SOM`, 10 seeds): MCC 0.475 ± 0.041,
    top-1 **0.592**, top-2 **0.727**, top-3 **0.813**; per isoform in the plan, 3A4 weakest
    (top-1 0.526) and 2C19 strongest (0.683). Never the instance-split figures, and no comparison
    against SMARTCyp/XenoSite/FAME — every published number in this field is on the inflated
    basis.
  - Chemistry spot-check is in the tests: testosterone → C6 (3A4's 6β-hydroxylation),
    paracetamol → the amide N, caffeine → C8, ethanol → the carbinol C for 2E1, each the
    top-ranked atom.
  - **M4 and M6 are done too** (2026-11-18): Chemistry ▸ Calculate ▸ Sites of Metabolism…
    (`chemsuite/apps/table/tools/metabolism/`, the two-file Predict pKa pattern) with the four common
    isoforms on and the other five under More Options, and Top Site / Score / Sites /
    Applicability columns per isoform; the guide section is `### Sites of Metabolism`, with the
    accuracy table, the `PRIMARY_SOM` definition and why the numbers are below published ones.
  - **M5 is done (2026-11-18): the sites are marked on the drawings.** It is an app feature,
    not the tool's: a structure column marks the atoms *any* column names (`C7`, or
    `C7 0.81, N3 0.05`), through **Highlight Atoms ▸** in its header menu, each name checked
    against the molecule in that row. New: Qt-free `apps/table/model/atom_names.py`; `graded_colors` /
    `drawn_highlight` / `render_png(highlight_colors=…)` in `apps/table/model/depict.py`; and
    `apps/table/grid/highlights.py`, which now owns every kind of cell highlight (`Highlight`,
    `AtomSource`, `AtomHighlight`) — `table_view.py` ended 3 lines shorter than before, and
    `ColumnActions` takes the view instead of four callbacks. Saved with the window layout, so a
    reopened document still marks them; a finished run marks the most prescribed isoform it was
    asked for; `ToolContext.highlight_atoms` is a tool's only way in. Full suite run (shared
    rendering). The guide is updated in the column-menu list and under Sites of Metabolism.
  - **The M5 by-hand check is done (2026-11-23, Windows)**, by a script that drives the real
    window offscreen (not committed; it is in the scratchpad). A 2D SMILES column and a 3D
    column read from an SDF mark the same atoms in every row, light and dark, and the dark
    theme's faded marks stay legible on the dark base.
    - **The index shift is real in the 3D case and is handled.** The SDF reader keeps a 3D
      record's explicit hydrogens (`chem/io/sdf.py`, `removeHs=False`), so testosterone is 49 atoms
      in the table and its top site is `C15`, where the 2D cell's is `C7`; the drawing leaves
      the hydrogens out and `depiction_mol`'s `_depictSourceAtom` tags carry each site to the
      atom it means. A molblock pasted into a cell goes the other way (`core/mols.py`,
      RDKit's default `removeHs=True`), so that column has no hydrogens to shift.
      `tests/apps/table/model/test_depict.py` now renumbers a molecule with its hydrogens *between* the
      heavy atoms — the earlier test used `AddHs`, which appends them and so never moved an
      index; without the tags it marks a carbon instead of the nitrogen.
    - Sites columns are named for the molecules of the column the run saw, so pointing a 3D
      column's drawings at a 2D column's Sites marks almost nothing. That is the guard working
      (element and index are both checked), but element and index can coincide, so a stray
      mark is possible: worth a line in the guide only if it ever confuses anyone.
  - **The hover preview marks the atoms too (2026-11-23**, at the user's request). The large
    drawing a structure cell shows on hover came from the model's tooltip and so knew nothing
    of highlights; `CellDelegate.helpEvent` now answers for a marked structure cell and
    `preview_html` takes the highlight and the column's alignment, so the enlarged drawing is
    the cell's drawing: a structure search's match is marked too, and an aligned column's
    layout is kept.
    - **A theme bug came out of it:** `_dark()` read `QToolTip.palette()`, which Qt freezes the
      first time anything reads it — the preview itself, on the first structure hovered — so
      after a switch to the dark theme in Preferences the preview drew a white-backed
      structure on the dark tooltip. It reads the application's palette now. The test runs the
      start-up-then-switch sequence in a process of its own, since the state cannot be
      reproduced once a suite has touched the palette. This is the same family as the menu-bar
      corner `QToolButton` issue above (a run-time theme switch not reaching a widget).
    - `table_view.py` was at its line budget, so the drawing half moved to
      **`apps/table/grid/cells.py`** (`Alignment`, `StructureImages`, `CellDelegate`); the budget in
      `tests/test_architecture.py` came down from 1,139 to 976.
  - **Phase C, step C1 is done (2026-11-24, Windows): CYP inhibition has data and a baseline.**
    Three uncommitted-data scripts in `scripts/cyp/` — `fetch.py` (OpenADMET's
    `cyp-challenge-train-test` at the pinned commit `5ab9dd9`, each file checked by SHA-256,
    into the uncommitted `samples/cyp/`), `curate.py` (chemsuite's own standardizer, InChIKey
    dedupe) and `benchmark.py` (ECFP4 counts + the 104 cheap 2D descriptors, Murcko
    scaffold-grouped folds, 3 seeds, a shuffled-label null, the unblinded 750 as a check).
    `docs/SOM_PLAN.md`'s Phase C section is rewritten as a record of what was measured.
    - **The data is clean but small.** 5,655 rows gave 5,655 distinct compounds: no duplicates,
      no salts, nothing unreadable, no train/test overlap, and **no censoring** (the pIC50s are
      continuous, one row at the minimum per isoform). But 4,905 is the *union*: per isoform
      the training set is only 1,285–2,335 compounds.
    - **Scaffold-split out of fold:** 3A4 R² 0.570 / Spearman 0.753; 2C9 0.338 / 0.574;
      1A2 0.226 / 0.485; 2D6 0.096 / 0.331. The null came back at noise (R² −0.12 to −0.16), so
      nothing is leaking. Accuracy tracks `n`, not chemistry: the limit is data, not method.
    - **2D6 scores R² −0.670 on the unblinded file** — worse than the mean — because that set
      was built by hit expansion over 1A2/2C9/3A4 hits only (its assay was still in
      development), so its test mean is 3.27 against a training mean of 4.78. The external
      check is unusable for 2D6, and its training values may not share the others' assay
      footing.
    - **The recommendation written into the plan: ship 3A4 only**, gated on three things —
      the license (Apache-2.0 is Hugging Face *metadata only*; no license text, no copyright
      holder, no word on the measurements), QSAR step 4 for `apply.py` and `.csqm`, and a
      scaffold-held-out slice kept aside from the start. **Not yet accepted by the user.**
    - Still open from the plan: whether predicted pKa earns its cost (seconds per molecule
      against microseconds), measured on a subsample; and running the pool through
      `qsar.search.run` (`benchmark.py --engine`) to see what the full search adds. Neither was
      run, to avoid two CPU-heavy jobs at once.

- **Saved for later: SQL import** (File ▸ Import from Database, read-only queries; SQLite
  built in, PostgreSQL/MySQL/Oracle/SQL Server through optional extras). The plan was approved
  2026-11-12 and is in [`docs/DATABASE_PLAN.md`](docs/DATABASE_PLAN.md). No code yet.

- **Parked, high priority: minimise after Prepare** (ROADMAP §7.0g, plan approved 2026-11-15
  in [`docs/SIMULATE_PLAN.md`](docs/SIMULATE_PLAN.md)). **M0 is done** (2026-11-15): all six
  feasibility gates pass on the Windows PC, natively and in WSL; the result and the changes it
  makes to the plan are in [`docs/simulate/m0-review.md`](docs/simulate/m0-review.md).
  **M1 is done** (2026-11-15; what it changed is listed under M1 in the plan): Prepare caps cut ends (ACE/NME from SEQRES), builds a residue missing alone (the
  user's choice over crowded caps), puts hydrogens on every kept water, charges ions by
  component/element (`prepare/ions.py`, one table with `energy.py`), turns rebuilt side chains
  clear, renames the neutral N-terminus state `N-neutral` (saved reviews migrate);
  `ligands.prepared_form`; `edit.insert_residue`; the Qt-free `chemsuite/apps/viewer/simulate`
  (`spec.py`, `build.py`, `result.py`; tests in `tests/simulate`). **M2 is done** too (the
  shared `core/jobs/lines.py` client, retro moved onto it, `simulate/worker.py`, `runner.py`,
  `config.py`, the External Tools rows, `envs/openmm-*.yml`; see M2 in the plan).
  **M3 is done** (2026-11-15: `Prepared.built`, restraints per class of atom, tightening,
  `simulate/minimise.py` measuring the result; the tuning findings are under M3 in the plan).
  **M4 is done** (2026-11-15: Minimise in Prepare and Protein ▸ Minimise…, each result a
  new protein `X-prep`/`X-min`; see M4 in the plan). **M5a is done** (2026-11-24, Windows PC:
  `scripts/review/minimise_review.py`, `tests/simulate/test_bench_minimise.py`; numbers under
  M5 in the plan): 167 of 262 neutron entries minimize, RMSD and clash score pass, neutron marks
  unchanged, surface Lys NH₃ swing in GBn2. **Rerun 2026-12-01 on current Prepare: 179 of 262
  minimize, 1 defect left** (1XQN: Glu183 OE1 starts 1.76 Å from Ser185 OG and the run
  diverges), the `DEFECTS` ratchet at 1; 5VG1's peroxide, which Sage has no O–O bond for,
  counts as unsupported like the hemes. Eight runs
  in the first M5a had diverged and passed as minimized (forces of 10⁸–10⁹ left); Minimise now
  refuses those, and Prepare removes waters starting under 2.0 Å from another heavy atom and
  keeps one occupant of a site shared partly by two. Metal-bound tyrosinate, Mn(III) and
  ligands OpenFF refuses count as unsupported (user's call, 2026-12-01). Details under M5 in the plan.
  The run's outputs are local (`samples/prepare/out/{chemsuite-prep,chemsuite-min,minimise}`),
  so the Mac needs its own run (`run --only ID,…` reruns some). On Windows `run` keeps the PC
  awake itself (it slept mid-run once); on the Mac use `caffeinate -i`. A by-hand run with the real env (Prepare + Minimise on 181L)
  is still owed. Two constraints for M4
  found in M3 are in the plan's M4 section (`built` is kept and unioned across re-prepares;
  minimise only from the prepared model). To run the real-env tests
  here: `$env:CHEMSUITE_OPENMM_PYTHON = "$HOME\miniforge3\envs\cs-sim-m0\python.exe"` then
  `pytest -m openmm` (about 5 minutes). On the Mac, before the merge: `pytest tests/apps/table/retro`
  (its fake worker is a shell script, so it skips on Windows) and gate 1. The P1 neutron marks hold after M1 (Asn 86.2, Gln 80.3, His 89.6,
  tautomer 63.8%; Reduce 85.4/78.9/88.3/62.5).
  - **Open, found 2026-11-15, older than M1:** the P2 mark fails. PKAD-R's pickled tables were
    from before P3 (20 energy terms, now 26) and `pkad_review.py chemsuite` crashed on them, so
    `chemsuite.csv` was stale (1.32). Rebuilt (`tables --redo`): chemsuite 1.48 against PROPKA
    1.33 (null 1.15). The same (1.475) with M1's ion charges, side-chain turning and
    true-C-terminus OXT rule all switched off, so P3's terms or defaults moved it;
    `pkad_review.py fit` against the new terms is the likely fix. `test_chemsuite_pka_values_match_propka` (`-m bench`) fails until then.
  - `waters.complete` is pure Python, about 3 ms a water (linear): fine for crystal
    structures, about a minute for 20,000 waters. Vectorise it if large cryo-EM boxes get slow.
  State on the Windows PC:
  - Miniforge 26.9.4-2 is installed per user at `C:\Users\hunte\miniforge3` (not on PATH, not
    the registered Python). `~/.condarc` sets `solver: classic`, so pass `--solver libmamba`.
  - The spike envs (openmm 8.4.0, openmmforcefields 0.15.1, CPU pytorch, `cuda-version=12.6`):
    native at `C:\Users\hunte\miniforge3\envs\cs-sim-m0` (moved off D: 2026-11-16; it is
    Settings ▸ External ▸ OpenMM Python, and passes Test with CUDA on the RTX 4070), and WSL at
    `~/miniconda3/envs/cs-sim-m0`. Recipes are in the review.
  - Hardware: RTX 4070 (driver 560.94, CUDA 12.6 at most; OpenMM 8.6 needs a newer driver).
  - Still owed: gate 1 on the Mac (osx-arm64 env and its platforms), and the choice between
    OpenMM 8.4.0 with this driver and 8.6.1 with a newer one.

1. Conformers at scale (§7.0f): measured and fixed 2026-11-17
   ([`docs/conformers/scale.md`](docs/conformers/scale.md); data from
   `scripts/review/conformer_scale.py data`, local under `samples/conformers/scale/`). Open
   for a decision: 2D-only work on a 3D column loads every conformer (the report's two
   options). Owed: the by-hand pass on a 1k × 300 document and the same benches on the Mac.
   Conformer energies (2026-11-17) are also owed a by-hand run in the app with 3D drawing.
2. Protein alignment (§7a 1, [`docs/ALIGN_PLAN.md`](docs/ALIGN_PLAN.md)): A0–A6 done
   2026-12-01 (status at the top of the plan); A6 is File ▸ Fetch Structure… from RCSB,
   PDB-REDO or AlphaFold DB, with Color ▸ Confidence (pLDDT). Owed: a by-hand pass in the app
   (fetch 1ATP and the AlphaFold model of PKA, P17612, align them, superpose on the pocket
   with a docked run and linked rows, Undo, save and reopen). Code:
   `apps/viewer/align/` (Qt-free engine), `workspace/{alignments,superpose,conservation}.py`,
   `ui/aligned_rows.py`, `apps/viewer/commands/{superpose,align_dialog,superpose_dialog}.py`;
   the benchmark is `scripts/review/align_bench.py` with the WSL env `cs-align-bench`.
   Bioactive conformers (§7.0b) are **closed (2026-12-01)**: see the close-out under §7.0b in
   the roadmap, which records how each candidate step ended. CONFORGE ships as the default, and
   Generate Conformers now opens at **50 conformers with the energy window off** (the user's
   call, 2026-12-01): 0.661 Å AMR-R against 0.837 Å for the old 10-with-window default, at the
   same median 0.02 s a molecule. The ETKDG fallback gains too (0.985 → 0.773 Å) but costs about
   2 s a molecule at 50 rather than 0.5 s. Nothing is left open except a macrocycle accuracy
   benchmark, which would be new work. The defaults now live in one Qt-free place,
   `chem/conformers/defaults.py`: the dialog, shape alignment (`apps/table/superpose/run.py`) and docking
   (`apps/viewer/commands/dock/dock.py`) all read them, so the window cannot be on in one place and
   off in another again. Docking had been asking ETKDG for its conformers with a 10 kcal/mol
   window, which was an inherited dataclass default, not a choice; it now generates with
   CONFORGE like everything else (the user's call, 2026-12-01).
   (Graceful exit is done and checked on Windows; on the Mac, run its three tests and the
   by-hand checks in ROADMAP §7.0.)

Still owed by the user: the ChemDraw hotkey list.

## Protein code map

- `chemsuite/apps/viewer/` (Qt-free outside `ui`):
  - `structure/`: `model.Structure` (a struct-of-arrays keyed by atom uids), `store` (its
    bytes), `io` and `fetch` (files and downloads), `bonds`, `bond_orders`, `components`
    (CCD cache), `classify`, `select`, `sequence`, `secondary`, and `data/`.
  - `chem/`: `ligands` (ligands as molecules; `GUESSED`), `poses`, `interactions`, `profile`
    (the PLIF columns).
  - `look/`: `display` (how each protein looks, with background `Build`s:
    `pending()`/`accept()`); `scene`, `cartoon`, `surface`, `mesh`, `colours`, `pick`: what is
    drawn.
  - `workspace/`: `session.py` (`WorkbenchSession`, Qt-free, plain `events.Event`s, reads an
    `AssetHost`) is the one object every other part talks to; `workspace.py`
    (`MacromoleculeWorkspace`) is the document part (`protein_workspace`) that keeps it and the view.
  - `ui/`: the Qt workbench. `session.py` is `SessionSignals` (the session's events as Qt
    signals, one per window);
    `host.py` holds `LinkedRow`; `panel.py` (a `ToolPanel`), `menubar.py`, `menus.py`,
    `export.py`, `tree.py`, `sequence_view.py`, `selection_bar.py`, `models_bar.py`,
    `pocket.py`, `labels.py`, `overlay.py`; `builds.py` runs builds as background jobs and
    drops stale results; `view.py` is on `RhiView`; `shaders/` holds the `pro_*` shaders.
- `chemsuite/apps/viewer/commands/`, the bridge: `tool.py` (the tool, its window, open, fetch,
  remove), `rows.py` (the ligand-row columns, `ligand_rows`), `follow.py` (`TableRow`, the
  current row followed in the workbench), `to_table.py` (Ligands, Add Ligand and
  Interactions to Table), `dialogs.py`.
- Tests: `tests/apps/viewer/{structure,chem,look,ui}`, `tests/apps/viewer/commands/test_protein_tool.py`,
  and the benchmarks (`pytest -m bench tests/apps/viewer/test_bench_protein.py`).
