# Handoff: open work (updated 2026-12-23, on the Mac)

The rules live in `CLAUDE.md`. This file holds what the next session on the other machine needs and
nowhere else keeps: the checks owed by hand in the app, what each machine still owes or is set up
with, the known failures and the defects found but not fixed. An item leaves when it is done.

**What to build next is not here.** It is one open list per application —
[docs/ROADMAP_TABLE.md](docs/ROADMAP_TABLE.md) and
[docs/ROADMAP_VIEWER.md](docs/ROADMAP_VIEWER.md) — with what belongs to neither, packaging above
all, in [docs/ROADMAP.md](docs/ROADMAP.md); each carries its own questions waiting on the user.
What was built, measured and found is in [docs/HISTORY.md](docs/HISTORY.md) and in each plan.
Items older than December were carried over and not all rechecked.

## In flight: the semi-empirical QM layer (X0 to X5a-0), measured on the Mac 2026-12-23 to 25

X0's six gates are **measured and frozen** (2026-12-24,
[docs/qm/x0-review.md](docs/qm/x0-review.md)), **X1 is built and measured**
([docs/qm/x1-review.md](docs/qm/x1-review.md)): **Simulation ▸ Ligand Strain…**, a Strain column
per pose in the Poses pane, and xtb's row in Settings ▸ External with Download…. **X2 is built**:
**Chemistry ▸ 3D ▸ Ligand Strain…** in the table, and the layer moved to `chemsuite/chem/qm/`.
**X3 is built**: **Chemistry ▸ 3D ▸ Rank Conformers (GFN2)…** ranks an ensemble by GFN2 and
writes global strain for a pose column. **X4 is built and measured**
(2026-12-25, [docs/qm/x4-review.md](docs/qm/x4-review.md)): all six of X4a's gates, and X4b's
**Scan with GFN2** on a picked bond in the table Browser's torsion mode and the viewer's ligand
torsions pane, drawn solid over the force field's own curve, and **X4c**'s **In Gas Phase / In
Water** menu on that button — with the reaction check under it (`chem/qm/intact.py`): every
`run.optimize` is read back against the bonds that went in, since a gas-phase GFN2 relaxation
reacts most zwitterions and exits 0 with another molecule's energy. X0's gates were all rerun
with it (no reported number moved; **gate 5 reworded with the user**). **X5 — tautomer and protomer
energies — is what is left of the layer.** Neither X2 nor X3 is **measured in the app yet**
(`docs/qm/x2-review.md` and `docs/qm/x3-review.md` are owed; see "Owed by hand").

- **Built and green:** `chemsuite/chem/qm/` (the Qt-free driver, `config.py` and `batch.py`),
  `chemsuite/apps/viewer/commands/qm/` (the viewer's dialog and job), the Strain column in
  `ui/poses.py`, `PoseStrain` and `replace_docked` in `workspace/`,
  `chemsuite/chem/qm/ensemble.py` (the ranked ensemble and global strain),
  `chemsuite/apps/table/tools/strain/` (the table's two dialogs),
  `chemsuite/ui/shell/settings_xtb.py`
  (xtb's External row, shared by both pages), xtb in `core/external_tools.py` and both tuples of
  `core/suite.py`, `scripts/review/qm_bench.py` (with its `poses` and `torsion` modes),
  `chemsuite/chem/qm/intact.py` (X4c),
  `chemsuite/chem/torsions/gfn2.py` and `chemsuite/chem/torsions/walk.py` (X4a), the Scan with
  GFN2 button in `apps/table/browser/torsions.py` and `apps/viewer/ui/torsions.py` with the
  three pieces they share — `ui/shell/xtb.py`, `ui/shell/pane_button.py` and `beside` on
  `ui/widgets/torsion_plot.py` (X4b),
  `docs/QM_PLAN.md`, `docs/qm/x0-review.md`, `docs/qm/x1-review.md`, `docs/qm/x4-review.md`, the
  `USER_GUIDE.md` sections, the `DECISIONS.md` section and the `CLAUDE.md` lines.
- **Two things about xtb that X4a measured, and that a later phase must not forget**
  (`docs/qm/x4-review.md`): xtb's own **`$scan` block does nothing** on 6.7.1 — it writes a frame
  per step, every frame is the geometry it started from, and it exits 0 with no warning — so
  chemsuite walks a relaxed scan itself, one constrained optimization an angle. And its **dihedral
  constraint is a harmonic bias, not a restraint**: a point can settle short of the angle asked
  for, so every point is checked and the profile refused past 5°, with the force constant at 2.0
  Eh/rad² rather than xtb's 0.5.
- **What X4a's gates found, and what X4b is built on** (`docs/qm/x4-review.md`): a GFN2 bond
  costs **24 s at the median, 121 s at the ninetieth and 222 s at the worst** — about 19 times
  MMFF94's — which is why X4b's scan is a **named, cancellable job** and why GFN2 is asked for
  **one bond at a time** with a flat "Scan with GFN2" button rather than set as the pane's
  method (decided with the user 2026-12-25). The two methods **disagree**, which is the reason
  to offer both: 3.8 kcal/mol apart at the median and the lowest point more than 30° apart on
  **14 of 30 bonds**. Every point held within 0.81° of its angle, the same scan twice
  bit-identical, nothing refused. **Known limit:** one start, so a GFN2 profile is an upper
  bound on about 4 bonds in 30, by 1 to 5.1 kcal/mol. The CSV is
  `samples/qm/torsion-36-normal.csv` (git-ignored); the run took 2 h 7 min.
- **A pane's job runner forwards its options now** (`run(label, work, done, **options)` in
  `apps/table/tools/browser/tool.py` and `apps/viewer/commands/window.py`). Both still default
  to the quick background lane the view's own work wants; Scan with GFN2 is the first caller to
  ask for anything else (`lane=QUEUE, background=False, counted=True`), because a minute of xtb
  a chemist asked for is not work made ahead. `Run` in `apps/viewer/ui/builds.py` is a Protocol
  rather than a `Callable` alias for it.
- **`Profile.force_field` is now `Profile.method`** (`chem/torsions/energy.py`): "force field"
  would be a lie on a GFN2 profile. It is in no document, so nothing had to be migrated.
- **The stand-in xtb moved to `tests/fake_xtb.py`**, beside `tests/gui.py`, because
  `tests/chem/torsions` drives xtb now as well as `tests/chem/qm`.
- **Use xtb 6.7.1, not the current release.** xtb **6.8.0**'s conda-forge macOS build fails every
  drug-sized optimization inside a second (cause not found; Windows and Linux not tried); 6.7.1 does
  all of them. Single points are fine on both, so the failure only shows on the thing the layer is
  for. `install.VERSION` already reads `6.7.1`; **the pin is not to be moved without running
  `scripts/review/qm_bench.py` again.**
- **xtb is set up in the app on this Mac** (2026-12-25): Settings ▸ External holds
  `samples/qm/xtb-671/bin/xtb`, so Ligand Strain, Rank Conformers and Scan with GFN2 all run
  without anything further. It is the benchmark's own copy, and `samples/` is git-ignored, so
  the path is local to this machine and the PC needs its own.
- **The xtb to measure with, on this Mac:** `samples/qm/xtb-671/bin/xtb`, a conda env made with
  `conda create -p samples/qm/xtb-671 -c conda-forge xtb=6.7.1`. `samples/` is git-ignored, so the
  PC needs its own. Put it on `PATH` and `program.configured()` finds it.
- **The benchmark set** is LigBoundConf 2.0 (`erwallace/LigBoundConf2.0` on Hugging Face,
  **Apache-2.0**) in git-ignored `samples/qm/ligboundconf/`. **Its two reference files are swapped
  against their names** — the one called `crest_global_min` holds the GFN2 local minima (0.10 Å from
  the raw pose) and the one called `xtb_local_min` holds the CREST global minima (1.44 Å). The
  review and the script both say so; the names are not to be trusted.
- **It is shared code now** (`chemsuite/chem/qm/`): X2 moved it out of the viewer with
  `scripts/move_modules.py`, the table's column being the second user
  `test_code_is_shared_only_when_two_applications_use_it` was waiting for. `qm` is gone from
  `VIEWER_LAYERS`. Each application keeps its own dialog and job.
- **X3's own decisions** (the user, 2026-12-24): the global minimum is the lowest of the
  conformers' **own GFN2 minima** (not single points on the force field's geometries); the
  cost is bounded by an **energy window**, with the real conformer total in the button because
  the window does not bound it; and **the ranked column holds only the conformers that were
  ranked** — carrying the rest would mix MMFF94 ΔE with GFN2 ΔE in one list. Global strain is
  **local plus the gap** between the two minima, off numbers `batch` already carries.
- **Two things X2 decided that X1 never had to** (the user, 2026-12-24), because a docked pose
  always arrives with meeko's hydrogens and as one geometry: a table row with **no explicit
  hydrogens gets them** (placed on the geometry, settled by the restrained step, and **counted in
  the message**) rather than being refused, and **only the first conformer** of a row is measured.
- **xtb's row is in Settings ▸ External** (X1), with Download…, and **Test names the build and
  warns on 6.8.0 on macOS** without refusing it. The registry entry and `core/suite.py` arrived
  together, as `tests/core/test_suite.py` requires. `config.program` looks in Settings, then
  chemsuite's downloaded copy, then `PATH` — the last is how `scripts/review/qm_bench.py` finds the
  xtb it measures.
- **`install.ARCHIVES` is deliberately unpinned:** every platform's `sha256` is `""` and
  `archive()` refuses, so no unpinned download can happen. The digests are filled when the
  `qm-xtb-1` release is cut from **6.7.1**. The release does not exist yet.
- **Owed on the PC — the only measurement X0 is still missing:** gate 4's other half. With xtb 6.7.1
  on `PATH` and the set fetched there, run
  `python scripts/review/qm_bench.py repeat samples/qm/ligboundconf/ligboundconf_2_raw.sdf samples/qm --limit 50`
  and compare against the Mac's `repeat-1.csv` (the Mac's own two runs were bit-identical). Write
  the largest difference into gate 4 in the review.
- **Owed on the PC — X4a's half of the torsion scan:** the same 30 bonds, with
  `python scripts/review/qm_bench.py torsion samples/qm/ligboundconf/ligboundconf_2_raw.sdf samples/qm --limit 30 --points 36 --names samples/qm/ligboundconf/SMILES.csv`
  (seed 20261224 picks the bonds, so they are the same bonds), against the Mac's
  `torsion-36-normal.csv`. It is **2 h 7 min** on the Mac at one thread. What it settles is
  whether gate 5's bit-identical profile is identical across machines as well as across runs.
- **Owed before X5a goes any further — the tautomer review itself.** `chem/qm/tautomers.py` and
  `qm_bench.py tautomer` are built and unit-tested against the stand-in xtb; **not one number has
  been measured with the real binary.** Two steps, in order:
  1. Build the pairs file. Tautobase (CC BY-NC 4.0, DataWarrior format) is **not committed and not
     shipped**: fetch it into git-ignored `samples/qm/tautobase/`, keep the aqueous pairs with a
     stated ratio, and write
     `samples/qm/tautobase/pairs.csv` with the header `id,smiles_a,smiles_b,prefers`. Record in
     [docs/qm/x5-review.md](docs/qm/x5-review.md) how the filtering was done — the hit rate means
     nothing without it.
  2. `python scripts/review/qm_bench.py tautomer samples/qm/tautobase/pairs.csv samples/qm --limit 100`
     with xtb **6.7.1** (6.8.0's macOS build cannot optimize), then write gates 1, 2 and 6 into the
     review. Start with `--limit` small: a molecule is its forms times `--conformers` xtb
     optimizations, and the cost is exactly what gate 2 does not yet know.

  **Gates 1 and 6 decide whether a chemist ever sees this.** If GFN2 beats neither RDKit's
  canonical tautomer nor the pKa model's own best microstate, X5a-1 is not built and the review
  says so — the same ending GFN-FF got as a strain method.

## Owed by hand, in the app

- **The two programs:** press Protein, close the table, open it again and press Protein (it comes back
  to the same viewer); each window comes to the front when the other asks.
- **Pharmacophores:** build one for 80U in 5GNK, screen a few rows with poses kept, see it in the
  Browser; export both formats and read them back.
- **Docking:** a run on an ensemble column (one conformer each by default), flexible side chains, and
  Rescore with MM/GBSA on a prepared protein: panel, tooltip, clipboard and Copy to Table.
- **Ligand Strain (X1):** measure a run's poses with xtb 6.7.1 on `PATH` — the column, the tooltip,
  the clipboard, a cancel partway (the finished poses stay), and save/reopen. Then Settings ▸
  External: Test with no path, with one, and Download… while nothing is pinned (it must report
  "not published yet" and fetch nothing). Only the tests have seen these so far.
- **Ligand Strain in the table (X2), and `docs/qm/x2-review.md` with it:** Generate Conformers on a
  few rows, then Chemistry ▸ 3D ▸ Ligand Strain… — the column, the optional Moved/Settled columns,
  the message's counts, a cancel partway (the finished rows stay), and the dialog's refusal with
  xtb's path cleared. What the review has to measure: the seconds for ~20 rows against gate 2's
  1.6 s a ligand, that **a hydrogen-less SD column gives the same strains as the same ligands with
  hydrogens already on them** (the one thing X2 adds that no review has measured), and that the
  table's number equals the viewer's for the same pose.
- **Rank Conformers (X3), and `docs/qm/x3-review.md` with it:** Generate Conformers, then
  Chemistry ▸ 3D ▸ Rank Conformers (GFN2)… with and without a Measure column — the ranked
  order against the Browser's conformer list (its tooltips must now say GFN2-xTB), the button's
  conformer count, a cancel partway, and save/reopen with the order and energies intact. What
  the review has to measure: **how often GFN2 puts a different conformer first than MMFF94**
  over ~30 LigBoundConf ligands (the number that says whether the tool earns its cost), the
  seconds a conformer against gate 2's 1.6 s, what a 10 kcal/mol window actually selects on a
  floppy ligand, and that global strain equals local plus the gap on real molecules.
  **One thing to look at with your own eyes while you are there:** a GFN2 *total* energy in
  kcal/mol is a large negative number, so the Browser's conformer list shows Energy as about
  −26,355.4 where MMFF94 shows tens. ΔE and Population are unaffected and are what the column
  is read for, and the number is true, so nothing was invented to hide it — but say if that
  column should show ΔE from the global minimum instead on a GFN2 column.
- **Trajectory Analysis on 4UJ1:** Ligand Interactions, the Stability preset, PCA and DCCM, play PC1,
  two runs ticked, a count of waters near the ligand.
- **System Builder:** each new box shape built, drawn and simulated for a few ps.
- **Preparation:** Prepare, Inspect, and Prepare + Minimize on an 8-residue gap and on 181L.
- **Alignment:** fetch 1ATP and AlphaFold's P17612, align, superpose on the pocket with a docked run and
  linked rows, undo, save and reopen.
- **Torsions:** the profile in the viewer's pane; Fix Bad Torsions in the Browser and on a column.
- **Scan with GFN2 (X4b), in both panes:** with xtb 6.7.1 on `PATH`, pick a bond in the Browser's
  torsion mode and press Scan with GFN2 — the job in the status bar with its point count, the
  entry in the Log, a cancel partway (MMFF94's curve must stay and the button come back), and
  one let finish: the two curves together and the tooltip naming which is which. Then the same
  on a docked ligand in the viewer's pane. Then clear xtb's path in Settings ▸ External and
  check the button is gone rather than offered and failing. The button is a menu since X4c: scan
  a charged or hydrogen-bonding ligand's bond In Gas Phase and In Water, and look at the two
  curves together (water solid, gas dashed) and at the button going after both. Nothing of this
  has been seen in a real window yet — the tests drive both panes against a stand-in.
- **Surfaces pane** and **Open Recent** in the viewer: not tried yet. With the exact surface
  (2026-12-23), before/after screenshots of a pocket and a whole protein, in both themes, are owed:
  the shape is the same and the shading is not.
- **extractor:** open an article, find its structures, stop halfway and go on, review them with the
  keys and the mouse, correct one in the sketcher, undo, save, reopen; the same with a patent's zip.
  Then the data: click a value, correct one, give a structure another compound's number.
  Then Joined: accept a scaffold and its compounds, correct a group, go from a part to its drawing.
  Then Export… in each format, the workbook opened in Excel, and Open in Table….
- **extractor, a figure's scaffold and its fragments** (2026-12-24,
  [docs/extractor/figures-review.md](docs/extractor/figures-review.md)): open PMC13488092, and in
  Joined see compounds 20–50 with their note and the values of the page's table; correct the
  scaffold once and watch every row of it follow; then save and reopen. Only the tests and the
  benchmark have seen this so far.
- **Table tools:** the four Similarity dialogs; Generate's objective grid without Permeability; Prepare
  Reagents from a file into R-Groups on a Core; a similarity file screen with 3D on, canceled midway
  (known gap: its second stage does not stop on cancel).
- **Conformers:** a 1k × 300 document, and conformer energies with 3D drawing.
- **Viewer basics:** 1D3Z's NMR models, labels, moving a pose from the sketcher, removing a protein then
  undo, WARP over RDP.
- **ChemDraw:** open what K2 writes (`samples/chemdraw-check`, on the PC) in a real ChemDraw.

## The two machines

- **After pulling extractor's M2:** run `pip install -e .[dev]` again (onnxruntime, pypdfium2).
- **extractor's M2 to M6** have not been tried on Windows or Linux.
- **After pulling the suite's folders (S6):** run `pip install -e .[dev]` again, and delete leftover
  `chemsuite/{simulate,protein}` and `tests/{simulate,protein}` folders. They hold only `__pycache__`
  but still import as empty packages.
- **Untested on macOS and Linux:** the two programs (S5) and the new folders (S6) have had no CI run.
- **Owed on the Mac:** `tests/core/test_children.py`, `tests/core/test_parallel.py` and
  `tests/ui/shell/test_exit.py` (process groups); `tests/apps/table/retro`; the focused-pocket cut on
  Metal; save and reopen of a window layout; gate 1 of the simulation plan (the osx-arm64 env).
- **On the Mac:** `pharm_bench.py fetch` fails with `CERTIFICATE_VERIFY_FAILED`; `curl` the file into
  `samples/pharmacophore/download/` first.
- **Owed on the PC:** `surface_bench.py pockets` and `proteins` on the four pockets whose files live
  only there (4AGC, 5GNK, 3QRI, 5C03) and on 8SE3, against the phase 2 and 3 targets in
  `docs/SURFACE_DETAIL_PLAN.md`. Only 1ATP could be measured on the Mac. 3QRI is the one that had
  83 false bubbles at Fine, so it is the one that shows the fix. **The memory figures above all**:
  the Mac's are peak resident set, which counts freed pages, and the target was set against
  Windows' private working set. What they say sets `blocks.BLOCK_POINTS` (4 million points today);
  lowering it lowers the peak and costs time steeply.
- **Owed on the PC:** the pharmacophore screen's **gates 2 and 3 on all ten DUD-E targets**, at the
  committed settings — `pharm_bench.py screen --actives 100 --decoys 1000 --conformers 50 --omit 1
  --features 4 --jobs 8`, one `--target` each. It was started on the Mac and stopped: ETKDG at 50
  conformers runs on one core and measured **~66 min a target, about 11 h for the ten**, which is
  the PC's job. The ten archives are downloaded on the Mac only (`samples/` is local and
  git-ignored), so the PC fetches them itself. What this settles is written up in
  [docs/pharmacophore/h7-review.md](docs/pharmacophore/h7-review.md): two changes are measured,
  reverted and recorded because CDK2 and THRB answer them with **opposite signs** — letting a
  probe's own uncertainty widen the cone (THRB ROC-AUC 0.552 → 0.706, CDK2 actives 14.5% → 10.6%)
  and reading the cone from the `.pml`'s own geometry. Ten targets are what decide them. Run the
  ablation per configuration on the same conformers, not one engine per run.
- **Owed on the PC:** gnina's **Test** button (Settings ▸ External, G2) has never been pressed
  against the real 1.3.3 install — it was written on the Mac, where gnina is not offered. Set the
  two paths below and check that Test reports the version, and that clearing the libraries folder
  makes it report the `libcudnn.so.9` failure instead.
- **Owed on the PC:** gnina over **more than one ligand** (G3, 2026-12-23) and with a **flexible
  receptor**, and **any run at all started from the Dock dialog** (G4, 2026-12-25). `run.py` docks a
  run with either engine and the dialog now offers **Method ▸ Engine ▸ Gnina** (and Gnina in Rescore
  Poses…), but G1 was driven against the real binary over a single rigid-receptor ligand, so
  `--flex` through gnina, a library run, and everything G4 built were measured on the Mac with
  gnina stood in for — on the Mac it is not offered at all. Dock two or three ligands into 5GNK
  from the dialog, with a flexible side chain, and check the **CNNscore**/**CNNaffinity** columns
  in the Poses panel, the pose order the network gives, and a gnina **Rescore Poses…** of the poses
  Vina found.
- **Owed on the PC:** **gnina's covalent gates C1 to C4** (G5a, 2026-12-25,
  [docs/dock/g0-review.md](docs/dock/g0-review.md)). `python scripts/review/gnina_bench.py
  covalent samples/dock/out`, then again with `--position` and with `--optimize-lig`. It reads
  the covalent bond out of the crystal itself (`A/CYS 797/SG — A/80U 1001/CAO`) and runs 80U
  both as deposited (the unreacted acrylamide) and as the adduct. **C1 is the one that matters
  first:** covalent flags make gnina read the receptor through OpenBabel rather than its fast
  PDBQT path, and whether Meeko's PDBQT keeps its chains, residue numbers and atom names
  through that reader decides whether the app can go on handing both engines the same file. If
  it cannot, a PDB receptor for covalent runs is the fallback and G5b has to carry it. Nothing
  in the app can ask for a covalent run yet; the bench is the only way to start one.
- **Owed on the PC:** **P0-d for the pocket finder** (`docs/pockets/p0-review.md`): the 48
  structures searched twice over give identical centers, volumes and lining atoms on the Mac, but
  the gate is machine to machine and the Monte Carlo volume is seeded while the tessellation is
  Qhull's. Run `pocket_bench.py fetch` then `run --engine ours --hetero strip` and compare
  `samples/pockets/out/ours-strip.json` with the Mac's, center by center. It is the last thing P0
  owes: with the second clustering pass (2026-12-24) P0-a, P0-b and P0-c are met on the Mac.
- **Found and not fixed, the pocket finder:** five of the 48 sites are missed and the second pass
  does not reach them — 1ROB, 1OKM, 1PDZ, 2H4N, 3MTH. Each has 40–85 alpha spheres within 4 Å of its
  ligand, in 6–9 clusters of 1–34 spheres, none reaching the floor of 35, because the sites are open
  and shallow rather than waisted; a pass loose enough to join them welds the surface elsewhere.
  Measured and written up in `docs/pockets/p0-review.md`, and not to be investigated again without
  a new clustering idea judged on the 48.
- **On the Mac:** fpocket 4.2.5, the pocket comparator, is built at
  `~/Projects/tools/fpocket/bin/fpocket` — outside the repository, from
  `github.com/Discngine/fpocket` at `16ff6d5`. The shipped makefile links the Linux x86-64 molfile
  library and the link fails on Apple silicon; `make ARCH=MACOSXARM64` is the whole fix. The PC
  needs its own build (WSL, plain `make`) before `run --engine fpocket` can be run there.
- **On the PC:** gnina is in WSL at `/usr/local/bin/gnina` and needs
  `/home/hp/miniconda3/envs/gnina-cuda/lib` on `LD_LIBRARY_PATH`. OpenMM is
  `C:/Users/hunte/miniforge3/envs/cs-sim-m0/python.exe` (`CHEMSUITE_OPENMM_PYTHON`). REINVENT is the WSL
  env `reinvent4`, its priors in `~/reinvent/priors`.

## Known failures

None is investigated again unless the user asks. Details are in `docs/HISTORY.md`.

- **Intermittent, all systems:** `test_jobs.py::test_idle_worker_processes_end_and_come_back`.
- **Windows CI, seen once (2026-12-23):**
  `test_similarity_ui.py::test_similarity_to_the_selected_rows`: the scores were right but the
  fingerprints were not in the cache afterwards. Not reproduced on the Mac.
- **Windows, `pytest -n`:** workers sometimes die with an access violation in shared GUI teardown
  (`tests/gui.py`), in `theme.py` `_set_style`, or in the viewer's `commands/md` and `commands/dock`
  tests, and the run may hang at 99%. Rerun the files that matter with `-n 0`.
- **macOS, `pytest -n 8`, seen once (2026-12-23):**
  `test_toggle_menu.py::test_interactions_are_ticked_one_after_another`: the Ligand toggle menu was
  no longer visible after Show Interactions was clicked. The file passes on its own (5 of 5), and
  nothing it touches was changed; it looks like menu visibility under load.
- **macOS, intermittent:** a test process dies with a segmentation fault in shiboken's
  `mainThreadDeletionHandler`, in a main window's event (seen twice on 2026-12-23, one of them in
  `commands/md/test_minimize_ui.py`). PySide deletes there what another thread let go of.
  Since 2026-12-25 garbage is collected on the GUI thread only (`ui/shell/collector.py`), which ended
  a freeze in the same code; it may have ended this too, and the crashes on Windows above. Take
  them off this list if they stay away.
- **macOS, `pytest -n 4`, seen once (2026-12-23):** the same crash as on Windows in `theme.py`
  `_set_style` (a segmentation fault in `QApplication::setStyle`), in `test_analysis_ui.py::test_menus`.
  The file passes on its own.
- **macOS CI:** `test_sites.py::test_the_shipped_model_reproduces_the_golden_scores` differed by 0.0066
  on arm64. It passes on this Mac (2026-12-23).

## Found, not fixed

- `pharm_bench.py`'s `_write_conformers` reuses an existing `conformers.sdf` on sight, so a run cut
  short leaves a **partial** library that the next run screens without a word: a stopped `aces` left
  470 of 1,100 compounds. It reports `cached` and the names it found but never checks them against
  the library it was asked for. Delete the file if a screen was interrupted (the stopped one was).
- **Our pockets hold about 1.6 times the alpha spheres fpocket's do** at the same site (measured
  2026-12-24, P3, `scripts/review/pocket_bench.py merge`). Not a defect to fix: the second
  clustering pass is not the cause (switched off they are still 1.59 times), no joining distance
  both matches fpocket's extent and finds sites, and the extra is a denser sphere set rather than
  a wider reach (1.40 times as many spheres in the same space, 14% of ours outside fpocket's
  cloud) which cannot be thinned without losing sites — dropping vertices within 0.05 Å of another
  costs 6.3 points of Top-1. The consequence is that druggability is to be read against the
  protein's other pockets, which `docs/pockets/p3-review.md` and the user guide both say.
- `scripts/screenshot.py` stops at `window.edit_current_structure()`, which no longer exists.
- Edit ▸ Select All after clicking a column header stays in column mode: Delete Selection does nothing.
- The Layout and Log buttons keep white text after switching to the light theme while running.
- With ~50,000 scattered rows selected, scrolling a page takes ~110 ms and a Ctrl+click ~0.5 s.
- A run's cluster row keeps its frame's index, not its time, so after an early stop of a very long run
  the jump can land on the wrong frame.
- An NMR model whose atoms differ from the first is dropped with only a log line.
- Save Protein As (mmCIF) drops the file's `_chem_comp_*` tables, so an unknown ligand reopened offline
  has its bond orders guessed.
