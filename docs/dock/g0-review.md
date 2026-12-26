# Gnina G0: the gates

Measured 2026-12-22 on win32 (Windows 10, Python 3.12) against gnina running inside WSL
(Ubuntu 26.04.1), with an NVIDIA GeForce RTX 4070 visible to it. Everything here comes from
`scripts/review/gnina_bench.py`; the receptor is the docking tests' own fixture, the EGFR
pocket of 5GNK with its inhibitor 80U, prepared exactly as
`tests/apps/viewer/dock/conftest.py` prepares it, so these numbers and the Vina tests' numbers
mean the same thing.

## The build, and what it takes to start it

```
gnina v1.3.3 master:6fe1ce2   Built Jun 30 2026.
```

`/usr/local/bin/gnina`, a single file of 2,056,131,000 bytes (1.9 GiB). **Gnina is never
bundled and never a dependency**: the releases are one Linux-only CUDA asset of this size, so
it stays an optional external program, as OpenMM and REINVENT are. Only
`scripts/review/gnina_bench.py` and the app's own `dock.gnina` ever run it.

**A path to the binary is not enough to configure it.** Run plain — including through
`wsl.exe -e bash -lc`, which loads the login profile — this build dies with

```
gnina: error while loading shared libraries: libcudnn.so.9: cannot open shared object file
```

It starts once `LD_LIBRARY_PATH` holds `/home/hp/miniconda3/envs/gnina-cuda/lib`, the conda env
that carries cuDNN 9.14. That is why G2 configures **two** things, the binary and a folder of
libraries, rather than a path alone. Graded: **certain**, reproduced on every run here.

## The options we rely on

All five were read from this build's own `--help` (79 options in all, kept as
`samples/dock/gnina-help.txt`), not from the wiki:

| Option | Default | What we use it for |
|---|---|---|
| `--cnn_scoring` | `rescore` | none / rescore / refinement / all |
| `--pose_sort_order` | `CNNscore` | CNNscore, CNNaffinity or Energy |
| `--covalent_rec_atom` | — | G5: `chain:resnum:atom_name` or `x,y,z` |
| `--no_gpu` | off | the CPU fallback, and its warning |
| `--device` | `0` | which GPU, when there is more than one |

Most of Vina's box and search flags carry over unchanged (`--center_*`, `--size_*`, `--seed`,
`--cpu`, `--exhaustiveness`, `--num_modes`), so `box.Box.arguments()` is already gnina's
spelling as well. `--flexdist` and `--flexdist_ligand` are both present, which is where
`commands/dock/flexres.py` took its 3 Å rule from in the first place.

**One of Vina's flags is missing, and it is not an optional one.** Gnina has **no
`--energy_range`**; passing it is a `Command line parse error: unrecognised option`, and gnina
then prints its usage and exits without docking anything. Found by giving the real binary the
command `dock.gnina` builds — the mocked tests could never have caught it. Gnina thins
redundant poses with `--min_rmsd_filter` (Å, default 1) instead, so `Options.min_rmsd` takes
`energy_range`'s place and a test holds that the flag is never sent.

## Gate 1 — redocking 80U into 5GNK

The usual 2 Å line (Trott & Olson, 2010), heavy-atom symmetry-corrected RMSD where the two
stand, `control.pose_rmsd`'s measure:

| Engine | `--cnn_scoring` | GPU | Seconds | Top pose | CNNscore | CNNaffinity | minimizedAffinity |
|---|---|---|---|---|---|---|---|
| gnina 1.3.3 | rescore | yes | 70.2 | **0.66 Å** | 0.976 | 9.30 | −11.17 |
| gnina 1.3.3 | none | yes | 60.8 | **0.66 Å** | — | — | −11.17 |
| gnina 1.3.3 | rescore | no | 92.2 | **0.66 Å** | 0.976 | 9.30 | −11.17 |
| Vina 1.2.7 (bundled) | — | — | 68.9 | 1.11 Å | — | — | −11.61 |

Gnina lands the pose at **0.66 Å against Vina's 1.11 Å** on the same prepared receptor, the
same box and the same seed. The three gnina rows agree to the second decimal because the search
is the same in all of them — `--cnn_scoring` only scores and sorts what the search found, and
here the best Vina pose is also the best CNN pose. A ligand whose ranking the CNN actually
changes is gate 2's business, not this one.

## Gate 2 — the CNN tells a pose from a wrong one

`--score_only` on the crystal pose, and on the same molecule pushed 30 Å out of the pocket
(the check `test_a_pose_can_be_scored_where_it_stands` already makes of Vina):

| Pose | Seconds | CNNscore | CNNaffinity | minimizedAffinity |
|---|---|---|---|---|
| crystal | 1.5 | 0.872 | 9.22 | −7.90 |
| pushed 30 Å | 1.5 | 0.180 | 4.86 | −1.23 |

All three numbers separate the two, and CNNscore does it most sharply (0.87 against 0.18).

**The network really does reorder the poses.** Docking the same ligand through `dock.gnina`
returned nine poses whose ranks follow CNNscore and not energy: rank 2 scores 0.655 at
−8.37 kcal/mol while rank 3 scores 0.489 at −9.30, so the better Vina energy is ranked below
the better network score. That is `--pose_sort_order=CNNscore` doing its work, and it is the
whole reason to offer the engine.
**Scoring is cheap — 1.5 s a pose — while docking costs a minute**, so rescoring a library of
existing poses with the CNN is an affordable thing to offer and docking one is not.

## Gate 3 — what it costs

**Gnina on the GPU costs what Vina costs**: 70.2 s against 68.9 s for the same ligand, so
choosing gnina over Vina is not a speed decision on this machine. Without a GPU it is
**92.2 s, 1.34× the GPU run** — far less than feared, because the Vina-style search dominates
and only the rescoring step touches the CNN. `--cnn_scoring refinement` and `all` put the CNN
inside the search and would change this picture; neither is measured here, and the dialog
should not offer them until they are.

This is what G4's warning is set against: a CPU-only gnina is about a third slower, not an
order of magnitude, so the warning says so plainly and never blocks the run.

## The gates, frozen

1. **Redocking.** Gnina's top pose for 80U in the 5GNK fixture is within 2 Å of the crystal
   pose, and no worse than the bundled Vina's on the same receptor and box. Measured: 0.66 Å
   against 1.11 Å.
2. **Discrimination.** On `--score_only`, the crystal pose scores above the same molecule
   pushed 30 Å clear of the pocket, on CNNscore and on CNNaffinity both. Measured: 0.872
   against 0.180, and 9.22 against 4.86.
3. **Cost.** One ligand on the GPU is no more than 1.5× the bundled Vina's time for the same
   ligand, and a CPU-only run no more than 2× the GPU run. Measured: 1.02× and 1.34×.
4. **It is never linked in.** Gnina is reached only as a program, through a configured path; no
   gnina file ships, and nothing imports it. A test holds that the app has no gnina binary.

## G1, built 2026-12-22

`chemsuite/apps/viewer/dock/gnina.py`: `Program` (where gnina is and how to launch it — through
`wsl.exe` on Windows, directly elsewhere, with `LD_LIBRARY_PATH` either exported into the shell
line or set in the child's environment), `Options`, `dock_one`, `score_only` and `version`.
Driven against the real 1.3.3 install it reproduces this document's numbers exactly: `score_only`
gives −7.89898 / 0.8716166019 / 9.2194347382, and a dock gives nine poses in 63.8 s with the top
one 0.66 Å from the crystal. `tests/apps/viewer/dock/test_gnina.py` (17) never runs gnina:
the program is a path and the command is caught instead.

## G2, built 2026-12-23

Gnina is configured in **Settings ▸ External**, two entries rather than one, as this document's
first section demands: `gnina` (the binary) and `gnina_libraries` (the folder prepended to
`LD_LIBRARY_PATH`). `ExternalTool.windows_only` became `platforms`, the `sys.platform` values an
entry is offered on, so the WSL entries stay Windows-only and gnina is offered on Windows and
Linux and **not on macOS**, where it has no row at all.

`chemsuite/apps/viewer/dock/gnina_config.py` reads the two paths into a `Program`, as
`simulate/config.py` reads OpenMM's interpreter: Browse…'s `\\wsl.localhost\…` becomes the Linux
path, nothing is looked up on the Windows `PATH` (a `gnina.exe` there would not be gnina), and
the wsl.exe set in Settings runs it (`Program.launcher`; `Program.found`, which hard-coded the
platform and nothing used, is gone).

**Test** starts the real binary and reports what it says it is. `version()` now raises rather
than returning `""` when gnina exits non-zero, so the `libcudnn.so.9` failure this document
found is what the page shows — the only way to tell whether the libraries folder is right.

Measured only on macOS, where gnina is not offered: **the Test button has not been pressed
against the real 1.3.3 install**, which is owed on the PC (`HANDOFF.md`). The Dock dialog still
has no Engine row; that is G4.

## G3, built 2026-12-23

`run.py` is both engines now: **which program docks a run is the options it is handed** —
`vina.Options` or `gnina.Options`, the latter with the `Program` to run — so one pool, one
progress count, one cancel and one "keep what finished" serve both, and `dock.py` needs no
second path. `GninaError` joins `VinaError` as a failure of one ligand beside the others.
Gnina's `score_only` gives back a whole pose with the network's numbers where Vina's gives an
energy alone, so a rescore through gnina carries CNNscore and CNNaffinity with it.

**Gnina runs one ligand at a time** (`run.engine_workers`). The work is on the GPU, which is
one device that gnina offers no way to share: a second process takes a second copy of the
network's memory on the same card and the two contend for it. Vina keeps filling the machine,
one ligand per hardware thread but one. `--no_gpu` is one at a time as well, for want of a
measurement — gate 3 timed one CPU ligand, not several at once.

**The two engines disagree about which pose is best**, and that reaches further than the
panel: a ligand docked as several conformers has their poses gathered and ranked afresh
(`dock._merged`), which sorted by energy and so threw away the network's ordering. It sorts
with `run.best_first` now — Vina's energy, or gnina's own `--pose_sort_order` — over the real
disagreement this document measured, where the better energy carries the worse CNN score. A
pose missing the number it would be sorted on goes last.

**The flags, re-read against this document rather than the binary.** Everything the app sends
is in the table above or in gate 1's own run: the box's six, `--seed`, `--exhaustiveness`,
`--num_modes`, `--cpu=1`, `--cnn_scoring`, `--pose_sort_order`, `--min_rmsd_filter` (never
`--energy_range`, which a test holds), `--device`/`--no_gpu`, `--receptor`, `--ligand`,
`--out`, `--score_only`. Two have never been through the real 1.3.3: **`--flex`**, since G1
was driven against a rigid receptor, and a **run of more than one ligand**. Both are owed on
the PC (`HANDOFF.md`).

**Open, and unmeasured: `--cpu`.** One ligand at a time with `--cpu=1` leaves the machine
mostly idle while a search that dominates the time runs on one thread. Gate 3's 70.2 s was
measured at `--cpu=1`, so raising it changes a frozen number and is not done here.

`tests/apps/viewer/dock/test_run.py` (17) stands gnina in for itself as before: no test runs
it. The Dock dialog still offers no choice of engine — that is G4.

## G4, built 2026-12-25

**The chemist can choose gnina.** Dock Ligands… has an **Engine** row at the head of Method —
Vina or Gnina — and Rescore Poses… has Gnina beside Vina, Vinardo and MM/GBSA. Both are
disabled with `gnina_config.ready_problem`'s own line as the tooltip until gnina can run, which
on macOS it never can; no dialog explains anything in text, as the project's rule has it.

The engines take different settings, so only the chosen one's rows are shown
(`Section.set_row_visible`): Vina keeps Scoring and Energy range, gnina gets **CNN scoring**
(rescore / none), **Pose order** (CNNscore / CNNaffinity / Energy), **Min RMSD**
(`--min_rmsd_filter`, which stands where Vina's energy range would) and **GPU**. Exhaustiveness,
Poses, Conformers, the flexible side chains, the Control and the Seed are shared, and both
engines are handed the same prepared receptor, which is what G0 measured them against.
`DockDialog.options()` gives back `vina.Options` or `gnina.Options`, and **which kind they are
is what sends the run to one program or the other** — G3 built that, so `dock.py` needed no
second path. Both settings are remembered for the session, so trying gnina and going back to
Vina loses nothing that was typed.

**The network's two numbers now travel.** `workspace.poses.Pose` carries `cnn_score` and
`cnn_affinity`, written into the document only where a pose has them and read back as `None`
rather than `0.0` — zero is the worst CNN score there is, not the absence of one. The Poses
panel shows them as two columns hidden unless `DockedPoses.scored_by_cnn`, exactly as Strain
is hidden, so a Vina run and a gnina run asked for `--cnn_scoring=none` show neither; a
ligand's own row carries its **highest** of each, against the lowest affinity beside it, and the
tooltip says which way they run, since a column of numbers does not. Ctrl+C and **Copy to
Table** carry the same two columns on the same condition. A run through gnina is saved as
`scoring = "gnina"`, which labels it *Run 3 · Docked (gnina)*.

**Save Input Files… stays Vina's**, grayed out with "Only a Vina run can be saved as files"
while the engine is Gnina: `export.py` writes `vina.conf` and a script calling
`vina --config … --batch`, which is not gnina's spelling of anything (no `--batch`, no
`--energy_range`). A saved gnina run is its own piece of work and is not promised anywhere.

Measured on macOS, where gnina is not offered, so **no gnina has run from the dialog against
the real binary**: the engine was stood in for, as every test of it is. That run is owed on the
PC together with G3's `--flex` and multi-ligand runs (`HANDOFF.md`). `dock_dialog.py` is at 943
lines of a 1,000-line budget; G5 should split it rather than raise the budget.

## G5a, built 2026-12-25 — covalent docking, measured nowhere yet

**Built on this Mac, where gnina does not run: every number below is still owed.** What is
here is the Qt-free covalent run (`dock/gnina.py`) and the bench that drives it
(`scripts/review/gnina_bench.py covalent`); nothing in the app can ask for it, which is G5b.

### The options, from primary sources

Read from gnina's README at the `v1.3` tag and its source — `gninasrc/lib/covinfo.{h,cpp}`,
`molgetter.cpp`, `main.cpp`, `result_info.cpp` — and from McNutt, Li, Meli, Aggarwal & Koes,
"GNINA 1.3: the next increment in molecular docking with deep learning", *J. Cheminform.*
**17**, 28 (2025), doi:10.1186/s13321-025-00973-x. **Not** re-read from this build's own
`--help`; `samples/dock/gnina-help.txt` on the PC is the check still owed.

| Option | Value | Default |
|---|---|---|
| `--covalent_rec_atom` | `chain:resnum[icode]:atom_name`, `chain:resnum:resname:atom_name`, or `x,y,z` | — (the master switch: every other covalent flag is ignored without it) |
| `--covalent_lig_atom_pattern` | SMARTS; the **first atom of the match** is the one that bonds | — |
| `--covalent_lig_atom_position` | `x,y,z`; otherwise OpenBabel's `GetNewBondVector` places the ligand | optional |
| `--covalent_fix_lig_atom_position` | flag; pins that atom instead of only starting from it | off |
| `--covalent_bond_order` | 1, 2 or 3 | 1 |
| `--covalent_optimize_lig` | flag; UFF over the merged residue and ligand | off |

**What gnina does with them.** The named atom's whole residue is cut out of the rigid
receptor and its atoms widen the search box; a hydrogen comes off each attachment atom; the
ligand is moved so its matched atom sits at bonding distance; residue and ligand are then
**merged and docked as one flexible residue** — torsions are searched, the ligand is never
moved as a body. The attached side chain itself stays rigid unless it is also named to
`--flexres`/`--flexdist`. What is written to `--out` is the **ligand alone**, with the usual SD
tags.

### The four facts that shaped the code

- **`--flex` is a hard error** with covalent docking ("Cannot mix -flex option with covalent
  docking"), and `_gnina` sends `--flex` for any receptor with flexible side chains. A covalent
  run with one is refused by name — "Gnina cannot dock covalently with flexible side chains" —
  rather than quietly docking a rigid receptor. `--flexres`/`--flexdist`, which gnina does
  allow, is G5b's business at the earliest; nothing drives it today.
- **The network is out of its domain.** Gnina warns "CNN scoring not yet calibrated for
  covalent docking. Recommend running with `--cnn_scoring none`", and the paper says it was
  trained on no covalent complexes and that Vina scoring does better here. The engine does not
  override what it is asked for; the bench measures `rescore` against `none` so that G5b's
  default rests on a number.
- **A ligand matching no pattern is skipped and gnina exits 0**, writing nothing — which would
  reach the chemist as "Gnina wrote no poses". `dock_one` matches the SMARTS with RDKit first
  and refuses by name, before a process is started.
- **The receptor is read through OpenBabel** once covalent flags are present, not by gnina's
  fast PDBQT path. Whether Meeko's PDBQT keeps its chains, residue numbers and atom names
  through that reader is **the risk this gate exists to settle** (C1). If it does not, the
  fallback is handing gnina a PDB receptor for covalent runs.

### The gates, all open, owed on the PC

`python scripts/review/gnina_bench.py covalent samples/dock/out [--position] [--optimize-lig]`.
It reuses the same fixture every other gate used — the EGFR pocket of 5GNK, prepared as the
tests prepare it — and reads the covalent bond **out of the crystal itself**: the structure's
own `struct_conn` link is `A/CYS 797/SG — A/80U 1001/CAO`, which gives `--covalent_rec_atom
A:797:SG` and the ligand atom, so no gate can be measured against the wrong atom. The warhead
SMARTS is grown from that atom's surroundings until it matches **one** atom of 80U and is
rooted there (`[$(C=CC)]` as deposited).

**80U is cut out of the crystal as the unreacted acrylamide**, not as the adduct: gnina applies
no reaction chemistry and wants the bound form with a hydrogen where the receptor will bond, so
the bench runs **both** forms — "deposited" and "adduct", the C=C reduced to C–C
(`[$(CCC(N)=O)]`, three hydrogens on the attachment carbon). Which form a chemist must supply
is C2's to answer, and it decides what G5b asks of them.

- **C1** — the run starts at all: the Meeko PDBQT survives OpenBabel's reader and `A:797:SG` is
  found.
- **C2** — where the pose lands: RMSD against the crystal pose, per ligand form, against
  gate 1's **0.66 Å** non-covalent redocking of the same ligand. Under 2 Å is the line.
- **C3** — what comes back: poses written, heavy atoms out against heavy atoms in (the output
  should be the ligand alone), whether RDKit reads them without complaint, which SD tags.
- **C4** — what it costs, against the non-covalent **70.2 s**, and `--cnn_scoring rescore`
  against `none`.

`tests/apps/viewer/dock/test_gnina.py` (30) stands gnina in for itself as always: the flags and
their spelling, both refusals, and that an ordinary run's command is unchanged.

## Notes for G1

- **The ligand goes in as SDF and comes back as SDF.** Gnina writes the scores as the SD tags
  `CNNscore`, `CNNaffinity` and `minimizedAffinity`, and the pose with its own bond orders, so
  no Meeko read-back is needed to get a molecule. The receptor stays Meeko's PDBQT, the same
  file Vina is handed, which is what makes the two engines comparable at all.
- **Gnina's SDF says 2D.** RDKit warns `molecule is tagged as 2D, but at least one Z coordinate
  is not zero` on every pose read back and then marks it 3D itself. Harmless, but `dock.gnina`
  should set the dimensionality rather than leave a warning per pose in the Log.
- `minimizedAffinity` is lower-is-better (it is a Vina score); CNNscore and CNNaffinity are
  higher-is-better. The Poses panel has to say which way each column runs.
