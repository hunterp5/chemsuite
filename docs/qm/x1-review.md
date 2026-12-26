# X1: ligand strain on the viewer's poses, measured

Measured on the Mac on 2026-12-24, with **xtb 6.7.1** (`edcfbbe`, conda-forge osx-arm64), GFN2-xTB,
gas phase, `--etemp 300`, `OMP_NUM_THREADS=1`. The plan is [QM_PLAN.md](../QM_PLAN.md); X0's own
gates are [x0-review.md](x0-review.md). The code is `chemsuite/chem/qm/`,
`chemsuite/apps/viewer/commands/qm/` and `scripts/review/qm_bench.py`; the CSVs behind every number
are in git-ignored `samples/qm/`.

X0 left exactly one thing to this phase: **whether a pose is relaxed before its strain is
measured** — to be decided on real docked poses, not on deposited geometries. It is decided below,
and the two questions that were waiting on the user are answered in the plan.

## What was measured against what

Two sets, because the question needs both:

| | |
|---|---|
| **Docked poses** | 47 poses of 6 LigBoundConf ligands docked into **6MOB**'s prepared site with the bundled AutoDock Vina, through chemsuite's own `apps/viewer/dock` — hydrogens placed by meeko, geometries Vina's |
| **Crystal poses** | the first 30 ligands of **LigBoundConf 2.0**'s `ligboundconf_2_raw.sdf`, the geometries as the PDB deposited them |

The crystal set is the control, and it is the whole reason this is a measurement rather than an
argument: **a geometry a ligand demonstrably adopts should not read as badly strained.** Whatever a
pose's strain is compared against, it is read against that baseline.

## The three preparations

    strain = E(the pose, as the preparation left it) − E(the nearest local minimum)

The minimum is the same whichever preparation is used — it is found by walking downhill from the
pose with nothing held. What changes is which geometry the strain is counted from.

Medians in kcal/mol, GFN2 at `normal`:

| Preparation | Docked (47) | Crystal (30) | s/pose | Refused |
|---|---|---|---|---|
| **as it stands** — a single point where the pose is | **60.1** | 39.2 | 1.0 | 0 |
| **hydrogens relaxed** — every heavy atom `$fix`ed | **79.7** | — | 1.9 | **19 of 47** |
| **heavy atoms restrained** — `$constrain`ed, 0.1 Eh/Bohr² | **11.5** | 7.4 | 1.2 | 0 |

**As it stands is not a strain, it is a hydrogen-placement charge.** A crystal pose reads 39
kcal/mol and a docked pose 60. Nothing in those numbers is the chemist's question: a ligand that
the PDB deposited is not 39 kcal/mol strained, and the difference between the two sets (1.5×) is
swamped by what both share — bond lengths and hydrogen positions that GFN2 simply disagrees with,
whoever placed them.

**Fixing the heavy atoms is worse, and it fails.** With every heavy atom removed from the
optimization, xtb did not converge on **19 of 47 poses** — two in five — and where it did converge
the number went *up* (median 80, one pose 561). Fixed atoms stay in the Hamiltonian but leave the
optimizer's coordinate system, and ANC optimization in what is left does not reliably go downhill.
A preparation that refuses two poses in five is not a preparation.

**Restraining them works.** Nothing refused, the same cost as a raw strain, and a number a third
the size.

## Which restraint, and why 0.1

The force constant sets the **scale** of the number and barely touches how it **ranks** poses:
between 0.1 and 0.02 the 47 docked poses rank the same to Spearman **0.913**. (Against the raw
strain it is 0.886 and 0.766 — so the preparation does change which pose looks worst, which is the
point: a raw strain partly ranks by hydrogen placement.)

So what chooses the constant is not the ranking but **how far it lets the pose move**, because a
preparation that moves the pose has relaxed away the strain it was meant to measure. `settled` is
the heavy-atom RMSD the preparation itself introduced, over the 30 crystal ligands:

| Eh/Bohr² | Crystal median | Docked median | settled median | settled 90th | **settled max** |
|---|---|---|---|---|---|
| 0.5 (xtb's own) | 15.3 | 22.2 | 0.032 Å | 0.062 Å | 0.118 Å |
| **0.1 (chosen)** | **7.4** | **11.5** | **0.058 Å** | **0.119 Å** | **0.147 Å** |
| 0.02 | 3.0 | 5.8 | 0.093 Å | 0.188 Å | **0.286 Å** |

**0.1 is the loosest restraint that still holds every ligand measured inside 0.15 Å.** At 0.02 one
ligand's heavy atoms moved **0.29 Å**, which is far enough to be a different pose — poses of one
ligand are told apart at 0.5 Å, and the panel's own RMSD columns are read on that scale. A number
produced by quietly moving the pose a third of the way to another pose is not a number about the
pose the chemist is looking at.

The 0.5 end was rejected for the opposite reason: at 15 kcal/mol for a deposited crystal pose it is
still mostly charging for bond lengths.

### What the chosen number reads like

| | Median | 90th | Max | Min |
|---|---|---|---|---|
| Docked poses (47) | 11.5 | 17.6 | 23.3 | 4.7 |
| Crystal poses (30) | 7.4 | 21.3 | 24.9 | — |

**The baseline is not zero, and it is not claimed to be.** A deposited geometry costs a few kcal/mol
against GFN2's own gas-phase minimum, and should: a crystal pose is strained by the site and the
lattice, and refinement restraints are not GFN2. What the table says is that a docked pose costs
about 4 kcal/mol more than a crystal one, and that the spread within the docked set (4.7 to 23.3)
is wider than the gap between the sets — which is exactly what a chemist is being asked to look at,
one pose against another of the same run.

**The number is calibrated, not absolute.** The user guide says so, and says what the crystal
baseline is, so nobody reads 8 kcal/mol as "strained".

## What was decided

- **The preparation is `restrained` at 0.1 Eh/Bohr²**, and it is **not a field of the dialog**, for
  the same reason the method and the solvent are not: one document's strains have to be comparable
  to each other. Every number records the preparation and the constant that made it
  (`PoseStrain`), so a default that ever moves does not silently rewrite the past.
- **`settled` is kept and shown.** The pose's own tooltip says how far the relaxation moved it
  (`moved`) and the number is the honest check on the preparation. A reviewer who doubts the
  convention can read it.
- **xtb only warns when it cannot read a constraint list**, and then optimizes with nothing held at
  all — exit code 0, a geometry written, and a number nobody asked for. Measured on 6.7.1, which
  answers a nonsense `atoms:` line with `-1- userdata_fix: something is wrong in the fixing list`
  and carries on. **chemsuite refuses that run** (`run._check`); without it, every constrained
  strain in the app would be one typo away from being silently wrong.

## What X1 shipped

- `qm/run.py`: `Constraints` and the `--input` detailed-input file, one-based atom ranges, and the
  refusal above. X4's relaxed torsion scans need the same thing.
- `qm/strain.py`: the three preparations, `settled`, and the chosen default.
- `qm/config.py`: which xtb to run — the path set in Settings, chemsuite's downloaded copy, then
  `PATH`.
- `commands/qm/`: **Simulation ▸ Ligand Strain…**, a number per pose, the poses filling the machine
  one thread each, `keep_partial=True`, and a pose xtb cannot do refused by name and counted while
  the rest go on.
- `workspace/poses.py`: `PoseStrain` on the `Pose`, and `MacromoleculeWorkspace.replace_docked`.
- `ui/poses.py`: the Strain column, shown only for a run that has one.
- Settings ▸ External: xtb's row, Test reporting the build it found and **warning on 6.8.0 on
  macOS**, and Download…

**Run in the app, not only in the bench** (2026-12-24): the six best poses of a Vina run on 6MOB,
measured through **Simulation ▸ Ligand Strain…** itself with xtb 6.7.1, read 5.0, 10.1, 12.3, 13.1,
15.6 and 18.2 kcal/mol — the distribution the bench predicted — and settled 0.054 to 0.109 Å, every
one inside the 0.15 Å the restraint was chosen to hold. The column appeared in the Poses pane only
after the run was measured, the unmeasured poses stayed blank, and no affinity or rank moved.

## Not measured, and why

- **Strain against the global minimum.** X3's question, and a different one: it mixes how bad this
  geometry is with whether a better conformer exists elsewhere.
- **Anything in solvent.** The default is gas phase (the user, 2026-12-24). A pose and its relaxed
  form are so nearly the same molecule that a continuum solvent mostly cancels, and nothing here
  would have had a reference to be measured against.
- **Whether the strain predicts anything.** Whether a strained pose is a wrong pose is a question
  about docking, not about this number, and it needs a set with known answers. The number says
  what the geometry costs; what to do about it is the chemist's.
- **The PC.** Gate 4's second half is still owed (`HANDOFF.md`), and this phase adds nothing to it:
  the same inputs on the same build are the same number, which is what that gate is for.

## Still owed

- **The PC's half of gate 4**, from X0, unchanged.
- **The `qm-xtb-1` release and the digests in `install.ARCHIVES`**, cut from 6.7.1. Until then
  every platform is unpinned, `archive()` refuses by name, and Download… reports that refusal
  rather than fetching anything whose digest is not known. **Done for macOS on 2026-12-26**;
  Windows and Linux are still owed.
