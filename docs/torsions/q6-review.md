# Torsion Explorer Q6: the strain profile beside the crystal histogram

Q6 of [TORSION_PLAN.md](../TORSION_PLAN.md), 2026-12-21. The crystal histogram says how often
this *kind* of bond is seen at an angle; it is keyed on the bond's environment
([keys.py](../../chemsuite/torsions/keys.py), five levels), so it cannot see that in *this*
molecule the common angle runs a substituent into something. Q6 adds a second curve: what
turning this molecule's own bond to each angle costs the molecule itself.

## What it is

`chemsuite/chem/torsions/energy.py` (Qt-free). A **relaxed scan**: the torsion is held at an angle
with a constraint while the rest of the molecule is minimized, exactly as
[fix.py](../../chemsuite/torsions/fix.py) relaxes a turn (MMFF94, UFF where MMFF has no
parameters, force 1000 kcal/mol/rad², tolerance 0.1°). Hydrogens are added first, at the end of
the atom list, so the heavy atoms keep the indices the score's quadruples name.

Read as Boltzmann weights, exp(−ΔE/RT) normalized to 1 at the lowest point, the profile sits on
the same 0–1 axis the crystal histogram is already read on, and its −RT ln is the statistical
strain the pane already reports. One axis, two curves, no second scale.

Grades, collars and the table's columns stay crystal-based. This phase only shows.

## What went wrong first, and why it matters

The first measurement was junk, and usefully so. With 200 minimization steps per angle the scan
never converged: each angle inherited the previous one's unfinished relaxation, so the profile
was a picture of the walk rather than of the bond. The crystal pose read **10.4 kcal/mol above
the scan's own minimum** (median), and the two directions round the circle disagreed by the whole
20 kcal/mol ceiling.

Two changes fixed it, and both are load-bearing:

- **The pose is relaxed at its own angle before the walk** (`SETTLE`, 4,000 steps). A crystal or
  embedded geometry sits well above the field's minimum; without this the scan spends the walk
  relaxing the rest of the molecule and reads that as the bond's profile.
- **The minimizer is called in passes until it reports convergence** (`PASS` of 200, up to
  `MAX_ITERS`), rather than once with a step budget.

The pose then read 1.6 kcal/mol above the minimum. Anyone revisiting this should treat an
unconverged minimization as the first suspect, not the force field.

## Choosing the settings, on Wang half A

39 bonds, one per ligand, median 20 heavy atoms. A scan's **start-dependence** is the largest gap
between the profile and the same profile scanned from starts turned 45° from the defaults, each
read above its own lowest point: whether the answer depends on where the walk began is the
question that decides whether a relaxed scan can be trusted at all.

| Angles × starts | s/bond, median | s/bond, p90 | Start-dependence, median | p90 | max |
|---|---|---|---|---|---|
| 72 × 1 | 1.31 | 3.48 | 1.169 | 8.367 | 18.317 |
| 72 × 2 | 2.885 | 10.407 | 0.159 | 3.610 | 9.468 |
| **36 × 2 (chosen)** | **1.595** | **4.775** | **0.166** | **4.089** | **8.973** |
| 36 × 1 | 0.808 | 2.640 | 0.867 | 6.897 | 18.408 |

- **The second start is what matters**, not the number of angles: it cuts start-dependence about
  sevenfold. The profile is a lower envelope over the sweeps, so another start can only lower it,
  and two starts 90° apart stop one trapped neighbor deciding the whole curve.
- **36 angles instead of 72 buys the second start back**: it follows the full scan to 0.59
  kcal/mol at the median, and 36 × 2 costs about what the old 72 × 1 did.
- Walking both ways from each start is also worth it on its own: one way differs from both by
  1.96 kcal/mol at the median.

So: `POINTS = 36`, `STARTS = (0°, 90°)`, each walked both ways, lowest energy kept at each angle.

The 0.59 and 1.96 kcal/mol above are the figures the settings were chosen on, measured before 36
points became the default. Re-measured on the same 39 bonds at the shipped settings (2026-12-22)
they read 0.308 against all 72 bins and 1.709 for one way only, so both conclusions hold; the
numbers are left as they were, since they are what the choice was made on.

## The shapes, and why they are the gate

MMFF94 reproduces the *shapes* a chemist reads a torsion profile for, and its absolute barriers
are its own. Measured here:

| Molecule | Profile | Experiment |
|---|---|---|
| Butane, gauche above anti | 0.84 | ≈ 0.9 |
| Butane, 120° eclipsed | 3.92 | ≈ 3.4–3.8 |
| Butane, syn eclipsed | 5.17 | ≈ 4.5–5.0 |
| *N*-methylacetamide, 90° out of plane | 11.74 | ≈ 15–20 |
| Biphenyl, planar | 3.58 | ≈ 1.6–2.0 |
| Biphenyl, minimum | 52.5° off plane | ≈ 44° |

**Decided with the user, 2026-12-21: gate on the shape MMFF should get right, not on the
literature value.** Butane is the one gated against experiment, where MMFF is accurate. The amide
and biphenyl are gated on shape alone, and their barriers reported above rather than gated: a
force field parameterizes conjugation approximately, and gating on its absolute barriers would be
gating on MMFF being something it is not. Ethane is dropped from the draft gates — it has no
rotatable bond, being a symmetric rotor.

## The frozen gates

Thresholds frozen on half A, as Q0 and Q1 froze theirs; measured on half B. The six shape gates
are each also an assert in `tests/chem/torsions/test_energy.py`, so they hold on every run of the
suite; the five below them are measured by the bench, since they are distributions over many
ligands rather than facts about one molecule.

Half B: 119 bonds, one per ligand, median 23 heavy atoms (half A's were 20, max 44 against 36),
`torsion_bench.py energy chemsuite/chem/torsions/data/torsions-1.npz --half B --limit 120`.

| Gate | Frozen | Half A | Half B | |
|---|---|---|---|---|
| Butane: gauche above anti, kcal/mol | 0.5 to 1.5 | 0.84 | 0.84 | pass |
| Butane: syn > 120° eclipsed > gauche > anti | ordered | ordered | ordered | pass |
| Amide: lowest angle planar, the other planar angle within | 4 kcal/mol | 2.17 | 2.17 | pass |
| Amide: 90° out of plane | > 10 kcal/mol | 11.74 | 11.74 | pass |
| Biphenyl: minimum off plane | 20° to 70° | 52.5° | 52.5° | pass |
| Biphenyl: both planar angles | > 2 kcal/mol | 3.58 | 3.58 | pass |
| Start-dependence, median | ≤ 0.5 kcal/mol | 0.166 | 0.293 | pass |
| Start-dependence, p90 | ≤ 5 kcal/mol | 4.089 | **5.44** | **miss, accepted** |
| Seconds per bond, median | ≤ 2 s | 1.511 | **2.692** | **miss, accepted** |
| Seconds per bond, p90 | ≤ 6 s | 4.184 | **8.791** | **miss, accepted** |
| Crystal pose above the scan's minimum, median | ≤ 2.5 kcal/mol | 0.887 | 1.263 | pass |

The six shape gates are molecule facts, identical on both halves by construction; they are listed
twice only so the table reads as one set.

The half-A column is one clean run at the shipped settings
(`torsion_bench.py energy … --half A --limit 40`, 39 bonds, median 20 heavy atoms, 2026-12-22).
It is not the column the thresholds were read off: those were frozen from the settings table
above, measured before 36 points became the default, where the pose sat 1.609 kcal/mol above the
minimum and 20% of green bonds read above 3 kcal/mol. At today's settings the same 39 bonds give
0.887 and 17.1%. Both pass either way; the column was refreshed so the table is one run rather
than three.

**Three gates miss, and the user accepted all three on 2026-12-22**, rather than move a frozen
threshold or buy them back with a slower scan. What makes that defensible is what the curve does:
it only informs. No grade, collar or table column is computed from it, it is scanned in the
background when a bond is picked, and it is cached per conformer and bond — so its cost is a
wait on one pick, not a cost on anything the rest of the app does.

- **Start-dependence p90, 5.44 against 5.** A real miss, and reproduced to three decimals on a
  second run: the energies are deterministic, so no amount of re-running changes it. Half B's
  ligands are the larger ones (median 23 heavy atoms against 20, max 44 against 36), which is the
  likeliest reason — a relaxed scan has more to settle, and the flexible tail is where it
  struggles. Nobody has correlated the gap against size bond by bond, so that stays a reading of
  the two halves rather than a measured cause. The threshold was frozen on the smaller
  half; a third start would cut the tail at about 1.5× the time, on speed gates that already miss.
- **Both speed gates: 2.69 s median against 2, 8.79 s p90 against 6.** The first measurement of
  these was taken while another session held six worker processes on this twelve-core machine, and
  read 3.03 and 12.05. **Contention inflated them but was not the cause.** Re-measured quiet
  (2026-12-22) they still miss, and the control settles it: half A re-run the same day reads
  1.511 s and 4.184 s against the 1.595 s and 4.775 s it was frozen at, so the machine is
  comparable and the half-B figures are the ligands, not the load. **The earlier "must be
  re-measured before anyone judges them" is answered: they were, and they miss.**

**For anyone who does want the scan faster**, the place to look first is
[energy.py](../../chemsuite/torsions/energy.py)'s `_minimize`: the force field is rebuilt on every
200-step pass, and once more to read the energy off a fresh field, so a bond that takes its full
`MAX_ITERS` builds eleven fields per angle, over 36 angles and four sweeps. Whether MMFF setup is
cheap next to the minimization itself was not measured, so this is a lead and not a finding.

One bench metric was broken when 36 points became the default: it compared the default against
`points=36`, which is the same setting, and so reported 0.0 throughout. It now compares against
all 72 bins (`kcal_apart_from_every_bin`): the median is 0.278 kcal/mol on half B and 0.308 on
half A, so 36 angles follow the full scan closely in the middle — but the p90 is 5.34 on half B
and 2.84 on half A, the same flexible tail that start-dependence shows.

**Reported, not gated.** On half A **17.1% of crystal bonds the library grades green sit above 3
kcal/mol** on the profile, and on half B 21% of 100 green bonds. Half B also had 3 red bonds, and
**none of them read under 1 kcal/mol**: where the statistics call an angle almost unseen, the
force field agrees it costs, which is the agreement worth having. That number is the whole point of the feature rather than a fault in
it: those are the bonds where the statistics and the molecule disagree, which is what the second
curve exists to show. It is reported each time and never gated, because gating it would be
gating on how often the two sources of truth agree.

## Limits, written into the user guide

- **Gas phase, the molecule alone.** No solvent, and for a ligand drawn in a protein, no protein.
- **The p90 tail is real.** About one flexible bond in ten gives a curve that depends on where the
  walk began — 5.4 kcal/mol at the p90 on half B, against 0.29 at the median. A relaxed scan
  cannot explore the rest of the molecule's conformational space, and no setting measured here
  removes that; 36 × 2 keeps the median under 0.3 kcal/mol, which is what can honestly be claimed.
  The two halves suggest the tail grows with the molecule, so treat a big flexible ligand's curve
  with the most caution; that is a reading of half A against half B, not a measured relationship.
- **A scan takes a couple of seconds, and longer on a big ligand.** About 2.7 s for a drug-like
  bond at the median and 8.8 s at the p90 (119 bonds, median 23 heavy atoms), on one core. It runs
  in the background when a bond is picked and is cached per conformer and bond, so it is paid once
  per bond looked at.
- **A bond with no crystal statistics gets no plot**, and so no profile either: the curve is
  drawn over the histogram and the pane hides the plot without one. That is the case where the
  profile would be worth most, and it is a deliberate later call rather than an oversight.

## What Q6 built

- `chemsuite/chem/torsions/energy.py`: `scan`, `for_torsion`, `Profile`, `weights`; 10 tests.
- `scripts/review/torsion_bench.py energy`: speed, start-dependence, the 36-against-72 check, the
  pose's height above the minimum, and the green-but-strained share.
- Q6b, the Browser: `TorsionPlot` draws the profile as a line over the filled histogram; the
  pane scans on pick through the panel's own `run` (the quick lane, as it already makes 3D
  structures), caches per conformer and bond, and drops the cache when the row or conformer
  changes.
- **Q6c, the Macromolecule Viewer's pane, is split out** and not built here: its pane keeps
  `LigandGrades`, which does not hold the RDKit molecule the scan needs — `grade_ligand` builds one
  through `ligands.to_mol` and lets it go. **The "no runner" half of that reason was wrong**
  (noted 2026-12-22): `panel.py` already hands a `run` to `SurfaceLayers` and `DensityLayers`, and
  `density.py` is the pattern to copy, down to dropping a result whose request is no longer the
  newest. What Q6c has to settle is the molecule, the cache's lifetime across structure edits and
  model or pose changes, and what a ligand with guessed bond orders shows.
