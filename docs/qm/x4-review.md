# X4a: the GFN2 relaxed torsion scan, measured

Measured on the Mac on 2026-12-24 (the two findings) and 2026-12-25 (the gates), with
**xtb 6.7.1** (`edcfbbe`, conda-forge osx-arm64), GFN2-xTB,
gas phase, `--etemp 300`, `OMP_NUM_THREADS=1`. The plan is [QM_PLAN.md](../QM_PLAN.md); X0's gates
are [x0-review.md](x0-review.md) and X1's measurement is [x1-review.md](x1-review.md). The code is
`chemsuite/chem/torsions/gfn2.py`, `chemsuite/chem/torsions/walk.py` and the `torsion` subcommand
of `scripts/review/qm_bench.py`; the CSVs behind every number are in git-ignored `samples/qm/`.

This phase builds and measures **the scan itself and nothing a chemist can click**. The method
choice in the two torsion panes is X4b, and the numbers here are what it is to be built on.

## The two findings that set the design

### 1. xtb's own `$scan` block does nothing, silently

xtb's detailed input has a `$scan` block that says it performs exactly this calculation — a
relaxed scan of a constrained coordinate, a frame per step into `xtbscan.log`. On 6.7.1 it **runs,
reports, and moves nothing**:

    $constrain
      force constant=1.0
      dihedral: 1,2,3,4,180.0
    $scan
      1: 180.0,540.0,36
    $end

against butane finished in **0.28 s**, wrote **36 frames** to `xtbscan.log`, and every frame is the
geometry it started from at the energy it started at (`-13.665127573238` Eh, thirty-six times).
`xtbopt.xyz` comes back at −180°, the dihedral it began at. The per-step output shows what
happened: `bias energy` climbs step by step, from 0.000 to 0.060 Eh, while `unbiased energy` never
leaves `-13.66512757` — the constraint's target is being moved and the geometry is not following
it. **Exit code 0. No warning.** The same with the range written `-180,180` and `180,120`, and with
7 steps instead of 36.

A caller that trusted it would hand a chemist a dead-flat profile and call it a measurement. It is
not used, and `gfn2.py`'s docstring says why so that it is not reintroduced. **chemsuite walks the
circle itself**, one constrained `run.optimize` per angle, which is also what makes the walk's
shape ours to choose.

A single constrained optimization — the thing the scan is actually built on — works. Butane asked
to hold 60° and 90° from an anti start came back at 60.1° and 89.7°.

### 2. The dihedral constraint is a bias, so every point is checked

xtb's `$constrain` is a harmonic penalty, not an exact restraint: the optimizer can settle short of
the angle it was asked for and report the energy of wherever it stopped. On a drug-sized
LigBoundConf ligand, walking four angles:

| Force constant | Worst drift from the angle asked for | Cost |
|---|---|---|
| 0.5 (xtb's own default) | **2.5°** | 1.0 s a point |
| 2.0 | **0.6°** | 1.0 s a point |

**2.0 Eh/rad² is what `gfn2.FORCE_CONSTANT` holds**: it costs nothing and gives four times the
grip. The check itself stays regardless — `gfn2.TOLERANCE`, 5°, past which the scan **refuses by
name** rather than reporting an energy at an angle it does not belong to. That is the same decision
`run._check` makes about a constraint list xtb would not read, and `tests/chem/torsions/
test_gfn2.py` holds it against a stand-in that settles every point back at the start.

While measuring this, the `userdata_` refusal X0 built for atom lists was confirmed to cover
dihedrals: a `dihedral:` line of the wrong length answers `-1- userdata_constr: not enough
arguments to constrain a dihedral` and one naming an atom the molecule has not got answers
`userdata_constr: Atomic index is out of bounds for dihedral constraint`, each with
`-2- userdata_rdblock: handler could not process input` beside it, and each followed by an
unconstrained optimization and exit code 0. `_check` now repeats both lines, because the one that
says what is wrong is not the first of them.

## The gates

Measured over LigBoundConf 2.0's raw poses, **30 ligands, one randomly chosen rotatable bond
each** (seed 20261224), scanned on the quadruple the torsion library reads its score from, at 36
points, one start, both ways, `normal`, gas phase, one thread. 25 to 76 atoms, 37 at the median.
Two hours and seven minutes in all; the numbers are `samples/qm/torsion-36-normal.csv`, written by

    python scripts/review/qm_bench.py torsion samples/qm/ligboundconf/ligboundconf_2_raw.sdf \
        samples/qm --limit 30 --points 36 --names samples/qm/ligboundconf/SMILES.csv

| # | Gate | Result |
|---|---|---|
| 1 | Every point is held within tolerance of the angle asked for | **Held.** Worst drift of any point of any scan **0.81°**, 0.29° at the median, **none past 1°** against a 5° tolerance |
| 2 | Seconds a bond, against MMFF94's | **24 s at the median**, 121 s at the ninetieth, **222 s at the worst**; MMFF94 1.2 s / 8.6 s / 10.0 s. About **19 times** MMFF94's cost. 25 of 30 bonds finished inside a minute |
| 3 | GFN2 against MMFF94 on the same bond | **They disagree, which is the reason to offer both.** The profiles sit **3.8 kcal/mol apart** at the median and 13.6 at the worst, read each above its own lowest point; barriers correlate at only **0.57** (0.59 by rank); and GFN2 puts the lowest point **more than 30° from MMFF94's on 14 of the 30 bonds** |
| 4 | What a cheaper walk costs the profile | **Both ways is not optional**; the rest is. Half the points (18): 0.31 median, **2.6 worst**. A third (12): 0.55, 3.6. **One way only: 0.30 median but 8.9 worst.** A **second start**: 0.02 median, but **5.1 on the worst of 4 bonds in 30** |
| 5 | The same scan twice gives the same profile | **Bit-identical on all 30**, 0.00 kcal/mol apart everywhere |
| 6 | What cannot be answered honestly refuses rather than reports | **0 of 30 refused** — no drift past tolerance, no constraint xtb would not read, no failure to converge, on real drug-sized ligands. The refusals themselves are held by `tests/chem/torsions/test_gfn2.py` against a stand-in, since nothing in the set triggers them |

**What gate 4 settles about the walk's shape.** `POINTS = 36` and `both_ways = True` stay: one
sweep is cheap at the median and wrong by 8.9 kcal/mol where it is wrong, which is exactly the
step this project's MMFF94 scan was given two sweeps to avoid. `STARTS = (0.0,)` also stays, but
not for nothing: a second start doubles the cost and lowers the profile by 0.02 kcal/mol at the
median, so it is not worth paying everywhere — and on **4 bonds in 30** it found between 1 and
5.1 kcal/mol that one start missed. A GFN2 profile is therefore an **upper bound** on a few
bonds in ten, as MMFF94's two starts make its own one less often. This is a known limit, not a
defect; raising it means doubling a scan that already costs 24 s.

One MMFF94 barrier hit `CEILING`, 20.0 kcal/mol, so that column is censored at the top and the
0.57 correlation is read on a scale MMFF94 cannot exceed. It is a disagreement either way.

**What gate 2 settles about X4b.** A median of 24 s and a worst of nearly four minutes is why the
pane runs this as a named, cancellable job rather than quietly off the window's thread as MMFF94's
second is. It is also why GFN2 is asked for one bond at a time rather than set as the pane's
method.

## What X4a owes

- **X4b**: the method choice in the viewer's ligand torsions pane and the table Browser's.
  Decided with the user on 2026-12-24 — MMFF94 the default and automatic, GFN2 picked
  deliberately and scanned on demand — and on 2026-12-25, once gate 2's cost was in hand: a
  **flat "Scan with GFN2" button per picked bond**, through the `_offer` helper the Browser's
  pane already uses, rather than a remembered method setting; and the scan **runs as a named,
  cancellable job**, with the MMFF94 curve left on the plot until the GFN2 one arrives, and
  **both curves drawn** once it has — GFN2 solid, the force field's faint and dashed — because
  gate 3's disagreement is what the minute was spent on. **Built on 2026-12-25.**
- The PC's half, as every phase of this layer owes: the same bonds, the same numbers, on the
  other machine.
