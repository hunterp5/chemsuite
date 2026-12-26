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

---

# X4c: the scan in water, and the reaction a gas-phase relaxation hides

Measured on the Mac on 2026-12-25, same machine and same **xtb 6.7.1** as X4a above. The code is
`chemsuite/chem/qm/intact.py`, `chemsuite/chem/torsions/gfn2.py` and the `solvent` subcommand of
`scripts/review/qm_bench.py`. **X4a's six gates are not touched by any of this** and stay frozen.

## The finding: GFN2 reacts a zwitterion in the gas phase, and exits 0

A tight-binding method is given atoms, not bonds. It walks downhill, and where downhill leads
through a reaction it reacts — then writes a converged geometry and a good energy **of another
molecule**. With nothing to screen them, a zwitterion's two charges are what finds that path:
the ammonium's proton crosses to the carboxylate. Five small amino acids, two ETKDG starts each:

| | Relaxations that changed the molecule |
|---|---|
| Gas phase | **9 of 10** |
| ALPB water | **0 of 10** |

Nothing about this is specific to the torsion scan: it is `run.optimize`, so it reaches Ligand
Strain and Rank Conformers too. Phenylalanine's strain came back **26.6 kcal/mol** in the gas
phase against **5.7** in water, and the 26.6 is the energy of a different molecule.

**So every optimization is now read back against the bonds that went in** (`intact.changed`,
called from `run.optimize`), and one that changed them is refused by name — `N0–H8 broke,
O4–H8 formed` — with the gas phase blamed only when it was the gas phase. A bond longer than
**1.3×** the sum of its two covalent radii has broken; an unbonded pair closer than **1.15×**
has formed one. **Metals are not judged**: a sodium beside a carboxylate is a contact, and
nothing says how long a drawn metal bond should be.

### The bounds have room, measured on 9,064 real geometries

LigBoundConf 2.0's raw poses, its published GFN2 minima and its CREST minima, every nonmetal pair
of every record:

| | Closest any real structure comes to the bound |
|---|---|
| Longest bond that is a bond | **1.254×** (refused past 1.3) |
| Nearest pair that is not bonded | **1.246×** (refused under 1.15) |

**One record of 9,064 is flagged**, a C–O at 1.309× in `ligboundconf_2_crest_global_min.sdf`.
The gap between a strained bond and a broken one is wide, and the bounds sit in it.

## What the recheck of X0's gates found

Every X0 and X1 measurement was run again with the check in place (`samples/qm/checked/`), and
gates 2 and 6 again **serially**, since four benchmarks at once inflates every timing.

**No number moved.** Across 200 ligands at `normal`, 200 at `crude` and the 50 of gates 4 and 6,
the largest change in any strain that is still reported is **0.000000 kcal/mol**. The check turns
a number into a refusal; it never moves one.

| Gate | Frozen at | Now | |
|---|---|---|---|
| 1 Accuracy | 0.00 kcal/mol, 0.001 Å, 159 ligands | **0.00, 0.001**, 158 ligands | holds |
| 2 Speed | 1.63 s median; 6.74 s at 60–75 atoms | **1.38 s**; **5.66 s** | holds |
| 3 Refusal | 6 of 6 | **5 of 5 run, plus the new one** | holds |
| 4 Repeatability | 0.0 kcal/mol, 50 of 50 identical | **0.0, 48 of 48** | holds |
| 5 Charge and spin | 10 of 10 derived, all ran | **10 of 10 derived, 6 of 10 run** | **its table was reworded** |
| 6 GFN-FF against GFN2 | r = 0.94, 4.52 apart, 20.6× cheaper | **r = 0.96, 4.50 apart, 17.3×** | holds, on 48 |

The ligand counts fall because refusals replace numbers, not because anything failed.

### Every refusal was read, and every one is real

| Refused | Of | What happened |
|---|---|---|
| 9 | 200 at `normal` | 7 zwitterionic amino acids (proton crossed), 1 hypervalent-sulfur record, 1 other |
| 5 | 200 at `crude` | the same, fewer because `crude` stops before the reaction completes |
| 4 | gate 5's ten charged molecules | 3 zwitterions, **and aspirin's carboxylate** |

**Every zwitterion among them relaxes intact in ALPB water**, which is the evidence that the
refusal is the chemistry and not the check. Two are worth naming:

- **Aspirin's carboxylate is not a zwitterion** and is refused anyway: the carboxylate closes on
  the ester carbonyl (`C1–O12 formed`), the anhydride that aspirin's own hydrolysis goes through.
  It does it **in water as well**, so this one is not the gas phase's doing. It is a real
  intramolecular reaction, correctly refused.
- **`1GV_4IWC_A_601`** is refused in both phases for `S7–C9 broke, S7–C10 broke`. Its record
  reads as a hypervalent sulfur cage (`C1=S23=C(...)C2C13`), so the bonds it went in with were
  already not a molecule. Refusing it is right for the wrong reason.

### Gate 5's wording, and nothing else, changed

Gate 5 is about **charge and spin being derived rather than defaulted**, and that still measures
**10 of 10**. What is no longer true is the sentence beside its table — "every one went through
xtb with that charge" — and the `Ran ✓` column, since four of the ten now refuse after the charge
is passed correctly. **The gate holds; its table did not.** Changing a frozen gate's text needs
the user's agreement (`CLAUDE.md`), which was given on 2026-12-25: [x0-review.md](x0-review.md)'s
gate 5 now reads `Relaxed` where it read `Ran`, names the four refusals and why each happens, and
says in the gate's own row that 6 of 10 go on to relax. **The bar and the result are untouched**
— 10 of 10 derived — because the charge is what gate 5 measures.

## The scan in water, measured on the same thirty bonds

The same ligands and the same randomly chosen bonds X4a measured (seed 20261224), each scanned
twice from the same pose — gas phase and ALPB water, 36 points, one start, both ways, `normal`,
one thread. `samples/qm/solvent-36-normal-water.csv`, written by

    python scripts/review/qm_bench.py solvent samples/qm/ligboundconf/ligboundconf_2_raw.sdf \
        samples/qm --limit 30 --jobs 4 --names samples/qm/ligboundconf/SMILES.csv

**One of the thirty refused**, and it is the new check doing its job inside the scan: `0A1_3QTC_A_811`
is a methoxy-phenylalanine, and its settling relaxation in the gas phase moved the ammonium's
proton to the carboxylate. In water it scans intact. The other 29 are neutral — LigBoundConf 2.0 is
the paper's neutral subset — so what follows is the **weakest** case for the solvent, measured on
molecules with no net charge at all.

| | median | p90 | worst |
|---|---|---|---|
| The two profiles apart (kcal/mol) | **0.60** | 3.04 | 3.69 |
| Barrier, gas | 4.56 | 11.46 | 15.93 |
| Barrier, water | 4.32 | 11.39 | 16.00 |
| Worst drift from the angle asked for, gas | 0.29° | 0.63° | 0.81° |
| Worst drift, water | **0.27°** | 0.66° | 0.79° |
| Seconds a bond, gas | 33.2 | 148.6 | 383.1 |
| Seconds a bond, water | 35.8 | 123.8 | 302.0 |

**Water costs nothing worth charging for**: a median **0.99×** the gas-phase time and 1.78× at the
worst — the two scans of a bond ran one after the other under the same load, so the ratio is what
is read and not the seconds, which are four scans deep. ALPB adds a continuum, not atoms.

**Water holds a dihedral exactly as well as gas does** — 0.27° against 0.29° at the median, nothing
past 0.81° against a 5° tolerance. Gate 1 of X4a holds in either solvent.

**And it changes the answer often enough to be worth offering.** Barriers correlate at 0.98 and
move by 0.34 kcal/mol at the median, so the *shape* is mostly the force field's own business — but
the curves sit **more than 1 kcal/mol apart on 12 of 29 bonds**, and water puts the lowest point
**more than 30° from the gas phase's on 6 of 29**. On neutral ligands. Whatever a charged or
folding one does, it does more.

**So gas phase stays the default and water stays one click away.** The disagreement is real but
smaller than GFN2's with MMFF94 (3.8 kcal/mol at the median, X4a gate 3), and a gas-phase curve is
what the MMFF94 curve under it and every other GFN2 number in chemsuite are. What water is *for* is
the molecule where the gas phase is not merely different but wrong: the zwitterion that reacts, the
charge pair that collapses, the hydrogen bond that nothing is there to screen.

## What X4c owes

- **The PC's half**, as every phase of this layer owes: the same gates, the same refusals, and
  the water scan's own numbers on the other machine.
