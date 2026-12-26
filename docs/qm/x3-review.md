# X3: an ensemble ranked by GFN2, measured

Measured on the Mac on 2026-12-26 with **xtb 6.7.1**, GFN2-xTB, gas phase, one thread a calculation.
The plan is [QM_PLAN.md](../QM_PLAN.md). The code is `chemsuite/chem/qm/ensemble.py` and
`chemsuite/apps/table/tools/strain/rank_dialog.py`, and the measurement is

    python scripts/review/qm_table_bench.py rank \
        samples/qm/ligboundconf/ligboundconf_2_raw.sdf samples/qm

on 30 LigBoundConf 2.0 ligands drawn at random (seed 20261224), each given the ensemble Generate
Conformers makes by default: CONFORGE, up to 50 conformers, no energy window. **Every** conformer was
relaxed, 1,150 in all, and the dialog's 10 kcal/mol window was applied to the result, so one run says
both what the ranking does and what the window costs it. The rows are in `samples/qm/rank.csv`.

## What was found

| Question | Answer |
|---|---|
| Does GFN2 put another conformer first? | **Yes, on 22 of 29** (inside the window), a different minimum on 21 |
| How much does the generator's first choice cost? | **1.1 kcal/mol** at the median, more than 1 on 16 of 29, more than 3 on 9, 11.1 at the worst |
| Do the two orders agree? | Hardly: Spearman **0.14** at the median, from −0.60 to 0.87 |
| Does the 10 kcal/mol window keep the best conformer? | **Not reliably.** It loses it on **12 of 29**, by more than 0.5 kcal/mol on 8, by 4.95 at the worst |
| Global strain of the crystal poses | 12.7 kcal/mol at the median, where local strain is 8.3 |
| Is global strain local plus the gap? | Yes, against the difference taken directly. One pose relaxed *below* its whole ensemble (below) |
| Ligands with nothing ranked | 1 of 30: a zwitterionic amino acid whose every conformer reacts in the gas phase |

**So the tool earns its cost**: on most ligands the first conformer is the wrong one by GFN2, and on
half of them by more than 1 kcal/mol.

## The window filters on clashes

This is the finding that needs a decision. **CONFORGE does not relax the conformers it writes**, so the
force-field ΔE they carry is mostly atoms that sit too close: the largest in these 30 ensembles is
**186,159 kcal/mol**. GFN2 relaxes such a contact away in a few steps, and what is left is often the
best conformer of all.

| Window (kcal/mol) | Keeps GFN2's best conformer |
|---|---|
| 5 | 9 of 29 |
| **10, the default** | **15 of 29** |
| 20 | 19 of 29 |
| 50 | 23 of 29 |
| 100 | 25 of 29 |

A wider window is not the answer: 100 still loses four, and relaxes nearly everything. (15 kept here
and 12 lost above do not add up to 29 because on two ligands another conformer inside the window
reaches the same energy.)

It also qualifies the headline. "Another conformer first" compares GFN2 with the order the *column
arrives in*, which is what a chemist has, and not with MMFF94 at its best: MMFF94 was never given a
relaxed geometry to score.

**What a relaxation first does to the window.** After an MMFF94s clean-up, which costs milliseconds, the
same ensembles span 0 to 62 kcal/mol instead of up to 186,159, and more of most ensembles falls inside
10. Whether the cleaned ΔE also *keeps GFN2's best* is **not measured**: it needs the ranking run again
from the cleaned geometries.

## Refusals

61 of 1,150 conformers were refused, 38 of them on SSI, a zwitterion that reacts in the gas phase. On the
one other ligand looked at (WA2), all four refusals were clashed conformers that swapped or lost bonds
as they relaxed, and all four were the last in MMFF94's order. `chem/qm/intact.py` is what caught them;
each had an energy xtb reported as converged.

## Global strain was understated, and is fixed

`global_strain` took the gap between the pose's own minimum and the ensemble's as it came, on the
grounds that a pose cannot relax below the ensemble's best. It can: an ensemble is a sample.
ligand-1609 relaxed 1.06 kcal/mol below all 50 of its conformers and read a global strain of 4.5 under
a local one of 5.6. The gap now counts for nothing when it is negative, since that minimum is then the
best one known. `rank.csv` was written before the fix; this one row is all it changes.

## The time, not settled

The run took a median 3.7 s a conformer, six at once with other programs running, and an attempt at a
clean timing found the machine busier still. X0's 1.6 s is for a whole strain from a crystal pose,
which starts much nearer a minimum than a conformer that has never been relaxed. **Owed: a timing on an
idle machine.** Until then the user guide says "a few seconds".

## The dialog, driven with the real xtb

In an offscreen window, on four small molecules: the button gave the real count (12 conformers), the
ranked column and Global Strain were written, the document was saved and reopened with the order and
every energy the same, and a cancel stopped in 0.2 s and kept the finished row. The Browser's Energy
column shows GFN2's total energies, as it should (the user, 2026-12-26), and any column of that list can
now be hidden from its header.
