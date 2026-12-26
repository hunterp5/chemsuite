# X2: ligand strain as a table column, measured

Measured on the Mac on 2026-12-26 with **xtb 6.7.1**, GFN2-xTB, gas phase, one thread a calculation.
The plan is [QM_PLAN.md](../QM_PLAN.md); the baseline is [x1-review.md](x1-review.md). The code is
`chemsuite/chem/qm/batch.py` and `chemsuite/apps/table/tools/strain/`, and the measurement is

    python scripts/review/qm_table_bench.py column \
        samples/qm/ligboundconf/ligboundconf_2_raw.sdf samples/qm

on 20 LigBoundConf 2.0 ligands drawn at random (seed 20261224), written to `samples/qm/column.csv`.

## What was measured

| Question | Answer |
|---|---|
| Seconds a row, one at a time | **2.53** on average; X0's 1.6 is a median, and this draw has ligands of 72 and 79 atoms |
| Seconds a row as the column runs, several at once | **1.07**: 21 s for the 20 rows |
| Is the viewer's number the table's? | **Yes**: 0.003 kcal/mol apart at the worst, through each application's own code. The two read the pose from different formats, and a molfile rounds coordinates to four decimals |
| Refused | None of 20 |

## A column that lost its hydrogens

The one thing X2 added that no review had measured. The same 20 ligands were run with the set's
hydrogens and with every hydrogen removed, so that chemsuite placed them.

| Strain with chemsuite's hydrogens against the set's | |
|---|---|
| Median difference | **0.006 kcal/mol** |
| More than 0.5 kcal/mol apart | **4 of 20** |
| Worst | **7.6 kcal/mol** (6MY: 12.1 with the set's, 4.5 with chemsuite's) |

**The number is as good as the hydrogens a crystal structure cannot show.** Most ligands do not
notice. The ones that move most have hydroxyls: 6MY is a sugar with four free ones, each placed 0.7
to 1.2 Å from where the set has it, and it relaxed into a different network of hydrogen bonds. Of the
other three, two are alcohols and one, an ethyl ester, has no polar hydrogen and relaxed to the same
minimum. Neither answer is the true one, since where a hydroxyl points is a guess in the set as well.

So the count of rows given hydrogens stays in the message, and the user guide now says which
molecules to distrust. Trying several hydroxyl directions a row would answer it properly, at several
times the cost, and is not planned.

## The dialog, driven with the real xtb

In an offscreen window, on four small molecules without hydrogens: the column was written, and the
message read "Measured the strain of 4 rows, worst 3.3 kcal/mol; hydrogens added to 4 rows". Not
looked at by a person yet: the optional Moved and Settled columns, a cancel by hand, and the refusal
with xtb's path cleared, which the tests cover against a stand-in.
