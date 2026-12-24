# A figure's scaffold joined to its numbered fragments

Measured on the Mac, 2026-12-24, with `scripts/review/extractor_score.py score --set development`.

## What was wrong

Some articles do not draw each compound whole. They draw one scaffold once, then the fragment that
each numbered compound carries, in a figure beside an ordinary data table. `join.py` looks for a
scaffold only in `table.over` — a drawing inside the table's own area above its head row
(`tables/layout.py`) — so a scaffold drawn in a figure was never found, nothing was joined, and
each fragment was then dropped by `export._whole()` for having an open end. The table's values had
no compound left to belong to.

PMC13488092 was the clearest case: its three tables read perfectly and its structures were found
and named 20–50, yet none of those compounds was exported and none of its 205 values came out.

Across the development set **46 answer compounds were lost this way**: 30 in PMC13488092, 9 in
PMC12169455, 5 in PMC13181495, 2 in PMC13266998. The machinery was otherwise sound — PMC12833870
and PMC12990037 hold 130 fragments between them and lost none, theirs being in R-group table cells.

## What was built

`compounds/figures.py` reads such a figure as a table of one column, so the compounds are put
together by the rules a table's are and none of the joining is written twice. Nothing is kept with
the document; it is worked out afresh from the findings, as a joined compound is, so the document
format did not change.

A page is read only where the pairing is certain: exactly one drawing with no number of its own has
an open position, it has exactly one, two or more numbered drawings have exactly one each, and the
scaffold stands over them all. Anything else is left alone, since the wrong scaffold does not fail
— it builds a whole wrong molecule. Every compound joined this way carries a note saying so, so it
can never count as a silent error while the inference has no measurement behind it.

**The open positions are counted in the reading's SMILES, not its labels.** The first attempt
counted labels, and read no figure at all: the scaffold of PMC13488092 has its open position
printed as an R, so no label of the reading is a `*` though its SMILES has one.

## What it is worth

| | before | after |
|---|---|---|
| recall | 119/293 (41%) | **136/293 (46%)** |
| precision | 119/208 (57%) | 136/238 (57%) |
| silent errors | 14/208 (7%) | **14/238 (6%)** |
| recall with stereo | 116/291 (40%) | **133/291 (46%)** |
| structures found | 140/293 (48%) | **170/293 (58%)** |
| values found | 166/579 (29%) | **358/579 (62%)** |

PMC13488092 alone: recall 40% → **74%**, structures 20/50 → **50/50**, values 0/205 → **192/205**,
silent errors 0.

**The silent errors did not rise**: 14 before and 14 after, over a larger set of exported records.
The other six documents are unchanged to the record, which is what the rule was meant to do — it
fires where the pairing is certain and nowhere else.

## What is left on this document

PMC13488092 is at 74%, not 100%. Twelve of its thirteen remaining records fail on one heading:
Table 2 prints `MDCK PappA-B (×10⁻⁶cm/s)/Efflux ratio` with no space before the unit while Table 1
prints one, and `heading()` makes `10 6cm ...` of the first and `10 cm ...` of the second. Extractor
reads both correctly; the benchmark counts twelve records wrong over a space. That is a fault in the
measuring instrument, like the footnote letter before it, and is fixed on its own so that this
milestone's numbers stay honest. The thirteenth is a true stereochemistry error on compound 3,
which predates this work.
