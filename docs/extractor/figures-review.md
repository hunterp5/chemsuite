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

## The benchmark's own fault, fixed after

PMC13488092 came out of the work above at 74%, not 100%, and twelve of its thirteen remaining
records failed on one heading: Table 2 prints `MDCK PappA-B (×10⁻⁶cm/s)/Efflux ratio` with no space
before the unit while Table 1 prints one, and `heading()` made `10 6cm ...` of the first and
`10 cm ...` of the second. Extractor read both correctly; the benchmark counted twelve records wrong
over a space. It was fixed on its own, after this milestone was committed, so that the numbers above
are the figure join's and nothing else's.

`heading()` now counts letters and digits apart, so a unit printed against its power reads as one
printed with a space, and it no longer drops a token for being short — the digit is often the whole
of the difference between two columns (SIK1, SIK2, SIK3), and dropping it merged all three.

Keeping short tokens cost PMC12169455 three records at first, its `IC50 PDE5 (μM)c` carrying a
footnote letter as a token of its own that the length rule had been quietly dropping. `_variants`
now takes a footnote letter off in either way it is printed — stuck to the last word, or standing
alone after a bracket — and `as_known` leaves a heading alone where taking the letter off would make
it two of the answers' headings at once.

With that, on the development set:

| | the figure join | and the heading fix |
|---|---|---|
| recall | 136/293 (46%) | **149/293 (51%)** |
| precision | 136/238 (57%) | **149/238 (63%)** |
| silent errors | 14/238 (6%) | 14/238 (6%) |
| values found | 358/579 (62%) | 395/592 (67%) |

PMC13488092 ends at **100% recall, 100% precision, 205/205 values and no silent errors**. The
silent errors are 14 throughout — the same fourteen as before any of this work.

The count of values rose from 579 to 592 because the old normalization had been merging headings
that are not the same, in PMC13181495 (112 → 124) and PMC13488376 (28 → 29), so the two value
columns are not measured against the same denominator.

What is left on PMC13488092 is one true error: compound 3's stereochemistry, which predates this
work and is still silent.
