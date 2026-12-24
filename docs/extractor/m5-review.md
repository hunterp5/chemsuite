# M5: scaffolds joined with their R-groups

Built and measured on the Mac, 2026-12-23, on documents in `samples/ocsr`.

## What it does

- **`compounds/substituents.py`** says what a cell's text means: a group on one bond, what stands in a
  ring for an X, or a chain that closes a ring. A text it is not sure of means nothing.
- **`compounds/join.py`** finds the scaffold whose open positions are the ones a row fills in, and puts
  the row's groups there. Handedness is kept on both sides of a new bond. What is not clear is not
  joined, with the reason.
- **`workspace/assembly.py`** gives each joined compound its state and what to look at. It is made anew
  from the drawings and the corrected cells, so a correction reaches every compound made of it.
- **The window** has a second tab, Joined.

## Measured

| Document | Rows | Joined | Checked |
|---|---|---|---|
| PMC13181495, Table 2 (X, R and drawn HetAr) | 12 | 12 | by eye against the page: 11 have the right atoms and bonds; 14 has a misread phenyl. See the wedge below |
| PMC13181495, Table 1 (drawn R) | 6 | 5 | not checked against the page; 10 is left out, its open end read as a cyclopropyl |
| US12822925, Table 2 (drawn Z) | 9 | 9 | listed, not compared with the drawings one by one |
| US12822929, five tables (text, R¹ to R⁷ and V) | 58 | 57 | II.01, II.02 and II.05 against the names in the patent's text; the last, `(Z)-hex-3-en-1-yl`, is left out |
| PMC12833870, Table 1 (text) | 10 | 6 | against the page: all 6 right; the other 4 are rings drawn over both columns |
| PMC12833870, Table 2 (drawn R1 and R2) | 24 | 12 | against the page: 9 right, 3 with a carbon too many (23, 32, 34), all 3 flagged |
| PMC12833870, Table 3 (drawn R1 and R2) | 14 | 0 | the scaffold's R1 was read as R7 |
| PMC12990037, Table 1 (text and drawn R3) | 27 | 20 | against the page: 18 right, 2 wrong and **not flagged**: 23 lost its NMe2, 24 has two carbons too many |
| PMC12990037, Table 2 (drawn R3, R4) | 28 | 0 | the scaffold's double bond was read on R4 instead of Z |

The last five rows are documents it was not designed on. There, 38 of 103 rows are joined and 33 of
those are right. Two misread scaffolds account for 42 of the 65 left out: each is one correction by
hand, but the rows were not joined again after one to see how many come right. PMC12169455,
PMC13266998, PMC13488092, PMC13488376 and PMC13492295 have no joined compounds; of the last four only
the pages with a table's caption were read. PMC13266998 and PMC13488376 gave no table at all, which
was not looked into.

Joining 58 rows takes 0.04 s, and nothing when nothing changed.

## Found on the way

- **An X written twice.** The reader gave the X of Table 2's scaffold two times at one place, each with
  part of its bonds, so none of the 12 could be joined. An R-group written twice is now one
  (`marks.without_doubles`). Doing the same for every atom made 12 of the bake-off's readings worse
  and 1 better, so it is not done.
- **MolScribe's formula reader is not safe here.** It reads `SO2NHMe` as S, NO2 and Me, with the right
  count of atoms. Texts are read by chemsuite's own rules instead.
- **Two isomers can come out as one structure.** 24 and 25 of Table 2 differ only in `(2S,6S)` and
  `(2R,6R)` under their drawings, and the second stands too low for its row. Rows of a table with the
  same structure are flagged, as is an isomer named in words.

- **A wavy line read as a carbon.** `*CCCO` for a drawn `*CCO`, with 0.76 to 0.85 confidence. The bond to
  such a carbon often crosses white paper, so the middle of the bonds at an open end is compared with
  the ink (`recognize/ink.py`). Of 164 drawn parts, 160 stay within 0.125 bond lengths of ink; the
  other 4 are at 0.236 or more. Three are known to be wrong; the fourth, in PMC12169455, was not
  compared. Two parts known to have a carbon too many lie along the line and are not caught.
- **A table printed as two halves** side by side has its scaffold over the first only. The second, with
  the same title and columns, now takes it.
- **Lettering read as atoms** can be a tangle RDKit cannot write, and a larger one crashes it. It
  stopped the whole search of PMC12833870. Such a reading is now no molecule.

## Better since (2026-12-24)

Of the same 103 rows, 58 are joined, from 38. The new ones were compared with the page as they came,
not in a second count against hand-typed structures.

- **A wavy line read as a bond along itself** (`marks._line`): two carbons with the mark halfway and the
  molecule square to them. This was the carbon too many of 24 in PMC12990037 and of 32 and 34 in
  PMC12833870.
- **A wavy line read as a molecule of its own** beside the drawing now opens the drawing at the nearest
  atom, instead of becoming the open end itself.
- **A short rule between two cells**, as long as the drawings it touches, joined them into one
  (`cutout._parted`). It changes 7 cutouts on 47 pages, all in PMC12833870, all rightly.
- **An R number that was misread** (R7 for R1, the whole of PMC12833870's Table 3): when one numbered R of
  the only scaffold has no column and one R column has no position, they are taken for each other, with
  a note to check it.
- PMC12990037's Table 2 scaffold has a double bond read on R4 instead of Z. Corrected by hand, 12 of its
  rows join.

## Known limits

- **A joined compound can be wrong without a flag**, as 23 of PMC12990037 is. Each drawn part has
  to be compared with its picture, which is why a compound cannot be accepted before its parts are.

- **A wedge that is not read is lost for every compound.** The one to R in Table 2's scaffold was read
  as a plain bond, with nothing to show for it. It has to be drawn in by hand.
- An isomer named in words is shown, not worked into the structure.
- The scaffold has to stand over its table. One in a figure or scheme elsewhere is not found, and
  cannot be chosen by hand.
- A group whose place on a ring is given in the text alone (`4-F` under R), a repeated part (n), and a
  drawn group with two open ends are not joined.
- Names of groups beyond the common ones are not understood; the cell can be corrected to a formula.
