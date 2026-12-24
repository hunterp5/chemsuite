# M6: export

Built and checked on the Mac, 2026-12-24, on documents in `samples/ocsr`.

## What it does

`workspace/export.py` makes a row of each whole compound, drawn or joined, and writes SD, CSV and Excel
files. **File ▸ Export…** asks which compounds and what kind of file; **Open in Table…** writes an SD
file in the cache folder and starts the table on it. Those files are deleted after a week, when
another is written.

## Checked

- **End to end, PMC13181495:** everything was accepted without correcting anything, saved, reopened,
  exported and read with the table's own loader. Of Table 2's 12 compounds, 11 have the atoms and bonds
  of structures typed by hand from the page. 14 differs: its phenyl was misread (`m5-review.md`).
  Handedness was not compared: the scaffold's wedge to R is not read.
- **Five documents, everything not rejected** (173 rows): every structure in the SD files reads back
  with the SMILES it was exported with. 0.3 s at most for a document.
- **End to end, US12821930** (65 drawings, 215 molecules), found, linked, joined, exported and opened in
  the table; nothing was reviewed by hand. 209 molecules read the same as the patent's own ChemDraw
  files; four of the other six are one generic formula. Of the 33 compounds in its activity table, 32
  come out with their data. Every structure in the SD file (164 rows) reads back the same.
  17 is missed: its number stands at the drawing's upper corner, with no heading before it.

## Found on the way

- **The same heading is not the same measurement.** Three tables of PMC12833870 have R1, R2 and an IC50
  column. Each table's values stay in a column of their own; its halves and "continued" parts share it.
- A patent's drawings and tables are counted separately, so its rows say Drawing 3 or Table 1.
- **Exporting what was not reviewed brings misreadings along**, with the data of the compound whose number
  stands by them: a curve on page 5 of PMC13181495 is read as a tangle of carbons and called 24. The
  Review and Notes columns say so; Accepted is what the dialog starts with.
- A joined compound without all its stereocenters and the same one drawn whole are two structures: both
  are rows, with a note that another has the number.
