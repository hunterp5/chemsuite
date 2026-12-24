# extractor M2: does the application read as the originals do?

Measured 2026-12-23 on the 8 GB M1 Mac with `scripts/review/extractor_check.py`, which runs the
application's own code on the files of the bake-off (`samples/ocsr`, not committed).

| Check | Result |
|---|---|
| Reading, against MolScribe's recorded SMILES | 1283 of 1304 the same (98.4%); of the 21 others 13 are not whole molecules |
| Cut-outs, against DECIMER Segmentation's on 124 pages | 523 for 523; 504 with the same box (overlap 0.9 or more) |
| Attachment points, held-out documents | 169 of 170 found, 3 of 252 false: as in M0 |
| Patents, reading against the ChemDraw file | 157 of 182 structures the same, a sample of ten patents |
| An article of 9 pages in the window (PMC13181495) | 52 structures in 63 s, 1.7 GB at most |

## Reading

- The 1304 are the bake-off's graded images, every cut-out of the eight articles and the patent
  sample.
- 13 of the 21 differences are pictures of proteins and plates, read as nonsense both times, and one
  small fragment. The other 8 are real drawings: a group inside a ring or chain (NMe, SiMe2) gives
  up its hydrogens where the original made a five-valent atom (4), two that the original
  could not turn into a molecule now can be, one was read as `[Pt]` and is now `*`, and one keeps
  its R-group numbers. Otherwise R-group numbers, which the original often loses, are not counted.
- The picture is prepared without OpenCV. Its values differ from the original's by one level in 255
  here and there, enough to turn the nonsense another way.

## Cut-outs

- The original also searches for slanted lines (a Hough transform) to keep the rules of tables out.
  Here, level and upright lines a quarter of the largest drawing long that cross no drawing are left
  out instead. Without that, neighboring drawings in a table were joined into one.
- All 19 boxes that differ were looked at beside the original's. No drawing of a molecule is lost.
  About half are pictures of proteins or plates. In the others a table's rule or a bracket is gone, two
  drawings the original joined are separate, or (one each) an arrow or a caption is kept.

## Attachment points

- Which atom a mark falls on was checked by eye on a sheet of 107 distinct held-out drawings: it is
  the marked end in nearly all. 4 marked drawings are flagged but no end is opened.
- Pieces of a wavy line read as loose carbons beside the mark are dropped.
- Known to be wrong: a dashed line that stands for a cut through a bond (PMC13181495, page 3).

## Patents

- Each drawing comes with the ChemDraw file it was made from. The file is laid over the picture
  (bond length and place are searched for) and each of its molecules is cut out alone. On 96 drawings
  this fitted 95. Where it does not fit, the picture is read whole.
- The file is not the truth, and the check finds it: in one structure the file has a butyl ether where
  the reading has a benzyl ether.
- Three causes of false alarms were removed. A list's punctuation in a label (`Cl,`) made the
  atom unknown, over 400 times in ten patents; the fix is in the shared ChemDraw reader. A wavy end
  is stored as two methyls on wavy bonds. A comma beside a molecule was read as an atom.
- What is left is mostly generic structures: a substituent drawn across a ring's bond, or `(R)n`.
- A patent with hundreds of drawings takes long: about a second a structure, and a second or more a
  drawing to lay the file over it.
