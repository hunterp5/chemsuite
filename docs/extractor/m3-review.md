# M3: what the review rests on

Measured 2026-12-23 on the recordings of M0 and M2: 565 graded images whose answer RDKit can read,
and 523 cut-outs of the eight articles.

## The flags

| Sign | Flagged | Wrong among them | Of the 65 wrong ones, caught |
|---|--:|--:|--:|
| Not a molecule | 8 | 100% | 8 |
| Several molecules | 17 | 76% | 13 |
| Confidence under 0.8 | 32 | 53% | 17 |
| Confidence under 0.85 | 65 | 38% | 25 |
| Confidence under 0.9 | 267 | 19% | 51 |

- 0.8 is where a flag still means something: under it half are wrong. **It does not find most wrong
  readings**: of those that are not flagged for it, 9% are wrong (48 of 533). So nothing is accepted
  without a look.
- The confidence is that of the original MolScribe, which the app's reader repeats.

## What is perhaps no structure

Low confidence alone does not tell a logo from a molecule: of the 55 cut-outs under 0.6, 24 are
real, most of them small fragments with a wavy line. The rule is: under 0.6, no attachment point,
not from a ChemDraw file, and read as bare carbons, as loose atoms, or with a confidence under
0.01. 31 cut-outs meet it, and by eye 3 of them are real (one with colored highlights, one
with a piece of a caption, and a methyl). It only suggests.

## The drawing

- Each of 1154 recorded readings was drawn as it stands in its picture (3 ms each). 42 cannot be drawn
  from a molecule and are drawn atom by atom, as they were seen.
- Compared with the known answers, on the 503 drawings read right apart from stereochemistry: the
  drawing is right with stereochemistry in 483, the reading's SMILES in 472. The drawing has the E and Z
  that the picture shows; MolScribe's text leaves out some.
- MolScribe turns over a stereocenter beside an abbreviation it writes out, depending on the order of
  its bonds. This is fixed here (3 of the 503).

## Also fixed

ChemDraw files R5 under the nickname `R`, with the number only in the label. The shared ChemDraw
reader now reads the label, so R-group numbers are no longer all R1.
