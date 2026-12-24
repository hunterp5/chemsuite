# M4: compound numbers and data

Built and measured on the Mac, 2026-12-23, on the 8 articles and 10 patents in `samples/ocsr`.

## What it does

- **Text:** the PDF's own where there is some (`pages/words.py`), else PaddleOCR's two small networks
  (`recognize/letters.py`). Drawings are cleared from the page first, all but a number that stands
  alone within a drawing's box.
- **Tables:** `tables/layout.py` for articles (caption, column of names, rules or halves between rows,
  gaps between columns); `tables/filed_tables.py` for a patent's XML, by the columns' widths.
- **Names:** `recognize/names.py`: under a drawing, or in the headings right before it in a patent.
- **Links:** `compounds/links.py`.

## Measured

| What | Result |
|---|---|
| Cells of 5 hand-copied tables that are artwork (the reader was tuned on these) | 307 of 307 |
| Numbers on 7 other pages, against the PDF's own text | 375 of 375; 58 more were read joined to a neighbor and not compared |
| Table 2 of PMC13181495 | 12 rows of 12, each with its fragment |
| Names on 3 pages of PMC13488376 | 17 of 17 |
| Names on 3 pages of PMC13488092, by eye | 35 of 36, the other left empty (its number stood too far down; it is found since the reach was widened) |
| Names in PMC12169455, listed and not looked at one by one | 24 of 33; it showed two wrong ones (a footnote, a residue of a protein), since fixed |
| Names of molecules in 11 patent schemes, by eye | all that were given are right; in two of them the scheme's own numbers are left out, as they should be |
| Time | about 5 s more for each page of an article |

The names and most tables were checked by eye, not against a list, and no table was counted cell by cell
but the five.

## Known limits

- A table of one compound's properties (PMC13488376, Table 1), and one where a compound has several
  columns (PMC13266998, Table 1), are left out.
- `6 (1 μM)` is not taken for a name, so Table 2 of PMC13266998 is left out.
- O alone in a cell can be read as 0. M5 has to allow for it in a column of substituents.
- An entry over two columns of a patent's table (a ring joining R⁴ and R⁵) is given to both. M5 has to
  see that they are one.
- A ratio under a drawing can be taken for its number (`1` under "trans" in Scheme 1 of PMC13181495).
- In PMC13181495, Figure 3, the 2 within its drawing is not read.
- US12822921 names its compounds within paragraphs (`MP_012a: ...`); only those in its table are
  linked. The products of schemes numbered from 1 again (US12822935) have no name.
