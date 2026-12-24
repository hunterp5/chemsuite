# extractor: what is left to build

Open work only. An item leaves this file when it ships. What was built and measured is in
[EXTRACTOR_PLAN.md](EXTRACTOR_PLAN.md) and the reviews in [extractor/](extractor/); what is owed by hand,
machine by machine, is in `HANDOFF.md`. The suite-wide work is in [ROADMAP.md](ROADMAP.md).

**The aim** (2026-12-24): the best open-source literature extractor there is, as good as paid software on
the documents it is given.

## In this order

1. **Results that can be trusted:** a benchmark, the printed mass as a check, and repair by hand.
   The plan is [EXTRACTOR_TRUST_PLAN.md](EXTRACTOR_TRUST_PLAN.md), saved for later (2026-12-24).
2. **More of what a paper says:**
   - **Names to structures.** IUPAC names in the experimental section, as a source and as a check. Which
     parser is open: its license and what it needs to run are to be looked at first.
   - **Supporting information** read together with its article, SMILES spreadsheets included.
   - **The assay behind a value:** target, cell line and kind of assay; units made the same, pIC50.
   - **Compounds and values given only in the text.**
3. **Many documents at once:** a folder in, one table out without duplicates, each value linked to its
   place on the page. Adding rows to an open table over the bridge belongs here.
4. **Fetching** patents by number and open-access articles by DOI.
5. **Known or new:** looking compounds up in ChEMBL or PubChem, only when asked, since it sends
   structures out.
6. **Reactions** (schemes with reagents, conditions and yields) and **Markush claims** (enumerating them, or
   whether a compound falls within one). Each is a large project with a plan of its own.

A second recognition model, to compare readings, comes after the mass check has been measured, if silent
errors are still too many. The rest of this file is smaller work, taken up where the benchmark says it
costs the most.

## Reading better

What costs a person the most corrections, by the measurements in
[m5-review.md](extractor/m5-review.md):

- **Misread scaffolds.** One wrong bond leaves a whole table unjoined, as in PMC12990037's Table 2. (A
  misread R number is put right where only one can be meant.)
- **Wedges that are not read** are missing from every compound of a table, with nothing to show it.
- **Extra or lost atoms at an open end**, now rarer; `recognize/ink.py` flags most that are left.
- **Tables laid out another way**, worth 46 values on the development set (2026-12-24).
  PMC13266998's Table 2 names its rows "6 (1 μM)" under heads of two levels (18 values). Its Table 1
  has proteins as rows and compounds over groups of columns, and PMC13488376's only table lists one
  compound's properties (28 values): neither is read.
- **A patent's compound number at the corner of a drawing** with no heading (17 in US12821930).

## Joining more

- Work the isomer a table names in words, (2S,6S), into the structure.
- A drawn group with two open ends, over two columns; a group given with its place on a ring (`4-F` under
  R); a repeated part (n).
- **A figure with more than one scaffold.** A figure whose scaffold and numbered fragments are
  certain is joined (2026-12-24, `compounds/figures.py`); a page carrying two scaffolds over two
  groups is left alone, because pairing them is a guess. PMC12169455's 4c–4g and 5h–5k are the
  case, worth 9 records there and 5 more in PMC13181495, whose fragments are partly unnamed.

## Other sources

WO and EP patents as a tested source, and reading vector drawings without a model.
