# extractor: what is left to build

Open work only. An item leaves this file when it ships. What was built and measured is in
[EXTRACTOR_PLAN.md](EXTRACTOR_PLAN.md) and the reviews in [extractor/](extractor/); what is owed by hand,
machine by machine, is in `HANDOFF.md`. The suite-wide work is in [ROADMAP.md](ROADMAP.md).

## Reading better

What costs a person the most corrections, by the measurements in
[m5-review.md](extractor/m5-review.md):

- **Misread scaffolds.** One wrong bond leaves a whole table unjoined, as in PMC12990037's Table 2. (A
  misread R number is put right where only one can be meant.)
- **Wedges that are not read** are missing from every compound of a table, with nothing to show it.
- **Extra or lost atoms at an open end**, now rarer; `recognize/ink.py` flags most that are left.
- **Tables laid out another way.** PMC13266998's Table 2 names its rows "6 (1 μM)" under heads of two
  levels. Its Table 1 has proteins as rows and compounds over groups of columns, and PMC13488376's
  only table lists one compound's properties: neither is read.
- **A patent's compound number at the corner of a drawing** with no heading (17 in US12821930).

## Joining more

- Choose a table's scaffold by hand, for one that stands in a figure or scheme elsewhere.
- Work the isomer a table names in words, (2S,6S), into the structure.
- A drawn group with two open ends, over two columns; a group given with its place on a ring (`4-F` under
  R); a repeated part (n).

## Left out of the first version

From the plan: fetching patents by number, adding rows to an open table over the bridge, reactions,
Markush claim enumeration, WO and EP patents as a tested source, and reading vector drawings without a
model.
