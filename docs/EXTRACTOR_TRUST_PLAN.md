# extractor: results that can be trusted

**Proposed 2026-12-24 and saved for later: not approved, nothing of it built.** T0 comes first. The second plan for extractor, after
[EXTRACTOR_PLAN.md](EXTRACTOR_PLAN.md) (M0 to M6, built).

## Context

The aim (set by the user, 2026-12-24): the best open-source literature extractor there is, as good as
paid software on the documents it is given. Reaxys and SciFinder sell curated data; that is not the
comparison.

What stands in the way is less what extractor cannot do than what it gets wrong without a sign. On the
two articles whose joined compounds were counted, 58 of 103 rows are joined and at least one is known
to be wrong. All eight test articles are from one publisher (ACS), and rules were tuned on several of
them, so nothing says yet how extractor does on an article it has never seen.

Three milestones: measure (T0), catch errors (T1), make the rest quick to repair (T2).

## T0. The benchmark

**What is scored is a record**: compound number, structure, and each value with its heading, qualifier
and unit. A record is right only if all of it is.

- **Recall:** the share of the document's records that come out right.
- **Precision:** the share of the records that come out that are right.
- **Silent errors:** the share that are wrong and carry no flag. This is the number to drive down.
- Structures are scored without stereochemistry and with it, separately.
- All of it before any review by a person, for articles and patents separately.

**Documents**

- **Development set:** the 8 articles in `samples/ocsr` and 2 patents (US12821930 and one other). Rules
  may be tuned on these.
- **Held-out set:** 10 articles and 2 patents, new. CC BY only, at least four publishers besides ACS, at
  most two articles from each. They are picked by a written rule before anyone looks inside, and
  scored only at the end of a milestone. A document that a rule is tuned on moves to the development set.
- More are added in later rounds, toward 50.

**The answers**

- Typed from the page, never corrected from extractor's own output, which would hide its errors.
- Each structure is checked a second way where the document allows it: the printed mass or formula, the
  patent's ChemDraw file, or the compound's name. What disagrees goes to the user to settle.
- **Claude types them and the user checks a sample** of 30 records drawn at random. If more than one
  is wrong, all are checked.
- Kept in `docs/extractor/benchmark/`: one CSV for each document, with its DOI and license. The PDFs are not
  committed; a script fetches them by their number.

**The script** is `scripts/review/extractor_score.py`. It saves what the networks read, so that scoring a
changed rule takes about a minute for the whole set.

**Stop and report to the user after T0.** The numbers may change the order of what follows.

## T1. The printed mass as a second opinion

Experimental sections print a mass for most compounds made. It does not depend on the drawing, so it
catches what the reader is sure of and wrong about.

**Tried 2026-12-24** with a throwaway script, on results already extracted:

| Document | Masses printed | Compared with a structure | Agree | Differ |
|---|---|---|---|---|
| PMC12833870 | 42 | 27 | 26 | 1 |
| US12821930 | 103 | 99 | 89 | 10 |

- The one in PMC12833870 is a true error: 23's hydroxyethyl was read as hydroxypropyl, 14 too heavy.
- The patent's ten are probably mostly not misreadings, since 209 of its 215 molecules match its own
  ChemDraw files. Two (1d, 1e) fit a ketal that loses methanol in the instrument. Each has
  to be looked at in T1.
- Without the second bromine and chlorine isotopes, 33 of the 99 differed instead of 10.
- **It will not help everywhere.** PMC12990037 prints its compounds' names with no numbers, and
  PMC13181495 has no masses in the article: they are in its supporting information.

How the trial did it: a number beside `m/z` or an ion such as `[M+H]` or `(M + H)`, given to the last
compound number before it and after the mass before that. In an article that is a number in brackets
that ends a heading, `(44).`; in a patent, `Synthesis of Compound 16` or `compound 16`. The largest
piece of the structure is compared, within 0.6, allowing +1.998 for each of up to two Cl or Br.

**What is built**

- `recognize/masses.py`: masses in the text and in a table's MS column, each with its ion, its place on the
  page, and the compound it belongs to. A mass that could belong to two compounds belongs to none.
  They are kept in `Findings`, so the document format goes to version 5.
- `compounds/weight.py`: compares one with a structure. It knows the ions (+H, +Na, −H and so on), Cl and Br
  isotopes, salts, and how exact the printed number is.
- **A new flag** on drawn and joined compounds: **Unlike the printed mass**, with the difference. Clicking
  it shows where the mass is printed.
- **Agreement is shown but accepts nothing.** Isomers have the same mass, so a methyl on the wrong carbon
  passes.
- The export gets the printed mass as a column.

**Gates**, on the held-out set

| Gate | Pass |
|---|---|
| Masses given to the right compound | at least 98% of those given to any |
| Right structures flagged | at most 5% |
| Silent errors | fewer than at T0; the number is reported whatever it is |

## T2. Repair by hand

What cannot be read should take seconds to put right. Correcting a scaffold already corrects every compound
made of it; what is missing is choosing one, and adding what was not found.

- **Choose a table's scaffold:** pick any structure in the document for a table, or none. Kept in the
  document as a review is, and undoable.
- **Say when a wedge may be missing:** a scaffold with a stereocenter that has no wedge gets a flag that
  names the atom. Today nothing shows it.
- **Add a structure:** draw a box on the page, and what is in it is read as any other drawing.
  It goes after the page's other structures, because tables refer to those by their order.
- **Add a table:** draw a box round one that was not found; its first row is taken as the headings, which can
  be corrected. The hardest of the four, so it comes last, and is dropped if the reader cannot do
  it on 8 of 10 tables that were missed.

**Checked by** a test for each that saves, reopens and undoes; screenshots in light and dark; and
PMC12990037's Table 2, whose scaffold has one wrong bond: corrected once, its rows have to join (12 did
when it was corrected in a script).

## Working rules

- Each milestone is committed on `dev` once its tests pass, with `docs/USER_GUIDE.md` in the same commit, and
  has a review in `docs/extractor/`.
- No new dependency, no new network, no CI run without asking.
- `join.py` (470 lines) and `extract.py` are near what is comfortable: new work goes in files of its own.

## Not in this plan

Everything after it is in [ROADMAP_EXTRACTOR.md](ROADMAP_EXTRACTOR.md), in order.
