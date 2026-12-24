# The extractor benchmark

What extractor reads from a paper, measured against answers typed by hand from the pages. It is
step T0 of `docs/EXTRACTOR_TRUST_PLAN.md`: until it exists, no claim about how much of a document
extractor gets right can be checked.

## What is measured

A **record** is one compound: its number, its structure, and every value printed for it with the
heading that value stands under. A record counts as **right** only if the structure matches and
every value matches; it is **exact** when its stereochemistry matches too.

| column | what it says |
| --- | --- |
| recall | right records / records in the document |
| precision | right records / records extractor exported |
| silent errors | records extractor got wrong **and did not flag** / records exported |
| recall with stereo | exact records / records whose stereochemistry the answers carry |
| silent with stereo | counting wrong stereochemistry as an error |
| structures found | compounds whose structure came out, whatever their values |
| values found | values matched, over every value in the answers |

A record extractor flags (a note in the Review column, or no compound number) is not a silent
error: the chemist is told to look at it. Silent errors are the number that matters for trust.

## The documents

`documents.csv`: one row a document, with its set (`development` or `held-out`), its kind
(`article` or `patent`), the file under `samples/`, its DOI and its license. The files are not in
the repository; `samples/` is local test data.

The development set is read while the rules are being written. The held-out set is read once,
at the end, and tells what the work was worth.

## The answers

`answers/<document>.csv`, one row a value: `compound,smiles,page,table,heading,value`. The
structure sits on the compound's first row; a compound with no values has one row with an empty
heading.

Rules the answers follow:

- **Typed from the pages, never from extractor's output.** A structure is read from its drawing
  (or from the name in the experimental section when the compound is only named), and checked a
  second way wherever the document allows it — against a printed `[M+H]+` mass, or against the
  configuration printed in words.
- **Every numbered compound of the document is an answer**, including scheme intermediates and the
  published compounds a figure shows for comparison.
- **Values are the values of tables.** A number printed under a drawing is not a value: it belongs
  to no column. Where a table is laid out with the compounds across the top and the properties
  down the side, the property is the heading.
- **A structure whose stereochemistry could not be read is written with a leading `~`**: the record
  is then scored flat, and left out of both stereochemistry columns. It never counts for or against
  extractor.
- Where the document contradicts itself, the drawing is typed and the contradiction is written
  down in the review.

## Running it

```
python scripts/review/extractor_score.py read               # run the networks once and keep what they said
python scripts/review/extractor_score.py score --set development [--wrong]
python scripts/review/extractor_score.py check              # slips in the answers themselves
```

The networks' readings are cached in `samples/ocsr/benchmark/networks.sqlite`, keyed by the
picture and by the source of the module that read it, so rescoring after a rule change is quick
and re-reads only what the change touches.
