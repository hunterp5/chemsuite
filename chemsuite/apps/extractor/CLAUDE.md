# extractor — rules for Claude

A program of its own (`chemsuite-extractor`, `.csxt` documents) that reads journal articles (PDF)
and US patents (the USPTO's own zip) and gets the structures and their data out. The rules for the
whole suite are in the root `CLAUDE.md`; the plan and its milestones are `docs/EXTRACTOR_PLAN.md`,
and the measurements behind it `docs/extractor/`.

## Structure

- Lowest first: `pages` (the files read), `workspace` (the document and its file), `ui`, `commands`.
  Only `ui`, `commands` and `main` use Qt. The order is `EXTRACTOR_LAYERS` in
  `tests/test_import_boundaries.py`; `recognize`, `tables` and `compounds` go between `pages` and
  `workspace` when they are built.
- `ui` knows no command: `commands/host.py` hands it a dictionary of them.
- The document holds the article or patent itself, so it reopens anywhere as it was saved.

## Never

- **Never trust a file:** what one is is read from its bytes, sizes are checked before unpacking, and
  no path inside a zip is ever written to.
- **Never accept a structure automatically**, whatever a recognizer's confidence: it separates right
  from wrong too little.
- **Never treat the USPTO's MOL or CDX files as the truth:** some are wrong without a sign of it.
- **Never put torch or TensorFlow in the app**, nor PyMuPDF or Ultralytics (AGPL), nor MolParser's or
  MolDetv2's weights (non-commercial).
- **Port MolScribe's decoding as it is:** every token gets the position encoding of the first
  (`docs/extractor/m0-review.md`).
