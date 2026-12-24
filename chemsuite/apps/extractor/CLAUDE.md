# extractor — rules for Claude

A program of its own (`chemsuite-extractor`, `.csxt` documents) that reads journal articles (PDF)
and US patents (the USPTO's own zip) and gets the structures and their data out. The rules for the
whole suite are in the root `CLAUDE.md`; the plan and its milestones are `docs/EXTRACTOR_PLAN.md`,
and the measurements behind it `docs/extractor/`.

## Structure

- Lowest first: `pages` (the files read), `tables` (rows and columns out of text, rules and boxes),
  `recognize` (the structures and the text in pictures, and the whole job), `compounds` (which
  compound a structure is, and its values), `workspace` (the document and its file), `ui`,
  `commands`. Only `ui`, `commands` and `main` use Qt. The order is `EXTRACTOR_LAYERS` in
  `tests/test_import_boundaries.py`.
- `recognize/extract.py` is the whole job. An article: `detect` → `cutout` → `read` → `marks`. A
  patent: `filed` splits each drawing by its ChemDraw file, then `read` → `marks`. The detector is
  let go before the reader is opened: together they need 2.6 GB. Between the two, the text of each
  place is read (`letters` where it is only ink) for its tables and the names by its drawings.
- **A compound's name is a suggestion** (`compounds/links.py`, made anew from the findings);
  `Review.label` is what a person said. A wrong name puts another compound's data on a structure, so
  where it is not clear, leave it out. A value belongs to a cell (`CellKey`), corrections included.
- **A joined compound** (`compounds/join.py`, `workspace/assembly.py`) is made anew from its scaffold,
  parts and cells, never stored or drawn on. Its review (`Settled`) holds only for the SMILES that was
  reviewed. What a text means is `compounds/substituents.py`: a text it is not sure of means nothing.
  Do not read these with `recognize/symbols.smiles_of`, which makes SO2NHMe a nitro group.
- **RDKit crashes on a large enough tangle of bonds**, which lettering is sometimes read as: a reading
  goes through `graph.is_tangle` before RDKit sees it.
- The networks (`recognize/models.py`) are not in the repository. Tests use the stand-ins in
  `tests/apps/extractor/made.py`; `scripts/review/extractor_check.py` measures the real ones
  against the originals, from `samples/ocsr`. Run it after a change in `recognize`.
- **The structure is its drawing** (`review.drawing_of`), not `Reading.smiles`, which leaves out most
  E/Z: `recognize/redraw.py` makes the drawing from the reading, atoms where the picture has them.
- `workspace/review.py` holds the states and the flags. A review belongs to a place and a box
  (`key_of`), so that searching on does not lose it, and a drawing in one is never edited in place.
  Every change goes through `Document.set_state` or `Document.redraw`: one undo stack, the canvas's
  own undo included.
- **What is exported** is `workspace/export.py`: whole compounds only, one row each. Values of two
  tables are never put in one column because their heads are the same; the parts of one table are.
- `ui` knows no command: `commands/host.py` hands it a dictionary of them.
- The document holds the article or patent itself, so it reopens anywhere as it was saved.

## Never

- **Never trust a file:** what one is is read from its bytes, sizes are checked before unpacking, and
  no path inside a zip is ever written to.
- **Never join what is ambiguous**: say why instead.
- **Never accept a structure automatically**, whatever a recognizer's confidence: it separates right
  from wrong too little.
- **Never treat the USPTO's MOL or CDX files as the truth:** some are wrong without a sign of it.
- **Never put torch or TensorFlow in the app**, nor PyMuPDF or Ultralytics (AGPL), nor MolParser's or
  MolDetv2's weights (non-commercial).
- **Port MolScribe's decoding as it is:** every token gets the position encoding of the first
  (`docs/extractor/m0-review.md`).
