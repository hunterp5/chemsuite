# extractor — rules for Claude

A program of its own (`chemsuite-extractor`, `.csxt` documents) that reads journal articles (PDF)
and US patents (the USPTO's own zip) and gets the structures and their data out. The rules for the
whole suite are in the root `CLAUDE.md`; the plan and its milestones are `docs/EXTRACTOR_PLAN.md`,
and the measurements behind it `docs/extractor/`.

## Structure

- Lowest first: `pages` (the files read), `recognize` (the structures in them), `workspace` (the
  document and its file), `ui`, `commands`. Only `ui`, `commands` and `main` use Qt. The order is
  `EXTRACTOR_LAYERS` in `tests/test_import_boundaries.py`; `tables` and `compounds` go between
  `recognize` and `workspace` when they are built.
- `recognize/extract.py` is the whole job. An article: `detect` → `cutout` → `read` → `marks`. A
  patent: `filed` splits each drawing by its ChemDraw file, then `read` → `marks`. The detector is
  let go before the reader is opened: together they need 2.6 GB.
- The networks (`recognize/models.py`) are not in the repository. Tests use the stand-ins in
  `tests/apps/extractor/made.py`; `scripts/review/extractor_check.py` measures the real ones
  against the originals, from `samples/ocsr`. Run it after a change in `recognize`.
- **The structure is its drawing** (`review.drawing_of`), not `Reading.smiles`, which leaves out most
  E/Z: `recognize/redraw.py` makes the drawing from the reading, atoms where the picture has them.
- `workspace/review.py` holds the states and the flags. A review belongs to a place and a box
  (`key_of`), so that searching on does not lose it, and a drawing in one is never edited in place.
  Every change goes through `Document.set_state` or `Document.redraw`: one undo stack, the canvas's
  own undo included.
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
