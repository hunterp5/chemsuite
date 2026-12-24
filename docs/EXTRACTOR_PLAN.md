# extractor: the first version

## Context

Chemists copy structures and data out of papers and patents by hand. extractor, chemsuite's third
application, opens a journal article or US patent, finds and reads every structure, links it to its
compound number and data, lets the user check it against the source, and saves or exports the result.

The bake-off (`docs/extractor/bench.md`) shapes the design:

- MolScribe reads best: 81% on ACS journal drawings, 96% on patents, ignoring stereo. Its confidence
  does not separate right from wrong, so **review is the core of the app**.
- DECIMER Segmentation missed no drawing on the two pages checked.
- Marked attachment points are read as real carbons (15 of 15 in the sample), silently.
- USPTO MOL/CDX files can be silently wrong, so they are cross-checked, never trusted alone.
- SAR tables are often artwork with no text, so they need OCR.

**Decided with the user:** the name is extractor (first called litextractor); it opens PDFs and a patent's own USPTO zip (no
fetching by number yet); models are downloaded on first use.

## M0. Tests that decide the design (no app code)

Extend `scripts/review/ocsr_bench.py`; results go in `docs/extractor/m0-review.md`. **Stop and
report to the user after M0.** Thresholds are set now, before measuring.

| Gate | Pass | If it fails |
|---|---|---|
| MolScribe in ONNX Runtime | same SMILES as torch on >= 99.5% of the 631 graded images; no more than 1.5x the time | a worker in its own interpreter (`core/jobs/lines.LineWorker`, as OpenMM) |
| Detector in ONNX Runtime | on the 8 articles, >= 99% of torch/TF boxes matched at IoU 0.9; its weights' license (Zenodo 10663579) confirmed | same worker, or stop if the license does not allow it |
| Attachment points | recall >= 95%, false flags <= 2%, on documents not used to build it | flag every fragment in a table for review |
| OCR of artwork tables (RapidOCR) | >= 98% of numeric cells exact on 5 hand-transcribed tables | table cells start as unverified, page crop beside them |

Attachment points: look at the pixels around each terminal atom, whose position MolScribe reports,
for a wavy or dashed line crossing the bond; use the PDF's own line paths where the drawing is
vector. Label the journal crops and patent fragments by hand, split by document.

Also measured: installed size of `onnxruntime`, `pypdfium2`, `rapidocr` (brings OpenCV) against the
550 MB budget, and peak memory on this 8 GB Mac.

## M1. The empty application, and what becomes shared

**Built 2026-12-23**, with two changes. The sketcher moves with M3, when extractor first uses it:
code is shared only once two applications do. Of the layers, only those with code in them exist so
far (`pages`, `workspace`, `ui`, `commands`). Also shared: `ui/widgets/status_strip.py`,
`ui/widgets/file_stack.py` (dropped files) and `core/held_file.py` (the lock on an open file).

- **App:** `chemsuite/apps/extractor/` with `main.py`, `CLAUDE.md`; command
  `chemsuite-extractor`; documents `.csxt`; manifest in `core/suite.py`; entries in
  `pyproject.toml`; its own `JobRunner`, status bar and Log; `tests/apps/extractor`.
- **Layers** (added to `tests/test_import_boundaries.py`), lowest first:
  `pages` (PDF and USPTO zip) → `recognize` (models, attachment check) → `tables` → `compounds`
  (labels, linking, R-groups) → `workspace` (session, `.csxt`) → `ui` → `commands`.
  Only `ui`, `commands` and `main` use Qt.
- **Moves to shared code** with `scripts/move_modules.py`, since a second application needs them:
  - `apps/table/sketcher` → `ui/sketcher`, a new top layer in `UI_LAYERS`. Its four ties to the
    table (`depict`, `structure_input`, `structure_clipboard`, `drawn_query_text`) move to `chem` or
    `ui`, or are passed in by the caller.
  - The general part of `apps/viewer/ui/program.py` (`Program`, `ProgramWindow`) → `ui/widgets`.
- The tests that assume two applications (`test_an_application_never_loads_another`,
  `test_an_applications_tests_leave_the_other_alone`, `scripts/select_tests.py`) cover three.

## M2. Read a document

**Built 2026-12-23**: `docs/extractor/m2-review.md`. Three changes. Text with its positions, line
paths and the patent's XML text move to M4, where they are first used. A patent's drawings are
split by their ChemDraw files, which are also the second opinion; the MOL files are not used. The
window lists what was found; M3 replaces the list. The weights were published the same day
(release `extractor-weights-1`).

- `pages`: render pages, text with positions and line paths through **pypdfium2** (never PyMuPDF:
  AGPL). The USPTO zip gives XML text, pictures, MOL and CDX (read by `chem/sketch/cdx.py`). Both
  are untrusted input: size and page limits, no path from a zip is ever written to.
- `recognize`: detect, crop, read, check attachment points. MolScribe's graph-to-molecule step is
  ported with its MIT license beside it. Weights are on a GitHub release of chemsuite, with license
  and NOTICE, fetched by `core/download.py`, pinned by SHA-256, or installed from a folder.
- Runs as one job per document that keeps finished pages on cancel.
- **Publishing the weights release needs the user's go-ahead at that point.**

## M3. Review

**Built 2026-12-23**: `docs/extractor/m3-review.md`. What was added to the plan: a flag for several
molecules in one picture, and the drawing, not the reading's text, is the structure from here on. The
sketcher's `reaction_text.py` stayed with the table, which alone uses it.

One window: pages on the left with a box on each structure; the list of compounds; and the selected
one as source crop beside the editable structure (the shared sketcher).

- Each structure is **Unreviewed**, **Accepted** or **Rejected**. Nothing is accepted automatically.
- Flags, worst first: attachment point, disagrees with the USPTO file (both shown, pick one), does
  not sanitize, low confidence. Junk (logos, 3D pictures) is suggested for rejection.
- Keyboard: next, accept, reject, edit. Every change is undoable (`core/history.py`).
- `.csxt` uses `core/container.py` and holds the source file, so it reopens exactly as saved.

## M4. Compound numbers and data

**Built 2026-12-23**: `docs/extractor/m4-review.md`. What was changed: `tables` is under `recognize`,
whose job fills it; molecules in a patent's schemes are named by what is printed under them; a table
of one compound's properties is left out; values read with low confidence are marked.

- `tables`: use the PDF's text where there is some, OCR where the table is artwork; rows and columns
  come from alignment and rules. USPTO XML tables are read directly.
- `compounds`: link a structure to its label by row, or by the nearest label under the drawing; in
  patent XML, by the heading and example around it. Every value keeps its page and box, so clicking
  it shows the source. Qualifiers (`>`, `<`, `±`) and units are kept as written.
- Links are suggestions: the user can relink, and unlinked structures are listed.

## M5. R-groups

**Built 2026-12-23**: `docs/extractor/m5-review.md`. What was added to the plan: text substituents have
a reader of their own (the abbreviations' table is one part of it); a table may have several scaffolds;
the joined compounds have a review of their own, which their scaffold and parts limit but do not give;
and rows that come out as the same structure are flagged.

Join a scaffold with its table's R, X and fragment columns into full molecules, using the checked
attachment points; text substituents (Me, CF3, Ph) through `chem/sketch/abbrev.py`. A joined compound
is accepted only when its scaffold and fragments are. Anything ambiguous stays unjoined, with the
reason. Test table: Table 2 of PMC13181495 (one scaffold, 12 compounds).

## M6. Export

**Built 2026-12-24**: `docs/extractor/m6-review.md`. What differs from the plan: the choice is Accepted
or Not Rejected, since `RowsChoice` is for a table's rows; and a heading that two tables share stays
two columns.

- **SDF, CSV and Excel**, accepted compounds by default (`RowsChoice`), with label, data, document,
  page and review state.
- **Open in Table** writes an SDF and starts the table on it (`children.start_sibling`; the table
  already opens files named on its command line). No bridge change in this version.
- `docs/USER_GUIDE.md` section, `docs/ROADMAP_EXTRACTOR.md`, and `DECISIONS.md` entries for the
  new dependencies and model licenses.

## Not in this version

Fetching patents by number, adding rows to an open table over the bridge, reactions, Markush claim
enumeration, WO/EP patents as a tested source, and reading vector drawings without a model.

## Working rules

- Each milestone is committed on `dev` once its tests pass, starting with the bake-off's two scripts
  and document; pushed at the end of the work. No CI run without asking.
- New dependencies: `onnxruntime`, `pypdfium2`, `rapidocr`. Never torch or TensorFlow in the app.
- `samples/ocsr` (5.1 GB) stays until M2 passes; then ask before deleting the model environments.

## Verification

- **M0:** the gate table filled in with measured numbers.
- **M1:** quick broad check once (modules moved); start all three programs; draw in the sketcher from
  the table.
- **M2:** app pipeline against the bake-off on the same images: no lower than the scores in
  `bench.md`. Tests use a tiny generated PDF and zip, a fake recognizer and no network.
- **M3–M6:** mirrored tests per package, a save-and-reopen test for `.csxt`, screenshots of the
  window in light and dark.
- **End to end:** PMC13181495 (PDF) and US12821930 (zip): open, review, link, join, export, open in
  the table; compare Table 2's 12 compounds with a hand-made answer.
