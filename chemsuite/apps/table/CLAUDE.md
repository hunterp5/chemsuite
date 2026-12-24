# The table — rules for Claude

The data table (`chemsuite`, `.csd` documents). The rules for the whole suite are in the root
`CLAUDE.md`; the layers and what enforces them in `docs/ARCHITECTURE.md`.

## Structure

- **Layers, lowest first** (`TABLE_LAYERS`): the Qt-free packages (`model`, and one per subject);
  `widgets`; `plots` and `browser`; `grid`; `document`; `tools`. `main.py` is above all.
  A dialog that drives the window lives in `document`, not beside the widget it uses.
- **Computation is Qt-free**, in the subject's package (`sar`, `qsar`, `generate`, …). A tool in
  `tools/<name>` is its dialog, its panel and its `Tool` declaration.
- **Tools use the app only through `ToolContext`**, never `.column(`, `slots_of(`, `.mol(` or direct
  table writes. Read with `structure_inputs` and `table.read`; write with `ctx.apply_results`. A
  missing capability becomes a `ToolContext` helper.
- **A tool imports only its own package and `tools/shared`**: move what two tools share there, or,
  without Qt, to the subject's package. Never import another tool's internals.
- **The table never imports the viewer.** Its end of the bridge is `tools/protein`; `companion.py`
  starts the viewer's program. The table keeps only a link to a `.cspx`, never a protein.

## State

- State that lives with the document, not a window, is a document part (`ToolContext.document_part`):
  saved under its own key whether or not the tool's window is open, with a `revision` for "needs
  saving".
- New window state registers as a `Part` in `document/session.py`; a tool's panel is a `ToolPanel` with
  a `tool_id`, `state()` and a `restore`.

## Decided (reasons in `docs/DECISIONS.md`)

- **QSAR** is chemsuite's own engine, fitted with scikit-learn and applied in numpy. A `.csqm` is an
  `.npz` and a JSON manifest; the export refuses to write when numpy and scikit-learn differ by more
  than 1e-9. No neural candidates; QSARtuna is a design reference, never a dependency.
- **The sketcher** (`chemsuite/ui/sketcher`, shared with extractor) is original code; Ketcher
  (Apache-2.0) is a reference for its rules only.
- **Generative design** drives REINVENT's command line in its own interpreter; `generate` never
  imports it.
- **A molecule being matched to a pharmacophore** offers what `perceive.probe` finds, more than a
  hypothesis is built from; `perceive.counts` counts what `probe` offers, never less.
