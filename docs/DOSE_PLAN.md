# Dose-response curves: IC50s from concentration–response data

Plan approved 2026-12-10. ROADMAP §7.0j item 2. The phases are E0–E4 ("E" for EC50), kept
apart from Alignment's A, Pharmacophores' H, Prepare's P, Loops' L, MD's D, Minimize's M,
Families' F, Uni-pKa's U, Density's V and Trajectory Analysis' T.

**Status (2026-12-11):** E0 is done and its gates frozen (2026-12-10). **E1 is done**
(`chemsuite/apps/table/doseresponse/`): every gate passes, gate 1 as amended by the user on 2026-12-11
to count only identifiable curves ([dose/e0-review.md](dose/e0-review.md), E1 results).
**E2 is done**: Analyze ▸ Dose-Response ▸ Fit Curves… writes a new compound table
(`ToolContext.open_table` takes `parts=`). **E3 is built**: the Dose-Response Review pane opens
with the results (`open_table`'s `tools=`), and is grayed out without a Points column
(`Tool.needs`, a per-document availability check every tool can use, added 2026-12-11 with the
user's approval). The pane shows the profile-likelihood CI while the table keeps the asymptotic
one (E1, gate 4). **E4 is built**: Plot ▸ Dose-Response (`apps/table/plots/dose.py`). One departure:
with nothing selected it draws the first 12 plotted compounds rather than the current row (the
plot panel does not follow the current row; the review pane shows it). Checking the
sources corrected two things this plan was approved with; both are folded in below:
- **Prism's default IC50 CI is profile likelihood**, not the asymptotic one (GraphPad's guide,
  "Asymmetrical confidence intervals", default since Prism 7). The asymptotic CI on logIC50 is
  drc's `confint` default. E0 measures the coverage and cost of both before one is chosen.
- **Inglese et al. 2006 define classes 1a, 1b, 2a, 2b, 3 and 4** (Table 1), not 1.1–4.
  Their criteria leave gaps (below), which E0 settles before any code is written.

## Context

Chemists leave chemsuite for Prism, Genedata or an Excel add-in to turn concentration–response
data into IC50s. Nothing in the tree fits a sigmoid:
- `apps/table/statistics/columns.fit_curve` offers only polynomial, exponential, log and power fits;
- log axes landed on 2026-12-10, so a log-concentration plot is now possible.

The goal: pick a table of dose-response points, get a new compound table with one row per
compound (IC50, pIC50, Hill slope, top, bottom, 95% CI, R², quality flags), then review each
curve. In review a click leaves a point out, top, bottom or slope can be fixed, and the row
refits, with undo.

## Decisions (asked 2026-12-10)

1. **Input:** long data (one row per point: compound ID, concentration, response, optional
   replicate) **and** wide data (one row per compound, one response column per
   concentration). Wide data is reshaped to long inside the engine.
2. **Output:** a **new compound table** in its own document window (`ctx.open_table`). The input
   table is never changed.
3. **Scope of v1:** automatic 4PL fits, quality flags, and a **review panel** with point
   knock-out and fixed parameters. 3PL/5PL, biphasic fits, global fits with shared parameters,
   and F-test comparisons are left for later.
4. **Response values** are taken as they are: % inhibition, % activity, or any signal. No
   normalization to plate controls; that belongs to the plate-map and assay-QC item, §7.0j
   item 10.

## Method

- **Model** (Prism's "log(inhibitor) vs. response, variable slope"; drc's LL.4 in log form):
  `y = bottom + (top − bottom) / (1 + 10^((logIC50 − x)·hill))`, where `x = log10(conc)`.
  - The sign of `hill` follows the curve's direction, so one model covers both inhibition and
    activation.
  - Any parameter can be **fixed**: it is removed from the vector being fitted.
- **Fit:**
  - `scipy.optimize.least_squares` (TRF), on every individual point, replicates included
    (Prism's default), unweighted.
  - Starting values from the data: bottom and top from the lowest- and highest-concentration
    responses, logIC50 where the response crosses half-way (interpolated), hill ±1 from the
    trend.
  - Then a few restarts (hill 0.5/1/2 × logIC50 at the start value and ±1 log unit), keeping the
    lowest SSE.
  - No bounds on logIC50, so an extrapolated result is flagged rather than hidden. Hill is
    bounded to |hill| ≤ 10 so the optimizer cannot run away.
- **Uncertainty:**
  - Asymptotic standard errors from the Jacobian, `(JᵀJ)⁻¹·s²` with df = n − p.
  - A 95% CI on logIC50 from the t distribution, turned into an asymmetric CI on IC50 (drc's
    `confint` default, and Prism's "asymmetrical" CI).
  - **Profile likelihood** (Prism's default): each limit is the logIC50 at which the SSE of a
    refit with logIC50 fixed reaches the F-based threshold, found by root finding. It costs
    about 10–30 refits a compound. E0 measures coverage and time for both methods. If the
    profile CI is too slow for a batch, the batch uses the asymptotic one and the review panel
    computes the profile CI for the row it shows.
- **Qualified results:**
  - An IC50 above the highest tested concentration, or a response that never reaches
    half-way, becomes **"> highest concentration"**; one below the lowest becomes **"< lowest"**.
  - The limit goes in the number column and the qualifier in its own text column, read the way
    `apps/table/column_math/units.parse_value` reads `>`/`<`.
  - **Inactive** (the largest effect is below a threshold, 30% to start, set under More
    Options) is reported as "> highest" with no fit drawn.
- **Flags** (a text column, several joined with "; "): `extrapolated`, `incomplete`
  (fewer than 2 points on a plateau), `shallow` (|hill| < 0.5), `steep` (|hill| > 3),
  `poor fit` (R² < 0.8), `wide CI` (the CI spans more than 10-fold), `top/bottom off`
  (with free top or bottom on % data: top outside 70–130, bottom outside −30 to 30). The
  thresholds go under More Options.
- **Curve class** (Inglese et al., *PNAS* 2006, 103, 11473, Table 1 and Results,
  "Concentration–Response Analysis"; checked 2026-12-10), a column of its own:

  | Class | Efficacy | r² | Asymptotes | Inflection |
  |---|---|---|---|---|
  | 1a, complete | > 80% | ≥ 0.9 | 2 | yes |
  | 1b, partial | ≤ 80% (text: 30–80%) | ≥ 0.9 | 2 | yes |
  | 2a, incomplete | > 80% | > 0.9 (text: ≥ 0.9) | 1 | yes |
  | 2b, incomplete | < 80% | < 0.9 (text: "and") | 1 | yes |
  | 3, single point | > minimum (30%) at the top concentration only | — | 1 | no |
  | 4, inactive | < 30%, or none | — | 0 | no |

  - The 30% minimum was derived from three SD above the mean activity at the highest
    concentration in that screen, so it is a setting here (30% to start).
  - The gaps E0 settles: what makes a fitted curve have "two asymptotes" (points needed on
    each plateau); an incomplete curve with efficacy above 80% but r² below 0.9, which neither
    2a nor 2b covers; and the 1b lower bound (30% in the text).
  - The paper gives no rule on the number of points.
  - Classes carry a sign for the curve's direction only (−: falling response), naming no
    mechanism. The rules that close the gaps are proposed in the E0 review.
- **Points in the table:** each result row keeps its points in a text column,
  **"Points (µM)"**, written `0.01: 5.2; 0.03: 12; 0.1: 48 ×`, where `×` marks a point that
  is left out. A **"Fixed"** column holds constraints such as `top=100; bottom=0` (blank: all
  free). Review edits are therefore ordinary undoable cell edits, the document is
  self-contained, and a chemist can read the raw data. The unit is part of the column name, so
  the plot kind in E4 works on any document that holds such a column.

## What is reused

- `apps/table/column_math/units.py`: `MOLAR` and `parse_unit` for the concentration unit and for reading
  wide headers such as "% inh 10 µM"; `parse_value` for the qualifier convention.
- `ui/widgets/dialogs/kit.py`: `ToolDialog`, Input / Method / Output `Section`s, the folded
  "More Options" section, and `problem()`.
- `ToolContext`:
  - `run` for the background fit; whole-dataset output, so `keep_partial` stays off;
  - `open_table` for the result window;
  - `apply_results` and `cell_ops` for the review panel's undoable refits;
  - `watch_current` to follow the current row;
  - `document_part` for the set's settings;
  - `add_panel` with `tool_id`, `state()` and `restore` (session `Part`).
- `apps/table/plots/log_axis.PlotAxis` and the log axes of `PlotSpec` for drawing the curves.
- The plot panel's renderer protocol (`apps/table/plots/renderers.py`) for the E4 plot kind.
- `scipy.optimize` (already a dependency). No new dependency.

## Phases (one commit on `dev` each, usable on its own)

### E0: sources and gates, first
- `docs/DOSE_PLAN.md` (this plan) and `docs/dose/e0-review.md`.
- ✅ Checked against the sources (2026-12-10): the curve-class criteria (Inglese 2006, Table 1)
  and Prism's default CI method (profile likelihood). Both are folded in above. The gaps in
  the classes are settled in the review.
- **Comparator:** R's `drc` (GPL-2+) in a WSL conda env, **`cs-dose-bench`**, used only by
  `scripts/review/dose_bench.py` and never by the app (the pattern of `cs-align-bench`).
- **Benchmark sets**, generated by the script and not committed:
  - 2,000 synthetic curves over typical designs (8–12 concentrations, 3-fold or half-log
    steps, 1–3 replicates, noise of 3–15% of the span);
  - edge cases: flat, incomplete, extrapolated, steep, an outlier, and activation instead of
    inhibition.
- **Gates to propose and freeze:**
  - ~~recovery of logIC50 within 0.1 log unit at median noise~~: drc itself meets it on only
    77% of curves (E0), so it is replaced by agreement with drc and "never a worse optimum";
  - 95% CI coverage of 93–97%, for the asymptotic and the profile CIs both, and the time each
    takes;
  - agreement with drc's LL.4 on logIC50, hill, top and bottom to 1e-3 (relative) where both
    converge;
  - no crash and a flag on every edge case;
  - 10,000 compounds fitted in under 10 s on the PC.

### E1: the Qt-free engine, `chemsuite/apps/table/doseresponse/`
- `model.py`: the 4PL, `fit_4pl(x, y, fixed) -> CurveResult` (parameters, SEs, CI, R², RMSE,
  n, qualifier, flags, curve class), and `predict`.
- `points.py`:
  - `Points` (conc, response, excluded) with a codec for the "Points" text that round-trips
    and tolerates hand edits;
  - `group_long(ids, conc, resp)`;
  - `from_wide(columns, concentrations)`;
  - wide header parsing on `units.parse_unit`.
- `quality.py`: the flags, the curve class, and a `Thresholds` dataclass.
- `fit_set(groups, settings, token) -> list[CurveResult]`: checks for cancel, and reports
  progress per compound.
- The new package is Qt-free: add it to `tests/test_import_boundaries.py` if the test does
  not cover new packages on its own.
- Tests in `tests/apps/table/doseresponse/`: model recovery, fixed parameters, qualifiers, every flag,
  the codec round-trip, and long vs. wide giving the same result. Run the E0 gates.

### E2: the tool, Analyze ▸ Dose-Response ▸ Fit Curves…
- `apps/table/tools/doseresponse/` (`tool.py`, `dialog.py`, `results.py`), registered in `TOOL_MODULES`.
- The dialog uses the kit:
  - **Input:** layout (Long or Wide); for long data, the compound, concentration and response
    columns, plus an optional structure column; for wide data, the response columns and a
    concentration for each, prefilled from the headers and editable; rows (`RowsChoice`); the
    concentration unit.
  - **Method:** the potency name (IC50 or EC50); Top (Free or Fixed at a value); Bottom (Free
    or Fixed); Hill (Free or Fixed).
  - **More Options** (folded): the inactive threshold and the flag thresholds.
  - **Output:** a new table, fixed, so no choice.
- The result table, one row per compound:
  - ID, Structure (the first non-blank per compound, if a structure column is chosen);
  - IC50 (unit), IC50 qualifier, pIC50, 95% CI low and high, Hill, Top, Bottom, R², n, Flags,
    Curve class;
  - Points (unit), Fixed.
- `ToolContext.open_table` gains `parts=` (to seed the new `Workspace`'s extras, so the
  settings arrive as a `document_part`) and `tools=` (tool ids to open in the new window).
  These are small changes in `apps/table/document/tool_api.py` and `main_window.open_table`.
- `docs/USER_GUIDE.md`: a Dose-Response section, in the same commit.

### E3: the review panel, Analyze ▸ Dose-Response ▸ Review Curves
- `apps/table/tools/doseresponse/review.py`: a docked panel that opens with the result window and follows
  the current row.
- **The curve:** points and the fitted curve on a log-concentration axis (`PlotAxis`).
  Left-out points are drawn hollow, and a dashed line marks the IC50 with its CI band.
- **Under the curve:** the parameters with their CIs, the flags, and the curve class.
- **Editing:**
  - clicking a point leaves it out or brings it back;
  - Top, Bottom and Hill each have Free / Fixed with a value;
  - every edit refits in process (milliseconds) and writes that row's Points, Fixed and result
    cells as one undo step (`ctx.cell_ops` / `apply_results`).
- **Moving between curves:** Previous and Next, with "Flagged only" to step through the
  flagged curves.
- The panel is a session `Part` (`tool_id`, `state()`, `restore`), so the document reopens as
  it was saved.
- Grayed out, with a tooltip, in a document without a "Points (…)" column.

### E4: the Dose-Response plot kind
- Plot ▸ Dose-Response, and a kind in the cog's Plot list.
- Draws the curves and points of the selected compounds (up to 12, each in its own color,
  with a legend), or of the current row when nothing is selected, on log X.
- Reads the Points and result columns, so it works in any document that has them.
- Box, lasso and click select compounds as on other plots. Export comes from the plot panel.

## Constraints to respect

- Architecture:
  - tools reach the table only through `ToolContext`, never `.column(` or `slots_of(`;
  - the engine is Qt-free;
  - no `getattr`/`hasattr` (that budget is full);
  - `except Exception` stays within its budget;
  - every file stays under 1,000 lines (`renderers.py` is at 978, so the E4 renderer goes in
    its own module, `apps/table/plots/dose.py`).
- No helper text in dialogs (tooltips only), American English, and the user guide updated
  with each phase.
- The comparator (`drc`, R) stays in WSL and is never imported or shipped. The benchmark sets
  are generated, not committed.

## Verification

- E1: `pytest tests/apps/table/doseresponse -q -rfE --tb=short`; `scripts/review/dose_bench.py` reports
  each gate against its frozen threshold in `docs/dose/e0-review.md`.
- E2–E4: the mirrored test files (`tests/apps/table/tools/doseresponse/test_*_ui.py`,
  `tests/apps/table/plots/test_dose_plot.py`). They cover:
  - long and wide input giving the same table;
  - a click knocking out a point, refitting, and Undo putting it back;
  - fixed parameters;
  - the panel restoring after a save and reopen;
  - the plot selecting rows.
- At the end of E2 (which changes shared document code: `open_table`), the selected set runs
  through the `test-runner` agent: `pytest -n 8 --dist loadfile -q -rfE --tb=short $(python
  scripts/select_tests.py main)`.
- Screenshots of the dialog, the review panel and the plot, with a real dataset in the running
  app (the `run` skill).
- CI only if the user asks.
