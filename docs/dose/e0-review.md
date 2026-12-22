# Dose-response E0: sources, comparator, benchmark and gates

Phase E0 of [DOSE_PLAN.md](../DOSE_PLAN.md), 2026-12-10. **The gates and the curve-class rules
below were approved by the user on 2026-12-10 and are frozen for E1.**

## Sources checked

| What | Source | Finding |
|---|---|---|
| Prism's default IC50 CI | GraphPad Prism guide, "Asymmetrical confidence intervals" (curve fitting) | **Profile likelihood** ("asymmetrical") is the default since Prism 7; earlier versions gave symmetric asymptotic intervals. The plan said asymptotic; corrected. |
| drc's CI | drc 3.0.1, `confint` | Wald (asymptotic) on the parameter as fitted, so `LL2.4` (log(e) as the parameter) gives a CI on the log scale, the "asymmetric IC50 CI". |
| Curve classes | Inglese et al., *PNAS* 2006, 103, 11473 (PMC1518803), Table 1 and Results, "Concentration–Response Analysis" | Classes **1a, 1b, 2a, 2b, 3 and 4**, not 1.1–4 as the plan said; corrected. Thresholds are in the table in the plan. The text and the table disagree in two places (1b's efficacy: "30–80%" vs "≤ 80%"; 2a's r²: "≥ 0.9" vs "> 0.9"). No rule on the number of points. The 30% minimum was three SD above that screen's mean at the top concentration. |

The paper's criteria are implemented from its text, with citation; nothing is copied but the
thresholds. The numbered 1.1–4.x scheme used by NCGC later is not adopted: its source was not
checked.

## Comparator

R's **drc 3.0.1** (GPL-2+) on R 4.5.3, in the WSL conda env **`cs-dose-bench`** (conda-forge
`r-base r-drc`, created 2026-12-10). Only `scripts/review/dose_bench.py` calls it; the app never
does. drc's `LL2.4` is the plan's model: `hill = −b`, `bottom = c`, `top = d`,
`log10 IC50 = e / ln 10`.

## Benchmark

`python scripts/review/dose_bench.py make` then `... drc` (seed 1), into `samples/dose/`
(local, not committed):
- **2,000 complete curves:** 8, 10 or 12 concentrations; 3-fold or half-log steps; top
  concentration 1–100 µM; 1–3 replicates; Hill log-normal around 1.1; bottom 0 ± 4 and top
  100 ± 4; noise 3–15% of the span; the IC50 at least two steps inside the tested range.
- **300 edge cases**, 50 each: flat, incomplete (IC50 within 0.3 log of the top
  concentration), extrapolated (0.5–1.5 log past it), steep (Hill 4–8), one 5σ outlier, and
  activation written as a falling curve.

drc fitted all 2,300 curves in 28 s, R start-up included.

### What drc achieves on it (the bar our engine is measured against)

| Measure | drc |
|---|---|
| Complete curves, median \|error\| in log10 IC50 | 0.067 |
| Complete curves, 95th percentile \|error\| | 0.442 |
| Within 0.1 log unit, at noise ≤ the median | 77% |
| Wald 95% CI coverage of the true log10 IC50 | **95.1%** (1 replicate 93.9%, 2: 95.1%, 3: 96.2%) |
| Edge cases: median \|error\| | flat 0.48, incomplete 0.50, extrapolated 2.69, steep 0.03, outlier 0.08, activation 0.06 |
| Edge cases: largest \|Hill\| | flat 16, incomplete 9.8, extrapolated 18, steep 16.5 |

Two consequences for the gates:
- The plan's proposed recovery gate, "within 0.1 log unit at median noise", fails for drc
  itself (77%). It measured the noise, not the fitter, and is replaced by agreement with drc
  plus "never a worse optimum".
- drc lets Hill run to 16–18 on edge cases, past the plan's |hill| ≤ 10 bound, so agreement is
  gated on the complete curves only, and the edge cases on flags.

## Gates for E1 (approved 2026-12-10, frozen)

1. **Agreement:** on the complete curves where both converge, log10 IC50 within 1e-3 log units
   of drc's, and Hill, top and bottom within 1e-3 relative (or 1e-2 absolute for values near
   zero), on at least 99% of curves. Every disagreement is listed. *Amended 2026-12-11 (see
   E1 results):* only curves that neither fit flags shallow, steep, wide CI or at the hill
   bound are counted, and every disagreement left out must carry one of those flags from our
   fit.
2. **Never a worse optimum:** on every curve, edge cases included, our SSE ≤ drc's SSE × (1 +
   1e-6) whenever our |Hill| is under the bound and drc's is too.
3. **Coverage:** the asymptotic 95% CI covers the true log10 IC50 on 93–97% of complete
   curves, and the profile-likelihood CI likewise.
4. **Cost:** 10,000 compounds of 10 points × 2 replicates fitted with the asymptotic CI in
   under 10 s on the PC (process pool allowed); the profile CI timed per compound. If it is
   over 20 ms a compound, the batch keeps the asymptotic CI and the review panel computes the
   profile CI for the row it shows (as the plan says).
5. **Edge cases:** no crash and no exception on any of the 300; every flat curve class 4 and
   reported "> highest"; ≥ 90% of extrapolated curves flagged `extrapolated` or qualified ">";
   ≥ 90% of incomplete ones class 2 or flagged `incomplete`; ≥ 90% of steep ones flagged
   `steep`; activation curves fitted with the right sign of Hill on every one.

## Curve-class rules (closing the paper's gaps; approved 2026-12-10, frozen)

Evaluated in this order, on the fitted curve over the tested range `[x_lo, x_hi]`:
- **Efficacy** = |f(x_hi) − f(x_lo)|, the fitted change across the tested range in response
  units. This is the paper's % efficacy when responses are % of control, and needs no
  assumption about where 0 sits.
- **Class 4** (inactive): efficacy < the minimum (30% to start), or no fit.
- **Class 3** (single point): only the highest concentration's response passes the minimum
  away from the others' mean, and a 4PL with an inflection cannot be supported (fewer than two
  points on the transition).
- **Asymptotes:** an end of the curve counts as an asymptote when the fitted curve at that end
  of the range is within 20% of the span (|top − bottom|) of its plateau, that is, the curve
  covers at least 80% of its transition on that side within the tested range.
- **Class 1** (two asymptotes): **1a** if efficacy > 80% and r² ≥ 0.9; **1b** if efficacy is
  30–80% and r² ≥ 0.9 (the text's lower bound); a two-asymptote curve with r² < 0.9 is
  **2b** (the paper leaves it unclassed; a poor fit is not "complete").
- **Class 2** (one asymptote): **2a** if efficacy > 80% and r² ≥ 0.9 (the text's ≥); every
  other incomplete curve is **2b**, including the efficacy > 80%, r² < 0.9 case the paper's
  "efficacy < 80% and r² < 0.9" leaves out.
- The class carries a sign for the curve's direction only: "−1a" when the response falls with
  concentration, "1a" when it rises. Whether that is inhibition depends on what the response
  measures (an inhibitor rises on % inhibition and falls on % activity), so the sign names no
  mechanism.

## E1 results (2026-12-11, `python scripts/review/dose_bench.py compare`)

| Gate | Measured | Threshold | Verdict |
|---|---|---|---|
| 1 Agreement with drc, as frozen | 1,926 of 1,983 (97.1%) | ≥ 99% | failed as frozen, see below |
| 1 Agreement with drc, as amended | 1,636 of 1,636 (100%); 347 left out as unidentifiable, every left-out disagreement flagged by our fit | ≥ 99%, all flagged | passes |
| 2 Never a worse optimum | 0 curves worse | 0 | passes |
| 3 Coverage, asymptotic | 94.65% | 93–97% | passes |
| 3 Coverage, profile likelihood | 94.90% | 93–97% | passes |
| 4 10,000 compounds, asymptotic CI | 4.4 s (8 processes) | < 10 s | passes |
| 4 Profile CI per compound | 22–26 ms | ≤ 20 ms for the batch | over: the batch uses the asymptotic CI and the review panel computes the profile CI for the row it shows, as the plan provides |
| 5 Edge cases | no crash; flat 100% class 4 and ">"; extrapolated 100%; incomplete 96%; steep 96%; direction 100% | as frozen | passes |

What changed while measuring:
- **drc was rerun converged to `relTol` 1e-12** after the gates were frozen. Its default (1e-7)
  stopped short on about 5% of curves, which showed up as disagreements where our SSE was
  lower by about 1e-5 relative. The comparator is measured at its best.
- **Fitting is Levenberg-Marquardt** (MINPACK `leastsq`, 0.34 ms a solve against 2 ms for
  bounded TRF), falling back to bounded TRF only when hill passes ±10. Restarts run only when
  the first fit is doubtful (hill at the bound, logIC50 more than a log unit outside the tested
  range, or r² < 0.9).
- **A plausible window for restarts:** a restart replaces a first fit whose logIC50 lies within
  a log unit of the tested range only if its own does too. Without it, 30 noisy complete curves
  took a lower-SSE near-straight line (hill 0.03–0.2, a plateau thousands of units away,
  logIC50 −45 to +40), which reports a mid-range compound as "< lowest concentration". drc stops
  at the sensible local optimum there. (Choosing the lowest-SSE plausible fit among all starts
  instead was tried and made one curve, 131, worse than drc: the ±1 log shifts miss basins
  drc's self-starter finds. If that rule is ever wanted, it needs logIC50 starts across the
  tested range.)
- **An unreached profile limit is ±∞** (Prism shows "???"), not missing: with a plateau free, a
  logIC50 past the data can be offset by moving the plateau, so the profile never reaches the
  threshold on that side. 334 of the 2,000 profile CIs are open on one side, where the Wald CI
  gives a finite, overconfident interval. E3 must show them, as Prism's "???" does.

### Why gate 1 fails, and the amendment proposed

All 57 disagreements are curves that are **not identifiable** from their data:
- our fit flags every one of them `shallow`, `steep`, `wide CI`, or hill at its bound;
- drc's own fit is shallow (|hill| < 0.5, mostly 0.10–0.38) or has a CI wider than 10-fold on
  54 of them;
- on 48 our SSE is lower than drc's, on 9 the same within 1e-6, on none higher.

On such a curve the SSE surface is a ridge: plateau, hill and logIC50 trade against each other,
so two correct optimizers (or drc from two starts) part by more than 1e-3. Like the recovery
gate replaced in E0, gate 1 as frozen measures identifiability, not the fitter.

**Approved by the user (2026-12-11), so gate 1 passes as amended:** gate 1 counts only the curves that neither fit flags
`shallow`, `steep`, `wide CI` or at the hill bound (1,636 of the 1,983 compared; agreement
there is 100%; `compare` reports it, with drc's flags taken from its hill and CI); gate 2 stays over every curve; and a new check holds that every curve left out of
gate 1 carries such a flag (57 of 57 do).

What a chemist will see on these curves: a shallow, ill-determined curve can still be reported
"< lowest concentration" when its fitted logIC50 falls below the range, always with the
`shallow`, `extrapolated` and usually `wide CI` flags beside it.

## Next

E1 (the engine, `chemsuite/apps/table/doseresponse/`, tests in `tests/apps/table/doseresponse/`) is done: the
amendment to gate 1 was approved on 2026-12-11. E2, the Fit Curves tool, follows.
