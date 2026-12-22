# REINVENT4 phase 5: REINVENT's own scoring components (2026-12-04, Windows PC)

Phases 1 to 4 scored every campaign through one `ExternalProcess` component — chemsuite's own
worker, answering with chemsuite's descriptors, alerts, models and pKa. REINVENT's own 60-odd
scoring components sat unused beside it. Phase 5 is the fifth **Kind** in the objective grid,
**REINVENT**, and the two constraints that are not endpoints at all.

What landed:

| Where | What |
|---|---|
| `apps/table/generate/components.py` | the catalog: 45 components in five groups, each refusal recorded with its reason |
| `apps/table/generate/scoring.py` | `render_scoring`, out of `stage.py`, and the curve → transform mapping |
| `apps/table/generate/constraints.py` | `Constraints`: the Must-contain penalty and the reaction filter |
| `apps/table/generate/objective.py` | the `REINVENT` kind, `Endpoint.param`, `local`/`external` splits |
| `apps/table/tools/generate/property_cell.py` | `PropertyCell`, out of the grid, with the component combo and its parameter |
| `apps/table/tools/generate/objective_grid.py` | a REINVENT row's shapes narrowed, Step forced, no histogram |
| `apps/table/tools/generate/optimize_dialog.py` | **Must contain** and **Match chirality** in More Options |

## 1. One curve language, measured both ways

chemsuite draws a desirability curve; REINVENT transforms a component's number inside its own
process, from a registry that has no linear ramp. The question phase 5 turned on was whether the
two are the *same functions*, because if they are, a REINVENT row can use the grid's own curve
editor and the curve a chemist draws is provably the curve REINVENT applies.

They are, for five of chemsuite's seven shapes, with

```
k        = 2·ln(99)·steepness / (10·ln 10)   ≈ 0.39913·steepness
coef_div = 100
coef_si  = coef_se = 100·2·ln(99)·steepness / (half·ln 10)
```

Measured twice, independently: against the install's own transform objects
(`generate_check.py --transforms`, REINVENT 4.9.34), and against a rewrite of its formulas from
source in `tests/apps/table/generate/test_scoring.py`, which needs no REINVENT at all.

| chemsuite | REINVENT | Max deviation over the curve |
|---|---|---|
| `sigmoid` | `sigmoid` | 1.5e-07 |
| `sigmoid` (wide) | `sigmoid` | 2.9e-08 |
| `reversesigmoid` | `reverse_sigmoid` | 1.6e-07 |
| `doublesigmoid` | `double_sigmoid` | 1.0e-04 |
| `doublesigmoid` (narrow) | `double_sigmoid` | 1.2e-06 |
| `maximize` + Step | `right_step` | 0 |
| `minimize` + Step | `left_step` | 0 |
| `target` + Step | `step` | 0 |

The two that have **no counterpart** are refused before the run rather than silently approximated:
the soft linear ramps (`maximize`, `minimize`, `target` without **Step**) and `gaussian`.
REINVENT's `symmetric_exponential_decay` is `exp(-k|Δ|)`, a cusp, not a bell.

## 2. What is offered, and what is not

The rule: it needs nothing but REINVENT itself, no data file chemsuite cannot write, and no
licence problem. That leaves 45 components — 19 physical properties, `SAScore`,
`TanimotoSimilarity`, `GroupCount`, three slow 3D ones (`PMI` twice, `MolVolume`) and the 20
`Fragment*` components, which score only the fragment LinkInvent invented and are offered for
Linker alone.

The duplicates of chemsuite's own descriptors are offered, as asked, with a tooltip saying the
Descriptor kind computes the same number with all seven shapes and a histogram. The 20 refusals
each carry their reason in `NOT_OFFERED`, and a test holds that nothing is both offered and
refused.

Three of REINVENT's components are **not scorers** and so are not grid rows: `customalerts` and
`reactionfilter` are filters, and `matchingsubstructure` is a penalty that multiplies the whole
score by 0.5 when its SMARTS is absent. The penalty is the dialog's **Must contain**; the user
guide says it halves rather than rejects, because a chemist reading "must" would expect otherwise.

## 3. The real run

A 25-step de novo campaign, five endpoints across both sides at once — chemsuite's QED and PAINS
through the worker, REINVENT's `SAScore`, `TanimotoSimilarity` and `GroupCount` in blocks of
their own — with the Must-contain penalty on (`generate_check.py --components`, 24-core PC,
RTX GPU):

| | |
|---|---|
| 8 steps, batch 32 | 40.2 s, **5.02 s a step**, 251 molecules kept of 256 |
| Columns REINVENT wrote | one per endpoint, plus `<name> (raw)` for each of its own |

Every endpoint arrived as its own column, the two sides' numbers alongside each other:

| Endpoint | Side | Raw mean | Desirability mean |
|---|---|---|---|
| QED | chemsuite | 0.529 | 0.529 |
| PAINS | chemsuite | — | 0.957 |
| SA score | REINVENT | 2.799 | 0.762 |
| Similarity | REINVENT | 0.126 | 0.003 |
| Halogens | REINVENT | 0.535 | 0.648 |
| Must contain | penalty | — | 0.836 |

Two things that run reads back, and that the user guide now says:

- **REINVENT names its own components' numbers `<name> (raw)`, not `<name> value`.** Only
  chemsuite's worker sends a raw value as metadata, and REINVENT writes metadata under the
  *first* endpoint of the component it came from — so chemsuite's raw values arrive as
  `QED value (QED)` and `PAINS value (QED)`. Ugly, upstream's naming, and harmless: `read_learned`
  is header-driven and carries any column into the table.
- **Similarity to one reference is close to unreachable de novo.** The run's molecules sat at
  0.126 of the reference and the band asked for 0.2–0.6, so that endpoint scored 0.003 and, in a
  geometric mean, pinned the total at 0.120 for all 8 steps. Nothing was wrong with the config;
  the objective was. The review script's own band was lowered to 0.05–0.35 afterwards.

One `Fragment*` endpoint was then run under Linker, which upstream documents and nothing here had
exercised: 58 molecules kept, `Linker size` in the summary CSV.

## 4. What is left

The **reaction filter** has a data model (`Constraints.reaction_filter`, `reactions`) and no UI.
REINVENT's ReactionFilter wants **retro** reaction SMARTS — `product >> frag1.frag2` — while
chemsuite's named Hartenfeller templates in `apps/table/analysis/reaction_templates.py` run forwards. They
are not interchangeable and no conversion was invented, so the field is not offered. Either a
plain text box for retro SMARTS, or a second template set written for the purpose, is a question
for the user.
