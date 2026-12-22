# REINVENT4 phase 6: the rest of staged learning (2026-12-04, Windows PC)

Every campaign chemsuite had ever run used REINVENT's default learning strategy, no inception
memory, two of its five diversity filters, and could not be carried on. Phase 6 is the other
half of staged learning.

What landed:

| Where | What |
|---|---|
| `apps/table/generate/stage.py` | all five filters with only the settings each reads, `[inception]`, `use_checkpoint`, `min_steps` clamped |
| `apps/table/generate/config.py` | `inception_problem`: a structure the prior cannot spell is refused here |
| `apps/table/generate/runner.py` | `learn(..., inception=[...])` writes `inception.smi` beside the seeds |
| `apps/table/tools/generate/filter_row.py` | the filter and the rows it alone reads |
| `apps/table/tools/generate/inception_row.py` | the memory, from the document's own rows |
| `apps/table/tools/generate/optimize_dialog.py` | the **Strategy** combo, and `continue_from` |
| `apps/table/tools/generate/campaign_panel.py` | **Continue**, enabled when the checkpoint is on this machine |

## 1. Twelve configs, validated by REINVENT itself

Before any GPU time: each new config shape was handed to REINVENT's own pydantic model
(`reinvent.runmodes.RL.validation.RLConfig`), which is what rejects a bad config after start-up.
All twelve passed — the five filters, the four strategies, inception, a continuation, and a
one-step campaign.

## 2. The one-step bug, and the proof it was one

`SectionStage` requires `min_steps` **strictly** below `max_steps`. chemsuite wrote
`min_steps = 1, max_steps = 1` for a one-step campaign, which REINVENT accepts from the dialog
and rejects after the model has loaded. `render_toml` now clamps it to `steps - 1`, so a one-step
campaign writes `min_steps = 0`.

Verified both ways against the install: the new config validates, and the old one — the same file
with `min_steps = 1` — is **rejected** with a pydantic `value_error`.

## 3. Inception crashes on anything the prior cannot spell

The first real run of inception died inside start-up:

```
<CRIT> unknown token *: ['^','O','c','1','c','n','c','c','(','*',')','c','1','|', …]
RuntimeError: unknown token *
  models/reinvent/models/vocabulary.py:64, via RL/memories/inception.py:264
```

REINVENT reads the memory's molecules through the **prior's own vocabulary**, and no prior holds
REINVENT's markup. The case that will actually happen is a chemist pointing inception at the
table a LibInvent or LinkInvent run filled, whose structures carry `*` and `|`. So
`inception_problem()` refuses them in the dialog, with the reason, rather than letting the run
start and die. The review script hit this first; a chemist would have hit it second.

## 4. Continuing a campaign

`use_checkpoint = true` restores only the diversity filter's memory
(`runmodes/RL/run_staged_learning.py`), so carrying a campaign on means handing REINVENT its
`learning.chkpt` as the **agent** while the prior stays the prior — that is what the run's KL term
pulls against. The Campaign pane's **Continue** reopens Optimize with the campaign's generator,
settings, objective and constraints restored and the checkpoint set; the button is off when the
checkpoint is not on this machine, which is the normal state of the other machine's copy of the
document.

REINVENT's own log, from the run that carried on:

```
Prior read from      /home/hp/reinvent/priors/reinvent_pubchem.prior
Agent read from      …/cs-phase6/staged/learning.chkpt
Using diversity filter from …/cs-phase6/staged/learning.chkpt
```

Both halves confirmed in its words, not inferred.

## 5. The real runs, and one number not to read too much into

A 24-step de novo campaign with inception (20 kept, 4 mixed in), `PenalizeSameSmiles` and the
`mauli` strategy, then carried on for 6 more steps (`generate_check.py --staged`):

| Run | Steps | Time | Mean score |
|---|---|---|---|
| With inception, PenalizeSameSmiles | 24 | 48.7 s (2.0 s a step) | 0.326 |
| Control: same, no inception | 24 | — | **0.326** |
| Carried on from the checkpoint | 6 | — | 0.545 |
| Control: fresh 6 steps, no filter | 6 | — | **0.540** |

Read carefully, because the obvious reading is wrong:

- **Inception changed nothing measurable here** — 0.326 either way, to three figures. Upstream
  warns in every run that has it off, but 24 steps seeded with molecules unrelated to the
  objective is not where it earns that warning.
- **The continuation's higher score is not learning.** A *fresh* 6-step run scores 0.540, the
  same 0.545. What separates the 0.33 runs from the 0.54 runs is `PenalizeSameSmiles`, which
  roughly halves the reported batch score from the first step. Across filter choices the Score
  column is not comparable, and the user guide says so.
- 24 steps is far too short to say anything about convergence, and nothing here claims to.

The 768 molecules of the 24-step run were all distinct, so the repeat penalty never fired on an
actual repeat — another reason not to read its effect as a verdict on the filter.

## 6. What is still untested

The three `*_reinforce` learning strategies REINVENT accepts and `STRATEGIES` does not carry;
BitBirch's `recluster_*` settings; and whether inception helps a campaign long enough to
converge. None is exposed, so none can mislead a chemist.
