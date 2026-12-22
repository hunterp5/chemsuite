# REINVENT4 phase 3: a campaign a chemist can run (2026-12-02, Windows PC)

Phases 1 and 2 left a generator a chemist can sample and a scorer only a script could drive.
Phase 3 is the part they meet: **Design ▸ Optimize…** builds an objective and starts a campaign,
the **Campaign** pane draws the score curve while it runs, the campaign is kept with the document,
and the best molecules land in a table when it ends — or when it is stopped, which keeps
everything up to the last finished step.

What landed:

| Where | What |
|---|---|
| `apps/table/generate/learn.py` | the per-step log line (`step_of`), and the summary CSV read back best-first (`read_learned`) |
| `apps/table/generate/runner.py` | `learn()`: the config, the objective, the seeds, progress, the curve, `Cancelled(partial)` |
| `apps/table/generate/stage.py` | `smiles_file` and `sample_strategy` for the seeded generators, an optional `[diversity_filter]`, and `limit` |
| `apps/table/generate/objective.py` | `choices_for`: what a dialog may offer, so a refusal is a last resort |
| `apps/table/tools/generate/campaign.py` | the campaigns as a document part |
| `apps/table/tools/generate/optimize_dialog.py`, `objective_grid.py` | Design ▸ Optimize… |
| `apps/table/tools/generate/campaign_panel.py`, `curve.py` | the Campaign pane and its score curve |

## 1. The curve comes from the log, not from the CSV

REINVENT logs one line a step, and this project's own install writes it like this:

```
08:38:43 <INFO> Score: 0.59 Agent NLL: 36.17 Valid:  98% Step: 1
```

The worker already forwards it, because `_notable` has matched `Step:` since phase 1, and
`core/jobs/lines.py` resets the request's silence timer on every event. So the pane's curve is
drawn from a line that has already arrived rather than by polling a file another process is
writing, and a step's number is REINVENT's own count. Two decimals of score is all the line
carries, which is plenty for a curve and is never used as a result: the molecules come from the
CSV.

A sampling run logs `Step:` lines of its own with no score in them, so a line counts as a step
only when it carries both.

## 2. The summary CSV is mostly duplicates

A 500-step campaign of 64 writes 32,000 rows, one per molecule per step, and most of them are
near-copies: that is what reinforcement learning *is*. `read_learned` therefore collapses a
molecule to its best-scoring appearance, sorts by score and keeps the best `limit` (the dialog's
**Keep best**, default 1,000). The run's folder keeps the whole CSV, and the pane's **Open
Molecules** reads all of it back.

## 3. What was measured against the real install

`scripts/review/generate_check.py --rl` now drives `runner.learn()` instead of the worker by hand,
so the by-hand check exercises the shipped path. WSL, CUDA, REINVENT 4.9.34, a 25-step de novo
campaign scored entirely by chemsuite (QED up, PAINS down):

```
probe: ok=True 'REINVENT 4.9.34 … PyTorch 2.13.0+cu126.' (7.2 s)
scorer alone: 128 molecules in 1.02 s then 0.92 s (7.2–7.9 ms a molecule)
rl (chemsuite):          25 steps in 59.6 s, 2.39 s a step
    score 0.590 -> 0.820 over 25 steps, 1,000 molecules kept of 1,600 sampled
rl (REINVENT's own QED): 25 steps in 62.1 s, 2.48 s a step
```

The campaign learns through the shipped runner, every step reaches the curve, and the molecules
come back deduplicated and ranked. **The bridge's share came out at −0.1 s a step here**, which is
not a speed-up: it is this machine's noise, and it is the same noise phase 2 warned about (§3
there: two runs of the same thing differed by 0.13 s a step). Phase 2's careful 0.92 s a step —
about 7.7 minutes over a 500-step campaign — remains the number to plan with. What this run does
settle is that `runner.learn()` costs nothing measurable over driving the worker by hand.

The CSV's columns are phase 2's, with chemsuite's endpoints in it:

```
Agent,Prior,Target,Score,SMILES,SMILES_state,QED,QED (raw),PAINS,PAINS (raw),
QED value (QED),PAINS value (QED),step
```

## 4. A seeded campaign

Phase 0 only ran de novo reinforcement learning. The other three generators need `smiles_file`
in `[parameters]` (and `sample_strategy` for the transformer-style ones), which upstream's own
`configs/staged_learning.toml` documents and `runmodes/RL/validation.py` confirms:
`smiles_file: Optional[ExistingFilePath] = None`, `sample_strategy: Optional[Literal[...]]`,
`distance_threshold: int = 99999`. chemsuite writes the first two and leaves the threshold at
REINVENT's own default.

**It works, and it is slower.** An Analogs (Mol2Mol) campaign on one seed, 5 steps of 16:

```
rl (analogs, seeded): 5 steps in 86.7 s, 61 molecules kept of 80 sampled
```

17 s a step against de novo's 2.4 s, on a quarter of the batch — a seeded transformer samples far
more expensively than the de novo network, which is worth knowing before a chemist asks for 500
steps of it. The molecules come back and the curve is drawn, so nothing about the shape is
special-cased; only the expectation is.

## 5. The pane does not own the run

The campaigns are a document part (`apps/table/tools/generate/campaign.py`), and the pane only draws them:

- closing the pane does not stop a run, and reopening it picks the run back up — the part is a
  `QObject` whose `changed` signal the pane follows;
- a campaign saved while running comes back **stopped**, not running, since nothing is running
  when a document is reopened;
- the curve, the objective and the counts are saved; the molecules are not (they are in a table,
  and the run's folder has the rest);
- **Stop** is offered only for a run this window started, because a job belongs to a window and
  the part belongs to the document. The Log window's Jobs tab stops any run.

## 6. Tests, where REINVENT cannot be installed

`tests/apps/table/generate/fake.py`'s stub grew a `staged_learning` branch: it reads the config chemsuite
wrote, logs REINVENT's real per-step line, appends a batch to `<prefix>_1.csv` each step and
writes a checkpoint, with `FAKE_REINVENT_LEARN` choosing a clean run, a failure or a run that
waits to be stopped. It still runs chemsuite's own `worker.SCRIPT`, so the protocol, the event
stream, the log file, the exit codes and the cancel are the real paths.

One deliberate difference from REINVENT: the stub writes its checkpoint **each step** rather than
when it is signalled, because Windows cannot deliver a signal to a handler, and the cancel path is
the one most worth testing on both machines.

## 7. What phase 4 (or a later item) inherits

- **Continuing a campaign from its checkpoint** was left out deliberately. `Campaign.checkpoint()`
  already finds the file, and REINVENT takes `use_checkpoint` with the checkpoint as `agent_file`;
  what is missing is the UI decision of whether that is a new campaign or more steps of this one.
- **The diversity filters** offered are the two `Identical*Scaffold` ones, which need only a bucket
  and a threshold. `ScaffoldSimilarity`, `PenalizeSameSmiles` and `BitBirchDiversityFilter` each
  need a parameter of their own.
- **Transfer learning** (phase 4) is the one mode that genuinely wants a GPU, and it writes a model
  file the document must reference by path rather than contain.
