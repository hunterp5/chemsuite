# REINVENT4 phase 2: chemsuite as the objective (2026-12-01, Windows PC)

Phase 1 ships **Design ▸ Generate…**, which samples molecules. Phase 2 is the other direction:
REINVENT's `ExternalProcess` component runs a chemsuite scorer, so a reinforcement-learning run
is driven by **the app's own endpoints** — the descriptor catalog, a project's `.csqm` models, the
structural alerts — with torch never entering chemsuite's environment
and GPL code never entering REINVENT's.

Nothing about REINVENT is modified. chemsuite writes a TOML, runs the stock install, and reads
what it writes.

What landed: `chemsuite/apps/table/generate/objective.py` (the endpoints and their desirabilities),
`chemsuite/apps/table/generate/score.py` (the scorer REINVENT runs) and `chemsuite/apps/table/generate/stage.py` (the
staged-learning config, with the `[stage.scoring]` block). There is **no dialog yet**: phase 3's
Design ▸ Optimize… is where a chemist meets this. The by-hand check is
`scripts/review/generate_check.py --rl`.

## 1. What the bridge sends, and why it is not what the plan said

The plan had one MPO profile rendered twice: as the table's column, and as REINVENT's scoring
block with our desirability curves mapped onto its `sigmoid`/`double_sigmoid`/`step` transforms.
**That cannot be done**, and the reason is in the install:

```
reinvent/scoring/transforms/: sigmoid, reversesigmoid, doublesigmoid,
                              step, leftstep, rightstep, valuemapping,
                              exponentialdecay, symmetricexponentialdecay
```

There is **no linear ramp**. chemsuite's `maximize` and `minimize` desirabilities — 0 at one end,
1 at the other, a straight line between — are the two a chemist reaches for first, and neither has
an expression in that registry. Mapping them onto a sigmoid would quietly change what the chemist
asked for.

So each endpoint's **desirability is computed in chemsuite** and sent as its own payload property,
and REINVENT's scoring block carries only the weights and the mean. The curve is
`chemsuite.apps.table.column_math.mpo.Desirability`, used unchanged, so the number that drives the run is the
number the table's MPO column shows. A test holds that (`test_the_desirabilities_are_the_tables_own`).

chemsuite has since grown its own `sigmoid`, `reversesigmoid` and `doublesigmoid` shapes
(2026-12-03), whose names match three of the transforms above. **That is not a reason to push them
into REINVENT's config.** They are not the same curves: ours are parameterized so that `low` and
`high` mean what they mean for `maximize` and `minimize` (0.01 and 0.99 at steepness 1), with a
`steepness` that bends them around their center, where REINVENT's take a `k` and its own
coefficients. Half the shapes would still have to be computed here in any case, and splitting them
between the two sides is how the number on screen stops being the number driving the run.

chemsuite goes in as **one ordinary component**, not a replacement for REINVENT's own: its
components can sit in the same block, which the baseline run in §4 does.

Two differences from the table's column remain, and are deliberate rather than approximated:

| | the table | REINVENT's scoring block |
|---|---|---|
| a property scoring 0 | the compound scores 0 | `geometric_mean` clamps each score at 1e-8, so the molecule keeps a ranking |
| a missing property | the row is NaN (or skipped, if asked) | the component's weight is masked to NaN and the rest are renormalized |

The second never arises, because **the scorer never sends NaN**: a molecule RDKit cannot read, or
one an endpoint has nothing to say about, is desirability 0.0. The raw value behind it is sent as
`null`, since that one is read rather than optimized.

## 2. Four things `ExternalProcess` does that a scorer must survive

Phase 0 §6 found the first three by reading `comp_external_process.py`; the fourth was found here,
in `runmodes/RL/reports/csv_summmary.py`, and it is the one that would have cost a campaign.

1. **`check=True`**: a non-zero exit from the scorer aborts the whole run with a `ValueError`
   several frames deep. `score.py` catches everything and still prints a payload.
2. **Metadata is zipped**: a scalar in the payload dies as `TypeError: 'int' object is not
   iterable`, naming nothing. Every value is a list as long as the batch; diagnostics go to
   stderr, which lands in the run's log.
3. **The executable is `os.path.abspath`'d**, so it is a path and never a name on `PATH`. And
   `args` is split with `shlex.split`, which is POSIX **even on Windows**: a Windows path's
   backslashes are escapes to that parser, bare or inside double quotes, so the spec path is
   `shlex.quote`d — single quotes, the one POSIX quoting that returns a path unchanged. Linux CI
   caught this: `Path.as_posix()` converts nothing on Linux, because a backslash is a legal
   character in a filename there.
4. **The CSV header may not change between steps.** `RLCSVReporter.submit` raises
   `RuntimeError: CSV header changed between steps. Expected […], got […]. Scoring components
   must declare metadata_keys for consistent headers.` So a batch that fails **must still answer
   with every key the objective names** — zeros, not an empty payload — or a single bad batch at
   step 200 ends the campaign. `blank_payload` is that answer, and a test holds that its keys are
   the keys a scored batch gives.

   The deliberate exception: a failure *before* any molecule is scored — an unreadable objective,
   or one whose endpoints are refused — sends an empty payload, which stops the run at step 1 with
   REINVENT's own clear error. Better than optimizing nothing for an hour.

A fifth, harmless: a metadata column is named `"<our key> (<the component's **first** endpoint>)"`
(`csv_summmary.py:154`), so both of ours arrived as `QED value (QED)` and `PAINS value (QED)`. Our
keys name their own endpoint, so nothing is ambiguous — but a reader must not take the suffix
seriously. This is also why the value column is called `<name> value` and not `<name> (raw)`:
REINVENT writes its own `<name> (raw)` column for every component.

## 3. What the scorer costs

`ExternalProcess` spawns a fresh process for every batch, so interpreter start plus imports are
paid once a step, forever. A persistent server is not an option. Measured on this PC
(6 cores / 32 GB), batches of 64 and 256, three runs each:

| objective | 64 molecules | 256 molecules |
|---|---|---|
| bare interpreter (`-I -c pass`) | 0.03 s | |
| `import numpy; from rdkit import Chem` | 0.16 s | |
| PAINS alerts only | 0.33 s | |
| QED only | 0.58 – 0.59 s | |
| QED + PAINS | **0.69 – 0.70 s** | |
| QED + Caco-2 (an 8.7 MB `.csqm`) | 1.53 – 1.69 s | 2.64 – 2.67 s |
| QED + both permeability models | 1.95 – 2.20 s | 4.70 – 4.81 s |

Three things follow.

- **The floor is ~0.2 s** and the imports are not the problem — RDKit and numpy together cost
  0.16 s. QED itself costs more than the whole alerts catalog, which was the opposite of the guess.
- **A model endpoint costs about 0.9 s a batch of 64**, most of it loading the archive and
  building fingerprints, and it grows with the batch: 2 s more for 256 molecules than for 64. A
  campaign of 500 steps with two models is roughly 15–25 minutes of scoring. That is the number to
  quote a chemist, and it is why `[stage.scoring]` holds the weights rather than chemsuite running
  a second pass.
- **Nothing here is per-molecule expensive enough to matter** next to REINVENT's own step, except
  models. A batch of 256 with two models is 19 ms a molecule.

## 4. A real campaign, scored by chemsuite

25 steps of `staged_learning` on the de novo prior (`batch_size = 64`, `dap`, σ 128), run twice:
once scored by chemsuite's objective (QED maximized 0.3 → 0.9, PAINS as a hard zero) and once by
REINVENT's own `QED` component, which is what isolates the bridge. Both through the WSL install,
CUDA, REINVENT 4.9.34, the app's own `.venv` interpreter doing the scoring from inside WSL.

| | 25 steps | a step |
|---|---|---|
| REINVENT's own `QED` component | 37.0 s / 38.8 s | 1.48 s / 1.55 s |
| chemsuite's objective through `ExternalProcess` | 56.7 s / 61.9 s | 2.27 s / 2.48 s |
| **the bridge's share** | 20 s / 23 s | **0.79 s / 0.92 s** |

**It learns**: the first batch's mean score 0.595, the last batch's **0.842**, with 1,600 molecules
in the summary CSV — every molecule sampled, not only the kept ones.

0.92 s a step is about **7.7 minutes over a 500-step campaign**, against phase 0 §4b's 0.32 s with
a stand-in scorer that computed QED and nothing else. The difference is the real objective's work,
and §3 says where it goes. Both numbers are from this PC, whose `import numpy` has been measured
to range over an order of magnitude (phase 0 §6b: Defender scanning the venv), so the two runs
here differing by 0.13 s a step is this machine, not the bridge.

The summary CSV, which phase 3's table streaming will read:

```
Agent,Prior,Target,Score,SMILES,SMILES_state,QED,QED (raw),PAINS,PAINS (raw),
PAINS value (QED),QED value (QED),step
```

Each endpoint is a column; REINVENT's own `(raw)` column beside it holds the same number, since we
send no transform; and each raw value arrived as its own column for free.

## 5. What phase 3 inherits

- `objective.py` refuses what cannot be scored **before** a run starts, with a reason to show:
  the pKa-backed descriptors (`CNS_MPO`, `BBB_SCORE`, `AB_MPS`, `CLOGD74`, `PKA_*`, seconds a
  molecule), the `3D Shape` group (a generated SMILES has no conformer), a text descriptor, a
  `.csqm` whose kept features include a table column (a generated molecule has no row), and a
  multiclass model (no one score). `Objective.problem()` is what a dialog shows as its ⚠.
- `stage.py` writes the config and `LearnOptions.problem()` validates the numbers in the dialog,
  not at launch — REINVENT validates after the run has started, so a bad number reads as a crash
  (phase 0 §3a).
- **There is no runner for learning yet.** `scripts/review/generate_check.py` drives the worker
  directly, which works because the worker's `sample` op takes a TOML path and a device and is
  run-type agnostic. Phase 3 adds `runner.learn()` with progress, the score curve and the
  campaign as a document part — and `keep_partial=True`, which sampling does not get: phase 0 §5
  measured that a cancelled staged-learning run keeps both its molecules and its checkpoint,
  provided the cancel signals the Linux pid (§5c).
- A `.csqm` is read **once per process**, which is once per step. If a campaign with several
  models ever needs to be faster, that is where to look first — not at the WSL boundary, which
  phase 0 §6a measured as 1.5–2 s of a *cold* launch and which §3 above shows is not the cost in
  a warm loop.

## 6. A defect this found in chemsuite, before the install ever saw it

The scorer read its batch with a trailing-newline strip, so a batch whose **last** SMILES was the
empty string — which a generator does produce — came back one value short. REINVENT matches the
scores against its own batch, so that would have ended the run with a length mismatch. The test
that asserts "the batch keeps its length" caught it on a batch of four ending in a blank.

REINVENT sends exactly `"\n".join(smiles)` with no trailing newline, so every newline separates
two molecules and only wholly empty input is an empty batch. That is what `read_smiles` does now.
