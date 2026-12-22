# REINVENT4 phase 4: the generator becomes the project's own (2026-12-02, Windows PC)

Phases 1 to 3 all run against AstraZeneca's stock priors, which know PubChem. Phase 4 is
**Design ▸ Fine-tune…**: transfer learning on the rows a chemist chose, writing a model that
Generate and Optimize can use in the prior's place. It is the last planned phase of the REINVENT
work.

What landed:

| Where | What |
|---|---|
| `apps/table/generate/tune.py` | `TuneOptions`, the transfer-learning config, the seeded split, `epoch_of`/`best_epoch_of` |
| `apps/table/generate/runner.py` | `tune()`: the two `.smi` files, progress by epoch, the model kept, the checkpoints cleaned up, `Cancelled(partial)` |
| `apps/table/generate/config.py`, `stage.py` | a `model` override: sampling reads it, a campaign *trains* it while the stock prior stays the anchor |
| `apps/table/tools/generate/models.py` | the fine-tuned models as a document part — by path, never in the document |
| `apps/table/tools/generate/tune_dialog.py` | Design ▸ Fine-tune… |
| `apps/table/tools/generate/models_panel.py`, `model_row.py` | the Models pane, and the Model row Generate and Optimize share |

## 1. Measured against the real install

REINVENT 4.9.34, WSL2 + CUDA on the Windows PC, through the shipped `runner.tune()`
(`scripts/review/generate_check.py --tune`, 2026-12-02). 194 molecules sampled from the de novo
prior, 175 trained on, 19 held back:

| Fine-tune | Epochs | Time | An epoch | Model | Kept |
|---|---|---|---|---|---|
| De novo (`reinvent_pubchem.prior`) | 10 | 38.8 s | **3.88 s** | 22 MB | epoch 1, loss 33.341 |
| Analogs (Mol2Mol, `pubchem_ecfp4…prior`) | 3 | 289.4 s | **96.45 s** | 77 MB | epoch 3, loss 3.073 |

Both models then sampled: 19 molecules from the fine-tuned de novo model in 4.3 s, 14 analogs of
the phase 0 seed from the fine-tuned Mol2Mol model in 8.0 s. That sampling run is the part of the
check that cannot be faked — a model file REINVENT could not read would fail only there.

**Analogs fine-tuning is twenty-five times the cost of de novo an epoch**, because Mol2Mol trains
on *pairs*: it indexes every pair of the input molecules inside the similarity window first, and
the transformer is the larger model. Ten epochs on a few hundred molecules is a quarter of an
hour, not a minute. The user guide says so.

De novo kept **epoch 1**, which is the right answer for that input and not a bug: the 175
molecules were an unrelated PubChem-like sample, so the validation loss was lowest before any
training had taken hold, and REINVENT logged its own "no clear minimum found" warning. On a real
series the minimum is later; the point of holding rows back is that chemsuite does not have to
guess which epoch that was.

## 2. There is no loss curve, deliberately

REINVENT's per-epoch loss never reaches the console. `runmodes/TL/learning.py` passes it to its
reporters, and the reporters are TensorBoard and a `[responder]` HTTP endpoint it POSTs JSON to —
nothing else. A curve would have meant one of:

- a tiny HTTP listener inside the worker (which runs in WSL beside REINVENT) to receive each
  epoch's JSON, or
- reading TensorBoard event files, which means a TensorBoard dependency on chemsuite's side.

Neither was built (decided with the user, 2026-12-02). Progress is epochs, which the console does
carry two ways: tqdm's bar, whose description REINVENT sets to `Epoch 3` (the worker reads its
child in text mode, so tqdm's `\r` updates arrive as ordinary lines), and a `… MiB GPU memory used
in epoch 3` line on CUDA. `epoch_of` matches either. The verdict at the end is REINVENT's own
line:

```
Best validation loss (33.341) was at epoch 1
```

`best_epoch_of` reads it, and that epoch's checkpoint is the model chemsuite keeps.

## 3. REINVENT will train on two molecules; chemsuite refuses under twenty

Measured on the real install: a de novo fine-tune of 3 molecules (2 trained on, 1 held back,
`batch_size` 50 — larger than the input) ran cleanly in 12.8 s, and 8 molecules in 6.8 s. So the
dialog's floor is **chemsuite's judgment, not REINVENT's limit**: a prior fine-tuned on a handful
of structures only learns to copy them. `FEWEST = 20` in `tune_dialog.py`, and the refusal says
"needs at least 20 structures to learn from" rather than pretending REINVENT would fail.

## 4. A checkpoint is the size of the prior, and REINVENT writes one every save epoch

`save_every_n_epochs` is not a cosmetic setting. On every save epoch REINVENT

- writes `<output_model_file>.<epoch>.chkpt`, 22 MB for de novo and 77 MB for Mol2Mol, and
- **samples a batch of molecules for its own report**, whether or not any reporter is listening
  (`learning.py` builds the report before it asks the reporters).

So saving every epoch of a 50-epoch Mol2Mol run would leave about 4 GB behind and pay for 50
sampling batches nobody reads. `tune.save_every` therefore spreads about ten saves over the run by
default, the dialog's "Measure every" is in More Options, and `runner._tuned` keeps one file: the
best epoch's checkpoint, renamed over `model.prior`, with every other checkpoint deleted. A
cancelled run keeps the last checkpoint it had reached, for the same reason a cancelled campaign
keeps its molecules — a chemist who stops at epoch 12 of 50 usually wants exactly that model.

`num_refs` is written as 0 always: it only feeds TensorBoard's similarity histogram, which is
never written, and upstream's own config warns to zero it above 200 molecules.

## 5. The model is in the cache, and the document holds the path

A fine-tuned model is 22 to 95 MB, so it cannot go in the document the way a QSAR model does.
The file is written under `<cache>/reinvent/models/<stamp>-<generator>/model.prior` and the
document keeps a `TunedModel` record: the path, the generator, the rows trained on, the epochs,
the epoch kept and its loss, the size. The consequences are honest and visible:

- a document opened on the other machine, or after the cache is cleared, lists a model whose file
  has gone. The Models pane says `(missing)` and the dialogs refuse to run it
  (`ModelChoice.problem`) rather than letting REINVENT fail halfway into a run;
- **Remove** takes a model out of the document and leaves the file alone — a run may be reading
  it, and another document may name the same path. **Save a Copy…** is how a model survives the
  cache being cleared.

Only models fine-tuned from the chosen generator are offered, because REINVENT reads a model's
vocabulary and architecture from the file: a Mol2Mol model cannot be sampled as a de novo one.

## 6. In a campaign the fine-tuned model is the agent, not the prior

`learn_paths` puts a chosen model in `agent_file` and leaves `prior_file` as the stock prior. The
prior is what the KL term pulls against, so a campaign that used the fine-tuned model as both
would have nothing to be pulled back towards and would drift. Sampling has no such term, so there
`model_file` simply becomes the fine-tuned model.

## 7. What is left of the REINVENT work

Nothing of phase 4 is outstanding, but these were never phase 4:

- **continuing a campaign from its checkpoint** (`use_checkpoint`, the checkpoint as `agent_file`;
  `Campaign.checkpoint()` already finds the file);
- **the other diversity filters** (`ScaffoldSimilarity`, `PenalizeSameSmiles`,
  `BitBirchDiversityFilter`), each needing a parameter of its own;
- **docking and route counts as endpoint kinds**, which cost seconds a molecule and so need a
  budget rather than a place in the objective's list; and whether REINVENT's own SynthSense/CAZP
  should point at the AiZynthFinder environment chemsuite already configures;
- the **five upstream defects** from phase 0, still unreported;
- **LibInvent and LinkInvent fine-tuning**, left out on upstream's own advice and needing a
  two-column input file chemsuite does not build.
