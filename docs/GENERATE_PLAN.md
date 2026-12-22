# Plan: generative design with REINVENT4 (drafted 2026-11-30)

> **Phase 0 is done (2026-12-01): [generate/phase0.md](generate/phase0.md).** REINVENT 4.9.34 is
> installed in WSL with CUDA and measured. The decision is **WSL + CUDA, no native Windows
> install**; all three open questions below (1, 2, 3) are answered there. Phase 1 offers **four**
> generators — Analogs (Mol2Mol), R-groups (LibInvent), Linker (LinkInvent), de novo — all four
> verified by sampling. Phase 2's bridge is proven end to end: a 25-step RL run scored by
> chemsuite's own interpreter, 0.32 s a step for the bridge. §3 and §8 below are superseded by
> that file; the rest of this plan stands, with the extra requirements phase 0 found listed in
> its §7.
>
> **Phase 1 is done (2026-12-01): Design ▸ Generate…**, built as §4 describes with three
> deviations worth recording. The kit has no `OutputChoice`, so the output is a `Segmented`.
> There is no separate scaffold or warheads text field: all four generators take their input
> from the table's rows, which is what REINVENT itself does (it reads a file of scaffolds or
> warhead pairs), and what every other tool in the app does. And `chemsuite/apps/table/generate/worker.py`
> is in `test_architecture.py`'s `POPEN_MODULES`, agreed with the user: its `Popen` is inside the
> script that runs in REINVENT's interpreter, where `core.jobs.children` cannot be imported.

Named for the feature, not the vendor, like `RETRO_PLAN.md` (AiZynthFinder) and
`SIMULATE_PLAN.md` (OpenMM). Scope agreed in-session: **phases 1 and 2 in detail** (sampling,
then the chemsuite scorer bridge), phases 3 and 4 sketched.

## 1. Goal and ground rules

A chemist picks a row and asks for analogs, or marks a scaffold's attachment points and asks
for R-groups: chemsuite drives a local REINVENT4 install and opens the generated molecules as a
new table, where every chemical-space view, model and plot already in the app applies to them.
Then chemsuite becomes the *objective*: its QSAR models, pKa, alerts and docking
score a REINVENT run through REINVENT's own `ExternalProcess` component.

- **Its own interpreter, always.** REINVENT4 pins `torch==2.13.0` (CUDA/ROCm/XPU/CPU wheels
  from their own index). Torch never enters the app (`CLAUDE.md`), so REINVENT is a third
  external environment beside OpenMM and AiZynthFinder: a path in Settings ▸ External with a
  **Test** button, and a subprocess. No REINVENT code is vendored and nothing is imported.
- **Local only.** Models and priors are files on this machine. The `REST` scoring component and
  the remote logger are never configured; `tb_logdir` stays inside our cache folder.
- **We write the config.** REINVENT is driven by TOML (`reinvent [-d cpu] [-l log] run.toml`;
  JSON and YAML also accepted). chemsuite generates the TOML from a kit dialog with a small
  opinionated surface — never a config editor, never a text box of keys.
- **Licences.** REINVENT4 is Apache-2.0 (AstraZeneca); the priors are Apache-2.0,
  © 2025 AstraZeneca, on Zenodo (`10.5281/zenodo.15641296` → record 20701824, v2, 534.6 MB,
  per-file md5 published). Separate processes exchanging JSON and CSV, so there is no linking
  question. **Never** install the `openeye` extra (proprietary, ROCS) or the `isim` git extra
  (licence unverified), and never build a feature on either.

## 2. What REINVENT gives us, and what we already have

| | REINVENT4 | chemsuite today |
|---|---|---|
| Generators | Reinvent (de novo), LibInvent (R-groups on a `*`-marked scaffold), LinkInvent (a linker between two `\|`-separated warheads), Mol2Mol (similar molecules), Pepinvent (peptides) | reaction enumeration, fragment recombination, the sketcher |
| Objectives | ~60 RDKit/similarity/alert components, ChemProp, Qptuna, Maize, DockStream | QSAR `.csqm` zoo, Uni-pKa, sites of metabolism, descriptors, alerts, medchem filters, Vina + meeko |
| Aggregation | `geometric_mean`/`arithmetic_mean` over weighted endpoints with `sigmoid`, `double_sigmoid`, `step`, `value_mapping` transforms | `apps/table/tools/mpo` weighted desirability |
| Looking at the output | a CSV and TensorBoard | TMAP, GTM, SOM, PCoA, CSNs, scaffold tree, activity cliffs, Free-Wilson, the Protein Viewer |

The division of labour writes itself: **REINVENT generates, chemsuite scores and looks.** The
bridge in both directions is a process boundary carrying SMILES and JSON, which is also what
keeps torch out of the app and GPL code out of REINVENT's interpreter.

## 3. Phase 0 — measure the environment before anything is promised

Their README: "The Linux version is fully validated… Windows is less well tested and therefore
support limited"; a GPU is "not strictly necessary but strongly recommended", less so for RL
"because most scoring components run on the CPU". So the first step is measurement, not code.

1. Install REINVENT4 twice on the PC: native Windows (CPU wheel, and CUDA if the card allows)
   and in WSL, and record install size, import time and `reinvent --version`.
2. Fetch the priors (534.6 MB) by hand once; **resolve the prior gap**: the configs name
   `priors/reinvent.prior`, `mol2mol_scaffold_generic.prior` and
   `mol2mol_medium_similarity.prior`, and the Zenodo v2 record holds none of them (it has
   `reinvent_pubchem.prior`, `libinvent.prior`, `linkinvent.prior`, `pepinvent.prior`, two
   `*_transformer_pubchem.prior` and the ECFP4 dict vocab). `reinvent/prior_registry.py` is a
   404 on `main`, so the installed package's dot-notation registry is the only source of truth
   for what a shipped prior is called. **Which generators phase 1 offers is decided here.**
3. Time one sampling run (1,000 molecules) and one 25-step staged-learning run on each
   install, CPU and GPU, and write the numbers into this file.
4. Test cancel: Ctrl-C writes a checkpoint; a terminated Windows child receives no Ctrl-C
   without `CREATE_NEW_PROCESS_GROUP` + `CTRL_BREAK_EVENT`. Record what survives each way.

Deliverable: a measured table in §3 and a decision on native-vs-WSL. The WSL path has
precedent (`openmm_wsl_python`) and costs path translation at the boundary for every file.

## 4. Phase 1 — Design ▸ Generate… (sampling)

New Qt-free package `chemsuite/apps/table/generate/`:

- `config.py` — the run's options as a frozen dataclass, and the TOML it renders
  (`run_type = "sampling"`, `[parameters]` with `model_file`, `smiles_file`, `num_smiles`,
  `unique_molecules`, `randomize_smiles`, `sample_strategy`, `temperature`, `output_file`).
  Refuses a config that would reach the network or write outside the run folder.
- `priors.py` + `download.py` — the Zenodo files, pinned by size and md5 (SHA-256 where we can
  compute one), `.part` + rename + resume, through `core/download.py` like `apps/table/retro/download.py`.
- `runner.py` — one run in a scratch folder under `ctx.cache_folder`: write the TOML and the
  seed `.smi`, start the process through `core/jobs`, stream the log for progress, and read the
  CSV when it exits. Cancel terminates and keeps whatever the CSV holds.
- `result.py` — the CSV to rows: SMILES, NLL, and the input it came from. Column names are
  undocumented, so they are read from the header, never assumed.

New `chemsuite/apps/table/tools/generate/` with one kit dialog (Input / Method / Output):

| Input | Method | Output |
|---|---|---|
| the selected rows' structure column, or a scaffold typed/sketched with `*` | Analogs (Mol2Mol), R-groups (LibInvent), Linker (LinkInvent) — only the ones phase 0 found a prior for | how many per input; a new table, or appended rows |

Generated molecules go to `ctx.open_table`, so they arrive as a document with the whole app
pointed at them. A cancelled run still opens what it sampled.

Plumbing: `generate_python` (and, if phase 0 says so, `generate_wsl_python`) in
`core/external_tools.py` with a `probe` in `apps/table/generate/runner.py`; `envs/reinvent-*.yml` beside
the OpenMM ones; a **Design** menu in the shell.

## 5. Phase 2 — chemsuite as the objective

**Done 2026-12-01 ([generate/phase2.md](generate/phase2.md)), and one decision below is
reversed on measured grounds.** The objective is *not* rendered as REINVENT transforms: its
registry has no linear ramp, so the `maximize`/`minimize` curves cannot be expressed at all.
Each endpoint's desirability is computed in chemsuite instead and sent as its own property, with
REINVENT's `[stage.scoring]` block holding only the weights and the mean — exact rather than
approximate, and chemsuite stays one ordinary component beside REINVENT's own. The rest of this
section held up: the scorer CLI, the endpoint list, and the cost (0.92 s a step of bridge).

REINVENT's `ExternalProcess` component runs an executable, writes SMILES on stdin and reads
`{"payload": {"<property>": [score, …]}}` on stdout. So:

- `chemsuite/apps/table/generate/score.py` — a small CLI (`python -m chemsuite.apps.table.generate.score <spec.json>`)
  run in **chemsuite's own interpreter**: it loads a saved objective and scores a batch of
  SMILES. It must stay import-light (numpy, RDKit, `apps/table/qsar/apply`) and must not touch Qt: the
  import-boundary test covers that.
- The objective is an **MPO profile**, saved once and rendered twice: as the table column
  `apps/table/tools/mpo` already produces, and as REINVENT's `[stage.scoring]` block (weights,
  `geometric_mean`, and our desirability curves mapped onto their `sigmoid`/`double_sigmoid`/
  `step`/`value_mapping` transforms, with anything that does not map refused rather than
  approximated). This is the piece that keeps the RL dialog down to "pick a profile".
- Endpoints available on day one: `apps/table/qsar/apply` `.csqm` models (~13 ms/row, the right shape for
  a per-step scorer), Uni-pKa, descriptors, alerts and medchem filters. Vina
  docking and AiZynthFinder route counts come later, as their own endpoint kinds, because each
  costs seconds per molecule and needs its own budget.
- A `scoring` run of REINVENT itself is **not** wrapped: we already score molecules better in
  our own table.

Measured before it ships: scorer throughput per batch, and the per-step overhead it adds.

## 6. Phase 3 — staged learning, as built

**Done 2026-12-02 ([generate/phase3.md](generate/phase3.md)).** Design ▸ Optimize… collects the
objective in a grid of its own (the MPO dialog's, with the first cell naming what to *compute*
rather than a table column), runs the campaign through `runner.learn()`, and the Campaign pane
draws the score curve from REINVENT's own per-step log line while the run goes. The campaign is a
document part, so it outlives the pane and comes back with the document. The molecules reach the
table **once, at the end** — the best unique ones by score, `Keep best` of them — rather than
streaming step by step: a step's rows are mostly duplicates of the step before, and one table
write is one undo step. The score curve is drawn in the pane rather than as a plot kind, because
the molecules are in no table until the campaign ends; afterwards the table's own plots do more
(`Score` against `Step`, colored by any endpoint).

Left for later, deliberately: **continuing a campaign from its checkpoint** (`use_checkpoint` with
the checkpoint as `agent_file`, which `Campaign.checkpoint()` already finds), and the three
diversity filters that need a parameter of their own. Both landed in phase 6.

The sketch this replaced:

- **Phase 3, staged learning.** `run_type = "staged_learning"` with `prior_file`/`agent_file`,
  `[learning_strategy]` (`dap`, `sigma`, `rate`), an optional `[diversity_filter]`
  (`IdenticalMurckoScaffold` and friends, `bucket_size`, `minscore`), `[[stage]]` with
  `max_steps`/`max_score`/`min_steps`/`chkpt_file`, and `[stage.scoring]` from phase 2. The
  campaign is a **document part** (`ToolContext.document_part`) so it is saved whether or not
  the panel is open; the score curve is one of our own plots, not TensorBoard; molecules stream
  into the table as the summary CSV grows. The interesting view is the run projected onto the
  training set's GTM/TMAP landscape — did it leave the series?
- Later or never: `enumeration` (peptide variants) is a nicety; their `data_pipeline` is
  skipped, we have our own standardizer.

## 6a. Phase 4 — transfer learning, as built

**Done 2026-12-02 ([generate/phase4.md](generate/phase4.md)).** Design ▸ Fine-tune… trains a prior
on the rows a chemist chose through `runner.tune()`, and Generate and Optimize gain a **Model** row
that runs the result in the prior's place — as `model_file` when sampling, and as `agent_file` with
the stock prior still the anchor in a campaign. **De novo and Analogs only**, on upstream's own
advice about LibInvent and LinkInvent. A tenth of the rows is held back by default, because
REINVENT names the epoch that trained best only when it has a validation set — and that epoch's
checkpoint, not the last one, is the model chemsuite keeps; every other checkpoint is deleted,
since each is the size of the prior. There is **no loss curve**: REINVENT's per-epoch loss reaches
only TensorBoard or a `[responder]` URL, so progress is epochs (tqdm's own bar, or CUDA's
per-epoch memory line) and the verdict is its closing "best validation loss" line. The model file
lives in the cache and the document keeps the **path**: at 22 to 95 MB it cannot live in the
document, so a cleared cache or another machine leaves it listed and missing, which the Models
pane says and the dialogs refuse.

Left for later, deliberately: LibInvent/LinkInvent fine-tuning. The other two landed in phase 6.

## 6b. Phase 5 — REINVENT's own scoring components, as built

**Done 2026-12-04 ([generate/phase5.md](generate/phase5.md)).** A fifth **Kind** in the objective
grid, **REINVENT**, names one of 45 of its own scoring components, which sit in `[stage.scoring]`
beside the single `ExternalProcess` block that is chemsuite; More Options gained the **Must
contain** penalty, which is not an endpoint because REINVENT applies it to the whole score.

What made one grid serve both sides: chemsuite's desirability curves and REINVENT's transforms
are the **same functions** for five of seven shapes, with
`k = 2·ln(99)·steepness / (10·ln 10)` — measured against the install's own transform objects
(deviation ≤1.5e-7, ≤1e-4 for the double sigmoid) and again against a rewrite of its formulas in
`tests/apps/table/generate/test_scoring.py`, which needs no REINVENT. The soft linear ramps and `gaussian`
have no counterpart and are refused rather than approximated.

Left out, and why: the **reaction filter** wants retro reaction SMARTS (`product >> a.b`) while
chemsuite's named templates run forwards, so it has a data model and no UI — a question for the
user. Every component not offered carries its reason in `NOT_OFFERED`.

## 6c. Phase 6 — the rest of staged learning, as built

**Done 2026-12-04 ([generate/phase6.md](generate/phase6.md)).** The **Strategy** combo, all five
diversity filters with only the rows each one reads, **inception** filled from the document's own
rows, and **Continue** in the Campaign pane, which hands REINVENT a campaign's `learning.chkpt`
as the agent and brings its diversity-filter memory back with it. Twelve new config shapes were
validated by REINVENT's own pydantic model before any GPU time.

Two latent crashes were fixed in passing, each one REINVENT only raises after start-up: a
one-step campaign wrote `min_steps = 1, max_steps = 1`, which it rejects, and inception molecules
carrying REINVENT's markup raised `unknown token *` from the prior's vocabulary.

## 7. Testing

Two by-hand scripts stand outside the suite, since REINVENT is never installed on CI:
`scripts/review/generate_check.py` drives `chemsuite/apps/table/generate` against a real install, and
`scripts/review/generate_gui_check.py` drives the dialogs and panes on a real window against the
same install, rendering each one to a PNG. Both are run when the supported REINVENT version moves.

REINVENT can never be installed on CI, so every test uses the `tests/apps/table/retro/fake.py` pattern: a
shim interpreter on PATH that recognises our TOML, writes a recorded CSV and emits recorded log
lines, including a run that fails mid-way and a run that is cancelled. Mirrored as
`tests/apps/table/generate/` and `tests/apps/table/tools/generate/`. The scorer CLI is tested directly, both as a
module and through a real pipe, since REINVENT's end of it cannot be.

## 8. Open questions

1. Which priors actually exist under which names (phase 0, step 2) — this gates phase 1's
   generator list.
2. Native Windows or WSL (phase 0, step 1), and whether a GPU is worth requiring for phase 4.
3. Whether a cancelled staged-learning run can keep its checkpoint on Windows.
4. Whether REINVENT's SynthSense/CAZP component should be pointed at the AiZynthFinder env we
   already have configured, or whether route counts come through our own scorer instead. (Still
   open after phase 5, which offers neither.)
4a. Whether the reaction filter gets a plain text box for retro reaction SMARTS, or a second
   template set written for the purpose (phase 5).
5. ~~Whether generated molecules default to a new document or to appended rows.~~ **Answered
   2026-12-02: a new window**, which is what Generate, Optimize and the panes' Open Molecules all
   do; adding to the table you started from stays as the other choice in the Output section.
