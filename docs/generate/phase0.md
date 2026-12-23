# REINVENT4 phase 0: measuring the environment (started 2026-12-01, Windows PC)

Phase 0 of [GENERATE_PLAN.md](../GENERATE_PLAN.md): install REINVENT4, find out which priors
exist, time a sampling run and a short staged-learning run, and settle cancel behavior. No app
code is written until this file has numbers in it.

**The PC:** RTX 4070 (12 GB, driver 560.94, CUDA works inside WSL2), 6 physical cores / 12
threads, 32 GB RAM. WSL2 Ubuntu 26.04 with miniconda at `/home/hp/miniconda3` and 886 GB free;
native Windows has Python 3.11/3.12 and 79 GB free on C:. Decision this session: measure
**WSL + CUDA first**, and only install natively if WSL proves unworkable.

## 1. Install (WSL, conda env `reinvent4`, Python 3.11)

REINVENT4 at `~/reinvent/REINVENT4`, commit `0f075b3` (2026-11-06, `main`).

The install is **not** what the plan assumed. There is no PyPI package: it is a git clone plus
`python install.py <processor> [-d PKGS …]`, which only computes a pip command line.

- Argument order matters: `-d` takes `nargs="+"`, so `install.py -d none cu126` fails with
  `invalid choice: 'cu126'`. The processor type is positional and must come first:
  `python install.py cu126 -d none`.
- **`-d` must always be given.** The default is `all`, which is `reinvent[openeye,isim,pumas]`
  plus `chemprop2` — and `openeye` (proprietary) and `isim` (git, license unverified) are both
  forbidden by `CLAUDE.md`. `-d none` installs plain `.` with no extras.
- Processor types: `cu126`, `rocm6.4`, `xpu`, `cpu`, `mac`. Everything but `mac` adds
  `--extra-index-url https://download.pytorch.org/whl/<processor>`.
- Extras defined upstream: `pumas`, `chemprop1`, `chemprop2`, `openeye`, `isim`, `bitbirch`
  (`bblean`, a diversity filter), and `all`. Only `-d none` is used here.
- `torch==2.13.0` and an unpinned `torchvision` are hard dependencies; Python `>=3.11`.
- **`-d none` installs a broken REINVENT.** `reinvent/runmodes/utils/plot.py` does
  `from scipy.stats import gaussian_kde`, but **scipy is not in `[project.dependencies]`** — it
  only reaches the environment transitively through one of the extras, so with no extras even
  `reinvent --version` dies with `ModuleNotFoundError: No module named 'scipy'`. An explicit
  `pip install scipy` fixes it, and chemsuite's `envs/reinvent-*.yml` must list scipy itself
  rather than trust upstream's dependency list. Worth reporting upstream.

Measured (WSL, cu126, `-d none` + scipy):

| | |
|---|---|
| `python install.py cu126 -d none` | 3 m 54 s wall (59 s user — nearly all of it download) |
| version | `REINVENT 4.9.34 (C) AstraZeneca 2017, 2023 using PyTorch 2.13.0+cu126` |
| conda env on disk | **7.0 GB** (181 MB for bare Python 3.11; torch and `cuda-toolkit-12.6.3` are the bulk) |
| `import reinvent` | 1.38 / 1.39 / 1.51 s |
| CUDA | `torch.cuda.is_available()` → True, `NVIDIA GeForce RTX 4070`, torch CUDA 12.6 |

7 GB per environment is the number that decides against installing it twice casually.

## 2. The priors, and the prior gap (settled)

The registry the README points at (`reinvent/prior_registry.py`) does not exist; it is
**`reinvent/utils/prior_registry.py`**, and it reads

```python
if "REINVENT_PRIOR_BASE" in os.environ:
    PRIOR_BASE = pathlib.Path(os.environ["REINVENT_PRIOR_BASE"])
else:
    PRIOR_BASE = pathlib.Path(reinvent.__file__).parents[1] / "priors"
```

That looked like the hook chemsuite wanted — priors in our own cache folder, named by key. **It
is not: the registry is unreachable dead code in 4.9.34.** Sampling's `model_file` and staged
learning's `prior_file`/`agent_file` are all typed `ExistingFilePath`, whose validator
(`reinvent/validation.py`) is a plain `Path(v).is_file()` check, and pydantic runs it *before*
`resolve_model_filename` is ever called. So every dot-notation key dies at validation:

```
parameters.model_file
  Value error, File not found: '.libinvent' [type=value_error, input_value='.libinvent']
```

Measured, not reasoned: `.libinvent`, `.linkinvent` and `.m2m_similarity` all failed this way
with the files present and `REINVENT_PRIOR_BASE` set. **chemsuite therefore writes absolute
prior paths into every config**, which costs nothing — the priors still live in our cache
folder, we just name them in full — and `REINVENT_PRIOR_BASE` is irrelevant to us. Third
upstream defect of the session, and the one most worth reporting, since the README documents
the feature.

The nine registry keys, against Zenodo record 20701824 (v2, 2026-06-15, Apache-2.0,
© Löffler/AstraZeneca, concept DOI `10.5281/zenodo.15641296`, 7 files, 534,634,123 bytes):

| key | filename it wants | on Zenodo v2? |
|---|---|---|
| `.reinvent` | `reinvent.prior` | **no** (`reinvent_pubchem.prior` is, 23,528,840 B) |
| `.libinvent` | `libinvent.prior` | yes, 94,756,131 B |
| `.linkinvent` | `linkinvent.prior` | yes, 94,754,999 B |
| `.m2m_high` | `mol2mol_high_similarity.prior` | **no** |
| `.m2m_medium` | `mol2mol_medium_similarity.prior` | **no** |
| `.m2m_mmp` | `mol2mol_mmp.prior` | **no** |
| `.m2m_scaffold` | `mol2mol_scaffold.prior` | **no** |
| `.m2m_scaffold_generic` | `mol2mol_scaffold_generic.prior` | **no** |
| `.m2m_similarity` | `pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior` | yes, 81,205,029 B |

Zenodo also holds three files no registry key names: `pepinvent.prior` (79,930,042 B),
`libinvent_transformer_pubchem.prior` (80,297,026 B) and
`linkinvent_transformer_pubchem.prior` (80,162,056 B).

**So the five named Mol2Mol similarity priors are not public.** The only public Mol2Mol-shaped
model is `.m2m_similarity` (the PubChem ECFP4 one), and whether it samples useful analogs is the
question that decides phase 1's headline feature ("give me analogs"). To be measured in §4.

Every file carries a published md5; sizes and md5s above come from the Zenodo API, and the
SHA-256 we pin ourselves is computed on download (§2a).

### 2a. Downloaded and verified

All 7 files fetched into `~/reinvent/priors` (510 MiB on disk), each md5 matching Zenodo's
published value. The SHA-256s below are ours to pin, computed on download:

| file | bytes | sha256 |
|---|---|---|
| `libinvent.prior` | 94,756,131 | `03e6cbe8a53e59a4ac3aa6728d041f1957bdd07b5eefdf2cfc5c8591036075af` |
| `libinvent_transformer_pubchem.prior` | 80,297,026 | `4876dc45f1362d434b03ff4df2ad43f59f7721b93d6bd16f51374c93975bf3f2` |
| `linkinvent.prior` | 94,754,999 | `3b8ac84f77c2c6b40f4c43aaf472f6d798ed906a37fbeb43f6648769b61f454b` |
| `linkinvent_transformer_pubchem.prior` | 80,162,056 | `3c79ee1b5e7d48d381d1e24b0ef77cc318b091abd100963cb334ecca63384320` |
| `pepinvent.prior` | 79,930,042 | `4dd907a2ae4a2cfeb3d68d3c378e2073c4717f2f690b2e1e3d508f585dd2d823` |
| `pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior` | 81,205,029 | `3bdf03adb4e77f21a1d344adcb8b2e18f06004cf9b9f276e412c5a7c4468ea31` |
| `reinvent_pubchem.prior` | 23,528,840 | `fe8cd1678452ad292a8f93e97cb19a85959b729e17113e157180d5e69ae89ef3` |

## 3. The CLI and the config surface (read from `configs/`, commit `0f075b3`)

`reinvent [-f toml|json|yaml] [-d cuda|cpu] [-l log] [--log-level …] [-s seed] [-V] FILE`.
Sampling TOML, as the example gives it:

```toml
run_type = "sampling"
device = "cuda:0"
json_out_config = "_sampling.json"   # writes the parsed TOML back out as JSON

[parameters]
model_file = "priors/reinvent.prior"
smiles_file = "scaffolds.smi"        # LibInvent: scaffolds with attachment points;
                                     # LinkInvent: two warheads per line, '|'-separated;
                                     # Mol2Mol/Pepinvent: one compound per line
sample_strategy = "beamsearch"       # multinomial | beamsearch (Mol2Mol, Pepinvent)
temperature = 1.0                    # multinomial only
tb_logdir = "tb_logs"                # kept inside our run folder, never elsewhere
output_file = "sampling.csv"
num_smiles = 157                     # per input SMILES
unique_molecules = true
randomize_smiles = true
```

### 3a. Validation rules worth enforcing before we launch anything

REINVENT validates the whole config with pydantic and then exits non-zero, which from the app's
side is a job that fails seconds after the chemist pressed OK. Every rule found here belongs in
`apps/table/generate/config.py`, surfaced as `ToolDialog.problem()` instead:

| rule | what it says |
|---|---|
| `model_file` / `prior_file` / `agent_file` | must be an existing file; registry keys are rejected (§2) |
| `max_score` | `Input should be less than or equal to 1` |
| `min_steps` vs `max_steps` | `min_steps (25) must be less than max_steps (25)` — strictly less |

| extra keys | forbidden outright: `[parameters → unique_sequences] Extra inputs are not permitted` |

A config that fails validation still costs ~4 s of torch import before it reports, so catching
these in the dialog is worth real time, not just manners.

**Their own example configs do not validate against their own code.** `configs/staged_learning.toml`
sets `unique_sequences = true` (commented "only here for backward compatibility") and the
validator rejects it as an extra input; the same file's `min_steps = 25` / `max_steps = 100`
happens to pass only because the numbers differ. Since the schema forbids extra keys, **the set
of keys chemsuite may emit is version-specific**, and the examples cannot be trusted as the
reference. Two consequences for phase 1:

1. We pin the REINVENT version we support, record it, and test the TOML we generate against
   that version — the fake interpreter in `tests/apps/table/generate/` cannot catch a schema change, so
   there is a real-install check that is run by hand when the pin moves.
2. Settings ▸ External's **Test** button should do more than `--version`: a one-molecule
   sampling run proves the install, the prior path and the schema all at once, for a few
   seconds of the chemist's time.

## 4. Sampling and staged-learning timings

All on CUDA (RTX 4070), `-d cuda`, REINVENT 4.9.34.

| run | asked | got | wall | max RSS |
|---|---|---|---|---|
| de novo, `reinvent_pubchem.prior` | 1,000 | **970** unique | **138.2 s — see §4c, a cold-start artifact; 4.8–5.4 s warm** | 1.32 GB |
| Pepinvent, 7 seeds | 100 | 97 | 8.3 s | 1.56 GB |
| LibInvent, 2 scaffolds | 100 each | 192 | 35.1 s | 1.46 GB |
| LinkInvent, 1 warhead pair | 100 | 94 | 16.0 s | 1.40 GB |
| **Mol2Mol, 2 seeds, multinomial** | 100 each | **156** | **18.7 s** | 1.50 GB |
| Mol2Mol, 2 seeds, beamsearch | 100 each | 164 | 8.1 s | 1.61 GB |
| LibInvent transformer prior | 100 each | 172 | 11.0 s | 1.52 GB |

### 4a. The analog gap is survivable (the finding phase 1 hung on)

**`pubchem_ecfp4_with_count_with_rank_reinvent4_dict_voc.prior` is a working Mol2Mol model**, so
"give me analogs" ships even though all five named `mol2mol_*_similarity` priors are missing. It
emits a `Tanimoto` column against the input, and the analogs are sensible — for
`O=S(=O)(c1cccc2cnccc12)N1CCCNCC1` (CHEMBL38380) multinomial returned ring-expanded and
ring-contracted homologs and an N-acyl variant at Tanimoto 0.54–0.84.

So phase 1 can offer **four** generators, every one verified here: Analogs (Mol2Mol), R-groups
(LibInvent), Linker (LinkInvent) and de novo (Reinvent). Pepinvent also works but is out of
scope for a small-molecule workbench.

Three behaviors the dialog and `result.py` must handle:

- **Beamsearch returns the input molecule itself as its top hit** (Tanimoto 1.0, NLL 2.29).
  Phase 1 drops rows identical to their input, or the chemist gets their own compound back.
- Each generator's extra columns are worth keeping as table columns, not discarding: LibInvent
  gives `Scaffold` and `R-groups`, LinkInvent `Warheads` and `Linker`, Mol2Mol `Input_SMILES`
  and `Tanimoto`. `Input_SMILES` is how a generated row is linked back to the row it came from,
  which is what the plan wanted for provenance.
- **The transformer priors emit atom-map numbers** in their SMILES
  (`[CH3:0][CH2:0]c1ccc2cncc(...)`), which would have to be stripped. `libinvent.prior` does
  not, so phase 1 uses the plain priors and ignores the two `*_transformer_pubchem` files.
- Mol2Mol and the transformer priors warn that `randomize_smiles` was requested but the model
  was not trained for it, and silently force it off. chemsuite must not set it for those
  generators, rather than let REINVENT correct us.

Notes that matter for phase 1:

- **`num_smiles` is per input SMILES**, and `unique_molecules = true` dedupes afterwards, so the
  row count is always a little under what was asked (970 of 1,000). The dialog must not promise
  an exact count.
- **The CSV header really does vary by generator**, as the plan assumed. De novo gives
  `SMILES,SMILES_state,NLL`; Pepinvent gives
  `SMILES,SMILES_state,Masked_input_peptide,Fillers,NLL,Filler_1,Filler_2` — a variable number
  of `Filler_N` columns. `result.py` reads the header and never assumes.
- `SMILES_state` is `1` for the rows that parsed; it is the validity flag to filter on.
- A de novo network is 5,880,195 parameters, Pepinvent 17,397,035.
- 138 s for 1,000 de novo molecules on a 4070 is the number the dialog's expectations are built
  around: this is a minutes-long job, so it belongs in `core/jobs` with a cancel, never modal.

### 4b. Staged learning, and phase 2 proven end to end

A 25-step `staged_learning` run on the de novo prior, `batch_size = 64`, `dap`, σ 128, scored
**entirely by chemsuite's own Windows interpreter** through `ExternalProcess` — a stand-in
`score.py` that reads SMILES on stdin and returns RDKit QED. It works, and it learns: step 1
score 0.59 → step 25 score 0.74, validity 98–100%.

| | 25 steps | per step |
|---|---|---|
| built-in `QED` component | 12 s (20.2 s wall with start-up) | 0.48 s |
| our `ExternalProcess` scorer, Windows `.venv` python from WSL | **20 s** | **0.80 s** |
| **the bridge's share** | **8 s** | **0.32 s** |

**0.32 s per step is the real cost of scoring an RL run from chemsuite** — about 2.7 minutes
over a 500-step campaign, against the ~42 minutes §6b's cold measurement implied. Phase 2 is
affordable, and the plan's design needs no change on performance grounds.

The summary CSV shows how our endpoints surface, which is what phase 3's table streaming reads:

```
Agent,Prior,Target,Score,SMILES,SMILES_state,chemsuite QED,chemsuite QED (raw),seconds (chemsuite QED),step
```

The endpoint's name becomes a column, with a `(raw)` column beside it for the untransformed
value, and **each metadata list becomes its own column** too — so per-endpoint desirabilities
sent as metadata arrive in the CSV for free, one column each, already aligned to the molecule.
1,600 rows for 25 × 64, so every sampled molecule is in there, not just the kept ones.

### 4c. No GPU is needed for sampling, and the first run after install is slow

The CPU run came in at 26 s against the GPU's 138 s, which was absurd enough to re-measure.
Same config, 1,000 de novo molecules, run repeatedly:

| | first run of the session | repeat | repeat |
|---|---|---|---|
| `-d cuda` | **138.2 s** | **5.38 s** | **4.81 s** |
| `-d cpu` | 26.1 s | 9.51 s | |

**The 138 s was one-time CUDA warm-up, not sampling.** A 3.0 MB PTX JIT cache appears at
`~/.nv/ComputeCache` after the first run, and every later run hits it; peak reserved GPU memory
is only 186 MiB, so the work itself is tiny. The CPU run's 26 s → 9.5 s improvement is the
23.5 MB prior landing in the page cache.

Two conclusions, and the first reverses what a single measurement would have said:

1. **A GPU is not needed for phase 1.** Warm, the GPU is ~2× faster (4.8 s vs 9.5 s) on a job
   that takes seconds either way. Sampling is comfortable on CPU, so **the Mac can run phase 1**
   without CUDA, and `-d cpu` is a fine default where no GPU is found. Upstream's "strongly
   recommended" GPU is about transfer learning (phase 4), which phase 0 did not test.
2. **The first run after an install costs minutes, later runs seconds.** The app must not show
   that as typical, and Settings ▸ External's **Test** button (§3a) is the right place to pay it
   once, deliberately, while the chemist is already waiting on a setup step.

This is also a caution about every number above: the per-generator timings in §4 each include
~4–5 s of fixed interpreter and model start-up, so they compare generators fairly but overstate
the marginal cost of more molecules.

### 4d. What LibInvent accepts as a scaffold (measured 2026-12-02, after phase 4)

§4 above records "LibInvent, 2 scaffolds, 100 each, giving 192" but not what those scaffolds
looked like, so two things phase 1 built on were never measured: how the attachment points are
marked, and how many there must be. `seed_problem` has refused a scaffold carrying fewer than two
`*` characters since phase 1, and nothing established that REINVENT wanted that.

Both measured with `scripts/review/libinvent_scaffold_check.py` (REINVENT 4.9.34, WSL + CUDA,
`--per-input 20`). Seeds reach the model exactly as typed, since `render_seeds` writes them
verbatim.

**Notation makes no difference, because REINVENT discards the atom map numbers.** One scaffold in
four spellings, all 20 of 20:

| seed | `Scaffold` as REINVENT echoed it |
|---|---|
| `[*:0]Cc2ccc1cncc(C[*:1])c1c2` (§4's own markup) | `c1ncc(C[*])c2cc(C[*])ccc12` |
| `[*:1]Cc2ccc1cncc(C[*:2])c1c2` (what the sketcher writes) | `c1ncc(C[*])c2cc(C[*])ccc12` |
| `[*]Cc2ccc1cncc(C[*])c1c2` | `c1ncc2ccc(C[*])cc2c1C[*]` |
| `*Cc2ccc1cncc(C*)c1c2` | `[*]Cc1cc2c(C[*])cncc2cc1` |

Two consequences. A core drawn in the sketcher
(`chemsuite.apps.table.reactions.rgroup_library.core_from_drawing` numbers from 1) needs **no renumbering**
before it is written as a seed. And a chemist **cannot** steer which substituent lands at which
position by numbering the points: the numbers are decoration, so the user guide must not imply
otherwise. The `[*:0]` in `generate_check.py`'s `SEEDS` is therefore arbitrary, not required.

**One attachment point works, and so do three.** The same benzamide core at each count, in both
numbering styles:

| positions asked | molecules of 20 | groups fitted per molecule | `seed_problem` before this |
|---|---|---|---|
| 1 | 20, 20 | 1 | **refused** |
| 2 | 19, 17 | 2 | accepted |
| 3 | 18, 20 | 3 | accepted |

Every molecule carried exactly as many groups as there were positions, and the one-point molecules
are sensible substitutions on a fixed core (`[*:1]c1ccc(C(=O)N)cc1` gave `CN(C)c1ccc(C(N)=O)cc1`,
`NC(=O)c1ccc(CCl)cc1`, an aminopyrimidine). **The two-point floor was ours, not REINVENT's**, and
there is no ceiling at two either. Growing one substituent off a fixed core is an ordinary
LibInvent job, and refusing it cost chemists a common use of the generator.

This also confirms that REINVENT separates the `R-groups` cell with a pipe, which phase 1 assumed
without recording: the fitted-group counts matched the positions asked for in all ten runs.

## 5. Cancel and checkpoint

A 500-step run interrupted after 45 s, once with SIGINT and once with SIGTERM. **Both keep
everything**, which settles the plan's open question 3:

| signal | steps reached | checkpoint | summary CSV | exit code |
|---|---|---|---|---|
| SIGINT (Ctrl-C) | 219 | `cancel-INT.chkpt`, 23.5 MB | 14,016 rows | 1 |
| SIGTERM | 225 | `cancel-TERM.chkpt`, 23.5 MB | 14,400 rows | 1 |

`runmodes/handler.py` installs a handler for both: `Received exception ('Signal 15'): saving
checkpoint and then terminate`, raising `StageInterruptedUncontrolled`. **SIGTERM mattering is
the good news** — that is what `subprocess.terminate()` sends on POSIX, so chemsuite's ordinary
cancel path gets a checkpoint without any Ctrl-C machinery.

Two things the runner must get right:

- **A cancelled run exits 1**, exactly like a crash. The runner must remember that *it* asked
  for the cancel and report "cancelled, 14,016 molecules kept" rather than a failure. Nothing in
  the exit code distinguishes the two.
- The CSV is complete up to the last finished step, so `keep_partial=True` is the right behavior
  here — and unlike the per-row tools, a cancelled RL campaign has a genuinely useful partial
  result.

### 5a. The prior fails REINVENT's own hash check (a trap for log parsing)

Every single run logs this, twice, as `ERROR`, then proceeds normally:

```
ERROR: /home/hp/reinvent/priors/reinvent_pubchem.prior has invalid hash:
  { 'hash_id': 'cb6c8ae795fefcc07c366041382b353d',
    'hash_id_format': 'xxhash.xxh3_128_hex 3.4.1', ... }
```

Our md5 matches Zenodo's published value, so the **file is intact**: it is upstream's embedded
`hash_id` metadata that is stale (the prior's own `comments` say "test small batch size", "TL",
suggesting it was re-saved after the hash was recorded). Fifth upstream defect, worth reporting
with the others.

The consequence is concrete: **`runner.py` must not decide a run failed by looking for `ERROR`
in the log**, or every run chemsuite ever starts will look like a failure. Success is the exit
code plus a readable output file, and this specific line is expected noise.

### 5b. Terminating `wsl.exe` is not enough (the path chemsuite would have taken)

The tests above signalled the Linux process directly. The *actual* chemsuite path on Windows is
to launch `wsl.exe` and later terminate **that**, so it was measured too: a 500-step run started
through `wsl.exe -e bash -lc '… exec reinvent …'`, terminated from Windows after 45 s.

| | |
|---|---|
| orphaned `reinvent` inside WSL afterwards | **none** — the Linux process dies with `wsl.exe`, so no leaked GPU memory |
| summary CSV | kept, 12,288 rows (192 steps) |
| **checkpoint** | **not written** — and no `Received exception` line in the log at all |

So terminating `wsl.exe` kills the Linux process outright rather than signalling it: the molecules
survive but the checkpoint is lost, and a lost checkpoint means a staged-learning campaign cannot
be resumed. For phase 1 (sampling) that costs nothing, since there is no checkpoint to lose. For
phase 3 it is the whole point of cancelling.

**The remedy, measured in §5c:** write the Linux pid into the run folder and cancel with
`kill -TERM` *inside* WSL, falling back to terminating `wsl.exe` if the process does not exit.

### 5c. The cancel design, verified

Same run, but the launcher records the Linux pid (`reinvent … & echo $! > reinvent.pid; wait`)
and the cancel sends `kill -TERM` to that pid from Windows through `wsl.exe`:

| | |
|---|---|
| log | `CRITICAL: Received exception ('Signal 15'): saving checkpoint and then terminate` |
| **checkpoint** | **`graceful.chkpt`, 23.5 MB — written** |
| summary CSV | 12,224 rows (191 steps) |
| orphans | none |

So `runner.py`'s cancel on Windows is: **`kill -TERM` the recorded pid inside WSL, wait for the
process to exit, and only terminate `wsl.exe` as a fallback.** On Linux and macOS, where
REINVENT runs natively, `subprocess.terminate()` already does this (§5). This is a verified
design, not a guess.

## 6. The scorer bridge, read from the source (phase 2)

`reinvent_plugins/components/comp_external_process.py` is more favorable than the plan assumed,
with one constraint the plan did not know about:

- The SMILES go in on **stdin**, newline-joined (`run_command([exe, *shlex.split(args)],
  input="\n".join(smilies))`), not as argv — so there is no command-line length limit and no
  temp file.
- stdout must be JSON with a `payload` key: `{"version": 1, "payload": {"<property>": [...]}}`.
  One `ExternalProcess` component may declare several `property` endpoints, all served by **one**
  executable (it raises if two endpoints disagree on the executable), and every other key in the
  payload is kept as metadata.
- **Metadata values must be per-SMILES lists of the batch's length.** `component_results.py`
  does `zip(*metadata.values())`, so a scalar diagnostic in the payload — a count, a timing —
  kills the run several frames deep with `TypeError: 'int' object is not iterable`, and nothing
  in the error names the offending key. Measured here by doing it accidentally. Per-endpoint
  desirabilities are exactly the right shape; anything scalar goes to our own log, never the
  payload.
- `run_command` uses `check=True`, so **a non-zero exit from our scorer aborts the whole REINVENT
  run** with a `ValueError`. The chemsuite scorer must therefore catch everything and still print
  a payload; that is a hard requirement on `apps/table/generate/score.py`, not a nicety.
- `executable` is passed through `os.path.abspath`, so it must be a path, never a name found on
  `PATH`. chemsuite writes the absolute path of its own interpreter.

### 6a. WSL → Windows works (measured, closes the question above)

Driving chemsuite's own Windows interpreter from inside WSL works exactly as `ExternalProcess`
needs it to. `os.path.abspath` leaves `/mnt/c/…/python.exe` untouched, WSL interop executes it,
and `subprocess.run(..., check=True, input=…)` round-trips the SMILES and the JSON:

```
abspath: /mnt/c/.../chemsuite/.venv/Scripts/python.exe
stdout:  {"version": 1, "payload": {"score": [3, 8]}}
```

So REINVENT may live in WSL and still be scored by the app's own interpreter. **WSL is viable
for both phases**, and nothing forces a native Windows install.

### 6b. The cost of a cold scorer, which phase 2 must design around

`ExternalProcess` spawns a **fresh process for every scoring call**, so interpreter start plus
our imports are paid once per RL step, forever. Measured on this PC:

| | |
|---|---|
| Windows `python.exe -c pass`, launched from WSL | 1.49 – 2.10 s |
| `import numpy; from rdkit import Chem` from WSL | 3.97 – 8.51 s |
| the same launched natively from Windows | 5.37 – 6.22 s |
| `import numpy` alone, in-process, three tries | **0.33 / 1.02 / 3.05 s** |

Two things follow. **The WSL boundary is not the problem** — it adds roughly 1.5–2 s, while the
native launch costs the same 5–6 s overall. The variance is this PC: the same `import numpy`
ranges over an order of magnitude, which is Defender scanning the venv (RDKit's own import is
44 ms by `-X importtime`, so it is not RDKit). A Defender exclusion for `.venv` would speed up
the whole app, not just this.

**Those cold figures turned out to overstate the real cost by about 15×** — see §4b, where the
same scorer inside a running RL loop costs 0.32 s per step, not 5 s. A repeatedly invoked
interpreter stays in the page cache, which the one-shot measurements above never showed. The
cold number is still the one that matters for the *first* call of a run and for Settings'
**Test** button, so it is kept here; it is not the number to design the RL loop around.

`apps/table/generate/score.py` must still keep its imports minimal and lazy, and the scorer is measured per
*step*, never per molecule. A persistent scoring server is not an option: the component always
launches a new process.

## 7. What phase 0 decided

**WSL + CUDA, and no native Windows install.** Everything phase 1 and phase 2 need was verified
inside WSL: all four generators sample, the app's own interpreter scores an RL run across the
boundary at 0.32 s a step, and a cancel keeps both the molecules and the checkpoint. A second
7 GB native environment would buy nothing measurable. The precedent (`openmm_wsl_python`) and
the path translation it costs are already understood in this codebase.

Settled, with the plan's open questions answered:

1. **Which priors exist** (open question 1) — §2. Only three of the nine registry keys name a
   published file, and the prior registry itself is dead code, so chemsuite writes absolute
   paths. Phase 1 offers **four** generators: Analogs (Mol2Mol on the PubChem ECFP4 prior),
   R-groups (LibInvent), Linker (LinkInvent) and de novo (Reinvent).
2. **Native Windows or WSL** (open question 2) — WSL, as above. **No GPU is required** for
   sampling (§4c): warm, CUDA is only ~2× faster than CPU on a seconds-long job, so phase 1
   runs on the Mac too. A GPU stays wanted for phase 4, which this phase did not test.
3. **Can a cancelled run keep its checkpoint on Windows** (open question 3) — yes, §5–5c, but
   only if the cancel signals the Linux pid rather than terminating `wsl.exe`.

What phase 1 must do because of what was measured here, beyond the plan as written:

- Write **absolute prior paths**, never registry keys (§2).
- Validate `max_score`, `min_steps < max_steps` and the exact key set in the dialog, not at
  launch (§3a), and pin the REINVENT version those keys belong to.
- Drop generated rows identical to their input, which beamsearch always returns (§4a).
- Keep each generator's provenance columns, and read the CSV header rather than assume it (§4).
- Never set `randomize_smiles` for Mol2Mol or the transformer priors (§4a).
- Decide success from the **exit code and a readable output file**, never by finding `ERROR` in
  the log, which every run prints (§5a).
- Treat a cancel it asked for as "cancelled, N molecules kept", not a failure, since the exit
  code is 1 either way (§5).
- Cancel by `kill -TERM` on the recorded Linux pid inside WSL (§5c).
- Default to `-d cpu` where no GPU is found, rather than refusing to run (§4c), and expect the
  first run after an install to take minutes.
- List **scipy** explicitly in `envs/reinvent-*.yml`; upstream omits it (§1).

Still unmeasured, and deliberately so: transfer learning (phase 4, the one mode that genuinely
wants the GPU), docking and AiZynthFinder endpoints as scorers, and anything about macOS. The
Mac in this project has no CUDA, so §4c's CPU number is the one that predicts it.
