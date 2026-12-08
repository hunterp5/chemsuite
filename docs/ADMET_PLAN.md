# hERG and clearance: two endpoints on chemsuite's own QSAR engine

Decided 2026-12-02, built 2026-12-03, hERG refitted as a class 2026-12-04. **Two endpoints
ship** — hERG blockade and human liver microsomal clearance, **both as classes** — each as a
`.csqm` archive fitted by `chemsuite/qsar` and applied in numpy, from descriptors alone. They live in `chemsuite/admet/`, a new package that
will also host plasma protein binding, blood-brain barrier and Ames when those are curated.

This is [PERMEABILITY_PLAN.md](PERMEABILITY_PLAN.md)'s arrangement a second time, deliberately:
the reason permeability was not a new modelling package is the reason these are not either, and
nothing was learned since that changes it. What is new here is that **both endpoints are
censored**, in two different ways, and most of this document is about what that forced — in the
end, a class for each, for two unrelated reasons.

Why these two, out of [GAPS.md](GAPS.md)'s list: hERG because cardiac liability kills programs
late and expensively and it is the safety endpoint chemists ask about first; clearance because
it governs dose and half-life, and because permeability without clearance is half a DMPK
picture.

## Why this is not a new modelling package

The short version, which [PERMEABILITY_PLAN.md](PERMEABILITY_PLAN.md) argues at length: the
field moved to where chemsuite already is. Classical ML over descriptors is the most stable
family across ADMET endpoints, the current leaders on these tasks are gradient-boosted
descriptor models rather than graph networks, and the remaining gain is in applicability domain
rather than architecture. `chemsuite/qsar` is already a complete Auto QSAR system — a feature
pool over the descriptor catalog and fingerprints, a model zoo, nested-CV search with scaffold
and cluster splits, conformal intervals and an applicability domain, and a `.csqm` archive
applied in pure numpy whose export refuses to write unless numpy reproduces scikit-learn to
1e-9.

So this work is curated data, two fitted archives shipped in-tree, and a thin tool that applies
them. No new runtime dependency, no torch, nothing downloaded at run time, and no pickle ever
loaded. **chemprop and torch stay out of the app**, as standing policy.

### What the code gained instead

Permeability's `models.py` and `predict.py` turned out to be entirely endpoint-agnostic: the
only package-specific things in them were the endpoint table and the data folder. Rather than
copy 13 kB of it, both were lifted into **`chemsuite/qsar/shipped.py`** — the `Endpoint` and
`Pin` records, the pin check, the one-model-per-process cache and the chunked, cancellable
prediction loop — and permeability was moved onto it. Its `test_golden.py` pins exact
predictions, which is what made that safe; the goldens did not move. The dialog went the same
way, into **`chemsuite/tools/qsar/endpoint_dialog.py`**, because Permeability and ADMET ask the
user the same three questions. Each package is now its endpoint table, its pins and its data;
each tool is a subclass that names them.

## The endpoints, and the data behind them

| Endpoint | Ships | Task | Unit | Source | License | Curated rows |
|---|---|---|---|---|---|---|
| `herg` | **yes** | classification | class, cut at 10 µM | Arab et al. 2023, Zenodo 8359714 v5 | **CC BY 4.0** | **21,313** |
| `hlm_clint` | **yes** | classification | Stable / Cleared | Fang et al. 2023, Biogen public ADME set, commit `b00df00` | **MIT** | **3,086** |

Both are attribution-only, so an archive fitted from them ships under GPL-3.0-or-later with the
credit in `chemsuite/admet/data/NOTICE-chemsuite-admet.txt`, beside Biogen's MIT license text.
A test checks that NOTICE is present and cites the hERG source. Neither snapshot nor curated CSV
is committed; `samples/` is local test data.

**The hERG source was chosen over the same authors' better-known earlier file.** Zenodo 5807719
(8,879 rows, also CC BY 4.0) is a plain CSV and would have been easier to read; 8359714 is a
`.rar` and needs libarchive to unpack. It was preferred anyway because it is the peer-reviewed
version (*JCIM* 2023, doi:10.1021/acs.jcim.3c01301), it records a per-compound source, and it
carries **two external test sets capped at Tanimoto 0.6 and 0.7** against the training
chemistry. That last is the out-of-domain holdout the permeability work wished it had, and it is
worth a `.rar`. Windows' own `C:/Windows/System32/tar.exe` is libarchive and reads it; so is
macOS's `tar`. GNU tar in Git Bash does not, and `scripts/admet/fetch.py` says so rather than
failing obscurely.

The same archive holds Nav1.5 and Cav1.2, and the Biogen file holds rat clearance (3,054 rows),
plasma protein binding (194 rows, too few) and kinetic solubility at pH 6.8 (2,173 rows,
essentially uncensored and so a genuine regression). None of those is in scope today; all are a
data change rather than a code change. **Solubility is the most attractive of them**: it would
be chemsuite's first measured solubility model, against the calculated ESOL descriptor it has
now.

## Both endpoints are censored, and that drove every decision here

### Clearance is censored at the floor, so it is a classification

Measured from the pinned snapshot:

```
LOG HLM_CLint   n=3087   958 rows (31.0%) sit exactly on 0.6757
LOG RLM_CLint   n=3054   346 rows (11.3%) sit exactly on 1.0279
```

That value is the assay's lower limit of quantitation: those are the compounds that did not turn
over. `scripts/permeability/curate.py` already refuses a regression when more than 5% of the
target sits on a bound, and that rule is right — the engine has no Tobit loss, so a censored
column cannot be scored honestly as a regression. Fitting only the 2,129 uncensored rows would
have been worse: the model would never learn to recognize a stable compound, which is the answer
chemists most want.

So `hlm_clint` is thresholded at the LOQ into **Stable** (class 0) and **Cleared** (class 1).
The 31/69 balance is healthier than the PAMPA set that permeability held back (85/15), and the
engine supports classification natively, Mondrian conformal class sets and all.
`scripts/admet/curate.py` checks the data's own minimum against the pinned threshold, so a
change to the assay floor upstream stops curation rather than quietly relabelling everything.

Rat clearance would ship the same way for the same reason, when it ships.

### hERG is censored in the middle, and that is kept

A third of the hERG pIC50 values sit on round imputed numbers, because a compound that did not
block is recorded as if it had been measured at the top concentration:

```
pIC50 5.00      2,983 rows (14.0%)   "IC50 > 10 uM"
pIC50 4.52      1,125 rows ( 5.3%)   "IC50 > 30 uM"
pIC50 6.00        589 rows ( 2.8%)
pIC50 4.00        419 rows ( 2.0%)
pIC50 5.52, 4.48  663 rows ( 3.1%)
                 ----------------
these six values 27% of all rows
```

Unlike a floor pile-up these are interior, so the bound check does not fire; `spikes()` in
`curate.py` is what puts them on the record, and it prints them on every run.

**They are kept, and the endpoint is a class, cut strictly above pIC50 5.0.** Four options were
weighed; the first three were weighed on 2026-12-03 and the last one replaced the choice on
2026-12-04, after the regression had been fitted and measured.

- *Drop the imputed rows.* Rejected: it would leave a model that has only ever seen blockers,
  and "did not block" is real information.
- *Classify at pIC50 ≥ 5.* Rejected, and it is the trap in this dataset: the 2,983 rows at
  exactly 5.0 mean "greater than 10 µM", i.e. **not** a blocker, and a `>=` test labels every
  one of them a blocker — 14% of the set mislabeled in the direction that matters most. A
  threshold of 5.5 avoids both spikes and gives 29/71, which was a real option.
- *Keep them, stay a regression.* Chosen on 2026-12-03, fitted, and then **superseded**.
- *Classify strictly above pIC50 5.0.* **Chosen 2026-12-04.** Note the inequality: `> 5.0`
  rather than `>= 5.0` is what separates this from the option rejected above, and it inverts
  that objection exactly. The 2,983 rows at exactly 5.00 land on the **Clear** side, which is
  what "IC50 above 10 µM" means, so the pile that would have been 14% mislabeled as blockers is
  instead 14% correctly labeled as non-blockers — and they are the clearest examples in the set
  of a compound measured and found not to block. The split is 46.8% / 53.2%. 10 µM is also the
  conventional liability line, so the boundary is not an artifact of this file.

**Why the regression was dropped after it was fitted.** It worked, and the numbers are kept
below as the evidence: out of fold r² 0.466, Spearman 0.669, and — the figure this plan said was
the one worth reading — it held up off its training chemistry, r² 0.430 at Tanimoto ≤ 0.7 and
0.314 at ≤ 0.6, where a published multi-source hERG regression reaches r² −0.09. That is at or
above the top of the published scaffold-split range (0.32 to 0.46).

What killed it is the dynamic range, which no amount of search budget touches. The 21,313 values
span a standard deviation of **0.872 log units**, and pooled hERG IC50 reproduces between
laboratories to about 0.5 log. So the best achievable r² is near 0.67 and the best achievable
RMSE near 0.50; the fit reached RMSE 0.637, within 0.14 log of that floor. The model was
therefore close to as good as this data allows — and still carried a 0.44 log mean error, a
**2.8-fold error in IC50**. A number with that error, printed in a table next to a structure, is
a number a chemist is right to distrust, and the class it implies is the part that was reliable
anyway (Spearman 0.669).

The remaining cost is stated rather than hidden, in the module docstring, the NOTICE and the
user guide: the class is a call at 10 µM, not a potency, and a compound close to the line is
exactly the one to measure rather than to trust.

### What else curation does

`scripts/admet/curate.py` is `scripts/permeability/curate.py`'s shape — standardize with
chemsuite's own standardizer (clean up, strip salts, neutralize, but **no** tautomer
canonicalization and **no** protonation, so a feature means the same number the table's own
descriptor columns would give), deduplicate by InChIKey, average readings within the endpoint's
agreement window and drop wider pairs, and print every count. Two additions:

- **A plausibility window on hERG**, 3.0 to 10.0 pIC50. The source carries values from 0.02 to
  12.0, which are an IC50 of a mole per litre and of a picomole per litre: 60 rows of 22,246,
  0.27%, dropped as not measurements of anything.
- **The external sets give up anything that lands on a training InChIKey.** The source caps them
  by Tanimoto against the training *SMILES*, but stripping a salt can land a "different"
  compound on a training compound's InChIKey. 17 of 250 and 44 of 473 did. Measured after
  standardizing both sides, the training set wins and the external set drops them, leaving 223
  and 415 — otherwise those sets would not be measuring anything out of domain. Curation would
  have reported a clean overlap and been wrong; this check is the only reason it is known.

Measured on the run that produced the shipped models: hERG read 22,246 rows, dropped 60 outside
the window, merged 817 duplicates, dropped 56 as disagreeing by more than a log unit, stripped
1,312 salts, and failed to standardize none; clearance read 3,521, of which 434 had no HLM
value, merged 1 duplicate and stripped 3 salts.

### The agreement windows

Half a log for clearance, as permeability used for the same assay family. **A full log for
hERG**, which is wider than assay precision and is meant to be: every public hERG compilation
aggregates patch clamp and radioligand binding across cell lines and temperatures under one
pIC50, and a log unit is the scatter that mixing implies. *The Catch-22 of Predicting hERG
Blockade Using Publicly Accessible Bioactivity Data* (*JCIM* 2018) is the standing warning. The
source records a per-compound `Source` but no assay type, so this cannot be filtered — it is a
stated limitation of the endpoint, not something curation can fix.

## The bake-off

`scripts/admet/train.py` reports the engine's own **out-of-fold** scores under a scaffold split,
same seed and budget per arm, differing only in the feature pool. Three arms:

| Arm | Pool | The question it answers |
|---|---|---|
| `plain` | every descriptor needing no conformer or model, plus Morgan counts | the baseline |
| `pka` | `plain` + the pKa-derived descriptors (`cLogD 7.4` and friends) | a hERG blocker is very often a basic amine whose charge at pH 7.4 is the point, so unlike permeability this arm has a mechanistic case. Ships only if it wins by ≥ **0.05 log MAE** |
| `descriptors` | `plain` without the fingerprint block | do 2,048 sparse columns earn their width? |

The `shape` arm is deliberately absent: permeability measured it and closed it, and nothing
about these endpoints reopens the question.

**The `pka` arm was reasoned about and not measured** (2026-12-03). The arm stays in
`train.py`, because the mechanistic case above is a real one and someone should run it one day,
but it was not run for these two models and nothing here claims a number for it. What decided
it was cost against the size of the prize: the pKa descriptors cost a model run per molecule
across 21,313 rows, and the arm has to beat `plain` by 0.05 log MAE to ship at all — a bar
`plain`'s own out-of-fold MAE of 0.438 log leaves little room under, on an endpoint whose
training values carry a full log unit of agreement window by design. An arm that is expensive
to measure, has a high bar to clear, and would be read against noise wider than the margin is
not the arm to spend the first day of compute on. It is recorded as an open question rather
than a closed one.

**hERG also gets an out-of-domain number**, on the two Tanimoto-capped external sets, reported
beside the out-of-fold score and again for the subset the model calls in-domain. That gap is the
figure worth reading. The November 2026 natural-products benchmark found three commercial ADMET
predictors correlating r = 0.05–0.10 with measurement once off their training chemistry; this is
how we find out whether ours holds up better, and it is a stronger check than anything in the
permeability work.

### Measured results

Out-of-fold, scaffold split, `quick` budget, seed 0, on the Windows PC (2026-12-03). Every
figure is the engine's own `Fitted.scores`.

**hERG blockade, as the regression that was fitted first** (21,313 compounds, pIC50). These
are kept because they are the evidence the class decision rests on, not because they describe
anything that ships:

| Arm | Candidate | MAE | RMSE | R² | Spearman | Features kept | Minutes |
|---|---|---|---|---|---|---|---|
| `plain` | hgb | **0.438** | **0.637** | **0.466** | 0.669 | 200 / 2,151 | 121.1 |
| `descriptors` | hgb | 0.442 | 0.647 | 0.449 | — | 91 / 103 | **72.9** |

Out of domain, on the two Tanimoto-capped external sets, all rows first and the in-domain
subset second:

| Arm | eval60 MAE (223 rows) | in domain (190) | eval70 MAE (415 rows) | in domain (380) |
|---|---|---|---|---|
| `plain` | 0.594 | 0.586 | **0.515** | **0.513** |
| `descriptors` | **0.592** | **0.581** | 0.529 | 0.521 |

**hERG blockade, as the class that ships** (21,313 compounds, Clear / Blocker, cut strictly
above pIC50 5.0, `quick`, seed 0, 2026-12-04):

| Arm | Candidate | ROC-AUC | Balanced accuracy | MCC | PR-AUC | Calibration | Features kept | Minutes |
|---|---|---|---|---|---|---|---|---|
| `descriptors` | rf | **0.853** | **0.769** | **0.542** | 0.842 | 0.060 | 91 / 103 | 653.5 |

Two things to read honestly off that row. **The pool was not re-compared as a class:** only
`descriptors` was refitted, because the regression's comparison had already closed the
fingerprint question on this endpoint — a tie out of fold and a split verdict out of domain —
and clearance had closed it the same way. If a `plain` class arm is ever wanted it is one
command, but nothing about thresholding a column makes 2,048 sparse descriptors earn their
width when they did not earn it twice already. **And a different estimator wins:** random
forests rather than the gradient boosting that won the regression, which is the same thing
clearance showed when it moved to support vectors — the estimator suits the task, not the
endpoint.

The 653.5 minutes is also the real reason the budget question below closes the way it does, and
it is worth flagging as **unexplained**: the same pool at the same budget and seed took 72.9
minutes as a regression and nine times that as a classification. `quick` takes the top four
candidates of each task and the two sets are near-identical in kind (`hgb, rf, svr, ridge`
against `hgb, rf, svc, logistic`), so a kernel machine on 21,313 rows is in both. Two things
could account for it and neither was measured: an RBF `SVC` needing far more iterations than
the `SVR` on the same points, or simple contention — this run shared the PC overnight with the
MD benchmark described in `docs/MD_PLAN.md`. It is recorded rather than explained because the
decision does not turn on it: at either reading, `standard` on this endpoint is days.

**Human microsomal clearance** (3,086 compounds, Stable / Cleared):

| Arm | Candidate | ROC-AUC | Balanced accuracy | MCC | Features kept | Minutes |
|---|---|---|---|---|---|---|
| `plain` | hgb | 0.807 | 0.714 | 0.472 | 200 / 2,151 | 11.4 |
| `descriptors` | svc | **0.832** | **0.723** | **0.473** | 92 / 103 | **4.7** |

### What the numbers decided

**The fingerprint block does not earn its width, on either endpoint — the same verdict
permeability reached, now on a set eight times larger.** On hERG the two arms are a tie: 0.438
against 0.442 log MAE is a gap of 0.004, which is a fifteenth of the `pka` arm's shipping
margin and a hundredth of the agreement window the training data was merged under. Reading it
as a win for `plain` would be reading noise. Out of domain the ordering does not even hold:
`descriptors` is ahead on eval60 and behind on eval70, which is what two arms of equal accuracy
look like. On clearance the narrow pool wins outright, 0.807 to 0.832 ROC-AUC, and a different
estimator wins with it (support vectors rather than gradient boosting) — 2,048 sparse columns
were crowding out a model that suited the problem better.

**So `descriptors` ships for both**, and the cost argument agrees with the accuracy one: 72.9
minutes against 121.1 on hERG, 4.7 against 11.4 on clearance. Being a 103-column pool is also
what makes the shipped archives small and the standard budget affordable at all.

**The out-of-domain numbers are the result worth keeping** — still of the regression, and **not
yet measured for the class that ships**: `train.py` gated external scoring to regressions, so
the class fit never got it. The gate is fixed, and the `--ship` run is the first that will
produce them; this paragraph and the table above it are about the regression until then.
hERG predicts at 0.51 to 0.59 log
MAE on compounds held out by Tanimoto cap, with Spearman 0.56 and 0.66 — against the r =
0.05–0.10 that the November 2026 natural-products benchmark measured for three commercial ADMET
predictors off their training chemistry. The degradation from in-fold is real but ordinary:
0.438 to 0.515 log. And the in-domain subset is barely better than the whole set (0.586 against
0.594; 0.513 against 0.515), which is worth saying plainly: **on these sets the applicability
filter is not what makes the model honest** — it is the size and diversity of 21,313 training
compounds. The filter earns its place as a warning on individual compounds far from anything
seen, not as a correction that rescues an average.

### The models that ship

Both on the `descriptors` pool the comparison chose. These are the numbers the user guide
quotes, because they are the numbers the shipped archives produce.

| Endpoint | Budget | Candidate | Score | Features | Archive | Fit |
|---|---|---|---|---|---|---|
| `herg` | `quick` | random forest | ROC-AUC 0.853, balanced accuracy 0.769, MCC 0.542 | 91 / 103 | 28.5 MB | 83.4 min |
| `hlm_clint` | `standard` | support vectors (RBF) | ROC-AUC 0.812, balanced accuracy 0.713, MCC 0.469 | 92 / 103 | 1.8 MB | 62.1 min |

**hERG ships at `quick`, and the budget question is closed** (2026-12-06, the user's call). It
was a cost decision when the endpoint was a regression, and becoming a class settled it.
**The 653.5 minutes first recorded for `quick` was wrong** and is corrected here (2026-12-07):
refitting it with the PC to itself took **83.4 minutes** and reproduced the out-of-fold scores in
this table exactly, so the original figure was wall clock from a run sharing the machine with the
detached `standard` attempt of 2026-12-04 — it measured contention, not the search.
`standard` is 2,489 estimator fits against `quick`'s 237, which on the corrected timing scales to
roughly **15 hours: one long overnight, not the days it appeared to be.** The cost argument is
therefore much weaker than it looked, and the detached attempt proves nothing either way
(`samples/admet/standard-trial/run.log` stops one minute in, after the pool was built).
What closes the question is not the cost, then, but that
there is nothing left for the budget to buy: the endpoint's ceiling is the data, which is why
the regression was dropped in the first place, and clearance got *nothing measurable* from the
same step up (ROC-AUC 0.812 at `standard` against 0.832 at `quick`, the same winning estimator,
inside the scatter at 3,086 rows). A larger budget on a column thresholded at 10 µM is spending
days to chase a boundary the assay itself does not resolve. If it is ever reopened it needs only
a rerun, a new pin and new goldens; nothing else about the endpoint changes.

**The hERG archive is 28.5 MB**, against permeability's 1.8 and 3.2 MB, because a `.csqm`
carries the identifiers and measured values of everything it was fitted on and this one was
fitted on 21,313 compounds. That is the price of the archive being refinable later rather than a
black box, and it is paid in the repository: `chemsuite/admet/data` is 30 MB, on top of
permeability's 5 MB.

**The archives are deflated** (2026-12-07). `Model.pack` writes `np.savez_compressed`, where it
had written `np.savez`, which took hERG from 103.9 MB to 28.5, clearance from 3.8 to 1.8, Caco-2
from 8.8 to 3.2 and MDCK from 3.7 to 1.8 — the node arrays repeat enough to deflate 2–4x. What
prompted it is that the class model came to **99.05 MiB uncompressed, under GitHub's 100 MiB
limit by less than a megabyte**, so any later refit that grew the forest would have been refused
outright. The existing three were repacked rather than refitted: every array was read back and
compared byte for byte before its file was replaced, so the arrays are untouched, predictions are
unchanged, and the only golden that moved is hERG's own, for the unrelated reason that it became
a class. All four pins moved, because the bytes did.

**The textbook cases come out right, with two thin calls worth recording.** They are checked
through the tool's own path and pinned in `tests/admet/admet_golden.json`, which `golden.py`
rewrote for the class model on 2026-12-07. `test_the_textbook_herg_calls_hold` reads the chosen
class by name rather than comparing two numbers, so a model calling everything *Clear* cannot
pass it. Terfenadine (0.904), astemizole (0.968), cisapride (0.885), dofetilide (0.808) and
verapamil (0.971) all come back *Blocker* — the three withdrawn over this channel, one deliberate
class III antiarrhythmic and one known blocker — while metformin, paracetamol, ibuprofen,
atenolol, propranolol, ethanol, glycine and benzamidine come back *Clear*, and benzene is the one
case flagged outside the domain. **Two sit just over the line and should not:** caffeine *Blocker*
at 0.580 and midazolam *Blocker* at 0.615, neither a cardiac liability over this channel at any
exposure that matters. The test asserts only terfenadine, astemizole and metformin, so neither is
covered by it; they are the boundary behavior the *Possible* class set exists to express, and at
0.58 and 0.62 both are the kind of call the class set should be read for rather than the label.
Clearance
separates the same set correctly, including
the cases that are easy to get wrong in both directions: midazolam and propranolol *Cleared*
(CYP3A4 archetype, and high first-pass), atenolol and metformin *Stable* (both cleared renally,
not by microsomes).

**The bigger budget did not pay on clearance, and that is recorded rather than buried.** At
`standard` — three times the configurations per candidate, five outer folds against three, and
the whole zoo rather than its four cheapest entries — the out-of-fold ROC-AUC came back 0.812
against `quick`'s 0.832, with MCC 0.469 against 0.473. Support vectors won both times, so the
search did not change its mind about the model; it is 2,489 estimator fits arriving at a
slightly worse estimate of the same thing. At 3,086 rows a 0.02 ROC-AUC difference is inside
the scatter of a scaffold-split out-of-fold estimate, so the honest reading is **no measurable
gain**, not a loss. Permeability found the opposite at a similar size (0.370 → 0.360 MAE, and a
different estimator winning), which is worth remembering before assuming a budget transfers
between endpoints.

The shipped archive is the `standard` one regardless. It was already fitted when the comparison
was read, refitting at `quick` to chase 0.02 of a noisy metric would have been fitting to the
estimate, and nothing about the `standard` model is worse — only its out-of-fold estimate is,
by less than that estimate's own precision.

### What the table shows, and the one defect this found

A classification writes its class into the cell verbatim, so the archive has to carry the names.
Derived from the curated values they would have been `0` and `1`, which is what the first
shipped clearance archive stored — a column reading `0` in front of a chemist with nothing
anywhere to say which way round it is. `CLASS_NAMES` in `train.py` now names them **Stable** and
**Cleared**, and it *refuses* to fit a classification endpoint that has no entry rather than
falling back on the numbers, so the next endpoint cannot repeat the mistake quietly. The case is
capitalized because these are the contents of a cell, where chemsuite already writes `Yes` and
`No`; the prose in this document and in the module docstring follows the cell, not the other way
round. A test in `tests/tools/admet/test_admet_ui.py` pins it, and that test is what caught the
archive — it had been written in advance and had never run, because it skips when no model is
installed. Worth remembering: **the admet and golden tests are silent until a model is built**,
so a green suite on a machine without the archives says less than it looks like it does.

### Open follow-ups

1. **hERG at the `standard` budget**, 8 to 15 hours, for the reason and the costing above. If it
   wins, it needs only a new pin and a rerun of `golden.py`; if it does not, record the number
   beside clearance's and the question is closed for both.
2. **The menu shows both Permeability… and ADMET…**, which is odd when permeability *is* ADMET.
   The shared `EndpointDialog` already allows folding permeability's two endpoints into the one
   dialog; what stops it being a five-minute change is that the two packages pin their archives
   separately, which is worth keeping.
3. **Plasma protein binding, blood-brain barrier and Ames** are the next endpoints, and **rat
   clearance** comes almost free from the file already pinned and fetched — the same thresholding
   argument applies to it at 11.3% on its floor.

## Reproducing it

```
.venv/Scripts/python.exe scripts/admet/fetch.py
.venv/Scripts/python.exe scripts/admet/curate.py

# the comparison: same split and seed for every arm
.venv/Scripts/python.exe scripts/admet/train.py --arm plain --arm descriptors

# the models that ship, on the pool the comparison chose. Clearance takes the default
# standard budget; hERG is given quick deliberately, for the reason recorded above
.venv/Scripts/python.exe scripts/admet/train.py --ship descriptors --endpoint hlm_clint
.venv/Scripts/python.exe scripts/admet/train.py --ship descriptors --endpoint herg --budget quick

# the pinned predictions the golden test checks
.venv/Scripts/python.exe scripts/admet/golden.py
```

`--ship` prints the `Pin(...)` line for each archive. The pins live in Python source in
`chemsuite/admet/models.py` that a reviewer reads, as the pKa weights' do, so updating one is a
deliberate edit and never a side effect of a fit; `tests/admet/test_models.py` fails if a shipped
archive and its pin disagree.

## Sources

1. Arab, I.; Egghe, K.; Laukens, K.; Chen, K.; Barakat, K.; Bittremieux, W. "Benchmarking of
   Small Molecule Feature Representations for hERG, Nav1.5, and Cav1.2 Cardiotoxicity
   Prediction." *J. Chem. Inf. Model.* **2023**. doi:10.1021/acs.jcim.3c01301.
   Data: Zenodo record 8359714 v5, doi:10.5281/zenodo.8359714, **CC BY 4.0**.
2. Arab, I.; Barakat, K. "ToxTree: descriptor-based machine learning models for both hERG and
   Nav1.5 cardiotoxicity liability predictions." arXiv:2112.13467 **2021**.
   Data: Zenodo record 5807719, **CC BY 4.0**. The earlier, smaller file; not used, recorded
   because it is the fallback if the `.rar` ever cannot be unpacked.
3. Fang, C.; Wang, Y.; Grater, R.; Kapadnis, S.; Black, C.; Trapa, P.; Sciabola, S. "Prospective
   Validation of Machine Learning Algorithms for ADME Prediction: An Industrial Perspective."
   *J. Chem. Inf. Model.* **2023**, *63*, 3263–3274. doi:10.1021/acs.jcim.3c00160.
   Data: github.com/molecularinformatics/Computational-ADME, **MIT**.
4. "The Catch-22 of Predicting hERG Blockade Using Publicly Accessible Bioactivity Data."
   *J. Chem. Inf. Model.* **2018**. The warning on aggregating public hERG assays.
