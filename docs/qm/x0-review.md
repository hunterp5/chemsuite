# X0: the semi-empirical layer, measured

Measured on the Mac on 2026-12-23. The plan is [QM_PLAN.md](../QM_PLAN.md); the code is
`chemsuite/chem/qm/` and `scripts/review/qm_bench.py`, and the CSVs behind every number
here are in git-ignored `samples/qm/`.

Before this, **no energy or strain this layer reports had ever been seen**: 26 tests drove a
stand-in xtb, which is right for the command line, the environment and the parsing, and says
nothing about what the real binary does. What the real binary did was
find a defect in the driver and show that the current release cannot be the one pinned. That is what the phase is for.

**The six gates below are frozen** (the user, 2026-12-24) and change only by agreement
(`CLAUDE.md`). One measurement inside gate 4 is still owed and does not hold X1 up: **the PC's
half** of it (`HANDOFF.md`).

## What was measured, and with what

| | |
|---|---|
| Engine | **xtb 6.7.1** (`edcfbbe`), conda-forge `gfortran_hc17bbfb_5`, osx-arm64, OpenBLAS 0.3.34 |
| Also tried | **xtb 6.8.0** (conda-forge, built 2026-11-19) — **unusable**, see below |
| Machine | Apple silicon, macOS 15.5, one thread per calculation |
| Set | **LigBoundConf 2.0**, `erwallace/LigBoundConf2.0` on Hugging Face, in `samples/qm/ligboundconf/` |
| Settings | GFN2-xTB, gas phase, `--etemp 300`, `--norestart`, `OMP_NUM_THREADS=1` |

**The set's license is Apache-2.0**, stated in its dataset card — the first benchmark set this
project has been able to use on stated terms rather than treat as DUD-E and LIT-PCBA are. The
original LigBoundConf it derives from (Tong & Zhao, *JCIM* 2021, DOI 10.1021/acs.jcim.0c01197)
states no license that was found, though a search result mentioned CC-BY-NC-ND 4.0 for its
conformations and that was not confirmed, so nothing of either is committed or shipped regardless; it is
local measurement only, in a git-ignored folder, as `docs/DECISIONS.md` now records.

### What the set actually carries

The plan assumed a published GFN2 strain to read off an SD tag. There is none: the files carry no
tags and **not even a molecule name**, the ligand ids come back only through `SMILES.csv`, and the
paper's own strain is a *global* one at `ωB97M-D3(BJ)/def2-TZVPPD`, which is X3's question. The
three SD files hold 3,199, 2,728 and 3,137 records, so there is no line order to pair them by
either; pairing is by canonical SMILES, and 1,870 ligands have exactly one record in both the raw
file and the reference — 1,869 of them unique in `SMILES.csv` as well.

**The two reference files are swapped against their names.** Measured against the raw poses:

| File | Heavy-atom RMSD from the raw pose | What it therefore holds |
|---|---|---|
| `ligboundconf_2_crest_global_min.sdf` | median **0.10 Å**, mean 0.13, 298 of 300 under 0.5 Å | the GFN2-xTB **local** minima ("bound") |
| `ligboundconf_2_xtb_local_min.sdf` | median **1.44 Å**, mean 1.50, 63 of 300 under 0.5 Å | the CREST **global** minima |

The paper describes its bound structures as "an average RMS displacement of 0.20 Å" from the raw
ones, which is the first row and not the second. The dataset card names the files a third way
again (`_crest_local_min`, `_xtb_global_min`) and its commit history shows both were renamed in
place. **The names are not to be trusted; the measurement identifies them.** Gate 1 is measured
against the first file, and `scripts/review/qm_bench.py` says so where someone will read it.

## The build decides whether this works at all

The current release cannot do the one thing the layer exists for. Same machine, same OpenBLAS,
same molecules, same flags — the first eight LigBoundConf ligands, each `xtb input.xyz --opt`:

| | 6.7.1 | 6.8.0 |
|---|---|---|
| Optimizations that finished | **8 of 8**, 0.3–9.8 s | **0 of 8**, every one inside 1 s |
| What failed | — | `mctc_lapack_potrf: Factorisation of matrix failed` (6), `optimizer_relax: internal rational function error` (2) |

The starting energy is fine on both; 6.8.0 fails 2 to 22 cycles into the optimization, six times
in the SCF of a later geometry and twice in the optimizer's rational-function step. Ethane and
butane work; all 25 drug-sized ligands tried failed at every convergence level, and so did
N-methylbenzamide (19 atoms), which 6.7.1 relaxes. **The cause was not found**, only that it is
this build: on the first ligand a bare `xtb input.xyz --opt` with a plain environment fails
identically, as it does at 1, 2 and 4 threads and without `OMP_STACKSIZE`. Only the conda-forge
osx-arm64 build was tried; 6.8.0 on Windows and Linux is unmeasured. Upstream publishes
**no macOS binary at all**, so conda-forge is the only macOS source there is.

`install.VERSION` already reads `6.7.1`, which this confirms rather than changes. What it adds is
that **the pin is not to be moved to a newer release without running this benchmark again** — and
that X1 warns on a build known to be broken (decided below).

## The gates, measured and frozen

Frozen on 2026-12-24 at the numbers measured. They change only by agreement (`CLAUDE.md`).

| # | Gate | Frozen at | Measured |
|---|---|---|---|
| 1 | **Accuracy** — chemsuite's GFN2 minimum against the published GFN2 minimum of the same structure, at the level the published one was made at | median \|gap\| ≤ 0.1 kcal/mol, median geometry ≤ 0.01 Å, over ≥ 150 ligands | **0.00 kcal/mol, 0.001 Å**, 159 ligands |
| 2 | **Speed** — cheap enough to be a per-row column | median ≤ 2 s a ligand at one thread; ≤ 8 s median for 60–75 atoms | **1.63 s**; **6.74 s** |
| 3 | **Refusal** — what cannot be done honestly reports nothing | every case refused by name | **6 of 6** |
| 4 | **Repeatability** — the same input gives the same number | bit-identical within a machine; ≤ 0.01 kcal/mol across the two | **0.0 kcal/mol, 50 of 50 identical** (the Mac; the PC is owed) |
| 5 | **Charge and spin** — derived, never defaulted | every ligand matches what a chemist would set | **10 of 10** (6 of 10 then relax; see below) |
| 6 | **GFN-FF against GFN2** — whether a cheap tier is worth offering | *decided a question rather than setting a bar* | **r = 0.94, 4.52 kcal/mol apart, 20.6× cheaper** |

### Gate 1: against the published GFN2 relaxation

200 raw ligands relaxed by chemsuite, each paired with the published minimum of the same
structure and single-pointed with the same settings; 159 of the 200 had a partner. *Gap* is
theirs minus ours, so a positive gap is chemsuite finding the lower minimum.

| Run | Gap, kcal/mol (median / mean / worst) | Geometries apart, Å (median / p90 / worst) | Ours at or below theirs |
|---|---|---|---|
| **At `crude`**, the published level | **0.00** / 0.03 / +6.36, −0.25 | **0.001** / 0.009 / 0.245 | 54 of 159 |
| At `normal`, chemsuite's default | 1.45 / 2.59 / +25.46, +0.05 | 0.284 / 0.763 / 2.026 | **159 of 159** |

The first row is the gate: run at the same level, **chemsuite lands where the published pipeline
landed** — a thousandth of an ångström and nothing in the energy. Ours is above theirs for 105 of the 159, never by more than 0.25 kcal/mol, and the largest gap
the other way is 6.36, one ligand where chemsuite went further downhill. The second row is the check that the default behaves: converge harder and chemsuite is at
or below the published minimum for **every single ligand**, a median 1.45 kcal/mol lower and 0.28 Å
further downhill. That is the driver reproducing GFN2, which is all this gate claims.

### Gate 2: what a strain costs

Both energies — the single point and the optimization — at one thread, on Apple silicon.

| Atoms | Ligands | `normal`, median / max | `crude`, median / max |
|---|---|---|---|
| under 30 | 41 | 0.56 s / 1.62 s | 0.22 s / 0.59 s |
| 30–45 | 76 | 1.26 s / 4.13 s | 0.39 s / 1.42 s |
| 45–60 | 59 | 2.66 s / 7.30 s | 0.61 s / 1.62 s |
| 60–75 | 21 | 6.74 s / 15.14 s | 1.13 s / 3.32 s |
| over 75 | 3 | 5.85 s / 9.37 s | 1.43 s / 2.01 s |
| **all** | **200** | **1.63 s** / 15.14 s | **0.44 s** / 3.32 s |

A drug-sized ligand is a second or two and the worst of 200 was fifteen. So **a per-row column is
affordable** — 200 rows took about eight minutes on one core, and chemsuite runs rows in parallel —
but it is not instant, which is why X2's column is a job with a progress bar and `keep_partial`
rather than something that happens while the chemist waits. Nothing hit the 30-minute timeout and
nothing refused for size.

### Gate 4: the same input twice

50 ligands, run twice on the same machine: **every one identical to the last decimal**, largest
difference 0.0 kcal/mol. The temporary folder per calculation, `--norestart` and the pinned thread
count are what make that true, and gate 4 is the reason they are there. **The PC owes the other
half of this gate** — the same 50 ligands, compared across machines.

### Gate 5: charge and spin, derived

**LigBoundConf 2.0 cannot measure this gate**: it is the paper's *neutral* subset, and all 200
ligands came back at charge 0 and no unpaired electrons, which is correct and says nothing. So
gate 5 has a set of its own, built in `scripts/review/qm_bench.py` rather than kept as a file, so
that the PC measures the same thing without sample data travelling: ten ionization states a
medicinal chemist would set at pH 7.4, each with the charge written beside it.

| Ligand | A chemist would set | chemsuite derived | Relaxed |
|---|---|---|---|
| aspirin, carboxylate | −1 | −1 | refused: closes to the anhydride |
| ibuprofen, carboxylate | −1 | −1 | ✓ |
| propranolol, ammonium | +1 | +1 | ✓ |
| arylpyridine, iminium | +1 | +1 | ✓ |
| methotrexate, dianion | −2 | −2 | ✓ |
| phosphoserine, zwitterion | −2 | −2 | refused: the proton crosses |
| glycine, zwitterion | 0 (±1 each end) | 0 | refused: the proton crosses |
| sulfonamide anion | −1 | −1 | ✓ |
| tetrazolate | −1 | −1 | ✓ |
| guanidinium–carboxylate | 0 (±1 each end) | 0 | refused: the proton crosses |

Ten of ten, and every one went through xtb with that charge rather than a default. **What this
shows is narrow:** the expected charges were written by Claude from the same SMILES chemsuite read,
so it proves the formal charges are summed and passed on, not that a protonation state is right.
No chemist has read the column yet. The two
zwitterions are the ones worth reading twice: chemsuite reports the **net** charge, which is what
xtb's `--chrg` wants, and a chemist checking "glycine is neutral" and "glycine is a zwitterion"
will find both true.

**The last column was `Ran ✓` throughout until 2026-12-25** (changed with the user; the
measurement is [x4-review.md](x4-review.md) X4c). Four of the ten are now **refused after their
charge is derived**, because a gas-phase GFN2 relaxation reacts them: three zwitterions whose
ammonium proton crosses to the carboxylate, and aspirin's carboxylate, which closes on the ester
carbonyl to the anhydride its own hydrolysis goes through — that one in ALPB water as well, so it
is a real intramolecular reaction and not the gas phase's doing. **The gate itself is unchanged
and still measures 10 of 10**: what it asks is whether the charge is derived rather than
defaulted, and the charge is right in all ten and passed to xtb in all ten. What changed is what
happens next, and a refusal there is the layer working — the alternative is a strain energy
belonging to another molecule.

### Gate 6: GFN-FF against GFN2

The same 50 ligands by both methods, strain against strain:

| | |
|---|---|
| Correlation | **Pearson 0.939, Spearman 0.912** |
| Difference in strain | median **4.52**, mean 6.98, worst 33.41 kcal/mol |
| Cost | GFN2 2.02 s, GFN-FF **0.098 s** a ligand — **20.6× cheaper** |

**It ranks, but it does not measure.** A correlation of 0.94 with a median disagreement of
4.5 kcal/mol means GFN-FF would sort a column of ligands into roughly the right order and put the
wrong number in every row, and a number is what this layer reports. So GFN-FF is **not** offered
as a strain method. What it is worth — and this is X1's to decide, not X0's — is 20× cheaper
*pre-relaxation* before the GFN2 step, which is a different use with no number of its own.

## The strain of a deposited pose is mostly the deposition

Measured on the raw PDB geometries, chemsuite's strain has a **median of 27.1 kcal/mol**, a p90 of
68.0 and a worst of 160.2. Those are not pose strains a chemist should read. (The StrainRelief paper's
cutoff of 16.1 kcal/mol is for *global* DFT strain, so it is not a yardstick for these.) LigBoundConf 2.0's authors say plainly why
their pipeline starts with a crude GFN2 minimization: to "relieve any artificial high-energy
artifacts from the deposited PDB structures". Bond lengths and hydrogen positions fitted to density
are not GFN2's bond lengths, and the difference is counted as strain by any method that measures
one.

Measured from a geometry that has already had that treatment — the published `crude` minima —
the strain is a **median 1.37 kcal/mol** (p90 5.03, worst 25.45, 50 ligands), and from a geometry chemsuite itself relaxed it is
**0.000**. The layer is consistent; the input decides what the number means.

**This is X1's first design question**, to be decided in its plan: a docked pose
comes from a force field, not from GFN2, so the same baseline will be sitting under every pose
strain the viewer reports unless the pose is relaxed first — which is what the published pipeline
does, and what ETKDG's 3.75 kcal/mol of ethane says in miniature.

### Gate 3: refusal, against the real binary

`python scripts/review/qm_bench.py refuse samples/qm`. Four of the five are turned down before a
process starts; the fifth is xtb's own complaint, relayed rather than turned into a number.

| Case | What chemsuite said | Who refused |
|---|---|---|
| No 3D conformer | "This molecule has no 3D conformer, so it has no energy to work out." | chemsuite |
| Implicit hydrogens | "This molecule has 6 implicit hydrogens. Add hydrogens with coordinates before running it." | chemsuite |
| An element past radon | "GFN has no parameters for U; it goes up to Rn (element 86)." | chemsuite |
| An open-shell molecule | "This molecule has 1 unpaired electron. chemsuite does not run open-shell molecules through xtb." | chemsuite |
| Two atoms in one place | "Some atoms in the start geometry are *very* close" | xtb, relayed |
| No xtb set up | `NotInstalled: There is no xtb at /nowhere/at/all/xtb.` | chemsuite |

Nothing answered a number it had no business answering. Two refusals are held only by the
stand-in's tests, because no molecule here provoked them from 6.7.1: a run that did not converge
(seen for real only from 6.8.0) and an optimization that ended above its start.

## What the measurement changed in the code

One defect in the driver, with tests that fail without the fix
(`tests/chem/qm/test_run.py`), and one wrong expectation in a test (`test_real_xtb.py`):

- **A failure that is really a non-convergence now says so.** xtb exits through a Fortran
  `ERROR STOP` whose stderr is `Error termination. Backtrace:` and six hexadecimal addresses,
  while the reason sits on stdout in its own block (`-8- Geometry optimization failed`,
  `-4- optimizer_relax: SCF not converged`). `run._check` read the exit code first and reported
  the backtrace, so a chemist whose molecule would not converge was told an address. It now reads
  what xtb printed before the code it returned, and `_message` passes over the backtrace in both
  of its passes.
- **A test's expectation about "relaxed" was wrong.** `test_a_twisted_ethane_has_strain_and_a_relaxed_one_has_little`
  called 2 kcal/mol of strain "little" for an ETKDG geometry. Measured: ethane straight out of
  ETKDG carries **3.75 kcal/mol** and butane **12.35**, against **0.12** and **0.20** after MMFF94
  and **0.000** after xtb itself. Nothing is wrong with the number — a force field's minimum is
  not GFN2's minimum, and the difference is real strain by this definition — but it is the trap
  the layer sets for its caller, and **X1 reports strain on poses that came from a force field**.
  The test now asks the two things that hold: a GFN2 minimum has no strain, and a nearly eclipsed
  ethane has the barrier.

## What the definition cannot see, and it is worth writing down

A strain found by walking downhill cannot see a stationary point it is standing exactly on. An
exactly eclipsed ethane is a symmetric first-order saddle; the gradient along the rotation is zero
there, the optimizer stays put, and the strain comes back **0.14 kcal/mol** instead of the barrier.
Two degrees off it falls off and measures the whole of it:

| H–C–C–H set to | 0° | 2° | 5° | 10° | 15° | 30° | 45° |
|---|---|---|---|---|---|---|---|
| Strain, kcal/mol | **0.14** | 2.73 | 2.69 | 2.55 | 2.33 | 1.36 | 0.40 |

2.73 kcal/mol against ethane's measured ~2.9 is the layer agreeing with the textbook. A docked
pose is never a symmetric saddle, so this costs nothing in practice; it is here because it is a
property of the *definition* rather than of xtb, and because the next person to see 0.14 where
they expected 3 deserves to find it written down.

## What X0 has already settled, without measuring

Written down because each was a real choice and each is cheap to re-litigate later.

- **Local strain, not global** — the pose against its own nearest minimum. Reasons in the plan: it
  needs no conformer search, cannot be moved by one, and answers the question being asked of a pose.
- **XYZ in, not a molfile.** A tight-binding method reads nothing from bond orders, so a ligand
  whose bond orders were guessed is not penalized for the guess.
- **A temporary folder per calculation, and `--norestart`.** xtb writes `xtbrestart` and five other
  files into the working directory unasked, and two runs sharing a folder answer differently for it.
  Gate 4 is only measurable because of this.
- **Threads pinned at one by default.** Left alone xtb takes every core, which collides with
  chemsuite's own parallelism and makes the answer depend on the machine.
- **No Settings row, and no `ExternalTool` entry.** `tests/core/test_suite.py` holds that every
  registered program is set up by some application; a row for a feature that does not exist would
  promise one. Both arrive in X1. The benchmark finds xtb on `PATH`.
- **Nothing is pinned for download yet.** Every platform in `install.ARCHIVES` has an empty
  `sha256` and `archive()` refuses, so an unpinned download cannot happen. The digests are filled
  when `qm-xtb-1` is cut from the build measured here, which is 6.7.1 and not the current release.

## Not measured, and why

- **Absolute GFN2 energies against DFT.** Not chemsuite's business: GFN2's accuracy is the Grimme
  group's published work, cited in the plan. What is measured here is whether *chemsuite's driver*
  reproduces GFN2, not whether GFN2 is right.
- **Tautomers and protonation states.** X5's problem, with its own gates. The literature on GFN2
  for tautomer ranking is the thinnest of the three payoffs, which is exactly why it is last.
- **Anything in solvent.** Everything here is gas phase. A pose and its relaxed form are so nearly
  the same molecule that a continuum solvent mostly cancels between them, and gate 1's reference
  was made in vacuo as well, so a solvated comparison would have had nothing to compare against.
  Whether the default stays gas phase is below.

## What X0 still owes

- **The PC's half of gate 4**: `python scripts/review/qm_bench.py repeat samples/qm/ligboundconf/ligboundconf_2_raw.sdf samples/qm --limit 50`
  with xtb 6.7.1, and the largest difference against the Mac's `repeat-1.csv` written here. The
  set has to be fetched there too (Apache-2.0, `erwallace/LigBoundConf2.0`, git-ignored
  `samples/qm/`).
- **The `qm-xtb-1` release and the digests in `install.ARCHIVES`**, cut from **6.7.1** and not from
  the current release. Every platform's `sha256` is still `""` and `archive()` refuses until they
  are filled, so nothing unpinned can be downloaded meanwhile. **Done for macOS on 2026-12-26**:
  the Apple silicon archive is the builds measured here, and on 12 ligands of 45 to 64 atoms the
  Intel one (under Rosetta) agreed with it to 0.001 kcal/mol. Windows and Linux are still owed.
- **Nothing else.** The gates are measured; X1 starts when they are approved.

## Decided on this review (2026-12-24)

- **The six gates are frozen** at the numbers above.
- **A build chemsuite knows is broken is named, not refused.** X1's Settings ▸ External row shows
  what `run.version` reports beside the path, and warns on a build this review found broken; the
  run still goes ahead. chemsuite does not refuse a third-party build on one platform's evidence,
  and the pinned download gives 6.7.1 to anyone who does not bring their own.
- **Whether X1 relaxes the pose before measuring its strain is X1's to decide**, in plan mode and
  measured on real docked poses rather than settled from deposited geometries. The evidence above
  is the input to that decision, not the decision.

## Still waiting on the user

1. **Gas phase or ALPB water as the strain default.** Gate 1 settles nothing either way — the
   reference is in vacuo — so this is a chemistry call, not a measurement.
2. **Where the Download button for xtb sits** — Settings ▸ External beside its path, or on first
   use of the feature. REINVENT's priors and the extractor's weights each chose differently.
