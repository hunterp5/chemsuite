# MM/GBSA: end-point binding energies on the worker that already runs MD (G0 done 2026-12-11)

**The gates in [gbsa/g0-review.md](gbsa/g0-review.md) are proposed, not yet approved.** G1 does
not start until the user has approved and frozen them, as every phase of this size has worked
(dose E0, density V0, families F0). All 13 ligands of the benchmark series are measured, so
every gate but one carries a number; **gate 7 (speed) is a target rather than a measurement**,
because the engine does not exist yet and G0 ran on OpenMM's Reference platform.

ROADMAP §7a item 6 is binding free energy, which [GAPS.md](GAPS.md) §6 calls the largest single
piece of distance left to the commercial suites. It has two halves: **end-point rescoring**
(MM-GBSA/PBSA), which is this plan, and **alchemical relative binding free energy** (openfe),
which is not. End-point first because it is cheap enough to run on every pose a chemist has,
because it needs nothing the app does not already have, and because the alchemical work needs an
atom mapper and convergence machinery that are a project of their own.

This plan is deliberately short on things [SIMULATE_PLAN.md](SIMULATE_PLAN.md) and
[MD_PLAN.md](MD_PLAN.md) already settle. Both were written with MM-GBSA named as a consumer of
the same `SystemSpec` + worker pair that minimization and MD use — "a minimised complex, its MD
and its MM-GBSA score all come from the same system" — and that is exactly how it lands here.
No new interpreter, no new dependency, no AmberTools.

## Decided with the user before any code (2026-12-11)

- **Poses first, trajectories next.** G2 scores the docked poses in the viewer's Poses pane; G3
  averages over an MD run's frames. One engine, two entry points, in that order.
- **No entropy term.** What is reported is the enthalpic effective binding energy
  ΔE<sub>MM</sub> + ΔG<sub>solv</sub>, which is what MM/GBSA ranking in the literature almost
  always means. It is labeled so that it cannot be read as an absolute ΔG<sub>bind</sub>: the
  column is **MM/GBSA ΔE**, never "ΔG". Interaction entropy (Duan et al., *JACS* 2016, 138,
  5722) is a later phase if the team asks; normal-mode entropy is out (a Hessian per frame).
- **GBn2 only** (Amber's `igb=8`; Nguyen, Roe & Simmerling, *JCTC* 2013, 9, 2020), in the app's
  own OpenMM worker. MM-PBSA, GIST and 3D-RISM stay where `SIMULATE_PLAN.md` put them: a WSL or
  Linux interpreter, if ever.
- **Single trajectory.** Receptor and ligand energies are evaluated at the complex's own
  geometry, so every intramolecular term cancels. The three-trajectory variant is not offered:
  its noise is far larger than the signal at this sampling.

## What G0 measured, and what it settled

Measurements and the full tables: [gbsa/g0-review.md](gbsa/g0-review.md), made by
`scripts/review/gbsa_bench.py`. The findings that shape the design:

| What | Finding |
|---|---|
| Comparator | AmberTools 26's `MMPBSA.py` (GPL-3.0) in the existing WSL env `AmberTools26`. **Its `igb` default is 66 (GBNSR6), not 5**, so `igb=8` is set explicitly. |
| The comparison's design | **Both sides read the same Amber topologies.** `MMPBSA.py` builds them and runs `igb=8`; OpenMM reads the same `prmtop` files and evaluates GBn2 there. Nothing about the force field differs, so what is left is implementation. |
| Bonded cancellation | Confirmed, not assumed: the three-system difference of every bonded term is **0.0 kcal/mol** (worst residual 1.5 × 10⁻¹¹). |
| ΔE<sub>vdW</sub>, ΔE<sub>elec</sub> | Agree with `MMPBSA.py` to **1 × 10⁻³ kcal/mol**, the precision its CSV prints. |
| ΔE<sub>GB</sub> | Agrees to **0.11 kcal/mol** on a 4,700-atom complex, about 0.3 % of the term, over all 13 ligands. |
| The nonpolar term | **The one real model difference, and it is a choice, not a bug.** `MMPBSA.py`'s GB run computes ESURF outside sander: cpptraj's **LCPO** surface area × `surften` 0.0072 kcal/mol/Å² (`gbsa=2`, the ICOSA route, is used only for decomposition). OpenMM's `implicit/gbn2.xml` uses **ACE**, an analytic approximation with 0.0054 kcal/mol/Å². They differ by up to **2.16 kcal/mol** on ΔESURF — a near-constant offset (ΔE<sub>total</sub> by −1.85 ± 0.23 across the series), which is why it barely moves a ranking and why gate 6 would not catch it. |
| GB radii | OpenMM's GBn2 assigns **mbondi3** radii from the topology and they match tleap's `set default PBRadii mbondi3` **exactly, on every atom of all 13 complexes** (4,684–4,694 each), ligands included. |
| GB screens | Ours are GBn2's own set (H 1.4260, C 1.0586, N 0.7336, O 1.0610, S −0.7035), the prmtop's the older mbondi values (0.85, 0.72, 0.79, 0.85, 0.96). This is correct: `igb=8` substitutes its own. The energy agreement above is the evidence. |
| M0's deferred caveat | Answered. The radius rules are graph rules, so they reach ligand atoms: a hydrogen on nitrogen gets 1.3 Å, a carboxylate oxygen 1.4 Å. **But GBn2 has no parameters for Cl, Br or I**: each chlorine of the tyk2 ligands falls on GBn2's default α, β, γ (1.0, 0.8, 4.851) and the default screen 0.5. Amber is in the same position, so the numbers still agree — but the app must say so. |

### What those findings decide

1. **The nonpolar term is ours, and it is stated.** The engine uses **our own SASA** — the
   Shrake–Rupley numba kernel T3 already built and gated against MDTraj
   (`simulate/analysis/`) — times a stated surface tension of **0.0072 kcal/mol/Å²** with no
   offset, which is Amber's convention and the one nearly all published MM/GBSA uses. The ACE
   term is switched off (`gbsaModel=None` on the GB force). Reasons: a number we compute from a
   surface area we can show beats an analytic approximation nobody can inspect; it matches the
   comparator, so the gate is tight rather than a 2 kcal/mol apology; and the same areas are
   already wanted for the per-residue decomposition in G4.
2. **A halogenated ligand is flagged, not refused.** Cl, Br and I get GBn2's defaults. The
   score is still computed — refusing would rule out most medicinal chemistry — but the result
   carries a note naming the elements that fell back, and the user guide says what it means.
3. **The gates can be strict**, because the comparison is at matched parameters: 10⁻² kcal/mol
   on the MM terms, not "the same ballpark". The ranking gate is the loose one, and necessarily
   so: `MMPBSA.py`'s own ρ on this series is 0.769 with a 95 % interval of 0.29–0.98, so gate 6
   compares our ρ to the comparator's on the same poses rather than claiming an accuracy.

## Phases

Each phase is one commit. G0 is done; **G1 is next**.

### G0 — the plan, the comparator, the gates (done 2026-12-11)

This document, `scripts/review/gbsa_bench.py` (`fetch | split | amber | radii | ours | score`)
and [gbsa/g0-review.md](gbsa/g0-review.md), whose gates the user approves and freezes before G1.

**Benchmark data, licenses checked.** The ranking benchmark is the Open Force Field
**protein-ligand-benchmark** (16 congeneric series with measured affinities, the sets the
Schrödinger *JACS* paper used): its **data is CC BY 4.0** (`LICENSE_DATA`) and its code MIT, so
it may be fetched, measured against, and credited. It is fetched into `samples/gbsa/` on request
only and is never committed or shipped, as `samples/` never is. **PDBbind and CASF-2016 are not
used**: their terms could not be established from their own pages, so nothing was downloaded.

### G1 — the engine, Qt-free (built 2026-12-11)

**As built**, with what building it found:

- `simulate/gbsa.py` (246 lines): `GbsaSpec`, `Energy`, `GbsaResult`, `split`, `fallbacks`,
  `nonpolar`, `assemble`. `difference` is written out term by term rather than looping over
  `getattr`: the fallback ratchet is full, as `CLAUDE.md` says.
- `simulate/worker_gbsa.py`: the `gbsa` request, joined by `worker.source()` after the MD half.
- `SystemSpec.subset(residues) -> Subset` (the part's spec, and the whole system's atom indices
  in the part's order).
- `Simulator.gbsa(system, forcefield, xyz, ligand, ...) -> GbsaResult`, which splits the complex,
  asks the worker for the MM and GB terms and measures the nonpolar one here.
- Tests: `tests/macromolecule/simulate/test_gbsa.py` (12 unit tests and one real complex under
  `-m openmm`: T4 lysozyme L99A with JZ4) and `test_bench_gbsa.py` (gates 1–6 against the saved
  comparator run, `-m bench`). The real complex gives ΔE = −16.4 kcal/mol, with ΔE_vdW −15.3,
  ΔE_elec −9.6, ΔE_GB +11.5 and ΔE_SA −2.9, and its bonded terms cancel to under 1e-6.

**Two things building it settled:**

1. **Contexts must be cached, not just systems.** A `CustomGBForce`'s kernels are compiled when
   its Context is made, which is most of a second: the first pose of a complex costs 4.6 s and
   every pose after it 0.62 s (2,642 atoms, CPU platform). Without the cache every pose paid the
   4.6 s and **gate 7 would have failed**. The worker keeps both the system and its
   charge-zeroed twin, and up to `GBSA_CONTEXTS_KEPT` Contexts, evicting a system's Contexts
   with it.
2. **Gate 8's 1e-6 kcal/mol is not reachable on the CPU platform** — see the review. The
   Reference platform is bit-exact; on the CPU platform the GB term alone moves by 3.4e-4
   kcal/mol between identical runs, because OpenMM sums `CustomGBForce` across threads in
   single precision in whatever order they finish. Nothing in chemsuite is nondeterministic.
   **The gate's number is back with the user.**

### G1 — the design

- **`chemsuite/macromolecule/simulate/gbsa.py`**: the spec (what to score, which GB model, the
  surface tension, whether to minimize first), the result (per-pose or per-frame terms with
  their sum), and the measuring — the counterpart of `minimise.py` for the `minimise` request.
- **`worker_gbsa.py`**, a new part of the worker script: `worker.py`'s `source()` already joins
  `SCRIPT` and `worker_md.MD_SCRIPT` (which itself carries `worker_metals.METALS_SCRIPT`), and
  G1 adds `GBSA_SCRIPT` to that join, with its request in `OPS`. The worker script is at its
  size limit; this is the established answer to that, not a reason to touch the ratchet.
- **`spec.py` grows a subset operation.** `SystemSpec.subset(residues)` gives the receptor and
  the ligand as their own specs, keeping atom order, formal charges and the **stored NAGL
  charges**, so no system is rebuilt and no ligand is recharged. This is the one genuinely new
  piece of engine design, and everything else in G1 is arithmetic on top of it.
- The request builds the three systems in GBn2 with no cutoff, evaluates them at one set of
  coordinates, and replies with ΔE<sub>vdW</sub>, ΔE<sub>elec</sub>, ΔE<sub>GB</sub>,
  ΔE<sub>SA</sub> and their sum, plus the elements that fell back to GBn2's defaults.
- Tests: `tests/macromolecule/simulate/test_gbsa.py` (the subset operation, the parsing, the
  fallback note), one real OpenMM run under `-m openmm` as `test_pipeline` does, and the gate
  numbers as a `-m bench` test, `test_bench_gbsa.py`.

### G2 — Poses: Rescore with MM/GBSA (wired up 2026-12-21, no by-hand run yet)

The viewer's Poses pane already keeps every run with a `kind` (`DOCKED` / `RESCORED`) and a
`scoring` name, and `tools/macromolecule/dock/dock.py` already has the rescore path, its job and
its progress. **MM/GBSA is a third `scoring` value on that machinery, not a new pane.** The
dialog is `ToolDialog` with the kit, Input / Method / Output as every tool has, and the new run's
poses carry their ΔE where `affinity` is shown, with the terms in the pose's tooltip.

**What was built (2026-12-21):** MM/GBSA is a third **Scoring** in Rescore Poses…, offered only
where it can run and only over poses kept with the protein. A run's score has a name
(`DockedPoses.score_name`), so the panel's column, the clipboard and the table column say
**MM/GBSA ΔE** rather than Affinity; a pose keeps the four terms and the GBn2 caveat, saved with
the document. The complex is the prepared protein with the pose inserted as a non-polymer
residue, built from the pose's own SMILES, bonds and formal charges.

**The pre-score minimization is not built.** `GbsaSpec.minimize` exists but `Simulator.gbsa`
does not act on it, so no check box offers it: a setting that does nothing is worse than none.
G0 could not measure whether it helps the ranking, so whether to build it at all is still open.

### G3 — a trajectory's average

The same engine over an MD run's frames, reached from Simulations ▸ Analyze… beside the
Trajectory Analysis measures: per-frame ΔE, its mean, and its standard error and equilibration
start from the code T3 already built and gated (`simulate/analysis/`), never a second copy. A
mean with no error bar is not reported.

### G4 — per-residue decomposition (if asked)

Which residues the ΔE comes from, colored on the cartoon as RMSF already is. The decomposition is
GB's own per-particle energies plus the per-atom surface areas G1 already computes.

## What this plan does not do

No entropy, no PB, no three-trajectory variant, no implicit-solvent choice beyond GBn2, no
absolute ΔG claim, and no alchemical free energy. Each is named here so that it is not quietly
smuggled into a later phase: ROADMAP §7a 6's second half (openfe RBFE) gets its own plan.
