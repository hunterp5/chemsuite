# X5a — the GFN2 tautomer ranking: gates, and nothing measured yet

**Status, 2026-12-25: the code is built and not one gate has been measured.** `chem/qm/tautomers.py`
and `scripts/review/qm_bench.py tautomer` are tested against the stand-in xtb only. Every number
below is blank on purpose; this file exists so that the gates are fixed *before* the measurement,
as X0's and X4a's were, and so the three documents that link here do not dangle.

What is owed, and how to run it, is in `HANDOFF.md`. Do not fill a row in from memory or from a
partial run: a gate is written when the whole set has been through one build of xtb (**6.7.1**;
6.8.0's macOS build cannot optimize a drug-sized molecule).

## What is being measured

GFN2-xTB with ALPB water, electronic energy only (**ΔE**, not ΔG — see `docs/DECISIONS.md`),
against experimental aqueous tautomer preferences.

**The set: Tautobase**, aqueous pairs with a stated ratio (Wahl & Sander, *JCIM* 2020,
doi:10.1021/acs.jcim.0c00035). **CC BY-NC 4.0 and a DataWarrior file**, so it is evaluation-only:
git-ignored `samples/qm/tautobase/`, never committed, never shipped, never trained on. Record here
how the aqueous subset was filtered out of it — which column decided "measured in water", how many
pairs survived, and what was dropped. **A hit rate without that paragraph is not a result**, since
the filtering chooses the difficulty.

## The gates

| # | Gate | Measured |
|---|---|---|
| 1 | How often GFN2+ALPB picks the measured dominant form, and the ΔE error against the measured ratio | — |
| 2 | Seconds a molecule, and the forms a drug-sized ligand enumerates | — |
| 3 | A molecule that cannot be done honestly is refused by name, the near-tie among them | — |
| 4 | The same input gives the same answer twice, on both machines | — |
| 5 | Whether a thermal correction changes the ranking, on a subset | — |
| 6 | Against RDKit's canonical tautomer, and the pKa model's own best microstate | — |

**Gates 1 and 6 decide whether a chemist ever sees this.** If GFN2 beats neither comparator,
X5a-1 is not built, this file says so, and the layer closes — the ending GFN-FF got as a strain
method in `qm/x0-review.md`. That is a permitted outcome and not a failure of the phase.

## Three counts that must be reported apart

The summary `qm_bench.py tautomer` prints separates them, and they must stay separate here:

- **Answered** — both forms of the pair were enumerated and GFN2 put one clear of the other.
- **Too close to call** — both enumerated, inside `NEAR_TIE_KCAL` (1.0 kcal/mol). Not a wrong
  answer and not a right one.
- **A form not enumerated** — the pair's own second form never came out of the enumerator, so the
  pair asks a question this run did not answer. **Counted apart from the ties**: folding these
  into the hit rate would compute it over the pairs chemsuite happened to enumerate, which
  flatters it. If this count is large, the enumerator is the finding, not the energies.

## What to write down besides the gates

- The enumerator's own coverage: how often Uni-pKa's templates, RDKit's transforms, or only the
  two together produced the measured partner. It decides whether the ceiling here is the energy
  method at all.
- What `--conformers` buys. It is the cost knob (a molecule is its forms times this many
  optimizations), and gate 2 is meaningless without the value it was measured at.
- Any pair where `intact` refused a form, with the molecule: those are the zwitterions the water
  default exists for, and they are worth naming.
