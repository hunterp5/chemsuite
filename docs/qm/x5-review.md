# X5a — the GFN2 tautomer ranking: measured, and RDKit's free answer is better

**Status, 2026-12-26: measured on the Mac with xtb 6.7.1.** GFN2 in ALPB water puts the measured
tautomer lower on **66%** of 203 aqueous pairs. RDKit's canonical tautomer, which costs nothing and
is already in the app, is right on **74%** of the same pairs; the pKa model, on 60%, is not told apart
from GFN2 by this set. The rule written below before anything was measured asks GFN2 to beat a
comparator, and it clearly beats neither, so **X5a-1 — the table's Tautomers (GFN2)… column — is
not built.**

## What is being measured

GFN2-xTB with ALPB water, electronic energy only (**ΔE**, not ΔG — see `docs/DECISIONS.md`),
against experimental aqueous tautomer preferences.

**The set: Tautobase**, aqueous pairs with a stated ratio (Wahl & Sander, *JCIM* 2020,
doi:10.1021/acs.jcim.0c00035). **CC BY-NC 4.0 and a DataWarrior file**, so it is evaluation-only:
git-ignored `samples/qm/tautobase/`, never committed, never shipped, never trained on. The
filter is a script, `scripts/review/tautobase_pairs.py`, so both machines measure the same pairs.

| Of 1,680 rows | |
|---|---|
| Solvent column is not exactly "Water" | 756 dropped |
| No numeric log K (blank, or a bound such as ">4") | 400 dropped |
| Marked calculated or estimated (C, E, C/E) | 304 dropped |
| Its own note says calculated, or 10–50% ethanol | 5 dropped |
| The same pair again | 3 dropped |
| log K of zero | 1 dropped |
| **Kept** | **211**, 143 of them preferring Tautomer 1 |

Two things about the set that the numbers rest on:

- **"Measured" here means *not marked otherwise*.** The provenance column is blank on nearly every
  row kept, and neither the file nor its README says what a blank means. Some log K values are too
  large to have been read off a ratio, so they were presumably derived.
- **log K is Tautomer 2 over Tautomer 1**, which the file does not say either. It was read off pairs
  that are not in doubt: 2-hydroxypyridine to 2-pyridone is +3.5, acetone to its enol −8.63.

## The gates

| # | Gate | Measured |
|---|---|---|
| 1 | How often GFN2+ALPB picks the measured dominant form, and the ΔE error against the measured ratio | **121 of the 172 it would call (70%)**; 31 more too close to call. Error **3.17 kcal/mol** median, 4.91 RMS |
| 2 | Seconds a molecule, and the forms a drug-sized ligand enumerates | 0.4 s median, 2.2 ninetieth, 3.7 worst (50 pairs, one at a time, five conformers a form, before the enumerator was fixed, which adds forms to one molecule in eleven) — but these are small molecules. Of 200 LigBoundConf ligands: 4 forms median, 25 ninetieth, 35 past the limit of 12 |
| 3 | A molecule that cannot be done honestly is refused by name, the near-tie among them | The near-tie fired on 31 of 203. xtb refused no form of any pair, so nothing else was exercised |
| 4 | The same input gives the same answer twice, on both machines | **Identical** on the Mac, 50 pairs, run serially and three or four at once. The PC's half is not measured |
| 5 | Whether a thermal correction changes the ranking, on a subset | Hardly: 0.40 kcal/mol median, 1.72 worst, order changed on 3 of 70. 46 right without it, 47 with |
| 6 | Against RDKit's canonical tautomer, and the pKa model's own best microstate | **RDKit 74%, GFN2 66%, pKa model 60%** (below) |

### Gate 6

Both comparators always answer, so GFN2 is made to choose here as well, ties included. The rows are
how decided the measurement itself is.

| Measured preference | Pairs | GFN2 | RDKit | pKa model |
|---|---|---|---|---|
| All | 203 | 133 (66%) | **150 (74%)** | 122 (60%) |
| Under 1 kcal/mol | 19 | 7 | 9 | 11 |
| 1 to 3 | 70 | 28 (40%) | 35 (50%) | 36 (51%) |
| 3 to 6 | 47 | 36 (77%) | 42 (89%) | 34 (72%) |
| 6 and over | 67 | 62 (93%) | 64 (96%) | 41 (61%) |

- **Against RDKit:** where the two disagree about being right, RDKit is the right one 45 times and
  GFN2 28 (exact sign test, p = 0.06). RDKit canonicalizes to neither form of the pair on 12, and
  those are counted against it.
- **Against the pKa model:** GFN2 is ahead 43 to 32, which this set cannot tell from chance
  (p = 0.25). That model was never trained to rank keto against enol.
- **Between 1 and 3 kcal/mol, where a chemist would want help, GFN2 is right 40% of the time.** It is
  right on the pairs nobody needs a calculation for.
- **Its confidence does not rescue it.** GFN2 is wrong by a gap of more than 3 kcal/mol on 25 pairs
  and more than 5 on 14, so no near-tie threshold makes the column safe.
- Always answering "Tautomer 1" is right on 137 of the 203. That is how the table was laid out and not
  a method, but it says how little 66% is.

The errors are chemical and not scatter: too much enol or hydroxy form for β-dicarbonyls,
barbiturates, furanones and benzyl azinyl ketones; too much imine for acylated
2-aminopyridines; and the hydroxy form of 4-pyridone, 6-substituted 2-pyridones and pyrazolones. That
is the semi-empirical energy, so a better ensemble does not touch it.

**Gates 1 and 6 decide whether a chemist ever sees this.** If GFN2 beats neither comparator,
X5a-1 is not built, this file says so, and the layer closes — the ending GFN-FF got as a strain
method in `qm/x0-review.md`. That is a permitted outcome and not a failure of the phase.

## Three counts that are reported apart

The summary `qm_bench.py tautomer` prints separates them, and they must stay separate here:

- **Answered** — both forms of the pair were enumerated and GFN2 put one clear of the other.
- **Too close to call** — both enumerated, inside `NEAR_TIE_KCAL` (1.0 kcal/mol). Not a wrong
  answer and not a right one.
- **A form not enumerated** — the pair's own second form never came out of the enumerator, so the
  pair asks a question this run did not answer. **Counted apart from the ties**: folding these
  into the hit rate would compute it over the pairs chemsuite happened to enumerate, which
  flatters it. If this count is large, the enumerator is the finding, not the energies.

As measured: 172 answered, 31 too close to call, 8 with a form not enumerated (seven never came out
of the enumerator, and one was past the limit of 12).

## Besides the gates

- **The enumerator is not the ceiling.** RDKit's transforms alone produced the partner on 204 of 211
  pairs. The pKa model's templates produced none of them.
- **Those templates had been contributing nothing at all, and this run is what showed it.** `forms_of`
  asked for one charge only, and that enumerator moves a proton by way of the next charge, so it
  returned the molecule it was given. Fixed: it now adds forms to 19 of the 211, the zwitterion of an
  amino acid among them. The whole set was run again afterwards and no hit rate moved.
- **More conformers buy nothing:** 15 a form instead of 5 gives 47 right of 70 instead of 46.
- **Matching is on the SMILES without stereo.** Tautobase marks an enol E or Z and the enumerators
  leave it open; matching exactly dropped 64 answerable pairs as "not enumerated".

## X5b is closed as well

Decided with the user, 2026-12-26, and not measured. Protomer energies would rest on the energies above,
off by 3.17 kcal/mol at the median, which is 2.3 pKa units, before the error of a fitted proton term.
chemsuite's own pKa model has an RMSE of 0.81 on its external tests (`docs/UNIPKA_PLAN.md`).

## To run it again

    python scripts/review/tautobase_pairs.py samples/qm/tautobase/Tautobase_SMIRKS.txt \
        samples/qm/tautobase/pairs.csv
    python scripts/review/qm_bench.py tautomer samples/qm/tautobase/pairs.csv samples/qm --jobs 4

The source file is `Tautobase_SMIRKS.txt` from `WahlOya/Tautobase` on GitHub. The whole set takes about
a minute and a half; `--limit 70 --thermal` is gate 5, and `--limit 50` with one job gate 2.
