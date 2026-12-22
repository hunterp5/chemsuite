# Pharmacophore H1: the engine, and the gates it can be held to

Measured 2026-12-01 on win32, Python 3.12, one core of a 6-core PC, with
`scripts/review/pharm_bench.py selfmatch` and `… speed`. The hypothesis tables are in
[h0-review.md](h0-review.md); this file is the matcher.

## What H1 built

`chemsuite/apps/viewer/pharmacophore/`, Qt-free, numpy + scipy + RDKit (perception only), no numba (below):

| Module | What it is |
|---|---|
| `model.py` | `Feature`, `Exclusion`, `Hypothesis`, versioned JSON; Phase's six types plus ML and XB |
| `data/features.json` | the perception SMARTS, adapted from RDKit's `BaseFeatures.fdef`, with its BSD-3 licence beside it and every deviation listed in the file |
| `perceive.py` | a molecule's or a conformer's features, and `located()`, which gives the atoms each sits on |
| `receptor.py` | a hypothesis from a complex: interaction-only, on the ligand's **own** perceived features |
| `match.py` | G3PS's design — type buckets, triplet seeds, Kabsch refinement, directions checked after alignment, exclusion clashes with up to three nudges, *n* of *m* |
| `score.py` | the fit score (ours), and ROC-AUC, EF and BEDROC |

Three decisions were taken while building it, each because a measurement forced it.

**A hypothesis is placed on the ligand's own features, not on its atoms.** The first cut put a
feature on the contact atom; nothing then self-matched, because perception lumps a phenyl's six
carbons into one hydrophobe at the ring's center and a hypothesis asking for a feature on one of
those carbons can never be met. `receptor.py` now looks each interaction up in
`perceive.located()` and takes that feature's center, so the two halves of the engine speak one
language. It also merges what is really one requirement: JZ4's six hydrophobic contacts in T4
lysozyme are four features, because three of them are the same ring.

**A feature the ligand's own perception does not produce is kept, but optional.** Five such
features turned up over nine test complexes: hydrophobic contacts on carbons RDKit's rule calls
polar (a carbon next to N, O or F) and a metal contact on an aromatic nitrogen. Left required,
they make a hypothesis that nothing — not even the crystal pose — can satisfy; left out, the
chemist would not know the pocket asked for them. They are made, marked optional, and their
origin says so. (A chlorine's hydrophobic contact *was* one of these: RDKit's hydrophobe types
count Br and I but not Cl, where chemsuite's interaction code counts every heavy halogen, as PLIP
does. features.json now counts Cl too, and that case is gone.)

**A direction is a constraint, not a gradient.** Scoring the angle put the crystal pose of ATP at
0.68 instead of 1.00, because a receptor-derived direction points at the partner while a ligand's
own points along its lone pair: the two are different vectors even in a perfect pose. The matcher
now rejects a pose outside a feature's cone and grades only the distance. The cone itself is
PLIP's own bisector cut-off, 50°, widened to 90° on a polar atom with a single heavy neighbor,
whose hydrogen turns and whose lone pairs stand either side of that one bond.

**numba was not needed.** The plan asked for the Kabsch refinement in numba. Measured, a match is
2 to 29 ms, of which the fits are a small part — a seed is three points and the refinement three
more fits — so the kernel would save a fraction of a millisecond against a minute of compiling on
first use. It is left in numpy, and if gate 3's ten-target screen turns out to be the hot path
this is where to look again.

## self-match (gate 1): **passed**

> Gate: RMSD ≤ 0.1 Å for the native ligand's own conformer against its own hypothesis; a miss is
> a failure, not a close call.

| Complex | Features | Optional | Matched | RMSD Å | Score | Moved Å | ms |
|---|---|---|---|---|---|---|---|
| 1B38.cif | 12 | 0 | 12/12 | 0.000 | 1.000 | 0.000 | 9 |
| 3QRI.cif | 10 | 3 | 7/10 | 0.000 | 0.700 | 0.000 | 17 |
| 4agc.cif | 9 | 0 | 9/9 | 0.000 | 1.000 | 0.000 | 3 |
| 5GNK.cif | 10 | 2 | 8/10 | 0.000 | 0.800 | 0.000 | 15 |
| 6BBU.cif | 4 | 0 | 4/4 | 0.000 | 1.000 | 0.000 | 2 |

RMSD is **0.000 Å** on all five, and "moved" — the furthest any atom travels under the transform
the matcher returns — is 0.000 Å as well, so the answer is the identity and not a lucky
realignment. Every required feature is met; the shortfall in the score is exactly the optional
features above, which no perception of that ligand could meet. The same run over the nine
committed test complexes (`tests/apps/viewer/pharmacophore/test_match.py`, which holds gate 1 as a test)
gives RMSD 0.000 Å on all nine, with scores 0.600 to 1.000.

Two more things that run measured, which the tests now hold:

- a pose rotated and translated away is found and put back to within 1e-4 Å;
- 0.2 Å of Gaussian noise on every atom still matches ATP and methotrexate (RMSD 0.24–0.27 Å);
  0.5 Å does not, which is what 1.0 Å tolerances on polar features should do.

## speed (gate 4): **our own half measured**

> Gate: within 3× of CDPKit per conformer on one core.

| Complex | Ligand | Features | Exclusions | Conformers | Matched | Match ms | Perceive ms |
|---|---|---|---|---|---|---|---|
| 1B38.cif | ATP | 12 | 49 | 50 | 0 | 29.2 | 2.6 |
| 3QRI.cif | 919 | 10 | 52 | 50 | 0 | 10.8 | 2.7 |
| 4agc.cif | AXI | 9 | 47 | 50 | 0 | 12.4 | 2.3 |
| 5GNK.cif | 80U | 10 | 55 | 50 | 0 | 10.0 | 2.2 |
| 6BBU.cif | D7D | 4 | 31 | 50 | 8 | 5.4 | 1.4 |

**34 to 184 conformers a second on one core**, 5.4 to 29.2 ms a conformer, plus 1.4 to 2.7 ms to
perceive one. CDPKit's own number is not here yet, so the gate is not called met: what is
measured is that the cost is milliseconds and scales with how many features are asked for, as
G3PS reports for its own method.

The "matched" column is 0 for the four larger ligands, and that is the right answer rather than a
bug: these are **fresh ETKDG conformers of the ligand's SMILES**, asked to satisfy every one of 9
to 12 features at once, which is what G3PS calls "all features required". The 20-guess setting
(`match.GUESSES`, G3PS's "Fast") is what makes a failure cheap. Measured on these same 50
conformers of 80U, against 5GNK's hypothesis of 10 features (8 of them required): **8 required
matches 0, 7 matches 6 and 6 matches 12** of the 50 — the partial matching works and the crystal
pose is simply a hard thing for ETKDG to hit, which is the point of asking for *n* of *m*. The
crystal pose itself, moved anywhere, matches at RMSD 0 — that is gate 1 above.

## hit-set agreement with CDPKit (gate 2): not measured

It needs CDPKit's own matcher, `Pharm.PharmacophoreAlignment`, fed the **same** hypothesis as
ours (H0 settled that it cannot be CDPKit's own hypothesis: its generator keeps the ligand's whole
feature set and ours is interaction-only, so only the matchers can be compared). That screen is
not written: it is the next piece of `pharm_bench.py`, and the gate stays open until it is.

## enrichment on the ten DUD-E targets (gate 3): not measured

It needs gate 2's screen and the ten DUD-E targets (`pharm_bench.py fetch`, about 20 MB a
target), which are not on this machine. The shape-only baseline it must beat is
`apps/table/superpose/shape.py`.

## What H1 did not do

- Gates 2 and 3, above.
- H6's ligand-based elucidation is gated on these numbers and stays deferred.
- The engine is not in the app yet: no document part, no drawing, no dialog, no exports. That is
  H2 to H4, and nothing a chemist can see has changed.

## What H2 added (2026-12-02)

The engine is now in the app, as far as keeping and drawing goes: the store
(`apps/viewer/workspace/pharmacophores.py`), the layer
(`apps/viewer/look/pharmacophore.py`, on new `spheres` and `cones` in `look/mesh.py`) and the
list (**Tools ▸ Pharmacophores**). Nothing yet makes a hypothesis inside the app — that is H3 —
so the panel can only be empty until then; the paths are held by 31 tests that build one by
hand. `docs/PHARMACOPHORE_PLAN.md` lists where H2 as built differs from H2 as planned.
