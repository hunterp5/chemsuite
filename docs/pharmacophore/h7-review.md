# The table screen (H7–H11): the gates, and what measuring them changed

Measured 2026-12-23 on darwin (Apple silicon), Python 3.12, with CDPKit 1.2.3 as the comparator
and RDKit's ETKDG for every conformer. The step is `scripts/review/pharm_bench.py screen`; its
data lives in `samples/pharmacophore/` and is never committed or shipped (DUD-E states no
licence; cite Mysinger et al., *J. Med. Chem.* 2012).

This review covers the table and library screen planned on 2026-12-23
([PHARMACOPHORE_PLAN.md](../PHARMACOPHORE_PLAN.md), "The screen: a pharmacophore applied to a
table"). It also closes **gates 2 and 3 of H0**, which stayed open from 2026-12-01 because both
need a screen to measure, and adds **two gates of the screen's own**.

## How the two engines are compared

H0 decided that gate 2 compares *hit sets, not hypotheses*, with one query fed to both matchers
so the generator is not what is measured. This run does that, and controls the conformers too:

| What | How it is held the same |
|---|---|
| The query | CDPKit's `InteractionPharmacophoreGenerator` on the target's own `receptor.pdb` and `crystal_ligand.mol2`, written by CDPKit as a `.pml` and read back by **each side's own reader** (H4 measured that the file carries every feature and exclusion volume) |
| The conformers | RDKit's ETKDG, generated once per compound into one SDF, which our matcher reads with RDKit and CDPKit's PSD screening database is built from — CDPKit's reader groups a molecule's records back into conformers, which the database then holds |
| What a hit is | Every query feature matched bar the `--omit` a screen is allowed to leave out, with exclusion clashes checked: ours a hypothesis whose `required` is lowered by that much, CDPKit's `ScreeningProcessor.setMaxNumOmittedFeatures` with `checkXVolumeClashes`. **No score threshold is invented on either side.** |
| The ranking | Each side's own fit score, for ROC-AUC, EF1% and BEDROC only |

`--omit 3` of a nine-feature query is the setting most of the numbers below are at: with every
feature required, **neither engine hits anything** on these libraries, which is itself worth
writing down — a receptor-derived pharmacophore of nine features is not a screening query until
some of them may be left out. G3PS measured both ways for the same reason.

## What measuring found: an aromatic ring is hydrophobic to other programs

The first run on CDK2 gave **ours 0 hits, CDPKit 1**, and the matcher was not at fault: it
reaches four-feature matches on those compounds, and raising `match.GUESSES` from 20 to 2,000
changes nothing (the seed space is exhausted in 91 ms). The cause is **perception**:

- our SMARTS, adapted from RDKit's `BaseFeatures.fdef`, call a ring hydrophobic only when every
  atom in it is carbon or halogen;
- CDPKit (and LigandScout) decide it by summing their atoms' hydrophobicity, so a pyrimidine or
  an imidazopyridine counts as hydrophobic too.

CDPKit's CDK2 query has **five hydrophobes among its nine features**. On one of its hit
compounds — `NS(=O)(=O)c1ccc(Nc2nccc(-c3cnc4ccccn34)n2)cc1`, four aromatic rings, one of them
all-carbon — CDPKit perceives four hydrophobes and we perceive one, so six of nine could never
be met. Over the 80 compounds sampled first, the averages agree closely (hydrophobe 3.2 against
3.6, aromatic 2.4 against 2.2, donor 2.2 against 2.1, acceptor 4.3 against 4.9): it is the
heteroaromatic rings of a kinase series that part the two.

**This is not only a benchmark artifact.** A chemist who imports a LigandScout or MOE
pharmacophore and screens a table would have got no hits for the same reason, and nothing in the
app would have said why.

**The fix (the user's call, 2026-12-23): a molecule being matched offers a hydrophobe at the
center of every aromatic ring that has none** — `perceive.probe`, which `match.match_molecule`
now uses in place of `perceive.perceive`. Only the matched side gains it:

- **a hypothesis chemsuite builds is unchanged**, one hydrophobe a ring system, so H1's gate 1
  still holds: the committed self-match tests pass at RMSD 0.000 Å (80U in 5GNK's pocket, ATP in
  1ATP) with the extra probe features in place. The bench's nine-complex `selfmatch` was not
  re-run on this machine, which needs the sample complexes;
- `perceive.counts`, which the library prefilter decides on, counts what `probe` offers, or the
  screen would drop compounds the matcher goes on to hit;
- it needs no atom-hydrophobicity table and no threshold of ours.

Re-measured on the same 80 compounds, **ours went from 0 hits to 2** (CDPKit's 1).

## The gates

### Gate 2, hit-set agreement with CDPKit

> At least 90% of CDPKit's hits are ours, with every difference listed by molecule.

**Not met, by a wide margin.** The numbers below are the first measurement; one of their causes
was found and fixed afterwards, which moves CDK2 to 110 hits and 29% agreement and THRB to 200 and
44% ([what the direction check was really doing](#what-the-direction-check-was-really-doing)). The
gate is still not met. 100 actives and 1,000 decoys a target, 50 conformers a compound,
CDPKit's interaction pharmacophore trimmed to four features (`--features 4`, :func:`_trimmed`),
three of the four required, exclusion clashes checked on both sides:

| target | query | ours | CDPKit's | shared | ours only | theirs only |
|---|---|---|---|---|---|---|
| cdk2 | 4 features (3 required), 20 exclusions | 100 | 131 | 29 (**22%** of theirs) | 71 | 102 |
| thrb | 4 features (3 required), 25 exclusions | 177 | 223 | 93 (**42%** of theirs) | 84 | 130 |

The two engines are given the same file and the same conformers and agree on a fifth to two fifths
of it. That is an engine finding and needs its own investigation before the screen is built out
further; it is **not** a benchmark artifact this time (see below for the two that were).

**Two harness faults had to be fixed before any of this meant anything**, and both had been hiding
the result:

1. `_cdpkit_screen`'s hit callback returned `False`. CDPKit reads that as *stop searching*, so the
   comparator ended at its first hit and reported exactly one hit, in ~0 ms, whatever query it was
   given. Every CDPKit number from the first run (1 hit a target, ROC-AUC 0.505) was that bug, not
   CDPKit.
2. `_trimmed`'s first version picked THRB's four features as four donors, **three of them at the
   same point** — CDPKit's interaction generator puts several directed donor features on one atom.
   A query with three coincident points has no geometry to fit, and ours scored the whole library
   zero. CDPKit matched it anyway, ignoring the duplicates. The trim now keeps only places
   `SAME_PLACE` (0.5 Å) apart.

Fault 2 was also **a bug in the app, not only the benchmark, and it is now fixed**. CDPKit's
unmodified THRB pharmacophore has **three donors on one atom of its eleven features** and asks for
all eleven, while only nine distinct places exist: no molecule can satisfy it, so the whole library
missed. The features are alternatives — one ligand donor reaching three different partners — so
`match._merged` now reads features of one type within `SAME_PLACE` (0.5 Å) as **one place met by
whichever of its directions fits**, and a hypothesis asking for more features than it has places
asks for every place. The stored hypothesis is untouched and a match still names the file's own
features. Measured cost: 47.0 compounds a second against 45.9, about 2%. Held by three tests in
`tests/chem/pharmacophore/test_match.py`, each of which fails without it.

### Gate 3, enrichment on the DUD-E targets

> ROC-AUC above the shape-only baseline on at least 7 of the 10 targets, and mean EF1% within
> 20% of CDPKit's.

**Not met.** On the same runs, and still not met after the donor fix below, which takes CDK2 to
ROC-AUC 0.536 and THRB to 0.552:

| target | our ROC-AUC | our EF1% | CDPKit ROC-AUC | CDPKit EF1% |
|---|---|---|---|---|
| cdk2 | 0.524 | 3.0 | 0.597 | 1.0 |
| thrb | 0.547 | 1.0 | 0.679 | 2.0 |

CDPKit ranks better on both targets, and the hit sets say the same thing more plainly: 9.1% of the
library is active, and of what each engine returns,

| target | actives among ours | among CDPKit's |
|---|---|---|
| cdk2 | 13 of 100 (13.0%) | 30 of 131 (22.9%) |
| thrb | 24 of 177 (13.6%) | 50 of 223 (22.4%) |

**Both engines enrich over the 9.1% base rate; CDPKit enriches about twice as hard.** Our hits are
real hits — the matcher is not returning noise — but it is letting in compounds CDPKit's scoring
or its alignment search turns away. The shape-only baseline was not measured: the comparison that
matters is against CDPKit, and we are behind it.

### Where the disagreement comes from (measured, CDK2)

Each of the 102 compounds CDPKit hit and we did not was asked again with one constraint relaxed
at a time. Of the first 40: **38 were rejected by a feature direction**, 2 by too few seed guesses,
none by an exclusion sphere and none by the required count. So the whole gap is the direction
check, and three things were then measured about it:

1. **Position matching is not the problem.** With the direction cones opened to 180° we hit 881 of
   1,100 compounds, and **127 of CDPKit's 131 hits (97%) are among them**. Everything it finds, our
   alignment finds too.
2. **Cone width alone does not explain it.** Screening the same library with our cones set to
   CDPKit's own `FeatureGeometryMatchFunctor` defaults (donor 45°, acceptor 85°, aromatic 45°, in
   place of the 50/50/30 the file carries) gives 260 hits sharing 45% of CDPKit's — more hits,
   **worse enrichment** (9.2% actives, the library's own base rate, against 13.0% with the file's
   cones and CDPKit's 22.9%). Loosening does not reproduce CDPKit's selection; it only dilutes
   ours.
3. **CDPKit does check direction** — reversing every directed feature of the query drops it from
   131 hits to 56, with 28 shared — so it is not that one engine checks and the other does not.
4. **Nor is it the tolerance spheres.** Widening ours (cones left as the file says) goes the same
   way as widening the cones: ×1.5, ×2 and ×3 give 172, 208 and 298 hits, agreement creeping from
   22% to 27%, 31% and 36%, and the active rate falling to 8.1%, 8.2% and 6.7% — below the
   library's own 9.1%.

**Our strictest setting is our best one**, and every relaxation along either axis dilutes toward
the base rate while barely closing on CDPKit's set. Whatever CDPKit does better is not a width we
can tune.

What the four together say: given the same pool of position-compatible compounds, CDPKit keeps a
much better subset (22.9% actives) than our direction filter does (13.0%), and no width we can set
reproduces it. Ruled out by measurement: cone width, tolerance width, seed count (20 → 2,000
rescues 2 of 40), direction convention, exclusion spheres and the required count.

What was left looked like **how the alignment is chosen**. Ours fits each seed on positions and
tests directions afterwards, exactly as `match.py`'s own note says ("directions after the
alignment, never during it"), and keeps the best of at most `GUESSES` seeds; CDPKit's
`seekBestAlignments` searches the mapping space for the alignment that maximizes its own fit
score, with its geometry constraints in play throughout. This review concluded that closing the
gap meant replacing capped seed sampling with a real search over feature mappings.

**That conclusion was wrong, and measuring it is what disproved it (2026-12-23).** The whole
seed and pairing space was enumerated for each of the 102 CDK2 compounds CDPKit hits and we miss
(`guesses=10**9`, which these four-feature queries exhaust in milliseconds): **2 of the 102 were
rescued**, the same two the `GUESSES` 20 → 2,000 run had already found. The search is not what
separates the engines, and rewriting `match.py` would have bought two compounds. What the
rejections are instead is in [the donor section below](#what-the-direction-check-was-really-doing).

**A false lead, recorded so it is not chased again.** Our acceptor directions sit 180° from
CDPKit's in-memory `getOrientation`, on every acceptor measured. That is **not** a bug: CDPKit's
internal HBA convention points from the partner into the acceptor, ours points outward from the
acceptor to the partner, and the `.pml` format reconciles the two with `pointsToLigand` — which our
reader honors and our writer sets (an HBA is written `pointsToLigand="true"` with the ligand atom
as `target`, verified by round trip). Donors agree to 2°. Ring normals read 180° apart as often as
not, which is meaningless because a ring has no front or back and `_angle` takes the absolute
cosine.

### What the direction check was really doing

Measured 2026-12-23, after the search was ruled out. Breaking the rejections down by feature type
on the 102 compounds (the alignment taken from a 180° run, so positions are held fixed and only
the angle is in question) gives donors 109, rings 62, acceptors 56. Relaxing one type at a time
over the whole 1,100-compound library says which of them is a real constraint and which is a
defect:

| relaxed to 180° | hits | actives | of the 102 recovered | shared with CDPKit |
|---|---|---|---|---|
| nothing | 103 | 14.6% | 2 | 31 |
| **donors** | 375 | **16.5%** | **71** | **100** |
| acceptors | 402 | 11.4% | 50 | 79 |
| rings | 281 | 16.7% | 27 | 56 |
| all three | 881 | 10.9% | 98 | 127 |

Relaxing the donors is the only one that **raises** the active rate instead of diluting toward the
library's 9.1%, which is what a constraint rejecting true matches looks like. The cause is
`perceive._direction`: a donor's direction was `_mean_unit` over all its N–H bonds, one averaged
vector. For an NH₂ the bisector sits **56–59° off both** of the bonds it stands for, measured on
aniline (56.2°), a sulfonamide aniline (56.9°, 56.2°), benzamide (58.6°) and an adenine-like
NH₂ (58.9°) — further than the 50° `ANGLE` allows a donor. **A primary amine or an amide NH₂ could
not satisfy a directed donor even in its crystal pose**, and those are kinase-series motifs.
LigandScout and CDPKit put one donor feature on each hydrogen; `perceive.probe` now does too, on
the matched side only, so a hypothesis chemsuite builds is unchanged and H1's gate 1 still holds.
`perceive.counts` counts the same way, so gate 6's construction is untouched (measured: no hit of
the full matcher dropped on either target).

Measured over the same libraries, against the numbers in the gate tables above:

| | CDK2 hits | CDK2 actives | CDK2 shared | THRB hits | THRB actives | THRB shared | THRB ROC-AUC |
|---|---|---|---|---|---|---|---|
| before | 100 | 13.0% | 22% | 177 | 13.6% | 42% | 0.547 |
| **one donor a hydrogen** | 110 | **14.5%** | **29%** | 200 | 13.0% | **44%** | **0.552** |

Both targets gain hits, agreement and ranking (CDK2 ROC-AUC 0.524 → 0.536, BEDROC 0.195; THRB
EF1% 1.0 → 2.0). **Gates 2 and 3 are still not met**: this is a defect removed, not the whole
distance to CDPKit, and the remaining rejections are rings 57, donors 96 and acceptors 53.

**Two further changes were tried and reverted, because the two targets disagree.** Both are
recorded so they are not retried blind:

- **letting a probe's own uncertainty widen the cone.** `perceive.cone` already gives a donor or
  acceptor with one heavy neighbor `WIDE_ANGLE` (90°) because a hydroxyl, a thiol or an ammonium
  turns freely, and `match` never read it: the probe's angle was computed and thrown away. Adding
  the excess over the type's default to what the hypothesis asks is a **large THRB win and a clear
  CDK2 loss** — THRB ROC-AUC 0.552 → 0.706 and agreement 44% → 88%, CDK2 actives 14.5% → 10.6% and
  BEDROC 0.195 → 0.144. Probe-uncertain features are 89 of the 206 remaining rejections, so this is
  the right place to look, but not at this width.
- **reading the cone from the `.pml`'s own geometry** (a vector's far-sphere radius against its
  length, a plane's normal tolerance), in place of the flat `ANGLE` defaults. CDK2's query implies
  60.0/37.3/44.6/26.7° where we use 50/50/50/30. It costs CDK2 (110 → 87 hits, BEDROC 0.195 →
  0.158) and is roughly neutral on THRB. The premise is also doubtful: CDPKit matches with its own
  fixed `FeatureGeometryMatchFunctor` defaults rather than the file's tolerances, and the user
  guide already records that the half-angle is in neither format. Not a fidelity fix after all.

Two targets with opposite signs cannot settle either one; the other eight DUD-E targets are what
would.

### Gate 5 (the screen's own), throughput

> Compounds screened a second, on one core and on a pool, so the dialog can be honest about what
> a 10,000-row table costs.

In the suite (`tests/chem/pharmacophore/test_bench_screen.py`, `pytest -m bench -s`): **49.7
compounds a second on one core** at 10 conformers each, against a six-feature query asking for
four. The count filter costs **0.32 ms a compound** against **22 ms** to match one: **68× dearer
to try than to rule out**, which is what makes a library screen possible at all.

### Gate 6 (the screen's own), the prefilter loses nothing

> The cheap count filter never drops a compound the matcher would hit.

It cannot, by construction: a match pairs each target feature with a probe feature of the same
type, so at most `min(targets, probes)` of a type can ever pair, and `match.possible` says no
only when the best case over all types falls short of what the hypothesis needs. A projected
target is counted as satisfiable, since its probe is placed rather than perceived. Held as a test
(`test_possible_never_drops_a_molecule_that_matches`) and measured on DUD-E below.

**Met, measured.** On both targets no hit of the full matcher was dropped, and the filter took
away a useful slice of the library before any conformer was made:

| target | kept | dropped | hits dropped |
|---|---|---|---|
| cdk2 | 1,078 | 22 (2%) | 0 |
| thrb | 1,083 | 17 (2%) | 0 |

2% is small because a four-feature query asks little and a DUD-E decoy is property-matched to the
actives, so it carries much the same feature counts; the whole nine-feature query dropped 7–10% of
the same libraries, and a vendor catalog of mixed chemistry is filtered far harder. The number that
matters for the gate is the last column, and it is zero, as the construction says it must be.

Cost, for the dialog's sake: **5–7 ms a compound on 8 workers** at 50 conformers (CDK2 5.14,
THRB 7.13), so a 10,000-row table is about a minute. CDPKit screens its prepared database in
0.25–0.56 ms a compound, but pays 7–8 ms a compound to build it, which is the same work in another
place.

## What is not measured here

- The shape-only baseline of gate 3 (there is nothing yet to compare against: see gate 3).
- The other eight DUD-E targets (the user's call: fix first, two targets, then the rest). They are
  now what the open questions turn on, since CDK2 and THRB answer the last two changes tried with
  opposite signs.
- Why the two engines still disagree, and why CDPKit enriches harder: gates 2 and 3's open
  question. One cause has been found and fixed (the averaged donor direction, above) and the
  search has been ruled out by measurement; rings are now the largest single group of rejections
  and nothing is yet known about them.
- Whether coincident same-type features should also be merged when a pharmacophore is *read*, so
  the viewer's panel shows places rather than features. They are merged in `match` only, so what
  the panel and the file say is unchanged.
- LIT-PCBA.
- Any vendor round trip: CDPKit reading our `.pml` is the one independent parser, as H4 said.
