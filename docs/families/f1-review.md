# Family Regions F1 review: the kinase engine

Part of [FAMILY_PLAN.md](../FAMILY_PLAN.md). Measured 2026-12-09.
- **Result: F1 passes every gate on the test half,** scored once (table below), against gates
  2–3 as revised with the user before that score.
- The sections after it record how the engine was tuned on the tune half, and the
  structure-based seed (option b), which was built and not adopted.

## Test half (scored once, 2026-12-09)

`families_bench.py score --method families`, with the engine as committed.

| gate | ePK test | ePK tune | seed members | required |
|---|---|---|---|---|
| 1. positives, not seed members | 100% of 435 (whole set) | | | ≥ 99% |
| 1. negatives passing | 0 of 850 (whole set) | | | none |
| 2. all pocket residues | **94.9%** (11,754) | 93.2% | 97.9% | ≥ 91% |
| 2. structures with ≥ 95% of pocket right | **66.4%** (140) | 69.5% | 83.3% | ≥ 65% |
| 3. β3 Lys | **97.8%** | 95.3% | 100% | ≥ 93% |
| 3. αC Glu | **97.8%** | 96.7% | 91.7% | ≥ 93% |
| 3. gatekeeper | **99.3%** | 96.0% | 100% | ≥ 93% |
| 3. hinge | **98.1%** | 94.9% | 100% | ≥ 93% |
| 3. DFG | **99.3%** | 94.0% | 100% | ≥ 93% |
| 4. per chain, warm | median 4.1 ms, max 37 ms | | | ≤ 20 ms, ≤ 1 s |

The weakest KLIFS regions on the test half:
- αE: 84.3%;
- αD: 85.1%;
- the hinge–αD linker: 87.8%;
- αC: 91.8%.

The structures gate passes by 1.4 points, about two structures. The PKA baseline gets 84.0% of
residues and 39.4% of structures on the same half.

## What was built

- `chemsuite/macromolecule/families/`, Qt-free:
  - `model.py`;
  - `data.py`, which loads `data/kinase.json`, pinned by SHA-256, with `data/NOTICE.txt`;
  - `search.py`: `search(structure)` and `scan(letters, family)`.
- `scripts/build_families.py` writes the data from the Pfam seeds and UniProt P05132.
- `scripts/review/families_bench.py score --method families` scores the engine as shipped.

**The method.** It differs from the plan in one way: the scorer.
- **Profiles.** Each Pfam seed (PF00069.32, PF07714.24) becomes a PSI-BLAST-style log-odds
  profile:
  - Henikoff weights;
  - BLOSUM62 pseudocounts, β = 10;
  - half-bit scores;
  - gap costs that follow the seed's inserts and gaps.

  The plan's "What is reused" table named `align/profile.py`'s sum-of-pairs column scores. A
  pseudocounted log-odds profile is the standard way to score one sequence against a family.
- **Columns.** Match columns are those where under half the seed has a gap. The InterPro seeds
  carry no RF line or lowercase inserts.
- **PKA.** Mouse PKA is aligned into each profile to number its columns, then added to the seed.
- **Membership.** A local alignment's E-value decides membership. Gumbel λ and K are fitted on
  random sequences drawn from BLOSUM62's background, at 100, 300, 1,000 and 3,000 residues; the
  largest K is kept. For PF00069, K is 0.074–0.086 across the lengths, and 0.086 is
  shipped (λ = 0.315). For PF07714, 0.092 is shipped (λ = 0.319).
- **The threshold**, E ≤ 1e-5, was fixed before any membership set was scored.
- **Numbering.** The best hit is aligned again with free chain ends and charged profile ends, in
  a window of 80 residues around the local hit, so a weak N-lobe is placed rather than trimmed.
  The hit is then masked and the chain searched again, for a second domain.

**The column map is checked:**
- On both profiles, each anchor column's top seed letter is the expected one (K72, E91, D166,
  D184, G186).
- All 85 of 1ATP's KLIFS pocket numbers land on a column.
- The only region number off a profile is αC's first residue, PKA 85. It falls in a PF00069
  insert, so αC shows from 86.

## Bench change: KLIFS numbering that does not match the file

Five structures are now skipped, for every method. For these, KLIFS's residue numbers point at
residues whose letters disagree with KLIFS's own pocket string (under 90% agree). The
structures were renumbered after KLIFS read them:
- 7tym IRR (5/76 agree)
- 8e06 LRRK1 (4/76)
- 9y68 LRRK2 (3/37)
- 9mhf PIK3R4 (6/79)
- 9x4x PINK1 (31/73)

The rule uses KLIFS's data alone. The engine itself finds LRRK2's kinase domain at 1874–2131.
The baseline is reported under both versions of the bench.

## Tune-half numbers

| | PKA baseline (F0 bench) | PKA baseline (now) | F1 engine | gate |
|---|---|---|---|---|
| all pocket residues | 79.4% | 81.3% | **93.2%** | ≥ 95% |
| structures with ≥ 95% of pocket right | 35.1% | 35.9% | **69.5%** | ≥ 85% |
| β3 Lys | 75.0% | 75.6% | 95.3% | ≥ 97% |
| αC Glu | 67.5% | 67.5% | 96.7% | ≥ 97% |
| gatekeeper | 86.7% | 88.8% | 96.0% | ≥ 97% |
| hinge | 85.2% | 87.2% | 94.9% | ≥ 97% |
| DFG | 90.6% | 92.7% | 94.0% | ≥ 97% |
| per chain, warm | 1.3 / 414 ms | 1.2 / 14 ms | 3.4 / 32 ms median / max | ≤ 20 ms / ≤ 1 s |

Seed members: 97.9% of residues, 83.3% of structures. The atypical group (PI3K, PIKK, RIO,
ADCK) gets 0%, as expected: those kinases are not in either profile.

**Membership** is scored on the whole set, with the threshold fixed beforehand:
- **Positives:** 100% of the 435 that are not seed members, and 100% of the 39 seed members.
- **Borderline:** 5.3% pass.
- **Negatives:** 2 of 861 pass, BUB1B (BUBR1, E = 1e-8) and PAN3 (E = 4e-10). Both are
  pseudokinases, and both have structures in KLIFS's kinase list (6tlj BUBR1; 9qtu PAN3, in the
  tune half). The negative set was chosen as "ATP-binding, in no CL0016 family". It lets in
  kinase-fold proteins that Pfam files elsewhere.

## What was tried on the tune half

| change | residues | structures |
|---|---|---|
| as shipped (gap 11/1, β = 10) | 93.2% | 69.5% |
| gap open 9 / 13 / 15 | 93.0 / 93.1 / 92.9% | 68.0 / 68.0 / 65.6% |
| gap extend 0.5 / 2 | 93.3 / 92.0% | 68.8 / 67.2% |
| β = 5 / 20 / 40 | 92.8 / 93.6 / 93.2% | 68.8 / 70.3 / 67.2% |
| profile end cost 0 / full | 93.2 / 93.2% | 69.5 / 69.5% |
| PF00069 only / PF07714 only | 92.8 / 91.6% | 68.8 / 64.1% |
| pure superposition on 1ATP chain E, seeded by the engine | 89.4% | 41.4% |

**Where the misses are.** Most failing structures are off by one or two residues in one segment,
and four misses out of about 85 already fail a structure:
- αE, +1, in TKL and STE kinases (ALK1/2, BMPR, TGFbR, MAP2K2, TAK1);
- the hinge–αD linker, −1, in CMGC and CAMK kinases (CDK5, CDKL2/3, CK2, CDC7, PASK);
- αC, −3 to −8, in COT, HGK and RSK;
- the divergent pseudokinases: Trb1/2, SgK223/269/495, VRK1–3, Haspin, PAN3, BUBR1.

**A quick test of structure was inconclusive.** Each tune chain was superposed rigidly on 1ATP
chain E (4 Å cutoff), seeded by the engine's numbering. Overall it got fewer structures right
than the profile: 41.4% against 69.5%.
- **It corrected most of the systematic shifts:**
  - CDKL3: 9 wrong → 0;
  - CDK5: 9 → 3;
  - CK1a: 20 → 3;
  - Haspin: 38 → 5;
  - ALK2: 22 → 9;
  - STLK5: 14 → 6;
  - SgK269: 22 → 11;
  - VRK3: 38 → 14.
- **It broke chains the profile had right,** where their conformation differs from PKA's: a
  moved αC or DFG falls outside the cutoff.
  - CaMK1d: 0 → 11;
  - CDK6: 3 → 24;
  - HIPK3: 3 → 75.

So structure does carry the information the profile lacks in the linker–αD and αE regions. A
single rigid reference is the wrong way to use it.

## Option b, the structure-based seed (built and measured 2026-12-09)

The user chose b. It was measured on a split of the tune half: tune-A, by CRC32 of the name
plus "/seed", supplies seed structures, and tune-B (58 structures) measures. On tune-B, one
structure is 1.7 points. The test half was not touched.

**The seed.**
- Each seed member's chain comes from RCSB by its UniProt accession, best resolution first.
  The first chain in which the engine numbers at least 200 modeled positions of PKA 40–300 is
  kept: `families_bench.py fetch-seeds`.
- 40 of the 145 seed members have such a chain. They are mostly tyrosine kinases, like the
  Pfam seeds. Tune-A adds 66 more.
- The library grows outward from 1ATP chain E, closest by sequence first. Each structure is
  numbered by voting over its 8 closest numbered structures. The votes come from
  `align/structural.py` correspondences, fitted lobe by lobe (N-lobe up to PKA 120, C-lobe
  from 121), kept in increasing order and filled from the sequence numbering.
- A profile with PKA's own numbers as columns is built from the numbered library. The Pfam
  profiles keep membership.

| tune-B | residues | structures |
|---|---|---|
| Pfam profiles (as shipped) | 94.3% | 72.4% |
| structural profile, 41 structures (seed members) | 94.1% | 72.4% |
| structural profile, 107 structures (seed members and tune-A) | 94.9% | 72.4% |
| each chain numbered by its own coordinates against the 107, k = 3 / 8 | 95.0 / 94.8% | 69.0 / 70.7% |
| majority of the three numberings | 95.4% | 74.1% |

**Verdict: not adopted.**
- The best gain is about one point of residues and one structure, which is within noise at this
  size.
- The vote would ship CA coordinates and fit coordinates at run time. That fit breaks chains in
  other conformations: FGFR1 4uwb, which is DFG-out, loses its DFG.
- The shipped engine is unchanged.

**Where the losses are.** The Pfam profile and the coordinate vote agree on 4,551 tune-B
pocket residues, and KLIFS differs on 65 of them (1.4%), mostly Trb1/2. So the truth is not the
ceiling. The misses are where the two methods disagree. Neither sequence nor a rigid fit settles
those places, especially in the variable linker–αD and αE segments.

**What 85% of structures asks for.**
- On the full tune half, 39 of 128 structures fail. Twelve of them are the divergent
  pseudokinases: Trb1/2, SgK223/269/495, VRK1–3, Haspin, PAN3, BUB1 and BUBR1. Even with
  those failing, a method could reach at most 116/128, 90.6%.
- To reach 85% (109 structures), a method must get all but 7 of the other 116 right. The engine
  gets 89 of them.
- The other 27 failures are mostly one segment off by one or two residues. Four misses out of
  about 85 already fail a structure.

## Revised gates 2–3 (decided with the user 2026-12-09, before the test half)

These were frozen before the test half was scored. The test half is scored once, with the
engine as committed in `kinase.json`, SHA-256 `e27fd2ea…`, and no further tuning. Gates 1 and 4
are unchanged.

2. **Correspondence.** At least 91% of all pocket residues right, and at least 65% of
   structures with 95% of their pocket right. The engine gets 93.2% and 69.5% on the tune half.
   The margin is the baseline's spread between its halves, 4–5 points.
3. **Anchors.** At least 93% each for the β3 Lys, αC Glu, gatekeeper, hinge and DFG, with the
   frozen KLIFS outliers left out. The engine gets 94.0–96.7% on the tune half.

## Decisions for the user

1. **Gate 1, the negatives: decided 2026-12-09.** Any protein that KLIFS lists as a human
   kinase (`klifs/kinome.json`, 555 kinases) is left out of the negatives. The rule takes out
   11 proteins:
   - BUB1B and PAN3;
   - BCKD, BCR, TAF1, HXK4 and FASTK;
   - PDK1–4.

   With the threshold unchanged (E ≤ 1e-5), **gate 1 passes**: 100% of the 435 positives and
   0 of the 850 negatives. The best negative, ZNFX1, scores E ≈ 1e-4.
2. **Gates 2 and 3.** The engine more than halves the baseline's misses: 93.2% of residues
   against 81.3%, and 69.5% of structures against 35.9%. Its anchors are at 94–97%. Neither the
   approved tuning nor a superposition-based seed reaches 95% of residues, 85% of structures
   and 97% anchors. The choices:
   - **a.** Fallback 2: add tune-half kinases from the groups that miss (TKL, CMGC, CK1, CAMK,
     STE) as seed members, from UniProt. From then on the tune half no longer measures honestly,
     and only the test half does.
   - **b.** A structure-based multiple alignment of the seed members' PDB chains (CC0), built
     progressively with `align/structural.py`, not by fitting each chain to PKA alone. Its
     columns would be numbered in PKA. This changes the approved fallback ("superposed with
     `align/structural.py`") from one reference to a progressive alignment.
   - **c.** Revise the gates to what the engine reaches, then score the test half once.
