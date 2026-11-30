# Alignment A0 review: licences, kernel speed, benchmark

Part of [ALIGN_PLAN.md](../ALIGN_PLAN.md). Sequence gates measured 2026-11-29, the structure
gate 2026-11-30; the gates were approved by the user on 2026-11-30.

## Licences (decided with the user, 2026-11-26)

Recorded in CLAUDE.md "Decided": the BLOSUM/PAM matrices ship as data with citations and
SHA-256 pins; BAliBASE, PREFAB, SABmark, HOMSTRAD and qscore are used for local measurement
only (`samples/align/`, never committed); MAFFT, FAMSA and MUSCLE 5 run only in the WSL conda
env `cs-align-bench`.

## The benchmark (in progress)

Sets: drive5's collection (`scripts/review/align_bench.py fetch`): BAliBASE 3 (386 families,
ten categories), BALIS (its 180 families with structures), SABRE (423, from SABmark). Core
columns are the reference's upper case. Families are split in halves by CRC32 of the ID;
everything is tuned on the train half and the gates are judged on the test half.

**The scorer.** Our Q and TC agree to three decimals with Edgar's `qscore` (built locally in
WSL from its source, never committed) on the five families checked.

**Comparators** (WSL env `cs-align-bench`, one thread each, run side by side): MAFFT 7.526
(L-INS-i, FFT-NS-2, `--auto`), FAMSA 2.4.1, MUSCLE 5.3.

**BAliBASE 3, train half, mean Q / TC** (n families; 2026-11-26):

| Method | RV11 (BB11) | RV12 (BB12) | all |
|---|---|---|---|
| MAFFT L-INS-i | 0.687 / 0.460 (19) | 0.943 / 0.856 (23) | 0.872 / 0.620 (193) |
| MAFFT `--auto` | 0.687 / 0.460 | 0.943 / 0.856 | 0.871 / 0.617 |
| MUSCLE 5 | 0.714 / 0.480 | 0.946 / 0.869 | 0.895 / 0.646 |
| FAMSA | 0.658 / 0.419 | 0.928 / 0.841 | 0.840 / 0.532 |
| MAFFT FFT-NS-2 | 0.580 / 0.340 | 0.914 / 0.796 | 0.830 / 0.517 |
| chemsuite, progressive + refinement (no library) | 0.623 / 0.384 | 0.926 / 0.841 | 0.831 / 0.526 |
| chemsuite, with the consistency library (A3) | 0.618 / 0.374 | 0.943 / 0.868 | 0.849 / 0.559 |
| chemsuite, posterior library (weight 20, delta 0.01, epsilon 0.9) | 0.672 / 0.419 | 0.947 / 0.873 | 0.876 / 0.588 |
| the same, weight 40 | 0.683 / 0.435 | 0.943 / 0.867 | 0.878 / 0.587 |
| **posterior library with end gaps (frozen, the default)** | **0.688 / 0.486** | **0.952 / 0.885** | **0.876 / 0.603** |

With the library, chemsuite matches L-INS-i on RV12 and passes FAMSA overall, in under a third
of L-INS-i's total time (480 s against 1,680 s for the same 193 families, ours using several
threads). **RV11 (equidistant, under 20% identity) does not move: 7 Q and 8.6 TC short of
L-INS-i**, so the proposed RV11 gate fails as things stand. The library is built from
identity-weighted pairwise alignments, which are least reliable exactly there.

**Probabilistic consistency** (decided with the user, 2026-11-26): the library's pairs now come
from pair-HMM match posteriors (ProbCons' design: Do et al., Genome Res. 2005, 15, 330; our own
code), with the HMM's emission odds taken from BLOSUM62 itself (its implied background and
scale, lambda 0.324 against the published 0.318) and two consistency transformations. A test
checks the posteriors against every path enumerated. On the train half this lifts RV11 by 5.4
Q, and the overall Q passes L-INS-i's (0.876 against 0.872); RV11 is now 1.5 Q and 4.1 TC
short of L-INS-i.

**End gaps.** The first posterior library made BB40 (long terminal extensions) worse, TC
0.681 to 0.606: the pair HMM charged an overhang like an internal gap, where the identity
library's ends-free alignments had not. The HMM now gives gaps in the first or last row or
column their own probabilities (open 0.05, extend 0.97); the exact-enumeration test covers
both. On the train half BB40 went to 0.924 / 0.703 and RV11's TC to 0.486. The settings
were then frozen (weight 20; delta 0.01, epsilon 0.9; ends 0.05 / 0.97; two transformations)
before the test half was run, once.

### The held-out test half (run once, frozen settings)

| Method | RV11 | RV12 | all | seconds |
|---|---|---|---|---|
| MAFFT L-INS-i | 0.612 / 0.369 (19) | 0.931 / 0.832 (21) | 0.869 / 0.597 (193) | 2,234 |
| MUSCLE 5 | 0.657 / 0.388 | 0.939 / 0.855 | 0.882 / 0.611 | 8,083 |
| FAMSA | 0.565 / 0.327 | 0.916 / 0.806 | 0.830 / 0.520 | 52 |
| MAFFT FFT-NS-2 | 0.509 / 0.247 | 0.899 / 0.771 | 0.824 / 0.491 | 242 |
| **chemsuite** | **0.596 / 0.357** | **0.934 / 0.833** | **0.865 / 0.578** | 348 |

Per category, test half (chemsuite against L-INS-i, Q / TC): BB20 0.911 / 0.315 against
0.918 / 0.410; BB30 0.748 / 0.353 against 0.798 / 0.433; BB40 0.930 / 0.581 against
0.906 / 0.546; BB50 0.860 / 0.583 against 0.891 / 0.602; BBS1 0.889 / 0.788 against
0.870 / 0.750; BBS2 0.937 / 0.531 against 0.937 / 0.525; BBS3 0.888 / 0.581 against
0.932 / 0.763; BBS5 0.886 / 0.522 against 0.905 / 0.538.

**Accuracy gate: met.** RV11 is 1.6 Q and 1.2 TC behind L-INS-i (allowed: 2 and 3); RV12
is 0.3 Q and 0.1 TC ahead. Overall chemsuite sits between L-INS-i and FAMSA. Known weak
spots, for later work: BB30 (divergent subfamilies, 5 Q and 8 TC behind) and BBS3 (the same
with terminal extensions, 18 TC behind), where L-INS-i's local pair alignments may matter.
MUSCLE 5 is the most accurate tool here overall, at 23 times L-INS-i's time.

### Speed (50 sequences × 400 residues, `samples/align/speed/fam50x400.fa`)

| | seconds |
|---|---|
| MAFFT L-INS-i, one thread (WSL, nothing else running) | 8.1 |
| MUSCLE 5, one thread | 33.6 |
| FAMSA, one thread | 0.27 |
| chemsuite, one thread (`NUMBA_NUM_THREADS=1`, WSL) | 15.5 |
| chemsuite, 12 threads (WSL) | 5.0 |
| chemsuite, 12 threads (Windows, native) | 6.5 |

**Speed gate: met.** 6.5 s natively (gate: 10 s), and 1.9 times L-INS-i on one thread
(gate: 3 times). On a single-core machine the absolute gate would not hold (15.5 s). The
47 s for L-INS-i measured earlier was contended by the benchmark jobs running beside it.

Not yet measured: the "beats our ClustalW-style baseline in all six categories" gate (the
no-library run, cs-v2, exists only on the train half).

What it took to get there, measured on a 58-family sample of the train half:
- The first progressive version scored Q 0.664: residues were set against gappy profile
  columns almost for free while gaps paid full price. Weighting each gap step by the occupancy
  of the column it holds fixed it (one family went from Q 0.44 to 0.96).
- BLOSUM45 with open 15 / extend 1 reached ClustalW (0.780 / 0.443 against its 0.769 / 0.450).
- Refinement on the weighted sum-of-pairs score: 0.804 / 0.491 (two passes; more gain nothing).
- The consistency library (A3), weight 4 with BLOSUM62 11 / 1: 0.832 / 0.567, against
  L-INS-i's 0.862 / 0.591 on the same sample.

## The structure gate (2026-11-30)

**Coordinates.** The sets hold sequences only; `scripts/review/align_structures.py` fetches
each named entry from RCSB (CC0; wwPDB's obsolete archive as a fallback, never needed: every
entry was found) and keeps each chain's modelled amino acids and Cα, in
`samples/align/structures/` (local). A sequence counts as having a structure when 95% of its
residues map onto a same-letter modelled residue (a local alignment); a family counts when every
sequence does: BALIS 87 of 90 (train) and 85 of 90 (test), SABRE 216 of 216 and 206 of 207.
BALIS and SABRE stand in for the plan's SABmark Twilight and HOMSTRAD: SABRE is SABmark (its
Twilight and Superfamilies sets) made consistent, and BALIS is BAliBASE's structural subset.

**How structure enters.** For each pair of chains with coordinates (`align/structural.py`):
superpose on the pairs whose sequence posterior is above 0.5 (then 0.2, then 0.05, while the
pairs found cover under half the shorter chain), realign on a TM-score-like closeness by
dynamic programming, refit on the pairs within 5 Å, three rounds; the final pairs within 4 Å
are the correspondences. The library entry becomes `0.1 P + 0.9 S` (S the closeness of those
pairs) before the two consistency transformations, so structure reaches sequences through
third ones too. Sequences without coordinates keep their posteriors only.

**The correspondences alone** (train half, against the reference core pairs; precision /
recall):

| %id | SABRE, posterior > 0.5 | SABRE, structural | BALIS, posterior > 0.5 | BALIS, structural |
|---|---|---|---|---|
| < 20 | 0.583 / 0.173 | 0.704 / 0.385 | 0.666 / 0.266 | 0.706 / 0.413 |
| 20–30 | 0.856 / 0.562 | 0.924 / 0.776 | 0.835 / 0.570 | 0.863 / 0.707 |
| 30–50 | 0.932 / 0.753 | 0.956 / 0.865 | 0.938 / 0.805 | 0.946 / 0.865 |

(The structural columns for BALIS are from the single-seed version; the seed fallbacks were
added after.) The weight was tried at 0.5, 0.8, 0.9 and 0.97 on the train half and set at
0.9 (a plateau from 0.8 up).

**The held-out test half, run once** (mean Q / TC, n families):

| %id | BALIS, sequence only | BALIS, with structure | SABRE, sequence only | SABRE, with structure |
|---|---|---|---|---|
| < 20 | 0.330 / 0.088 (13) | **0.494 / 0.233** | 0.352 / 0.107 (82) | **0.597 / 0.357** |
| 20–30 | 0.714 / 0.529 (37) | **0.830 / 0.686** | 0.675 / 0.464 (75) | **0.874 / 0.752** |
| 30–50 | 0.892 / 0.763 (31) | **0.923 / 0.820** | 0.871 / 0.751 (45) | **0.940 / 0.887** |
| ≥ 50 | 0.935 / 0.840 (4) | **0.996 / 0.985** | 0.993 / 0.990 (4) | **1.000 / 1.000** |
| all | 0.730 / 0.562 (85) | **0.820 / 0.680** | 0.595 / 0.395 (206) | **0.780 / 0.629** |

For scale, the sequence-only tools on the same halves (all families): BALIS L-INS-i
0.739 / 0.580, MUSCLE 5 0.760 / 0.591, FAMSA 0.730 / 0.559; SABRE L-INS-i 0.597 / 0.395,
MUSCLE 5 0.631 / 0.427, FAMSA 0.597 / 0.401.

**Structure gate: met.** With structures every bin scores at least as well as without, and
the bins under 30% identity gain 12–25 Q. Sequence-only, chemsuite matches L-INS-i on SABRE.

**The limit.** The first fit is seeded from the sequence posteriors. Below about 25% identity
the seeds can be wrong or bunched in one segment, and then the fit is wrong (a synthetic family
at 25% identity was recovered on one seed of four). A seed-free start (fragment
superpositions, as TM-align does) would lift that bin further; it is the "fold alignment"
the plan leaves for later.

**Speed with structures** (50 × 400, synthetic coordinates, Windows, idle): 9.3 s, against
7.3 s for the same run without them (the sequence-only figure above, 6.5 s, was measured on
an earlier day; the difference is machine noise). Inside the 10 s gate, with little room.

## Kernel micro-benchmark (2026-11-26, Windows PC, Python 3.12, numpy 2.5.4, numba 0.68.1)

`python scripts/review/align_kernel_bench.py`: a Gotoh global alignment with traceback
pointers on random 400-residue sequences, 50 sequences (1,225 pairs), best of three.

| Kernel | One pair, 400 × 400 | All 1,225 pairs |
|---|---|---|
| numpy, row by row | 8.7 ms | 10.6 s (estimated) |
| numpy, batched over all pairs | | 7.9 s |
| numba (`njit`, plain loops) | 0.53 ms | 0.68 s (plus 1.6 s compile, once) |

The numpy and numba scores agree exactly.

**What it means for the speed gate (50 × 400 aa in 10 s or less).** In numpy, the all-pairs
alignments that the guide tree, the consistency library (A3) and the structure library need
already take 8–11 s on their own, before any profile alignment or refinement; batching over
pairs gains only 25%, because the row loop is bound by memory traffic, not Python overhead.
A consistency pass needs forward, backward and posterior passes over every pair (about three
times this), so A3 is out of reach in numpy. In numba the same all-pairs work takes 0.7 s, so
the whole aligner with consistency fits the gate with room to spare.

numba is already installed with the base dependencies (umap-learn and pacmap require it; BSD
licence), but chemsuite does not depend on it directly. Using it in the aligner would make it a
direct dependency. **Decided with the user (2026-11-26): numba is a direct dependency**
(`numba>=0.60` in `pyproject.toml`) and the DP kernels are written with `njit(nogil=True)`, so
consistency (A3) and the structure library stay in the plan.
