# Torsion Explorer Q0: the library measured, and the gates proposed

Q0 of [TORSION_PLAN.md](../TORSION_PLAN.md), 2026-12-11. The gates below are **proposed, not frozen**:
the user approves them before Q1 starts.

## Data and licenses

- **Source:** COD's chemical structure collection (molecules.crystallography.net). Its license
  reads: "All data in the COD chemical structure collection are freely available under the
  CC0 Public Domain Dedication". The page asks users to cite Vaitkus, Merkys, Sander, Quirós,
  Thiessen, Bolton & Gražulis, J. Cheminform. 2023, 15, doi:10.1186/s13321-023-00780-2. COD
  itself asks that the original authors be acknowledged. Each record carries its paper in
  `PUBCHEM_SUBSTANCE_COMMENT`. The shipped NOTICE (Q1) will cite the paper and say this.
- **Fetched:** `rsync -rt rsync://molecules.crystallography.net/sdf/`, 365,330 entry SDFs (5.6 GB,
  directory times of 2026-05-27). They were synced into WSL, then packed into 61 gzipped shards
  in `samples/torsions/cod/` (750 MB). Nothing is committed.
- **Each record:** one V2000 SDF with bonds, charges, hydrogens and the crystal's Cartesian
  coordinates for the whole entry (every component, every copy). It carries COD's
  `COD_SDF_VALIDITY_STATUS` (1 = valid) and `COD_SDF_ISSUES`, but no R-factor.
- **Wang et al.'s ligands** come from the PDB (CC0) through the conformer bench's local copy
  (`samples/conformers/wang/`). They are used for measurement only.

## What `scripts/build_torsion_library.py` does

- **Entries:** keeps entries COD marks valid with no issues. That left out 96,053 (26%).
- **Components:** splits each entry into components and keeps the organic ones (H, B, C, N,
  O, F, Si, P, S, Cl, Se, Br, I) with 4 to 100 heavy atoms and at least one rotatable bond.
  - Components above 100 heavy atoms are left out. Sanitizing and InChI on them took up to
    half a minute each, and two workers ran out of memory.
  - 82 components RDKit could not sanitize and 164 with no InChI were left out and counted.
- **Weighting:** the result was 191,216 components of 110,938 distinct compounds (InChIKey
  connectivity block) and 839,237 torsions. Each compound counts once however many entries and
  copies show it.
- **Hold-out:** one compound in ten (11,334) is held out by InChIKey. Polymorphs and
  re-depositions of a held-out compound are never mined.
- **Mirror images:** each angle is counted together with its mirror image, because keys carry
  no stereo.
- **Keys:** four levels (two shells, one shell, bond atoms, hybridization pair).
  - At each level, the angle is measured from neighbors ranked only by what that level's key
    sees.
  - Neighbors that tie are equivalent there, so every combination is counted, each weighted
    by 1 over the number of combinations.
- **Histograms:** 72 bins, smoothed with a von Mises kernel (κ = 30, about 10°) and scaled so
  each histogram's highest point is 1.
- **Runtime:** extraction takes about 5 minutes on 4 workers, and the build takes 5 s.

## Measured (`scripts/review/torsion_bench.py`)

How many observations a key needs to be kept (its minimum count) decides how specific the
histograms are:

| Minimum count | Keys kept (levels 3 / 2 / 1 / 0) | Library size |
|---|---|---|
| 50 | 811 / 1,207 / 264 / 5 | 291 KB |
| **20 (recommended)** | 2,395 / 2,709 / 386 / 5 | 688 KB |
| 10 | 5,630 / 4,942 / 485 / 5 | 1.35 MB |

All rows below use the recommended minimum count of 20. Thresholds are green at a relative
frequency of 0.2 or above and red below 0.02 (amber between).

| Set | Bonds | Green | Amber | Red |
|---|---|---|---|---|
| COD held-out compounds | 81,877 | 93.9% | 5.5% | 0.5% |
| Wang et al.'s crystal ligands (3,352 read) | 16,184 | 87.5% | 10.0% | 2.6% |

Distorted poses start from bonds the crystal pose has green:

| Distortion | Bonds | Flagged (amber or red) | Red |
|---|---|---|---|
| sp3 C–C turned 60° (eclipsed) | 1,973 | 98.8% | 85.3% |
| Amide or ester C(=O)–N/O turned 90° | 1,400 | 100% | 97.1% |
| One bond at random, turned 60–120° | 3,300 | 60.4% | 35.3% |

The random turn is not a fair test. A 60–120° turn often lands on another real rotamer (an sp3
C–C has a peak every 120°, a biaryl has two), so it is reported but not proposed as a gate.

**Level reached:**

| Set | Two shells | One shell | Bond atoms | Hybridization only | No data |
|---|---|---|---|---|---|
| COD held-out bonds | 39.0% | 37.5% | 22.7% | 0.7% | 0% |
| Wang ligand bonds | 22.3% | 52.3% | 25.4% | 0.01% | 0% |

**Speed:** finding and scoring every rotatable bond takes 1.26 s per 1,000 Wang ligands on one
core.

**Threshold sweep:** a higher green level or minimum count trades crystal greens for detection.

| Minimum count, thresholds | Wang green | Wang red | Eclipsed flagged | Amide turned flagged |
|---|---|---|---|---|
| 50, 0.2/0.02 | 88.4% | 2.1% | 98.7% | 100% |
| 20, 0.2/0.02 | 87.5% | 2.6% | 98.8% | 100% |
| 10, 0.2/0.02 | 86.8% | 3.1% | 99.1% | 100% |
| 20, 0.1/0.01 | 92.7% | 1.6% | 97.6% | 100% |
| 20, 0.25/0.05 | 84.7% | 4.7% | 99.1% | 100% |

**Red bonds in the crystal ligands:** 336 of 3,352 Wang ligands (10%) have at least one red bond.
The most common is sp3 CH2–CH2 (115 of 418 red bonds), then CH2–O and CH2–C(sp2). Protein-bound
ligands are known to carry strained chains in some deposited models, so this is reported, not
tuned away.

## Proposed gates (frozen once approved)

| Gate | Proposed | Measured |
|---|---|---|
| COD held-out bonds not red | ≥ 99% | 99.5% |
| Wang crystal ligand bonds green | ≥ 85% | 87.5% |
| Wang crystal ligand bonds red | < 3% | 2.6% |
| Eclipsed sp3 C–C flagged | ≥ 95% | 98.8% |
| Amide or ester turned 90° flagged | ≥ 95% | 100% |
| Wang bonds read at hybridization level or not at all | < 1% | 0.01% |
| Speed per 1,000 molecules | < 2 s | 1.26 s |

Changes from the plan's draft gates:

- **Held-out bar raised** from 95% not red to 99%, since 99.5% was measured.
- **Distortion gate:** "one bond rotated 60–120° off" is replaced by the two physics-based
  distortions, for the reason above.
- **Coverage gate:** "90% non-generic" now means not read at the hybridization level.

## Settled in Q0

- **Minimum count 20:** the most specific histograms whose Wang red rate stays under 3%.
- **Thresholds 0.2 / 0.02.**
- **`scripts/review/torsion_bench.py` is a script**, like the conformer bench, not a `-m bench`
  pytest set.

## Open

- **No R-factor filter yet.** COD's search server (`result.php?format=csv`, which returns its
  whole `data` table with cell, temperature and quality columns) answered once, then dropped
  every connection. Q0 filters on COD's own validity flag only. Q1 retries once, and if R ≤ 0.05
  changes the numbers above, that change goes in this review.
- **RDKit's ETKDG torsion terms** were not run as a comparator. The two physics-based
  distortions give a ground truth that comparator would not.
