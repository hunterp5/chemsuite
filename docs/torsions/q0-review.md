# Torsion Explorer Q0: the library measured, and the gates frozen

Q0 of [TORSION_PLAN.md](../TORSION_PLAN.md), 2026-12-11. **The user approved the gates on
2026-12-11: the six that pass are frozen, and coverage is Q1 work** (see below).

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
    half a minute each. On the first run, workers stalled for minutes at about 1.3 GB on such
    components, and Claude Code stopped the job when the PC ran low on memory.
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

Wang's ligands are split in half by PDB id: 1,668 ligands in A, 1,684 in B. The minimum count
and thresholds were chosen on A only. The rule was the most specific library and thresholds
that keep A's crystal bonds at least 85% green and under 3% red, with some margin. On A, that is
a minimum count of 20 with green at a relative frequency of 0.2 or above and red below 0.02
(87.8% green, 2.4% red). A minimum count of 10 passes on A only by 0.1 point of red (2.9%). The
gates are then measured on B, which played no part in the choice. COD's held-out compounds
barely move with either choice, so they could not have made it.

All rows below are measured at minimum count 20, thresholds 0.2/0.02.

| Set | Bonds | Green | Amber | Red |
|---|---|---|---|---|
| COD held-out compounds | 81,877 | 93.9% | 5.5% | 0.5% |
| Wang half B (test) | 8,211 | 87.2% | 10.0% | 2.8% |
| Wang half A (used to choose) | 7,973 | 87.8% | 9.8% | 2.4% |

Distorted poses start from bonds the crystal pose has green:

| Distortion | Flagged on Wang B (amber or red) | All Wang: bonds, flagged, red |
|---|---|---|
| sp3 C–C turned 60° (eclipsed) | 99.0% | 1,973, 98.8%, 85.3% |
| Amide or ester C(=O)–N/O turned 90° | 100% | 1,400, 100%, 97.1% |
| One bond at random, turned 60–120° | not split | 3,300, 60.4%, 35.3% |

The random turn is not a fair test. A 60–120° turn often lands on another real rotamer (an sp3
C–C has a peak every 120°, a biaryl has two), so it is reported but not proposed as a gate.

**Level reached:**

| Set | Two shells | One shell | Bond atoms | Hybridization only | No data |
|---|---|---|---|---|---|
| COD held-out bonds | 39.0% | 37.5% | 22.7% | 0.7% | 0% |
| All Wang ligand bonds | 22.3% | 52.3% | 25.4% | 0.01% | 0% |

So a quarter of drug-like bonds are graded on the two bond atoms' types alone, with no neighbor
seen. The share read with their neighbors (one or two shells) is 63% at minimum count 50, 74.6%
at 20 and 80.8% at 10.

**Speed:** finding and scoring every rotatable bond takes 1.26 s per 1,000 Wang ligands on one
core.

**Threshold sweep on all of Wang:** a higher green level or a lower minimum count trades crystal
greens for detection.

| Minimum count, thresholds | Wang green | Wang red | Eclipsed flagged | Amide turned flagged |
|---|---|---|---|---|
| 50, 0.2/0.02 | 88.4% | 2.1% | 98.7% | 100% |
| 20, 0.2/0.02 | 87.5% | 2.6% | 98.8% | 100% |
| 10, 0.2/0.02 | 86.8% | 3.1% | 99.1% | 100% |
| 20, 0.1/0.01 | 92.7% | 1.6% | 97.6% | 100% |
| 20, 0.25/0.05 | 84.7% | 4.7% | 99.1% | 100% |

**Red bonds in the crystal ligands:** 336 of 3,352 Wang ligands (10%) have at least one red bond.
The most common is sp3 CH2–CH2, with 115 of the 418 red bonds. Measured, their C–C–C–C angles
(folded to 0–180°) are:

| 0–30° | 30–60° | 60–90° | 90–105° | 105–135° | 135–150° | 150–180° |
|---|---|---|---|---|---|---|
| 12 | 15 | 24 | 18 | 27 | 19 | 0 |

- 39 (34%) are near an eclipsed angle (0–30° or 105–135°): strained as measured.
- 19 sit 30–45° off anti (135–150°). That is a modest turn, and their red grade says the CH2–CH2
  histograms are narrow, either from the κ = 30 smoothing or because COD's chains sit tightly in
  their staggered minima.
- The other 57 lie at 30–105°, around and past gauche (60°). Those near 60° are red for the
  same reason: the histograms are narrow.
- So the red CH2–CH2 bonds are partly real strain and partly a strict library. A wider kernel or
  a per-level threshold for sp3–sp3 keys is Q1 work, and this table is measured again after it.

## Gates (frozen 2026-12-11)

Wang gates are measured on half B. Coverage was not frozen: the user made reaching it Q1 work.

| Gate | Proposed | Measured | Margin |
|---|---|---|---|
| COD held-out bonds not red | ≥ 99% | 99.5% | 0.5 pt |
| Wang B crystal bonds green | ≥ 85% | 87.2% | 2.2 pt |
| Wang B crystal bonds red | < 3% | 2.8% | 0.2 pt |
| Eclipsed sp3 C–C flagged (Wang B) | ≥ 95% | 99.0% | 4.0 pt |
| Amide or ester turned 90° flagged (Wang B) | ≥ 95% | 100% | 5.0 pt |
| Speed per 1,000 molecules | < 2 s | 1.26 s | |
| Bonds read with their neighbors (one or two shells) | **≥ 90% (the draft's)** | **74.6%: fails** | −15.4 pt |

- **Thin margins:** red is 0.2 points under its bar and green 2.2 points over. Q1's rebuild,
  with an R-factor filter or a wider sp3 kernel, could move either one.
- **Coverage fails as drafted.** At no minimum count built does the share of bonds read with
  their neighbors reach 90%: 80.8% at 10 is the most. The choices are:
  - lower the bar to what is measured (about 75%) and accept that a quarter of bonds are graded
    on the bond atoms alone;
  - or make coverage Q1 work. Candidate fixes: a level between one shell and the bond atoms,
    neighbors typed by element and aromaticity only; pooling counts across levels; adding
    PDB-bound ligands to the statistics.
- **Changes from the draft gates:**
  - The held-out bar is raised from 95% to 99% not red.
  - "One bond rotated 60–120° off" is replaced by the two physics-based distortions, for the
    reason above.
  - Wang is split so its gates are not measured on the data that chose the settings.

## Settled in Q0

- **Minimum count 20 and thresholds 0.2 / 0.02**, chosen on Wang half A.
- **`scripts/review/torsion_bench.py` is a script**, like the conformer bench, not a `-m bench`
  pytest set. The half split used for the gates is not in it yet; Q1 adds it.

## Open

- **No R-factor filter yet.** COD's search server (`result.php?format=csv`, which returns its
  whole `data` table with cell, temperature and quality columns) answered once, then dropped
  every connection. Q0 filters on COD's own validity flag only. Q1 retries once, and if R ≤ 0.05
  changes the numbers above, that change goes in this review.
- **RDKit's ETKDG torsion terms** were not run as a comparator. The two physics-based
  distortions give a ground truth that comparator would not.
