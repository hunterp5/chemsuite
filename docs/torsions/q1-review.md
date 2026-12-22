# Torsion Explorer Q1: coverage, the sp3 kernel, and the shipped library

Q1 of [TORSION_PLAN.md](../TORSION_PLAN.md), 2026-12-11. It measures the gates frozen in
[q0-review.md](q0-review.md) again, plus the coverage target the user made Q1 work.

## What changed

- **A coarse-neighbor key level.** Five levels now, most specific first:
  - 4: two shells;
  - 3: one shell, full types;
  - 2 (new): the bond atoms' full types, their neighbors typed only by element and whether
    they are aromatic, unsaturated or neither. The Q0 review's candidate named element and
    aromaticity only; the unsaturated mark was added so a carbonyl or alkene neighbor is not
    pooled with an sp3 one;
  - 1: the bond atoms;
  - 0: hybridization.

  Level 2's reference atoms are ranked by those coarse types, so the angle is still measured
  from atoms the key can see.
- **A wider smoothing kernel: κ = 20 (about 13°) instead of 30 (about 10°).** It eases the narrow
  CH2–CH2 histograms the Q0 review found.
- **The Wang half split is in the bench** (`torsion_bench.py wang … --half A|B`). Settings are
  chosen on A and the gates measured on B.
- **The library ships** as `chemsuite/chem/torsions/data/torsions-1.npz` (953 KB, minimum count 20,
  κ = 20). Its NOTICE cites COD (CC0), Vaitkus et al. 2023 and Gražulis et al. 2012, and credits
  the original authors. `library.SHA256` pins the file, and a test checks the shipped copy and
  four textbook torsions:
  - butane anti is green and eclipsed is red;
  - trans N-methylacetamide is green, and turned 90° it is red.

## Choosing on Wang half A (1,668 ligands)

Thresholds 0.2/0.02 throughout:

| Minimum count, κ | Read with neighbors | Green | Red | Eclipsed flagged | Amide turned flagged |
|---|---|---|---|---|---|
| 20, 30 | 94.5% | 86.4% | 2.8% | 98.8% | 100% |
| **20, 20 (chosen)** | 94.5% | 88.5% | 2.0% | 98.4% | 100% |
| 20, 12 | 94.5% | 91.2% | 1.2% | 96.3% | 100% |
| 10, 30 | 96.4% | 85.8% | 3.3% | 98.5% | 100% |
| 10, 20 | 96.4% | 88.0% | 2.4% | 98.1% | 100% |
| 10, 12 | 96.4% | 90.7% | 1.6% | 96.2% | 100% |

- **κ = 12** grades crystal poses best, but its eclipsed detection is only about 1 point above
  the 95% gate.
- **κ = 20 with minimum count 20** keeps margin on every gate.
- **The thresholds stay at 0.2/0.02.**

## The gates, on Wang half B and the COD hold-out

| Gate | Frozen | Q0 | Q1 |
|---|---|---|---|
| COD held-out bonds not red | ≥ 99% | 99.5% | 99.55% |
| Wang B crystal bonds green | ≥ 85% | 87.2% | 88.2% |
| Wang B crystal bonds red | < 3% | 2.8% | 2.3% |
| Eclipsed sp3 C–C flagged (Wang B) | ≥ 95% | 99.0% | 98.5% |
| Amide or ester turned 90° flagged (Wang B) | ≥ 95% | 100% | 100% |
| Speed per 1,000 molecules | < 2 s | 1.26 s | 0.93 s |
| Bonds read with neighbors (Q1 target) | ≥ 90% | 74.6% | 94.2% |

- **All seven pass.** Coverage counts two kinds of level. 74.7% of Wang B's bonds are read with
  full-type neighbors (levels 4 and 3), about as in Q0. Another 19.6% are read at the new coarse
  level 2, and that is what lifts the total to 94.2%.
- **Red margin:** 0.7 points, up from 0.2.
- **What the wider kernel gives up:** eclipsed bonds are still flagged, but fewer are graded red
  rather than amber (77% against 85% on all of Wang).

**Level reached:**

| Set | 4 | 3 | 2 | 1 | 0 |
|---|---|---|---|---|---|
| Wang B bonds | 22.1% | 52.6% | 19.6% | 5.8% | 0.01% |
| COD held-out bonds | 39.0% | 37.5% | 13.5% | 9.2% | 0.7% |

## Does the coarse level still discriminate? (Wang B, shipped library)

Coverage says which histogram a bond is read against, not whether that histogram can still
tell good angles from bad. So the gates are broken down by the level each bond is read at.
Distortions start from bonds the crystal pose has green.

| Level read at | Bonds | Crystal green | Crystal red | Eclipsed flagged | Amide turned flagged |
|---|---|---|---|---|---|
| 4 or 3 (full-type neighbors) | 6,128 | 87.8% | 2.6% | 100% (583) | 100% (655) |
| 2 (coarse neighbors) | 1,609 | 87.9% | 1.7% | 97.1% (313) | 100% (59) |
| The same 1,609 bonds in Q0's library | 1,609 | 92.7% | 0.8% | 97.1% | 100% |
| 1 (bond atoms only) | 473 | 94.1% | 0.8% | 95.5% (133) | 100% (15) |

In Q0's library these 1,609 bonds were read at the bond-atom level, with κ = 30.

- **Level 2 does discriminate.** It flags 97% of eclipsed bonds and every turned amide.
- **It is no better than the bond-atom level was for the same bonds:** detection is equal, and
  it marks about 5 points more of their crystal angles amber. So the coverage gain is real in
  what the key sees, but it adds no measured detection on these two tests.
- **Full-type neighbors (levels 4 and 3) are the strongest:** they catch every distortion.
- **What would make the coarse level count:** more detection there needs more data, for example
  PDB-bound ligand statistics (the plan's later option), so more bonds reach levels 4 and 3.

## The red CH2–CH2 bonds again (all of Wang)

There are 87 red CH2–CH2 bonds, down from 115. Their C–C–C–C angles, folded to 0–180°:

| 0–30° | 30–60° | 60–90° | 90–105° | 105–135° | 135–150° | 150–180° |
|---|---|---|---|---|---|---|
| 10 | 13 | 19 | 15 | 26 | 4 | 0 |

- 36 (41%) are near an eclipsed angle, against 34% in Q0.
- Only 4 sit 30–45° off anti, down from 19. The wider kernel removed most of the strict reds
  next to anti.

## Still open

- **The shipped library leaves out the 10% COD hold-out.** That is deliberate: it is exactly the
  library the gates measured. Rebuilding on every compound would add about 10% more data but
  ship a library no gate has measured. **Decided 2026-12-11 (the user): the hold-out stays out**
  of the shipped library, so it remains a test set the library never saw.

- **R-factor:** COD's metadata server (`result.php?format=csv`) still drops every connection
  (tried again 2026-12-11). The library keeps to COD's validity flag. If an R ≤ 0.05 filter
  becomes possible, the gates are measured again.
- **Coverage options left:** PDB-bound ligand statistics remain the plan's later option. With
  94% coverage they are not needed for the gate.
