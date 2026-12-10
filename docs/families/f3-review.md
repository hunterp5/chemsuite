# Family Regions F3: kinase conformation, measured (2026-12-10)

**Engine:** `chemsuite/macromolecule/families/conformation.py`. **Bench:**
`scripts/review/conformation_bench.py`.

**Method.** The criteria are Modi & Dunbrack's (PNAS 2019), implemented from the paper, with no
code read.
- **Spatial group.** It comes from D1 (αC-Glu(+4) Cα to DFG-Phe Cζ) and D2 (β3-Lys Cα to
  DFG-Phe Cζ).
- **Dihedral cluster.** It uses the seven X-DFG dihedrals and the paper's distance:
  - the nearest of the spatial group's Table S2 centroids is taken;
  - a chain further than 0.3 from it is noise.
- **αC.** It is in when the Lys Cβ and Glu Cβ are within 10 Å.
- **Spatial cutoffs.** The paper publishes none, so they were set on the tune half.

## Truth and sample

**The truth.** It is Dataset S1 from the paper's supplementary files: 4,834 human kinase chains,
each with its spatial group, cluster, dihedrals and αC Cβ distance.
- It comes with a CC BY-NC-ND 4.0 article, so it is used for measurement only. It is kept in
  `samples/families/zenodo/si/` and never committed (CLAUDE.md, Decided).
- Zenodo 2580462 holds the preprint's older six-state labels and is not used.

**The sample.**
- Up to 120 chains were taken per cluster, with Noise counted as a cluster: 980 chains from
  891 entries, fetched from RCSB.
- They were split into halves by kinase name with `families_bench.half`, the split F1 used.
- The cutoffs and everything else were frozen before the test half was scored. It was scored
  once.

## Spatial cutoffs (from the tune half)

On tune, the groups separate cleanly:

| Distance | Group | Range on tune |
|---|---|---|
| D1 | DFGin and DFGinter | 3.6–11.15 Å |
| D1 | DFGout | 12.1–16.8 Å |
| D2 | DFGinter | 7.0–9.95 Å |
| D2 | DFGin | 11.5–22.8 Å |

The cutoffs are frozen at the middle of each gap:
- **DFGout** when D1 > 11.5 Å;
- otherwise **DFGin** when D2 ≥ 10.75 Å;
- otherwise **DFGinter**.

## Gates (proposed in the plan, approved 2026-12-10)

| Gate | Needed | Tune | **Test** |
|---|---|---|---|
| 1. Spatial group agrees | ≥ 95% | 100.0% (440/440) | **97.4%** (484/497) |
| 2. Cluster agrees, chains S1 assigns a cluster | ≥ 90% | 97.4% (369/379) | **94.8%** (423/446) |
| 3. BLAminus precision | ≥ 95% | 96.6% (57/59) | **100%** (48/48) |
| 3. BLAminus recall | ≥ 95% | 100% (57/57) | **100%** (48/48) |
| 4. αC in/out agrees with S1's own Cβ distance | ≥ 97% | 99.1% (448/452) | **99.2%** (511/515) |
| 5. Time per chain, after the search | ≤ 5 ms | median 0.6 ms | **median 0.6 ms**, max 3.6 ms |

**Every gate passes on the test half.**

S1's noise chains are called noise by us in 95.5% of cases (107 of 112, both halves).

## What is not measured, and where it differs

**Not measured: 5.2% of test chains (27), 3.5% of tune.** They are counted apart, not dropped:
- **The DFG residue is not a Phe.** Across both halves this is 23 Leu, 11 Met, 4 Trp and 1 His.
  These are DLG, DMG, DWG and DHG kinases. There is no Cζ to place, so the spatial group, and
  with it the cluster, is left blank and a note says why.
  - Modi & Dunbrack still assign these, presumably from another atom; the paper does not say
    which.
  - The αC state is still given.
  - A DYG kinase's Tyr has a Cζ where the Phe's would be, and is measured.
- **A β3 Lys, αC Glu or Glu(+4) is not modeled** (4 chains across both halves).

**Cluster disagreements** are almost all chains we call noise that S1 assigned (test half):

| S1 cluster | Called noise by us |
|---|---|
| BLBtrans | 14 |
| ABAminus | 11 |
| BABtrans | 4 |

- The paper assigned its core members by DBSCAN density, and only its noise points by the 0.3
  centroid rule. A member at the edge of an elongated cluster can therefore sit further than
  0.3 from the centroid. We apply the centroid rule to every chain, which is the only rule
  that can be implemented without the paper's whole dataset.
- No chain moved between DFGin and DFGout clusters.
- BLAminus, the active conformation, has no false calls on the test half.
