# Annotate F9: the Venus flytrap of class C GPCRs, measured (2026-12-21)

**Bench:** `scripts/review/vft_bench.py`. **Data:** `data/vft.json`, numbered as human mGlu5.

## Method

- **Built as the LBD is** (f5-review): the AlphaFold DB models (CC BY 4.0) of the 15 human receptors
  with the domain, superposed on mGlu5 with glutamate (3LMK). No model ships; the NOTICE credits
  them. The eleven earlier families' files are byte-identical.
- **Each lobe is superposed by itself**, since the lobes open and close. Where they meet comes from
  1EWK, which holds an open and a closed copy of mGlu1: laid on each other by lobe 1, residues
  210–341 and 480–512 (mGlu5 197–328 and 467–499) move by 7–11 Å and the rest by 0.2–0.4 Å. The
  second crossing is within two residues of 330.
- **Pocket:** the 14 residues within 5 Å of glutamate in 3LMK. **Hinge:** two residues either side
  of each of the three crossings.
- **The dimer interface is left out.** The rule, set first, was that half of mGlu5's interface
  positions (6N51) must also be at the interface of the calcium-sensing receptor (7DTT) and of GABA-B
  (4MS4). 10 of 22 are.
- **Cutoff:** 1e-22, by F7's rule, against the 22 other human proteins with Pfam's PF01094:
  glutamate-gated channels, natriuretic peptide receptors and guanylate cyclases.

## Truth

The number of the mGlu5 residue each residue lies on (Cα within 3 Å, each the other's nearest). It
comes from the same method as the profile, never from the same receptors. UniProt's glutamate
residues are independent of it and agree: in all eight mGlu receptors they lie on the same mGlu5
positions.

**5-fold cross-validation**, everything made again without the proteins scored; the 22 relatives are
in the folds too, so a cutoff never saw the relatives it is tested on. Nothing was changed after
the held-out E-values were seen.

## Gates (approved with the plan)

| Gate | Needed | **Held out** | Shipped profile |
|---|---|---|---|
| Receptors found | 15 of 15 | **14, missed** (GABA-B2) | 15 |
| Related proteins called a flytrap | none of 22 | **1, missed** (GUC2F) | 0 |
| UniProt's glutamate residues, mGlu1–8 | ≥ 97% | **100%** (58) | |
| All residues | ≥ 95% | **85.4%, missed** (4768/5586) | |
| Time per chain, median | ≤ 20 ms | 7.9 ms | |

**The user accepted the three misses (2026-12-21).**

- **GABA-B2 and the relatives cannot be told apart by a cutoff when it is held out:** it scores 2e-19,
  behind ANPRC (4e-21), GUC2F (5e-21) and GRIN1 (8e-20). With it in the profile the cutoff separates
  them, but the relatives were seen by that cutoff, so the shipped column is no measurement.
- **Most residues missed get no number:** 97.2% of the numbers given are right. A position only the
  mGlu receptors have is no column of the profile (406 columns for 471 residues).
- **By region:** lobe 1's parts 90.2% and 74.7%, lobe 2's 89.4% and 80.7%, hinge 92.3%, pocket 90.0%.
  GABA-B2, which is not found, counts as wrong throughout.
- **Outside the gate:** GABA-B1's GABA residues, 3 of 4 (a fifth lies on no mGlu5 residue); the
  calcium-sensing receptor's tryptophan residues, 4 of 4.
- **A receptor family left out** (GABA-B, taste 1, the calcium-sensing receptor and GPRC6A in turn;
  the mGlu receptors are over half of all and cannot be): 6 of 7 found, 78.4% of residues, 92.3% of the
  numbers given right.
- **Other proteins:** none of 4,320 other membrane proteins passes, and none of the seven class C
  receptors with no flytrap (GPRC5A–D, GPR156, GPR158, GPR179).
- **On structures:** 6N51 (mGlu5) and 7DTT (calcium-sensing receptor) have both domains in each
  chain; 4MS4's GABA-B1 and B2 are both found, at 23% and 20% identity to mGlu5.
