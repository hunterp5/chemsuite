# Annotate F4: class A GPCRs, measured (2026-12-21)

**Engine:** `chemsuite/macromolecule/families/` (`generic.py` counts the helices).
**Bench:** `scripts/review/gpcr_bench.py`. **Data:** `data/gpcr_a.json`.

## Method

- **The profile** is computed from GPCRdb's residue tables (CC BY 4.0, credited in the NOTICE) of
  159 human receptors: the benchmark's tune half and the members of Pfam's 7tm_1 seed. Its columns
  are GPCRdb's structure-corrected positions (`3.50x50`); a bulge (`x461`) is an insertion. A loop
  is lengthened at a cost taken from its mean length, so a 240-residue ICL3 does not split a
  receptor in two.
- **The numbering** is Ballesteros–Weinstein, counted along the chain from each helix's x.50. Each
  helix reaches as far as it does in the median receptor.
- **The first profile, Pfam's 7tm_1 seed alone (62 sequences), was dropped:** 90.0% of TM1–7
  residues on tune, against 95.3% now.
- **The null model** draws from the receptors' own composition. With BLOSUM62's background, 7
  other membrane proteins passed.
- **Fused proteins** (T4 lysozyme in 2RH1) are cut out before the alignment where the file
  numbers them apart from the receptor. One numbered along with it cannot be told from it.

## Truth and sample

- **Correspondence:** GPCRdb's sequence-based numbers for the 287 human class A receptors, split by
  `families_bench.half`; the 26 members of the Pfam seed are scored apart.
- **Membership:** reviewed human UniProt sequences. Positives: Pfam 7tm_1. Negatives: other proteins
  with a transmembrane helix. Borderline: the rest of Pfam's clan CL0192.
- Gap costs and pseudocounts were compared by 5-fold cross-validation inside the training set
  (94.9% of TM1–7); none beat the settings already in use.

## Gates (approved with the plan, 2026-12-21)

| Gate | Needed | **Test half** |
|---|---|---|
| Membership, positives | ≥ 99% | **100%** (all 263 outside the seed; about half are the unseen test half) |
| Membership, negatives | none | **0** of 4,342 |
| Landmarks: x.50 of TM1–7 | ≥ 97% | **97.7%** |
| Landmarks: DRY, CWxP, NPxxY | ≥ 97% | **99.2%** each |
| Landmarks: PIF triad | ≥ 97% | **96.4%, missed** |
| All TM1–7 residues | ≥ 95% | **94.7%, missed** |
| Time per chain, median | ≤ 20 ms | **3.3 ms** |

**The user accepted the two misses as they stand (2026-12-21).**

**The threshold changed after the first test score.** The test half was scored at an E-value of 1e-5
first: 95.1% of residues, PIF 96.6%. A look at the borderline set then showed class B receptors
passing (GLP1R at 4e-6), to be numbered as class A. The threshold was set to 1e-10 from the
training receptors (all better than 1e-14) and the other classes (none of B, C or F better than
7e-7). It costs one test receptor, ACKR1 (5e-8), which Pfam does not count in 7tm_1 either, and
that is the whole difference. It was not moved again.

**Where it is weak.** TM5 (84.9–87.5%): receptors without P5.50 or with an unusual ECL2 (the
prostanoid receptors, GPR119, GPR148, GPBAR) can have it off by a residue or two. Most other
differences are where a helix ends, not how it is numbered.

**What else passes.** Olfactory receptors (429 of 430), which are rhodopsin-like. One taste
receptor (TAS2R8) and one vomeronasal receptor (VN1R2) also pass. No class B, C or F receptor does.

**H8 is left out**, by the plan's rule: in cross-validation its x.50 was right for 96.1% of
receptors and its residues for 88.1%.
