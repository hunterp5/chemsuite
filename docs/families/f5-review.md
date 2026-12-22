# Annotate F5: nuclear receptors, measured (2026-12-21)

**Bench:** `scripts/review/domain_bench.py`. **Data:** `data/nr_dbd.json`, `data/nr_lbd.json`. Two
families, both in human ERα's UniProt numbering (P03372).

## Method

- **DBD:** Pfam's seed (PF00105, CC0).
- **LBD:** Pfam's PF00104 stops at ERα 531, before H12, and places ERα's own H6 and H7 off by
  residues. The profile is built instead from 23 human receptors (the tune half), each one's
  AlphaFold DB model (CC BY 4.0) superposed on 1GWR; ERα itself is added. No model ships, only the
  profile computed from them, credited in the NOTICE. In cross-validation it took H12 from 0% to
  87% and H7 from 11% to 89%.
- **The regions:** helices as deposited in 1HCQ and 1ERE; the pocket is what lies within 5 Å of
  estradiol in 1GWR, and the coactivator groove within 4 Å of the TIF2 peptide there.
- Eight gap and pseudocount settings were compared by cross-validation on the training half: all
  within two points, so the defaults stayed.

## Truth

Every reviewed human member's AlphaFold model, superposed on the crystal structure: a residue
whose Cα lies within 3 Å of a reference Cα, each the other's nearest, should get its number. The
DBD's landmarks are UniProt's own zinc finger annotations. **The LBD's truth and its profile come
from the same method** (never from the same receptors), so a flaw in the superposition would not
show. The test half was scored once.

## Gates (approved with the plan)

| Gate | Needed | **DBD, test** | **LBD, test** |
|---|---|---|---|
| Membership | ≥ 99% | **100%** (19) | **100%** (24) |
| Negatives (DNA-binding proteins) | none | **0** of 1,994 | **0** of 1,994 |
| Landmarks | ≥ 97% | **100%** | charge clamp **90.5%, missed** |
| All residues | ≥ 95% | **98.4%** | **84.6%, missed** |
| Time per chain, median | ≤ 20 ms | 1.3 ms | 2.4 ms |

The user accepted the LBD's two misses (2026-12-21).

**The LBD's misses are mostly numbers not given, not wrong ones:** of the numbers it gives, 96.1%
are right. What is not numbered is mostly H1, H6, the β-sheet and the loops, which differ too much
between receptors; **H1, H6 and the β-sheet are therefore not regions** (52%, 0% and 29% in
cross-validation). By region: H3 97.7%, H4/H5 100%, H7 87.9%, H8 100%, H9 94.5%, H10/H11 95.0%,
H12 87.5%, ligand pocket 94.7%, coactivator groove 97.8%.

Two pocket residues, F404 and M421, have no column in the profile and were left out of the
region, M421 after the scoring.
