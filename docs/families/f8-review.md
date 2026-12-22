# Annotate F8: GPCR class F, measured (2026-12-21)

**Bench:** `scripts/review/gpcr_cv.py`. **Data:** `data/gpcr_f.json`. Reference: human Smoothened.

Frizzled 1–10 and Smoothened, built and measured by F7's rules, unchanged
([f7-review.md](f7-review.md)). The ten earlier families' files are byte-identical.

- **Kept motif:** the switch R6.32–W7.55 (Wright et al., Nat. Commun. 2019, 10, 667). R6.32 holds in
  9 of 11 receptors, the other two having Lys, and W7.55 in all 11.
- **Ligand pocket:** within 5 Å of vismodegib in 5L7I, 24 residues. The 15 in the helices are
  marked. The other nine are in loops and the extracellular domain, which have no class numbers.
- **Cutoff:** 1e-10, by F7's rule.

| Gate (F7's) | Needed | **Class F**, 5-fold |
|---|---|---|
| Human members found | ≥ 99% | **100%** (11) |
| Other membrane proteins (4,342) | none | **0** |
| x.50 of TM1–7 | ≥ 97% | **100%** (77) |
| Switch | ≥ 97% | **100%** (22) |
| Ligand pocket | ≥ 97% | **99.4%** (158/159) |
| All TM1–7 residues | ≥ 95% | **96.8%** (2477/2558) |
| Time per chain, median | ≤ 20 ms | 8–9 ms |

- **H8** passes the rule and is marked: 8.50 in 11 of 11, 97.2% of its residues (176/181).
- **With Smoothened left out,** the ten Frizzled receptors still place all its x.50s, switch and
  pocket, and 93.2% of its helix residues.
- **Weakest:** TM6 (89.4%). Smoothened's reaches 27 residues past 6.50 and the median receptor's 20,
  so its end is counted as ECL3.
- **The classes are told apart:** every class F receptor is called class F, FZD3 included, which F7
  had called B2 when it was held out. No receptor of another class, and none of the 504 in no
  class, is called F.
- **A short fusion** is not recognized: 6BD4's rubredoxin (54 residues, numbered from 1001) is under
  the 60 residues asked for, so it is counted in ICL3 and its two end residues in TM5 and TM6.
