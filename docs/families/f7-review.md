# Annotate F7: GPCR classes B1, B2 and C, measured (2026-12-21)

**Bench:** `scripts/review/gpcr_cv.py`. **Data:** `data/gpcr_b1.json`, `gpcr_b2.json`,
`gpcr_c.json`. References: human GLP-1R, ADGRL3 and mGlu5.

## Method

- **Built as class A is** (f4-review), from GPCRdb's residue tables (CC BY 4.0) of every human
  receptor of the class: 15, 33 and 22. Class A's file, and the six others, are byte-identical.
- **Class B is two families, not one as planned.** The plan's class B motifs hold in the secretin
  receptors and not in the adhesion ones, so one family would have lost them all. GPCRdb calls
  them classes B1 and B2; they share Wootten et al.'s numbering.
- **A motif is kept when each of its letters holds in 80% of the class:**

| Class | Kept | Dropped |
|---|---|---|
| B1 | HETY (H2.50 15/15, E3.50 15/15, T6.42 15/15, Y7.57 14/15), PxxG (14/15, 15/15), W4.50 15/15 | none |
| B2 | W6.53 31/33, the toggle switch (not in the plan) | HETY, PxxG, W4.50 (16/33) |
| C | none | K3.50 (15/22) and E6.35 (13/22), W6.50 (16/22), PKxY (21, 16 and 11 of 22) |

- **Class C's allosteric pocket** is the 23 residues within 5 Å of mavoglurant in 4OO9.
- **Cutoffs** follow a rule set before any receptor was scored: ten times below the best E-value
  that a human receptor of another class reaches, rounded down to a power of ten, never above
  1e-5. B1 and C are at 1e-5, B2 at 1e-7. B1 and B2 are not set apart from each other: the better
  match is kept.
- **The null model** uses the receptors' composition from TM1 to TM7 only.

## Truth and sample

GPCRdb's sequence-based numbers. The classes are too small to hold half out, so they are measured
by **5-fold cross-validation**: the profile, the helices' reach, the E-values and the cutoff are all
made again without the receptors scored. This measures the way the profiles are made; those that
ship are made from every human receptor. Nothing was changed after a score was seen, except that H8
is marked in B1, by the plan's rule. Orthologs, which the plan allowed, were not tried.

## Gates (approved with the plan)

| Gate | Needed | **B1** | **B2** | **C** |
|---|---|---|---|---|
| Human members found | ≥ 99% | **100%** (15) | **100%** (33) | **100%** (22) |
| Other membrane proteins (4,342) | none | **0** | **0** | **0** |
| x.50 of TM1–7 | ≥ 97% | **100%** (105) | **97.0%** (224/231 = 96.97%), **just missed** | **96.8%** (149/154), **missed** |
| Motifs, pocket | ≥ 97% | **100%** | W6.53 **93.9%** (31/33), **missed** | pocket **98.8%** |
| All TM1–7 residues | ≥ 95% | **97.5%** | **94.2%, missed** | **93.2%, missed** |
| Time per chain, median | ≤ 20 ms | 3.7 ms | 11.7 ms | 9.5 ms |

**The B2 and C misses are accepted as they stand (2026-12-21):** the user left the decision to Claude's
recommendation.

**Harder test, a whole receptor family left out:** x.50 100%, 95.7% and 94.8%; all of TM1–7 97.3%,
92.3% and 91.4%; the pocket 95.5%. Every receptor is still found.

**Where it is weak.** A few divergent receptors: ADGRF2 (71%), ADGRV1 (83%) and ADGRA1–3
(84–87%) in B2; TAS1R3 (69%), GPR158 (80%) and TAS1R1 and TAS1R2 (85%) in C. TM6 is B2's weakest
helix (89.0%), TM4 is C's (84.5%). The eight mGlu receptors are not among the worst.

**H8** is marked in B1 only, by the plan's rule: 382 of 382 residues. In B2 its x.50 is right for
28 of 29 receptors (96.6%); in C, 90.9%, and 90.5% of its residues.

**One domain each:** all 70 receptors come out as a single domain, with their fold's profiles and with
the shipped ones.

**On structures:** 5NX2 (GLP-1R), 7SF7 (ADGRL3) and 4OO9 (mGlu5). 6FFI, whose lysozyme is numbered
along with mGlu5, still gives the same 23 pocket residues, with the lysozyme counted in ICL2. mGlu5's
ECL3 is noted as not found: its TM6 and TM7 are counted up to each other, where GPCRdb has a loop of
one residue. Two of the 22 class C receptors do this. All ten families take under 0.1 s a structure.

## Telling the classes apart

Every human receptor of classes A, B1, B2, C and F was searched with all ten families, B1, B2 and C
made without it. None of A, B1, B2 or C was called another class (one class A
receptor is not found). **One class F receptor, FZD3, was called B2** in its fold, whose cutoff had not seen it; the
shipped cutoff has, and no class F receptor passes. A new class F-like sequence could still.

Of 504 receptors GPCRdb lists in none of these classes (taste, olfactory, vomeronasal, orphans),
one passes: GPR157, as B2.
