# Annotate F6: proteases, measured (2026-12-21)

**Bench:** `scripts/review/domain_bench.py`. **Data:** `data/trypsin.json`, `papain.json`,
`pepsin.json`, numbered as chymotrypsin (P00766), papain (P00784, mature) and porcine pepsin
(P00791, mature).

## Method

- **Papain-like and pepsin-like:** Pfam's seeds (PF00112, PF00026; CC0).
- **Trypsin-like:** Pfam's PF00089 places the loops loosely (85.6% of residues). The profile is
  built from 59 human members (all but the test half), their AlphaFold DB models (CC BY 4.0)
  superposed on 1CHO; no model ships, and the NOTICE credits them. In cross-validation: 93.0%.
- **The subsites** are the residues within 5 Å of the inhibitor's P residues in 1CHO (OMTKY3), 1PE6
  (E-64c), 1POP (leupeptin) and 1PSO (pepstatin), with the floor of S1 (189, 226, 228) and of
  papain's S2 (205). Residues most of the family has nothing at, or that lie in loops that differ
  too much, are left out: pepsin 12, 287 and 289, trypsin-like 174, 175 and 218.

## Truth

As in F5: AlphaFold models of the reviewed human members, superposed on the reference crystal
(1CHO, 1PE6, 4PEP). The landmarks are UniProt's active-site annotations, which are independent of
it. As there, the trypsin-like profile and truth share the method, never the proteins. The test
half was scored once.

## Gates (approved with the plan)

| Gate | Needed | **Trypsin-like** | **Papain-like** | **Pepsin-like** |
|---|---|---|---|---|
| Membership, test | ≥ 99% | **100%** (60) | **100%** (4) | **100%** (5) |
| Negatives (other proteases) | none | **0** of 420 | **0** of 397 | **0** of 509 |
| Annotated active site | ≥ 97% | **100%** (159) | **100%** (6) | **100%** (10) |
| All residues | ≥ 95% | **94.2%, missed** | **94.0%, missed** | **95.5%** |
| Time per chain, median | ≤ 20 ms | 1.7 ms | 2.7 ms | 5.2 ms |

The user accepted the two misses (2026-12-21).

Of the numbers given, 98.8%, 97.2% and 98.5% are right. Every subsite is 98% right or better on the
test half (S1 residue 189: 96.2%, two residues of 52). **Papain-like and pepsin-like have only 13
and 10 human members**, so their test halves (4 and 5) say little beyond the active sites.

**Not found, by design:** retroviral proteases (HIV-1's is a dimer of another family), subtilisins,
caspases, metalloproteases and the proteasome. A protease cut into chains, such as α-chymotrypsin,
has each chain found by itself, with the landmarks of the others noted as missing.
