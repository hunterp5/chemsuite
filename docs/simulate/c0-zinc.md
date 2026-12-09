# D6 phase C0: the structural-zinc set

The M5b gate's 4-coordinate zincs are all one kind of site: carbonic anhydrase II's His3 zinc,
5 times with a water and 7 times with a sulfonamide. The insulin zincs have 1–3 contacts because
the file lacks the symmetry mates. By the rule that one kind of site cannot validate an element
(the user's call on iron, 2026-12-06), no zinc model could be validated on that set. So phase C
starts with a set of its own (the user's call, 2026-12-09).

Each entry is a single-model X-ray structure at 2.0 Å or better. It has no other transition
metal, no nucleic acid and no nonstandard residue. Every zinc to be modeled has four protein
donors and no water. The deposits are fetched from RCSB into `samples/prepare/zinc/` and are not
committed. The inputs are written with no side chain flipped:

    python scripts/review/prepare_review.py inputs --set zinc
    python scripts/review/minimise_review.py run --set zinc
    python scripts/review/md_review.py run --set zinc --metals plain --out md-zinc-plain
    python scripts/review/md_review.py run --set zinc --metals polarized --out md-zinc-polarized

In the training column, **2019** means the entry is in Table 1 of Macchiagodena et al., J. Chem.
Inf. Model. 2019, 59, 3803, which the polarized charges were fitted on. Eight of the 18 that run
are outside it (1N8K, the ninth, is refused).

| Entry | Res. Å | Protein residues | Zinc sites (donors) | Training |
|---|---|---|---|---|
| 1IRN | 1.20 | 53 | C4 | — |
| 1ZIN | 1.60 | 217 | C4 (adenylate kinase lid; AP5 elsewhere) | — |
| 2PVX | 1.04 | 431 | 8 × C4 | 2019 |
| ~~1N8K~~ | 1.13 | 748 | refused at build: its NAD and pyrazole are one covalent adduct | — |
| 5FI3 | 1.05 | 688 | 2 × C4; 2 × Cys2HisGlu | 2019 |
| 1A8H | 2.00 | 500 | C3H (ND1) | — |
| 1PUD | 1.85 | 372 | C3H (ND1) | — |
| 2PUY | 1.43 | 129 | 2 × C3H (ND1), 2 × C4 (PHD finger) | — |
| 2QFA | 1.40 | 244 | C3H (NE2) | 2019 |
| 4J45 | 1.48 | 163 | 2 × C3H (NE2) | 2019 |
| 3SU3 | 1.30 | 201 | C3H (ND1) | 2019 |
| 1PI1 | 2.00 | 185 | C2H2 (NE2) | — |
| 2J7J | 1.65 | 85 | 3 × C2H2 (NE2) | 2019 |
| 3C5K | 1.55 | 108 | C2H2, 2 × C3H | 2019 |
| 6D6J | 1.35 | 225 | 2 × C2H2 (ND1) | 2019 |
| 4EGU | 0.95 | 233 | 2 × C2H2 (ND1) | 2019 |
| 3RFN | 1.80 | 151 | CH3 (NE2) | — |
| 1V4P | 1.45 | 457 | 3 × CH3 (NE2) | 2019 |
| 1RMZ | 1.34 | 159 | His3Asp structural; His3 + inhibitor (held) | — |

Candidates turned away by the screen:
- DNA in the deposit: 1JK2, 1LLM, 5EXH.
- Hg in the deposit: 1L8D.
- an acetyl-lysine: 2H4F.
- a cysteine bridging two zincs: 5TDA.
- a water on the zinc: 4CA1 (one chain), 4JXE, 4K1R, 2ZNR.
- no zinc site in the model: 2PS3.
- a site with water and only three protein donors, and duplicated chains: 1R1V.
- the C1H3 matrix metalloproteinase 5TH6 (869 residues), for its size.

## Results

To be filled from `md_review score` on `md-zinc-plain`, `md-zinc-1264` and
`md-zinc-polarized`.
