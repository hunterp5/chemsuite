# Pocket detection P3: the druggability score, settled against fpocket's own numbers

Measured 2026-12-24 on darwin (macOS 15.5, Apple silicon, Python 3.12) with
`scripts/review/pocket_bench.py drug` and `… site`, against fpocket 4.2.5 built from source on
the same machine. Every number here comes from those two steps and can be reproduced with the
commands at the end.

The model itself was read from the papers on 2026-12-23 and is written out in
`docs/POCKET_PLAN.md`: Schmidtke & Barril's three single-descriptor logistic models feeding a
fourth (*J. Med. Chem.* **53**, 5858–5867, 2010, eqs 1–3 with Table 3's constants) over Monera's
sidechain hydrophobicity scale (*J. Pept. Sci.* **1**, 319–329, 1995, Table 2). **Two things the
papers leave open** were settled here, and a third turned up while settling them.

**What made this measurable:** an fpocket run writes, for every pocket, the raw descriptors *and*
the score it gives them, in `receptor_info.txt`, and that pocket's lining residues in
`pockets/pocket<N>_atm.pdb`. Those output files are the labels fitted against. No fpocket source
is read anywhere in this project (`docs/DECISIONS.md`); the comparator stays a comparator.

**Read §"What the score inherits from the clustering" before reading the agreement figures.** Gaps
1 and 2 are measured with *fpocket's own reported descriptors* as the input, so what they settle is
the model and the tables it reads — not the descriptors chemsuite measures for itself. End to end,
on one protein, the two can differ widely, and §"What the score inherits" says why.

**The data**: the 48 bound structures of the PocketPicker set (`samples/pockets/set.txt`, the same
set P0 was measured on), each stripped to the receptor as the benchmark strips it — **739 pockets
in all**.

## Gap 1: which residues count as polar — settled exactly

The paper says each residue falls in one of two polarity categories, citing a web page rather
than a journal, and the scales disagree over exactly C, W, Y, G and H. fpocket prints an integer
polarity score per pocket, so a candidate set either reproduces it or does not:

| candidate polar set | exact | mean \|difference\| | worst |
|---|---|---|---|
| classic (D E H K N Q R S T) | 51.2% | 0.73 | 8 |
| classic + Y | 79.0% | 0.25 | 3 |
| classic + Y C | 72.1% | 0.36 | 5 |
| classic + Y C W | 88.9% | 0.18 | 6 |
| **classic + Y W** | **100.0%** | **0.00** | **0** |
| classic + C | 48.8% | 0.77 | 8 |
| classic − H | 40.3% | 1.05 | 9 |
| charged only (D E H K R) | 6.0% | 3.09 | 14 |
| classic + Y C W G | 52.4% | 0.83 | 10 |

**Frozen: polar = Arg Asn Asp Gln Glu His Lys Ser Thr Trp Tyr** — the classic polar set with
tryptophan and tyrosine, and *without* cysteine. It reproduces fpocket's polarity score on every
one of the 739 pockets, which is as settled as a question of this kind gets.

The score is a **count** of a pocket's polar lining residues, each residue counted once. The paper
describes it as a *mean* over the pocket's residues; the number fpocket reports, and scores with,
is the count (§"Gap 2" measures both readings, and the count wins).

## The scale: Pro is −46, not −28

The nineteen values of Monera's Table 2 were transcribed in `POCKET_PLAN.md`, with Pro — absent
from Table 2, its melting point not determined — derived from Table 1's Δt_R of −2.2 as −28.
Solving the whole scale out of fpocket's reported hydrophobicity scores (739 pockets, each one
the mean of the scale over its own residues: a linear system in the twenty values) gives:

- every one of the other nineteen values **exactly** as Table 2 has them, to the printed
  precision (least squares residual: mean 0.0002, worst 0.0006);
- **Pro = −46.00**, with no spread worth reporting.

So the derivation from Table 1 was wrong for this model's purposes, whatever Table 1 says: −46 is
the value the published coefficients were fitted with, and −46 is what `pockets/score.py` holds.
With it, chemsuite's hydrophobicity score matches fpocket's on **99.7%** of the 739 pockets to the
three decimals fpocket prints (worst difference 0.0005, which is their rounding).

## The density: the spheres a sphere overlaps, not the ones within 4.5 Å

The first descriptor is "for each apolar alpha sphere the number of apolar alpha sphere neighbors
… by seeking for **overlapping** apolar alpha spheres", divided by the pocket's apolar spheres.
P0 read "neighbor" as a fixed 4.5 Å between centers, which is chemsuite's own invention: two alpha
spheres have radii of 3 to 6 Å, so overlapping means centers nearer than 6 to 12 Å, and the fixed
cutoff counts a fraction of what the paper's test counts. fpocket's own numbers show the paper's
test saturating — 1ATP's ATP-site pocket has 40 apolar spheres and a reported density of 38.95,
which is all but 39 of them — and a fixed 4.5 Å cannot do that.

Measured over the 164 pockets both engines put within 3 Å of each other on the 48 structures:

| reading | correlation with fpocket's | mean \|diff\| | median ours ÷ theirs |
|---|---|---|---|
| within a fixed 4.5 Å (P0's) | 0.632 | 10.71 | 0.28 |
| **overlapping: centers < r₁ + r₂** | **0.755** | 9.41 | 0.36 |
| every pair, the whole pocket (control) | 0.773 | 8.70 | 0.39 |

**Frozen: overlapping** — the paper's own test, and ahead of the fixed cutoff on the measurement.
`descriptors.hydrophobic_density` now takes the radii and `NEARBY` is gone. The control line is
there to show how near saturation the right answer sits, not as a candidate: counting every pair
would make the descriptor the apolar sphere count and nothing more.

The ratio column is the honest part: ours still reads about a third of fpocket's, because our
pockets hold fewer apolar spheres than fpocket's do at the same site. That is the clustering,
below — and because the descriptor is normalized over the protein's own pockets before it enters
the model, a uniform factor like that largely cancels.

## Gap 2: what "normalized compared to other binding pockets on the same protein" means

The paper never gives the formula. Each candidate was scored by rebuilding fpocket's own
druggability score from the descriptors it reports — its hydrophobicity score used as it stands,
so nothing here depends on the scale above:

| d1 (mean local hydrophobic density) | d3 (polarity score) | mean \|diff\| | median | within 0.05 | same side of 0.5 |
|---|---|---|---|---|---|
| **min–max over the protein's pockets** | **min–max over the protein's pockets** | **0.0396** | **0.0096** | **85.7%** | **96.2%** |
| over the protein's max | min–max over the protein's | 0.0402 | 0.0096 | 85.4% | 96.3% |
| min–max over the protein's | over the protein's max | 0.0436 | 0.0123 | 83.8% | 96.1% |
| over the protein's max | over the protein's max | 0.0443 | 0.0123 | 83.5% | 96.2% |
| min–max over the protein's | mean per residue, min–max | 0.0487 | 0.0181 | 82.3% | 96.2% |
| z-score over the protein's | z-score over the protein's | 0.0800 | — | 74.7% | 92.8% |
| raw, not normalized (control) | raw (control) | 0.8160 | — | 0.8% | 14.7% |

A wider grid was run beside it — the density over a constant, over its own spheres, over the whole
set's maximum, and the same for the polarity — and two cells came in marginally ahead of the
chosen one (0.0361 with the polarity over a constant near 20). They were **not** taken: a constant
fitted to this benchmark is not "compared to other binding pockets on the same protein", and it
would not travel to a protein outside the set. The control line is the point of the table — some
normalization is needed, and the per-protein readings are all within 0.01 of each other.

**Frozen: min–max over the pockets of the same protein**, for the density and the polarity alike.
Pockets that all share one value take 1.0, a single pocket included: each is the largest there is.

## What is left over, and why it is not chased further

With the three choices above, chemsuite's druggability reproduces fpocket 4.2.5's to a **median of
0.010**, within 0.05 for **85.7%** of the 739 pockets, and on the same side of the 0.5 threshold
for **96.2%**. The remaining tail is real: **9.5%** of pockets are off by more than 0.1, and ours
reads higher than fpocket's in two thirds of those.

Two tests say that tail is not the normalization and not the constants:

- no reading of "normalized" in the grid above gets the mean below 0.036;
- refitting the fourth model's intercept and three weights to fpocket's scores outright — which is
  no longer the published model at all — only moves the mean from 0.0396 to 0.0297.

So part of fpocket 4.2.5's score comes from something its printed descriptors do not show.
chemsuite implements **the published model**, and the number it shows is named as chemsuite's
reading of that model rather than as fpocket's score. That is the decision taken with the user
before the measurement: ship the best reading and say so plainly.

## Does it tell the ligand's site from the rest?

The question the app actually asks. Over the same 48 structures, searched by our own engine with
the ligand taken away, taking the pocket within 4 Å of the ligand as its site:

| | the ligand's site | at or above 0.5 | every other pocket | at or above 0.5 |
|---|---|---|---|---|
| chemsuite | median **0.104** (43 sites) | 17/43 (40%) | median 0.015 (365) | 7% |
| fpocket 4.2.5 | median 0.159 (47 sites) | 13/47 (28%) | median 0.001 (688) | 2% |

Seven times the median of the pockets around it, and five times as likely to pass the threshold —
and the same behavior fpocket's own score shows on this set, including the plain fact that **most
of these sites do not pass 0.5**. That is the model working as published rather than failing:
the PocketPicker set's ligands are nucleotides, sugars, peptides and cofactors as often as they
are drug-like, and the model was trained to pick out sites that bind drug-like ligands. A low
score is not "no site"; it is "not a site this model was trained to call druggable".

Our 43 sites against fpocket's 47 is the clustering difference P0 already measured, not a
difference in scoring.

## What the score inherits from the clustering

**1ATP, worked through, because it is the worst case found.** Both engines put a pocket on the ATP
site. fpocket scores it **0.93**; chemsuite scores it **0.10**. Nothing about the model explains
that — it is the pocket itself:

| | alpha spheres | apolar | hydrophobicity | polar residues |
|---|---|---|---|---|
| fpocket's pocket 1 | 106 | 37.7% (40) | 21.63 | 14 |
| chemsuite's Pocket 1 | 202 | 15% (30) | 26.11 | 19 |

Our cluster is twice the size and takes in polar ground around the site, so its apolar spheres are
a smaller share and more spread out, its hydrophobic density is middling among its own protein's
pockets rather than the largest, and the normalization then reads it as unremarkable. **A pocket
merged with its surroundings scores lower than the same pocket on its own.**

P0 measured the clustering on *finding* sites, where it is level with fpocket or ahead, and a site
found as part of a larger cluster still counts as found. Druggability is the first thing that
cares how far a cluster reaches, and it says the merge pass is generous. **The gates are frozen**,
so nothing here changes them; the next measurement worth making is our apolar sphere share against
fpocket's reported *Apolar alpha sphere proportion*, pocket by pocket, which would say whether the
difference is the merge pass or the apolar test itself. It is written up in `HANDOFF.md`.

## What the score does not say

- It was trained on **70 druggable and 16 nondruggable cavities** of the NRDD plus 354 decoys. It
  carries that set's idea of druggable and no other.
- A score near 0.5 is not a verdict. The threshold is where the published model puts its line.
- **A pocket's score depends on the other pockets found in the same protein**, because two of its
  three descriptors are normalized over them. Searching the same protein with different options
  can move a score without the pocket having changed.
- It says nothing about whether the protein is a target, only about the shape and lining of the
  cavity.

## Reproducing it

```
python scripts/review/pocket_bench.py fetch
python scripts/review/pocket_bench.py drug --fpocket ~/Projects/tools/fpocket/bin/fpocket
python scripts/review/pocket_bench.py site
```

`drug` caches fpocket's reported descriptors in `samples/pockets/out/fpocket-drug.json` and `site`
our own scores in `ours-drug.json`; both skip what is already done unless `--again` is given. The
scale was solved, and the wider normalization grid run, from those two files.

## Where this leaves P3

**The three choices above are frozen**, as the P0 gates are: they change only with the user's
agreement, and a change means measuring again. What P3 does **not** do: it does not change the
ranking (still the alpha sphere count, which is what P0-a and P0-b were measured against), and it
does not send the score or the descriptors to the table as columns.
