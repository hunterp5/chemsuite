# Pocket detection

Where a ligand could bind, found from the protein's geometry alone. Pocket detection is the step
logically before docking: without it the user must already know where the site is, and an apo or a
modeled structure cannot be docked into at all.

## Decided (2026-12-23)

- **Alpha spheres**, fpocket's geometry, written from the paper: Le Guilloux, Schmidtke & Tuffery,
  *BMC Bioinformatics* **10**:168 (2009). A sphere through four atoms that holds no fifth is small
  inside the packed protein and large in open solvent; the ones between 3 and 6 Å line a cavity.
  Delaunay's tessellation gives them, over scipy's Qhull, because the circumsphere of a Delaunay
  tetrahedron contains no other point by construction.
- **A measured gate before anything reaches the app**, as gnina's G0 and the surface plan did.
- **fpocket is the comparator alone**: built locally or in WSL, never bundled, and **none of its code
  is read**. Where chemsuite's rule differs from fpocket's, the difference is written down here and
  the benchmark is what judges it.

## P0 — the engine and its measured gate

The Qt-free engine, a benchmark script and the review document. **Nothing in the app**: no menu
item, no panel, no dialog, no user guide change.

### Built (2026-12-23)

`chemsuite/apps/viewer/pockets/`, its own layer in `VIEWER_LAYERS` between `ligands`/`align` and
`dock`: it reads `structure` and nothing else.

| File | What it holds |
|---|---|
| `model.py` | `Options`, `Pocket`, `Pockets`; a pocket names its lining atoms by **uid** |
| `alpha.py` | the tessellation, the circumspheres, the radius bounds, apolar spheres |
| `cluster.py` | spheres → pockets: single linkage at `join` Å |
| `descriptors.py` | sphere count, radii, apolar share, hydrophobic density, Monte Carlo volume |
| `find.py` | `find_pockets(structure, options, model, stop)`, the whole search |

Decisions inside it, all of them ours rather than the paper's, and all for the benchmark to judge:

- **There is no second clustering pass, and the one there was had to go.** fpocket's second and
  third passes cluster by multiple linkage. Ours joined two clusters that shared at least half of
  the smaller one's lining atoms, meaning to put one cavity back together when a narrow waist split
  it. Measured on 3HTB, 1ATP and 6OIM (2026-12-23) it **welded the whole protein surface into one
  pocket** — 143 of 387 lining residues on 3HTB, 307 of 462 on 1ATP, 146 of 170 on 6OIM — because a
  surface covered continuously by 3–6 Å spheres has neighbors sharing most of their lining
  everywhere, not only across a waist. Without it the same three give 19, 38 and 21 lining residues
  and the ligand's own site at rank 1–3. `test_find.py::test_no_pocket_swallows_the_protein` holds
  the line at a quarter of the protein's residues, and fails on all three structures with the pass
  restored. **Anything that replaces it must be judged on a protein, not on a pair of clusters.**
- **`join` is 1.73 Å**, measured in the same sweep: below 1.5 Å the clusters fall under
  `fewest_spheres` and nothing is found at all, and by 2.5 Å neighboring sites have run together
  (3HTB's site falls from rank 2 to rank 5).
- **The hydrophobic density's 4.5 Å cutoff** is ours, set a little above the joining distance so the
  measure says something about packing rather than repeating the clustering.
- **Ranking is by the number of alpha spheres**, the volume breaking a tie. It is geometric and says
  nothing about whether a drug would bind.
- The volume is Monte Carlo over the union of the spheres, seeded, so two runs agree.
- The receptor alone is searched — ligands, waters and ions are taken away first, so a holo
  structure is searched as the apo form it would be docked into. `keep_hetero` turns that off for a
  cofactor that is part of the site. Hydrogens never take part.

58 tests in `tests/apps/viewer/pockets/`, all passing in 3 s: the circumsphere against two textbook
cases, a flat tetrahedron dropped rather than solved near-singularly, the no-fifth-atom property
checked directly, single linkage along a channel, the volume of a ball, and `stop` cancelling.
`test_find.py` runs the whole search on three real fixtures — 3HTB (JZ4), 1ATP (ATP) and 6OIM
(sotorasib) — and asserts the ligand's own site is found with the ligand stripped, that no pocket
swallows the protein, that hydrogens make no difference, and that two runs agree exactly.

**Where it stands on the three test fixtures**, the ligand stripped, searched in 0.3–0.7 s each:

| | residues | pockets | site's rank | DCA |
|---|---|---|---|---|
| 3HTB T4 lysozyme / JZ4 | 387 | 5 | 2 | 0.9 Å |
| 1ATP protein kinase A / ATP | 462 | 13 | 1 | 1.3 Å |
| 6OIM KRAS G12C / sotorasib | 170 | 7 | 1 | 0.8 Å |

Three fixtures are not a benchmark — they are the three this engine was debugged on, so they say
only that it is not broken.

### Owed, in order

1. **The benchmark set itself.** `scripts/review/pocket_bench.py` is written and runs end to end
   (`fetch`, `run --engine ours|fpocket`, `score`), but it **ships no set of its own**: it reads
   `samples/pockets/set.txt`, a line per structure, `PDBID LIGAND`. What is there now is a
   three-structure smoke set of the fixtures the engine was debugged on, marked as such in the file,
   and no number from it belongs in a review. Populate it from a published list — PocketPicker's 48
   or the LIGSITE-CS set — then `fetch`.
2. **An fpocket build** on the machine in hand, for `run --engine fpocket`. Both engines are handed
   the same stripped receptor.
3. **`docs/pockets/p0-review.md`** — the numbers, in `docs/dock/g0-review.md`'s style, against the
   gates below.
4. `docs/DECISIONS.md` and `docs/ROADMAP_VIEWER.md` updated to point here.

### The gates (agreed in plan, not yet measured)

| | Gate |
|---|---|
| **P0-a** | Top-n success within 5 points of fpocket's, on the same structures in the same run |
| **P0-b** | rank 1 is the ligand's pocket at least as often as fpocket's, within 5 points |
| **P0-c** | a 300-residue protein under 2 s, a 3,000-residue one under 20 s, single-threaded |
| **P0-d** | the same input gives the same pockets in the same order, run to run and machine to machine |

## The druggability score: what the papers give, and the two gaps left

P0 ships **no `score.py` and no residue-based descriptors**: every descriptor built is geometric and
needs no external scale, and the ranking is the sphere count. The two papers were obtained on
2026-12-23 and read (they are copyrighted and live in `samples/pockets/papers/`, git-ignored, never
committed), so most of what P3 needs is now written down here.

**Schmidtke & Barril, *J. Med. Chem.* 53, 5858–5867 (2010)**, [doi:10.1021/jm100574m](
https://doi.org/10.1021/jm100574m) — the model is three single-descriptor logistic models fed into
a fourth, eqs 1–3 with Table 3's constants:

```
drugscore = sigmoid(z)
z  = -6.238 + 4.592·f1(d1) + 5.717·f2(d2) + 3.985·f3(d3)
f1 = sigmoid(-5.141 + 6.579·d1)    d1 = mean local hydrophobic density, normalized
f2 = sigmoid(-2.669 + 0.056·d2)    d2 = hydrophobicity score
f3 = sigmoid(-2.445 + 2.762·d3)    d3 = polarity score, normalized
```

Eqs 1 and 3 are typeset in the paper as `e^-z/(1+e^-z)`, which decreases in z; with every
coefficient positive and every descriptor rising with druggability, the intended form is the
ordinary logistic `1/(1+e^-z)`, and the sub-models confirm it (f1 runs 0.006→0.81 over d1 ∈ [0, 1],
f2 runs 0.065→0.95 over a 0–100 hydrophobicity). Threshold 0.5; trained on the NRDD, 70 druggable
and 16 nondruggable cavities plus 354 decoys.

**Monera et al., *J. Pept. Sci.* 1, 319–329 (1995)**, [doi:10.1002/psc.310010507](
https://doi.org/10.1002/psc.310010507) — the hydrophobicity scale is Table 2's normalized sidechain
column, `(Δt_R / 7.8) × 100`, Phe 100 and Gly 0 (fpocket's docs miscite the journal as *Protein
Science*):

| | | | | | | | | | |
|---|---|---|---|---|---|---|---|---|---|
| Phe 100 | Ile 99 | Leu 97 | Trp 97 | Val 76 | Met 74 | Tyr 63 | Cys 49 | Ala 41 | Thr 13 |
| His 8 | Gly 0 | Ser −5 | Gln −10 | Arg −14 | Lys −23 | Asn −28 | Pro −28 | Glu −31 | Asp −55 |

Checked twice over: Table 2's column against Table 1's raw Δt_R divided by 7.8. Pro is absent from
Table 2 (its melting point was not determined) and is computed from Table 1's Δt_R of −2.2.

**Two gaps remain, and neither paper closes them:**

1. **The polarity categories.** The paper says each residue falls in one of two polarity categories,
   1 or 2, citing a `info.univ-angers.fr` page, not a journal. The split is almost certainly polar
   against non-polar, but *which* residues are called polar is not stated, and Trp, Tyr, Cys, Gly and
   His are exactly the ones scales disagree on.
2. **What "normalized" means.** Both d1 and d3 are "normalized compared to other binding pockets on
   the same protein". The paper never gives the formula — over the maximum, min-max over the
   protein's pockets, or a z-score are all consistent with the wording, and they are not the same
   function. It also makes the score depend on which other pockets were found, which is worth
   knowing before it is relied on.

**So P3 starts by settling those two**, each by measurement against fpocket on the benchmark rather
than by guessing: with the coefficients and the Monera scale fixed, the polarity table and the
normalization are the only free parameters, and a disagreement with fpocket on a structure says
which choice is wrong. Neither needs reading fpocket's source.

## After P0

- **P1** — the pockets kept on the document (`workspace/pockets.py`), listed under their protein and
  in a Pockets pane, ranked, with focus: stored and never searched again on load, as
  `workspace/regions.py` does it.
- **P2** — the pocket's surface drawn and colored by property, as MolManager's Pocket Surface did,
  through `look/surface.py` at `POCKET_QUALITY`; **Dock here**, building a `dock.box.Box` from the
  pocket's spheres.
- **P3** — druggability, once the question above is settled; the score and the descriptors to the
  table as columns.
- **P4** — pockets across a receptor ensemble, which the roadmap's next docking item wants.
