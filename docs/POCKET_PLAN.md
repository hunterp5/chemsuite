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

## The druggability score is blocked, and P0 does without it

The plan was to take the score from Schmidtke & Barril, *J. Med. Chem.* **53**, 5858–5867 (2010), as
published. **Its coefficients could not be obtained**: the paper is paywalled, the author's thesis at
tdx.cat answers 403, and the only open copy of the equation is fpocket's own source, which this
project does not read. The current fpocket coefficients are in any case reoptimized and differ from
the paper's.

So P0 ships **no `score.py` and no residue-based descriptors** — the residue hydrophobicity scale
(Monera et al., *Protein Sci.* **1**, 319–329, 1995) is tabulated in fpocket's `aa.c` and was not
found in an open secondary source either. Every descriptor built is geometric and needs no external
scale, and the ranking is the sphere count. **This is a question for the user before P3**: buy or
borrow the paper, drop the clean-room rule for these constants, or fit chemsuite's own score on a
public set of druggable and undruggable sites.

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
