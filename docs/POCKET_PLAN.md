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
| `cluster.py` | spheres → pockets: single linkage at `join` Å, then the second pass |
| `descriptors.py` | sphere count, radii, apolar share, hydrophobic density, Monte Carlo volume |
| `find.py` | `find_pockets(structure, options, model, stop)`, the whole search |

Decisions inside it, all of them ours rather than the paper's, and all for the benchmark to judge:

- **The second pass joins clusters that face each other** (`merge_touching`, measured 2026-12-24 on
  the 48): two clusters are joined when at least **12** pairs of their spheres lie within **2.5 Å**
  of each other and the smaller of the two holds fewer than **50** spheres, and it runs *before* the
  floor, since reassembling a cut cavity is worth nothing if the pieces have been dropped first.
  Worth **14.6 points of Top-n and 12.5 of Top-1** on the set, which is what carried P0-a and P0-b;
  it is read as a region, 2.5–2.75 Å with 10–15 pairs and *under* 40–120 all being worth about as
  much, and not as a point. What it recovered is the *ranking* of sites that were found all along,
  not the five that are missed.
- **The first second pass went by shared lining atoms and had to go.** It joined two clusters that
  shared half of the smaller one's lining, and measured on 3HTB, 1ATP and 6OIM (2026-12-23) it
  **welded the whole protein surface into one pocket** — 143 of 387 lining residues on 3HTB, 307 of
  462 on 1ATP, 146 of 170 on 6OIM — because a surface covered continuously by 3–6 Å spheres has
  neighbors sharing most of their lining everywhere, not only across a waist.
  `test_find.py::test_no_pocket_swallows_the_protein` holds the line at a quarter of the protein's
  residues and fails on all three structures with that pass restored; `sweep`'s **swallowed** column
  says the same thing over the 48, and one touching pair at 4.5 Å still welds every one of them.
  **Anything that replaces or joins the present pass is judged on the 48, never on a pair of
  clusters.**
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

65 tests in `tests/apps/viewer/pockets/`, all passing in 4 s: the circumsphere against two textbook
cases, a flat tetrahedron dropped rather than solved near-singularly, the no-fifth-atom property
checked directly, single linkage along a channel, the volume of a ball, and `stop` cancelling. The
second pass has six of its own: two rows of spheres facing each other over their whole length are
joined, the same two rows slid apart until they overlap in two places only are not, *under* holds
two clusters that both stand on their own apart, the pass runs before the floor, and the default
options carry it (`test_find.py::test_the_second_pass_is_on_by_default`).
`test_find.py` runs the whole search on three real fixtures — 3HTB (JZ4), 1ATP (ATP) and 6OIM
(sotorasib) — and asserts the ligand's own site is found with the ligand stripped, that no pocket
swallows the protein, that hydrogens make no difference, and that two runs agree exactly.

**Where it stands on the three test fixtures**, the ligand stripped, searched in 0.1–0.5 s each:

| | residues | pockets | site's rank | DCA |
|---|---|---|---|---|
| 3HTB T4 lysozyme / JZ4 | 387 | 6 | 2 | 0.9 Å |
| 1ATP protein kinase A / ATP | 462 | 14 | 1 | 1.3 Å |
| 6OIM KRAS G12C / sotorasib | 170 | 7 | 6 | 1.0 Å |

Three fixtures are not a benchmark — they are the three this engine was debugged on, so they say
only that it is not broken. With one pass they gave 5, 13 and 7 pockets and ranks 2, 1 and 1: the
second pass costs 6OIM's switch II pocket five places here while gaining 12.5 points of Top-1 over
the 48, and the set is what the gates are read on. The site is still found at 1.0 Å.

### Measured 2026-12-23: `docs/pockets/p0-review.md`

The benchmark set, the fpocket build and the review are done, and they are what the rest of P0 now
answers to.

- **The set** is the **48 bound structures of the PocketPicker set** (Weisel, Proschak & Schneider,
  *Chem. Cent. J.* **1**:7, 2007, Table 1), in `samples/pockets/set.txt` with the paper's own pocket
  ligands. Twelve entries needed work: seven remediated component codes, four ligands the reader now
  calls glycans or additives, and two inhibitors written as peptide chains of standard residues
  (1APU, 1PSO) that only a chain name tells from the protein. The script names a ligand by component
  code or by chain, and both engines are handed the identical atoms.
- **fpocket 4.2.5** is built from source outside the repository (`make ARCH=MACOSXARM64`, since the
  shipped makefile links the Linux molfile library), and run as a comparator alone.
- **The engines are compared twice over**, the cofactors stripped and kept, because stripping them
  changes the answer (1PHD's heme moves fpocket's rank from 2 to 22), and **under each engine's own
  ranking and under one shared ranking rule**, because fpocket 4 ranks by its trained score and we
  rank by the sphere count.

| | Gate | Measured | |
|---|---|---|---|
| **P0-a** | Top-n within 5 points of fpocket's | with the second pass **+22.9** as fpocket ships and **+4.1** against its clustering under our ranking rule (one pass: +8.3, −10.5) | **met** |
| **P0-b** | rank 1 as often as fpocket's, within 5 points | **+20.8** as it ships, **+2.1** under one ranking rule (one pass: +8.3, −10.4) | **met** |
| **P0-c** | 300 residues under 2 s, 3,000 under 20 s | 0.23 s worst under 300; 8,029 residues in 10.7 s against fpocket's 76.8 s | **met** |
| **P0-d** | the same pockets in the same order, run to run and machine to machine | all 48 twice over, identical; the PC is still owed | **half** |

**What the first measurement decided (2026-12-23).** Our clustering was behind fpocket's by about
10 points once the ranking rule was held fixed, and in one way: **a cavity that narrows is cut into
pieces too small to keep**. All five of the misses were that — the site's cluster falls under
`fewest_spheres` and never reaches the ranking, so the search returned a median of 6 pockets where
fpocket returns 11, and the site is somewhere in the list for 43 of 48 structures against fpocket's
47. Sweeping
`fewest_spheres` over 10–45 on the whole set does not help: 35, the value the engine was written
with, is already the best of them, because a lower floor surfaces the missed sites underneath dozens
of others. Neither does the published comparison rescue it — **fpocket 4.2.5 does not reproduce its
paper's 83% rank-1 on this set** (45.8% here, 64.6% re-ranked by size), so the paper's number is not
a line anything can be held to, and the comparator is the build in hand.

**What the second measurement decided (2026-12-24).** The second pass closed that gap: Top-n 58.3 →
**72.9** and Top-1 54.2 → **66.7** stripped, 58.3 → 70.8 and 54.2 → 62.5 kept, which puts our
clustering level with or ahead of fpocket's under one ranking rule and carries P0-a and P0-b. It did
it by **reassembling the cavity around sites that were already found**, so that they outrank their
neighbors — not by recovering a missed one. **The five misses are unchanged**, and their cause is
now measured at the ligand rather than guessed at: 40–85 alpha spheres sit within 4 Å of the ligand
at each of them, in 6–9 clusters of 1–34 spheres, none reaching the floor either alone or after the
pass, because those sites are open and shallow rather than waisted. A looser pass reaches them and
welds the surface elsewhere, which the **swallowed** column of `sweep` reports in a line.

### Owed, in order

1. **P0-d on the PC**: the same set, the same two commands, the centers compared to the Mac's.
2. `docs/DECISIONS.md` and `docs/ROADMAP_VIEWER.md` point here (done 2026-12-23).

Answered: a second clustering pass judged on the 48 (2026-12-24), `merge_touching` above. **The
five open and shallow sites it does not reach are the standing record** for whatever clustering
idea comes next; they do not hold P1 back.

### The gates

| | Gate |
|---|---|
| **P0-a** | Top-n success within 5 points of fpocket's, on the same structures in the same run |
| **P0-b** | rank 1 is the ligand's pocket at least as often as fpocket's, within 5 points |
| **P0-c** | a 300-residue protein under 2 s, a 3,000-residue one under 20 s, single-threaded |
| **P0-d** | the same input gives the same pockets in the same order, run to run and machine to machine |

Read **against one ranking rule as well as against fpocket as it ships**: that distinction is what
the first measurement turned up, and `docs/pockets/p0-review.md` reports both.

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

## P1 — the pockets in the app (built 2026-12-24)

The engine reaches the user: **Structure ▸ Find Pockets…** searches one protein in a job and the
**Pockets pane** lists what it found, ranked under its protein. Nothing is drawn — the surface and
**Dock here** are P2 — and nothing is scored: the ranking is still the sphere count.

| File | What it holds |
|---|---|
| `workspace/pockets.py` | `KeptPocket`, `PocketRecord`, `FoundPockets`, `record_of`, `lining_atoms`, `stale` |
| `commands/pockets/pockets.py` | the job, what is kept, the pane |
| `commands/pockets/pockets_dialog.py` | `FindPocketsDialog` |
| `ui/pockets.py` | `PocketsPanel` |

- **One record per protein, its newest search**, saved under `pockets` of the workspace's state
  (`workspace.py`, `VERSION` unchanged: an older document simply has no such key) and **stored,
  never searched again on load**, as `workspace/regions.py` does it: the clustering is measured and
  may change between versions. Sphere centers and radii are saved to three decimals, as a surface's
  points are; the lining is uids, so an edit elsewhere leaves a pocket on the same atoms.
- **A record goes stale** when the structure has lost an atom that lined one of its pockets
  (`stale`): the pane marks it ⚠ and refuses to look into it. A protein edited *while* the search
  ran has its result dropped, as an Annotate search does.
- **Looking into a pocket is `focus.on_atoms`** on its lining: the camera that was already there
  for a focused ligand frames it, slabs it and fades the rest (`ui/pocket.py`). No new drawing.
- **The dialog asks what belongs to the structure in hand** — Keep Cofactors, and Fewest Alpha
  Spheres under More Options. `join` and the second pass are **not offered**: they are the gates'
  measured values, frozen in `docs/pockets/p0-review.md`. What is searched is what the proteins
  list leaves in (`included_of`), hydrogens aside.
- A duplicated protein takes its original's pockets (`FoundPockets.follow`, the same uids).

## P2 — the pocket drawn, and docked into (built 2026-12-24)

A found pocket becomes something to work with: its wall drawn and colored, and a docking run aimed
at it. Almost no new machinery — a surface whose source is `pocket` already means "the part of the
protein's surface within `reach` Å of these points", and a box already comes from a cloud of points
— so P2 is mostly the wiring, with the alpha sphere centers as what a pocket's extent is.

| File | What it holds |
|---|---|
| `workspace/pockets.py` | `box_points`, `KeptPocket.moved`, `FoundPockets.move` |
| `workspace/surfaces.py` | `site_of_pocket`, and `of_pocket(…, name=…)` |
| `workspace/superpose.py` | `MovePockets`, in `move_ops` beside `MoveSurfaces` |
| `ui/pockets.py` | the Surface and Dock here… buttons, `live_pocket` |
| `commands/pockets/pockets.py` | `draw`, `dock_at` |
| `commands/dock/dock_dialog.py` | the `Pocket` box source and its chooser |

- **The surface is the wall around the spheres**, cut at the ordinary `skin.REACH` (5 Å) from the
  alpha sphere centers, not from the lining atoms: the spheres fill the pocket, so the cut follows
  its shape. It is made through `Surfaces.make` with source `pocket`, which already opens the
  session's first pocket surface at `POCKET_QUALITY` (Very Fine) — a pocket is small enough for the
  finest grid, and that is where its detail is. Once made it is an ordinary surface, which the
  Surfaces pane colors, restyles, hides and deletes; the pane opens with it, so that is in reach.
  The surface is named for its pocket (**Pocket 3**), not `Pocket 3 Pocket`.
- **The box goes around the spheres too** (`box.from_points`, the dialog's own padding), rather
  than around the lining atoms, which would reach a shell further out on every side.
- **`Pocket` is a box source of its own** in Dock Ligands…, with a chooser of the protein's
  pockets, best first. It is disabled for a protein with no search and for one edited since its
  search; nothing else about a run changes, and Save Input Files… and Flexible ▸ Near Box go on
  working off the same box.
- **Superposing moves the spheres** (`MovePockets`, undone with the rest of the move): the lining
  is uids and needs no moving, but the spheres are coordinates, and the surface and box are built
  from them.
- **Neither is offered on a stale record**, as looking into one is not: the pocket is no longer
  where it was found, and the honest answer is to search again.

## P3 — druggability, settled by measurement (built 2026-12-24)

The two gaps above are closed, each against fpocket's own reported numbers over the 739 pockets of
the benchmark set, and the measurement is `docs/pockets/p3-review.md`. **The three choices are
frozen there**, as the P0 gates are:

- **polar = Arg Asn Asp Gln Glu His Lys Ser Thr Trp Tyr** — the classic set with Trp and Tyr and
  without Cys, which reproduces fpocket's integer polarity score on *every one* of the 739 pockets;
- **Pro = −46** on Monera's scale, not the −28 that Table 1's Δt_R implies: solving the scale out
  of the reported hydrophobicity scores gives the other nineteen values exactly as Table 2 has them
  and Pro as −46, so −46 is what the published coefficients were fitted with;
- **normalized = min–max over the pockets of the same protein**, for the density and the polarity
  alike, pockets that all share one value taking 1.0.

Two more things were settled on the way, both of them P0 readings that scoring exposed:

- **an alpha sphere is apolar with three apolar contact atoms of four**, not four. P0 wanted all
  four, which made a protein's spheres 11% apolar where fpocket has about 35%; at three or more our
  apolar share is 0.350 against fpocket's reported 0.345 over 275 matched pockets. This was a
  defect, and it is what made 1ATP's ATP site score 0.10. The clustering and the ranking do not
  read the flag, so the P0 gates are untouched and were re-run to confirm it.
- **the hydrophobic density is the apolar spheres a sphere overlaps**, as the paper's words have it
  (centers nearer than the sum of the radii), not the ones within a fixed 4.5 Å. It correlates
  0.866 with fpocket's reported density against 0.785 for the cutoff.

| File | What it holds |
|---|---|
| `pockets/score.py` | the scale, the polar set, the four models, `normalized`, `drug_score` |
| `pockets/descriptors.py` | `hydrophobic_density` over overlapping spheres, in place of `NEARBY` |
| `pockets/alpha.py` | `APOLAR_CONTACTS = 3`, the apolar test fpocket's own proportions give |
| `pockets/find.py` | `hydrophobicity` and `polarity` per pocket, `_add_druggability` over them |
| `ui/pockets.py` | the **Drug** column, and `—` for a search from before it |
| `scripts/review/pocket_bench.py` | the `drug`, `site` and `merge` steps the review is measured with |

- **The ranking does not change.** It is still the alpha sphere count, which is what P0-a and P0-b
  were measured against; druggability is a column beside it.
- **The score is worked out once, at the search**, and saved with the pocket: two of its three
  descriptors are read over the protein's other pockets, so it cannot be worked out pocket by
  pocket, and a stored search is never recomputed on opening.
- **It is named as chemsuite's reading of the published model**, not as fpocket's number: 85.7% of
  the benchmark's pockets agree within 0.05 and 96.2% on the side of 0.5, with a tail that neither
  a different normalization nor refitting the constants explains.
- **What the score inherits from the clustering:** with the apolar test fixed, 1ATP's ATP site
  measures what fpocket measures there (density 39.07 against 38.95), but our clusters hold about
  1.6 times the spheres and our run holds a denser pocket than it — PKA's myristyl pocket — so
  the normalization reads the ATP site at 0.18. **That was measured out** (`pocket_bench.py
  merge`): the second pass is not the cause, no joining distance both matches fpocket's extent and
  finds sites, and the denser sphere set cannot be thinned without losing sites. Nothing changed;
  the score is read against the protein's other pockets.
- **Not done here:** the score and the descriptors to the table as columns over the bridge.

## After P3

- **P4** — pockets across a receptor ensemble, which the roadmap's next docking item wants.
- **The table's columns** — the score and the descriptors over the bridge, if a use for them turns
  up; nothing asks for them yet.
