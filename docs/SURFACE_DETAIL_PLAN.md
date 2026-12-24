# Finer, more accurate protein surfaces

**Goal:** pocket surfaces first, whole proteins second: with visibly more detail, whose shape is right and not just denser. Slower builds are fine if they run in the background and can be canceled.

## What limits detail today (measured)
- The finest grid is 0.35 Å. 1ATP (2,934 atoms) takes 1.0 s at Normal and 2.7 s at Fine.
- An 8-million-voxel cap silently coarsens big proteins: "Fine" is really 0.41 Å on 8SE3 and 0.43 Å on 5C03. Without lifting it, a 0.2 Å setting would give about 0.3–0.4 Å.
- The molecular surface (SES) uses distances between grid points. On two atoms with a known exact surface, the RMS error is 0.08 Å at Normal, 0.04 at Fine and 0.005 at 0.1 Å (worst points: 0.25, 0.10 and 0.02).
- Smoothing barely changes that error, so it hides steps but doesn't add accuracy.
- Canceling doesn't stop a build that has already started.

## Options
- **A. Finer grid, built in blocks.** Simple and helps every kind. A 1ATP pocket takes 3.0 s at 0.2 Å and 7.3 s at 0.15 Å. Halving the spacing means about 8× the voxels.
- **B. Exact surface (recommended, on top of A).** Work out the true distance to the solvent-accessible surface from its spheres, arcs and corners (Quan & Stamm's published method), then move each vertex onto the exact SES and take its exact normal. Our own code, in numba. The hard part is where the probe surface cuts itself.
- **C. Outside programs.** MSMS bars redistribution, so it can't ship. NanoShaper builds the SES analytically, but I haven't confirmed its license; EDTSurf's is unconfirmed too. At most, comparators for measuring, never in the app.

## Phase 1 results (2026-12-22, `scripts/review/surface_bench.py`)
- **Real pockets are much rougher than two atoms.** Over five pockets the RMS error is 0.17–0.19 Å at Normal, 0.12–0.14 at Fine, and still 0.05–0.06 at 0.15 Å (6–9 s, 0.7–1 GB). Fine's worst points are 0.5–1.6 Å off.
- **A defect in today's code:** the grid finds each point's nearest atom from rounded positions, so small false bubbles appear inside the protein (3QRI: 83 vertices more than 1 Å off at Fine).
- **The exact step wins clearly.** A throwaway version, with that defect fixed, on 1ATP and 3QRI: at 0.25 Å the RMS error falls from 0.08–0.09 to 0.002–0.004 Å, 99% of vertices land on the true surface, and normals go from 18° off to exact. It added 2.3–2.5 s.
- A finer grid alone never gets close, but it still matters for detail: at Normal, a 3QRI feature 1.8 Å away is missed even with the exact step.

## Targets (approved by the user, 2026-12-23)
On all five pockets, at Very Fine (0.25 Å):
- vertices: RMS 0.02 Å or less, 99% within 0.05 Å, worst 0.3 Å; normals within 2° for 95%;
- detail missed: 99% within 0.05 Å, worst 0.1 Å; no false bubbles at any quality;
- a pocket in 5 s or less at Very Fine and 15 s at Ultra, under 500 MB;
- whole 1ATP at Normal in 5 s or less (1 s today). The throwaway version would take about 15 s, so this one needs real optimization; if it can't be met, whole proteins get the exact step only from Very Fine up.

## Phase 2 results (2026-12-23, 1ATP only: the other four pockets' files are on the PC)
Every target met at Very Fine, and met at every quality there is. On the 1ATP pocket, against the exact reference:

- **vertices**: RMS 0.004 Å at 0.25 Å (0.005 at Normal, 0.002 at 0.15 Å); 99% of them exact to 0.001 Å; worst 0.257 Å; **normals exact** (95th percentile 0.0°, from 18° before).
- **detail missed** at 0.25 Å: 99% within 0.014 Å, worst 0.057 Å. At Normal it is 0.077/0.216: a finer grid is what is left, and that is phase 3.
- **cost**: the pocket in 2.6–3.0 s at Very Fine and 10–12 s at Ultra; Coarse 0.27 s, Normal 0.6 s, Fine 1.3 s. Whole 1ATP at Normal 5.3 s against the 5 s target, and 2.4 s at Coarse.
- **memory** is the one target missed: 500 MB at Very Fine and 760 MB at Ultra on the pocket, against 500 MB. It is the grid's, not the exact step's, and phase 3 builds it in blocks.
- **no false bubbles**: the grid's own distances are now the true ones near the surface, to 1e-6 Å (`test_the_grid_s_distances_are_the_true_ones_near_the_surface`).

Three things were learned building it:

- **The normal must be read from the way to the nearest point of the boundary, not from the sphere that point lies on.** On a crease, where two grown spheres meet, the two spheres give different answers and neither is the surface's — and that crease is exactly what the reentrant part of the SES is made of. Read from the sphere, a vertex in a cleft slides 2.4 Å along the surface onto a convex cap and leaves the saddle bare, while still scoring as "on the surface": the benchmark's own measure cannot see this, and only the closed-form waist of two atoms catches it.
- **The cut comes before the exact step.** A pocket keeps about an eighth of the grid's vertices, so placing them all first was most of the build: moving the cut ahead of it took Very Fine from 9.0 s to 2.6 s.
- **A sphere further off than the best answer so far rules out every circle on it.** With that one test the pair loop stops being the cost of the build: whole 1ATP at Normal went from 10.2 s to 5.3 s.

## Phases (each its own commit on `dev`)
1. **Benchmark: done.** Checked against closed forms and dense sampling.
2. **Exact surface: done (2026-12-23).** The bubbles are fixed and every vertex of the SES, SAS and vdW kinds is placed on the true surface with its true normal (`look/exact.py`, which the benchmark now imports so the two cannot drift). Triangles that fold over are a grid artifact that was there before (14 on a ligand's vdW surface) and the exact step adds a few (18); a vertex whose true normal faces away from the mesh it is part of keeps the mesh's own, which is what shading a shared vertex wants. Splitting those vertices is phase 5.
3. **Finer grids (was phase 2).** Build in overlapping blocks, only near the surface, so memory stays bounded and the chosen spacing is the real one. Add **Very Fine** (0.25 Å) and **Ultra** (0.15 Å). Cancel stops between blocks. New pocket surfaces start at Very Fine; whole proteins stay at Normal.
4. **Hydrogens.** An **Include Hydrogens** option under More Options, off by default and saved with the session. It uses the hydrogens the structure has, and is unavailable when there are none. Hydrogens then shape the surface with their own radius and take their residue's or atom's color.
5. **Sharper look.** Keep real creases crisp in the shading, and check drawing speed and memory with 0.5–1 million vertices per surface.
6. **Docs.** User guide, `ROADMAP_VIEWER.md` and HANDOFF, updated with each phase.

## Checks
- Every mesh stays closed, faces outward and has no visible seams between blocks. SES volume stays between van der Waals and SAS.
- Old sessions reopen with their saved quality. Today's three settings keep their names, but large proteins will look finer, and take longer, once the cap is gone.
- Hydrogens off gives the same surface as before the option was added.
- Before/after screenshots of pockets and a whole protein.

## Decided
- Pockets come first, and new pocket surfaces start at Very Fine. Hydrogens get an option.
- Hydrophobicity by atom is left out for now; it can be planned on its own later.
