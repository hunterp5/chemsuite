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

## Proposed targets (yours to approve)
On all five pockets, at Very Fine (0.25 Å):
- vertices: RMS 0.02 Å or less, 99% within 0.05 Å, worst 0.3 Å; normals within 2° for 95%;
- detail missed: 99% within 0.05 Å, worst 0.1 Å; no false bubbles at any quality;
- a pocket in 5 s or less at Very Fine and 15 s at Ultra, under 500 MB;
- whole 1ATP at Normal in 5 s or less (1 s today). The throwaway version would take about 15 s, so this one needs real optimization; if it can't be met, whole proteins get the exact step only from Very Fine up.

## Phases (each its own commit on `dev`)
1. **Benchmark: done.** Checked against closed forms and dense sampling.
2. **Exact surface (was phase 3).** Fix the bubbles, then move each vertex onto the exact surface, for SES, SAS and van der Waals. Check that no triangles fold over where the surface has creases.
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
