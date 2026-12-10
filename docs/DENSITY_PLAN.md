# Density maps: electron density and cryo-EM maps in the Protein Workbench

Plan approved 2026-12-09. ROADMAP §7a; the gap is written up in [GAPS.md](GAPS.md) §6. The
phases are V0–V5 ("V" for volumes), kept apart from Alignment's A, Pharmacophores' H, Prepare's
P, Loops' L, MD's D, Minimize's M, Families' F and Uni-pKa's U.

**Status (2026-12-10):** V0 is done: measured in [density/v0-review.md](density/v0-review.md),
its gates and 1 GiB size cap **approved 2026-12-10 and frozen**. **V1 is done (2026-12-10)**:
the engine meets gates 1-8 (results under V1 below). **V2 and V3 are done (2026-12-10)**, as one
phase: maps are drawn, in the menus, and kept with the document; V4 is next. V0 corrected five things this
plan was approved with, listed in the review's first table; the main ones, folded in below:
- the size cap is on the float32 size of the larger of the stored grid (N) and the cell's grid
  (M), since gemmi's `setup()` expands a map to M (an honest file with a lying M made it ask for
  238 GiB);
- ISPG 2–230 is always a crystal and wraps; only ISPG 1 is decided by the structure's method, and
  a map that does not wrap is empty outside its box, never edge-extended;
- gemmi reads every MRC2014 density mode (0, 1, 2, 6, 12), not "mode 2 only" as its docstring
  says, so the first of decision 6's accepted limits does not exist;
- PDBe answers an **honest 404** for an entry with no map, not an HTML page under a 200; the
  earlier note came from a `curl` call that saved a 404's body without checking its status.

## Context

Nothing in the tree reads a map: no CCP4, MRC, DSN6 or MTZ reader. A map is what keeps
structural biologists on Coot, PyMOL and ChimeraX, and it is what lets a medicinal chemist check
whether the ligand in a deposited structure is actually supported by the experimental data or
was modeled into noise.

Most of what it takes is already built:
- `look/surface.py` contours a scalar grid with surface nets at a level;
- `ui/view.py` draws named mesh layers in `transparent` and `lines` (wire frame) modes, the
  classic density look;
- `look/mesh.py`'s `carve` cuts any mesh to within *r* Å of a point set, on vertex positions,
  with no reference to owners, so "density around the selection" is immediate;
- the **Surface ▸** menu already establishes Kind / Style / Color / Carve / Quality, including
  **Carve Around Selection ▸ 3, 5, 8, 12 Å**;
- `core/download.py` fetches under the app's network policy, and `core/folders.derived_cache()`
  is where downloads already live;
- **`gemmi`, a core dependency since the Protein Workbench began, reads CCP4/MRC maps.**

The outcome: a chemist opens a PDB entry, fetches its density, and sees whether the ligand they
care about sits in it; in the last phase they get a number for it, in a column.

## Decisions (2026-12-09)

1. **Scope:** fetch deposited maps (PDBe for X-ray, EMDB for cryo-EM) **and** open local
   CCP4/MRC/MAP files.
2. **Persistence:** the map's path plus its options; re-read on open; say plainly when the file
   has moved. Never embedded, never re-fetched silently.
3. **RSCC** (real-space correlation: is the ligand in the density, as a number) is in, as the
   last phase.
4. **On superpose the map moves with the protein.** It carries a grid→world 4×4, and a `MoveMap`
   op composes the superpose transform into it, beside the existing `MoveRuns` and
   `MoveHypotheses` in `workspace/superpose.py`. No data is resampled and the renderer needs no
   model matrix, since mesh vertices are built on the CPU in world space.
5. **The density mesh owns no atom** (`NO_OWNER`, −1) and is its own panel layer, as
   pharmacophores are: outside `Scene`, and so outside `Display` altogether.
6. **gemmi is the reader**, accepting that it loads the whole array into memory. (Its other
   supposed limit, mode 2 only, turned out not to exist: V0.)

## Sources (checked 2026-12-09)

| Source | URL | Serves | License |
|---|---|---|---|
| PDBe | `https://www.ebi.ac.uk/pdbe/entry-files/{id}.ccp4` | 2Fo-Fc map | CC0 |
| PDBe | `https://www.ebi.ac.uk/pdbe/entry-files/{id}_diff.ccp4` | difference map | CC0 |
| EMDB | `https://files.wwpdb.org/pub/emdb/structures/EMD-{n}/map/emd_{n}.map.gz` | cryo-EM map | CC0 |
| PDB-REDO | `https://pdb-redo.eu/db/{id}/{id}_final.mtz` | MTZ only | V5b, if ever |
| RCSB edmaps | `edmaps.rcsb.org` | shut down; did not respond | — |

PDB and EMDB archive data are CC0 ([wwPDB usage policy](https://www.wwpdb.org/about/usage-policies);
EMDB's FAQ: free of copyright restrictions for commercial and non-commercial use). Maps are
still never committed or shipped: they are fetched on request, as AlphaFold DB and PDB-REDO
structures are (CLAUDE.md, A6), with the credit kept in the record's `meta`.

Entries deposited without structure factors have no map: PDBe answers 404 (4HHB, 1HVR). The app
says "PDBe has no map for 4HHB" rather than reporting a download failure.

## Method

**Reading: gemmi, behind a header pre-check of our own.** gemmi handles the cell, the space group,
the axis order (`MAPC/MAPR/MAPS`), the `NSYMBT` symmetry records, skewed cells and every density
mode, and V0 measured it right on all of them. What it does not do is protect the allocation: it
allocates the size the header declares before reading, so a lying header asks for that memory
(V0: a header claiming 4000³, in N or in M, made gemmi request 238 GiB and raise `MemoryError`).
So a 1024-byte pre-check runs first — the magic bytes; the mode; the ISPG (0 and 401–630 are
image and volume stacks, refused); the float32 size of the larger of N and M against the 1 GiB
cap; the declared size against the file's length (a gzip file's `ISIZE` trailer) — and only then
gemmi.

**Periodicity: the header first, then the experimental method.** An X-ray map from PDBe covers
one whole unit cell and must wrap so that a model anywhere in the cell is covered; a cryo-EM box
must not. Under the [MRC2014 specification](https://www.ccpem.ac.uk/?p=700) an EM volume has
ISPG 1, so **ISPG 2–230 is always a crystal and wraps**. ISPG 1 is ambiguous: V0 found EMD-3488
(ISPG 1, no symmetry records, `N == M`, a zero start) indistinguishable from a P1 crystal's whole
cell. For ISPG 1 the attached structure's method decides: X-ray wraps, anything else does not.
**A map that does not wrap is empty outside its box, never edge-extended** — extending edge
values would draw slabs of density that do not exist.

**σ is the standard deviation of the whole loaded array**, computed once and kept on the `Map`;
never over the carved box, which would make the contour level drift as the user moves. (V0 found
the header RMS equal to it on every real map, but computing it costs a millisecond, so nothing
trusts the header.)

**Contouring reuses surface nets**, which returns vertices in grid-index units — what a map
wants. Three things differ from the surface path, each of which V0 or the code exploration
turned up:
- `positions = origin + vertices * step` (`surface.py`) assumes one isotropic step and
  axis-aligned voxels. A map needs `to_world @ [i, j, k, 1]`, with **normals through the inverse
  transpose**. Two of the three PDBe maps measured are non-orthogonal (120°, 114.55°): skewed
  cells are the common case.
- **Winding is decided in index space**, so a negative-determinant `to_world` would turn every
  triangle inward. gemmi's `setup()` always hands back x, y, z order whatever the file stores
  (V0, in odd and even orders), so `to_world` starts as the orthogonalization matrix, whose
  determinant is positive; a test keeps our own code from breaking that.
- Normals come from the public `vertex_normals`, not the gradient trick the Gaussian surface
  uses, which is right only on an isotropic cubic grid.

`_surface_nets` is private, so V1 promotes it to a public function rather than importing a
private name across modules.

**Speed:** contour a sub-box of the grid around the selection, then `mesh.carve` for the rounded
cut. V0 measured the existing surface nets on a 10 Å box at 3–16 ms; the whole cell takes
107–403 ms.

## What is reused

| Piece | Where | How |
|---|---|---|
| Map reading | `gemmi.read_ccp4_map` | behind our header pre-check |
| Isosurface | `look/surface.py` surface nets | promoted to public; vertices through `to_world` |
| Normals | `look/surface.py` `vertex_normals` | as is |
| Carving | `look/mesh.py` `carve` | as is, on positions |
| Wire frame, transparency | `ui/view.py` `set_mesh(..., lines=True)` | as is |
| 16-bit GPUs | `look/mesh.py` `chunks` | as is |
| An unowned mesh | `look/pharmacophore.py` `NO_OWNER`, `_unowned` | copied |
| Fetching | `core/download.py`, `core/folders.derived_cache()` | as is |
| A large file referenced by path | `workspace/md_runs.py`, `simulate/trajectory.py` | copied |
| Moving with a superpose | `workspace/superpose.py` `MoveRuns`, `MoveHypotheses` | a `MoveMap` beside them |
| The menu | `ui/surface_menu.py` `fill_surface`, `_choices` | mirrored |
| Model density (V4) | `gemmi.DensityCalculatorX` with IT92 coefficients | no table of our own to cite |
| MTZ (V5b) | `gemmi.Mtz`, `transform_f_phi_grid_to_map` | if asked for |

## Phases (each one a commit on `dev`, usable on its own)

### V0: sources, benchmark maps and gates, first

Measured in [density/v0-review.md](density/v0-review.md) by
`scripts/review/density_bench.py` against `samples/density/` (never committed). No code in
`chemsuite/`. Done: the gates were approved on 2026-12-10 and are frozen.

### V1: the Qt-free engine, `chemsuite/macromolecule/density/`

Inside `macromolecule`, so already Qt-free by `tests/test_import_boundaries.py`.
- `read.py`: the header pre-check (magic, mode, ISPG, the float32 size of the larger of N and M
  against the cap, declared size against the file's length), then gemmi; raises `DensityError`
  (as `trajectory.py` raises `TrajectoryError`). No blind excepts: `OSError`, `RuntimeError`,
  `MemoryError` and `ValueError` by name.
- `grid.py`: the `Map` value object — the array, the cell, σ, whether it is periodic, and
  `to_world`, into which decision 4's superpose transforms are composed.
- `contour.py`: the sub-box, surface nets, `to_world`, normals, carve.
- `structure/io.py`'s `_meta` keeps the cell and space group, which it drops today, so that a
  map whose cell disagrees with its X-ray model's can be reported rather than drawn wrongly. Not
  checked for AlphaFold models or EM entries, whose cells are placeholders.

**Done 2026-12-10.** `density/{read,grid,contour}.py`; `look/surface.py`'s surface nets are now
the public `surface_nets`; `_meta` keeps `cell` and `spacegroup` when gemmi calls the cell a
crystal's, and `grid.cell_disagreement`, `is_xray` and `model_cell` are there for V2 to use.
Tests in `tests/macromolecule/density/` write their own maps (`maps.py`, struct and the PDB
orthogonalization, independent of gemmi); no map file is committed. Against the frozen gates:

| # | Result |
|---|---|
| 1, 3 | Cell, grid and x, y, z order right in all six axis orders, monoclinic and triclinic; stored values equal the analytic Gaussian, and gemmi's interpolation at `to_world(node)` equals them, to 1e-6; the same nodes placed with the axes in the wrong order are off by more than 0.1 |
| 2 | σ equals the whole array's float64 std to 1e-6, summed in slabs (no 2 GiB copy of a 1 GiB map); contouring elsewhere and moving leave it alone |
| 4 | Mean distance to the analytic sphere 0.011, 0.025 and 0.052 Å at L = 0.2, 0.5 and 0.8, against a limit of 0.33 Å (half the 0.65 Å step); largest 0.093 Å |
| 5 | 8-26 ms for a whole re-contour of a 10 Å box around each real map's highest node (`pytest -m bench tests/macromolecule/density`) |
| 6 | Positive volume and agreeing normals in all six orders, for a negative contour and for a mirrored map. gemmi reorders every file to x, y, z, so no file gives a negative determinant: only the mirrored map (a move with a reflection) exercises the determinant check, and without it that case fails in all 12 cell and order combinations |
| 7 | Truncated (plain and gzip), N lying smaller and larger, a lying M, a non-map, image and volume stacks, a nonexistent space group, a non-density mode, an impossible axis order or cell, an ORIGIN that disagrees with the start, and a map past the cap: each refused with a sentence while gemmi is replaced by a function that fails the test if called. The PDBe 404 sentence belongs to the fetch, in V2 |
| 8 | ISPG 2-230 wraps whatever the method, ISPG 1 only for X-ray; a box cut through a peak shows no vertex past its face, and the same peak at a cell's edge continues across it; a P1 X-ray map short of its cell is kept as its box. A box's placement is also checked against gemmi's own full-cell setup, independently of the tests' writer |

Found while building it: gemmi's `ReorderOnly` grid knows only the box's own size, so `to_world`
takes the cell's sampling (M) from the header, not from gemmi's grid (the box test caught a box
drawn many Å from its place). Some cryo-EM software places a box by the header's ORIGIN (Å)
rather than its start, and gemmi ignores ORIGIN, so a map whose ORIGIN is neither zero nor the
start times the grid step is refused with a sentence rather than drawn in the wrong place; no
real map with a nonzero ORIGIN has been tried yet. A block of more than 16 million nodes raises `contour.TooLarge`
for V2 to turn into a sentence. A level in σ is `mean + n σ`, PyMOL's convention (Coot's too
for a map whose mean is zero).

### V2: drawn, and in the menus

- `look/density.py` builds the mesh, owned by `NO_OWNER`. This is forced, not a style: `Scene`
  shifts owners by an atom offset (turning −1 into a real atom) and `mesh.look` indexes colors by
  owner, where −1 silently takes the last atom's color.
- `ui/density.py` draws the layer, beside `ui/pharmacophores.py`; `ui/panel.py` is 818 of its
  1,000 lines.
- Its own versioned job on the QUICK lane through `ctx.run`, latest wins — not `Builder`, whose
  protocol belongs to `Display` parts.
- Wire frame by default; solid and transparent as options. A difference map draws two contours,
  green at +3 σ and red at −3 σ.
- Hidden, with the reason, while an MD trajectory plays (frames are unwrapped and the complex
  tumbles, so it is not in the crystal frame); removed with its protein.
- **File ▸ Open Map…** (naming the structure it attaches to) and **File ▸ Fetch Map…** (PDBe or
  EMDB by the entry's method, the EMD number read from the entry or asked for), as dialogs in
  `tools/macromolecule/dialogs.py` beside `FetchDialog`.
- **Display ▸ Density ▸** Level (σ), Style, Color, Carve Around Selection ▸ 3, 5, 8, 12 Å,
  Follow Selection, Remove Map.

**Done 2026-12-10, with V3.** V3 was pulled in: CLAUDE.md's "documents reopen exactly as saved"
means a map shown in V2 could not vanish on reopen, and the record V2 needed was V3's anyway.
What was built, and where it differs from the list above:
- `density/fetch.py` (PDBe and EMDB, a 404 read as `NoMap`, a fetched file used again),
  `look/density.py`, `workspace/maps.py` (`MapRecord`, `Maps` on `md_runs.Records`),
  `ui/density.py` (`DensityLayers`, a layer `density <key>` per map), `ui/density_menu.py`; the
  dialogs are in a new `tools/macromolecule/maps.py`, not `dialogs.py`. `ui/panel.py` gained
  only the `maps=` argument and the layer (859 lines).
- Around what a map is drawn: **Follow Selection** (the default) uses the selection, else the
  focused ligand, else the protein's ligands, else the whole protein; **Carve Around Selection**
  keeps the selected atoms by uid, so they follow a superpose; **Around Whole Protein**. Six
  recent EMDB maps (EMD-15000 to 50000) are 140-328³; the two largest pass the 16 million node
  limit around a whole protein, so the default is never the whole protein while there are
  ligands, and too large a block says to carve.
- A map is hidden, with the reason at the workbench's foot, while a simulation plays over its
  protein, while its file is missing, and while its protein is hidden. A refused file and too
  large a block say so the same way.
- `superpose.MoveMaps` moves maps **by key**: superpose, remove the map, undo the superpose,
  and the map stays removed (tested), unlike a tuple put back as `MoveHypotheses` does.
- `structure/io.py`'s `_meta` keeps an EM entry's EMDB ID (`emdb`, from
  `_pdbx_database_related`), which Fetch Map… fills in. The six EMDB headers all had ORIGIN 0
  and start 0, so the ORIGIN refusal does not fire on archive maps.
- Not done: no check of an EMDB map's size before it is downloaded (the cap refuses it after).
- Seen offscreen on Windows (Direct3D): 1O08 with its 2Fo-Fc and Fo-Fc maps, the mesh on the
  pocket's residues, its G16 ligand and its waters.

### V3: kept with the document

**Done 2026-12-10, with V2** (above).

A `workspace/maps.py` record per protein, on `md_runs.py`'s pattern: the path, source and credit,
level, style, color, carve radius and `to_world`; a `missing` property; damaged records skipped
and logged; dropped on save when their protein has gone. Since the state lives in the workspace
and not on `Display`, a structure edit keeps it with no `carry` change. No `VERSION` bump.

### V4: does the ligand fit the density?

RSCC per ligand (and per residue on request), written back as a column through `ToolContext`.
The model map is `gemmi.DensityCalculatorX`'s, in real space. The gate is provisional: within
0.05 of the value in PDBe's validation report across a set of deposited ligands, restated if
wwPDB's method cannot be reproduced closely enough. No ligand in the box, partial occupancy, or
a resolution too low for the question each refuse rather than report a number.

### V5a, V5b: later, if asked for

- **V5a, maps past the size cap**: our own memory-mapped reader behind the same `Map`.
- **V5b, MTZ**: `gemmi.Mtz` and the FFT, for PDB-REDO and a crystallographer's own files.

## Constraints to respect

- No blind excepts (the budget is spoken for); the `getattr`/`hasattr` budget is full.
- `look/display.py` is 938 of its 1,000 lines and density does not touch it.
- `macromolecule/ui` imports no tool, `app.document` or `app.table`: the dialogs are in
  `tools/macromolecule`.
- Every new file carries the GPL header; American English in menus, guide and code; no helper
  text in dialogs.
- `docs/USER_GUIDE.md` changes in the same commit as each behavior change.

## Verification

- No map files are committed. Tests build synthetic maps in the test, written by a small writer
  of their own (as `density_bench.py` does), where the right answer is analytic.
- Engine tests assert invariants (outward winding, distance to the analytic isosurface, the node
  test), never golden vertices; `tests/macromolecule/look/test_mesh.py`'s helpers are reused.
- Persistence gets a round trip and the house "corrupt every field" test.
- Menu tests follow `tests/macromolecule/ui/test_protein_ui.py`.
- Each phase runs its mirrored test files; the surface-nets promotion and the `_meta` change are
  shared, so V1 ends with one selected run through the `test-runner` agent. CI only if asked.
