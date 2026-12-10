# Density maps V0 review: sources, measurements, proposed gates

Part of [DENSITY_PLAN.md](../DENSITY_PLAN.md). Measured 2026-12-09 with gemmi 0.7.5 and numpy
2.5.4 on Windows, by `scripts/review/density_bench.py` (`fetch`, `synth`, `measure`, `score`)
against `samples/density/`, which is never committed. **The gates and the size cap at the end were
approved by the user on 2026-12-10 and are frozen for V1.**

## What V0 changed in the approved plan

V0 exists to find out what is true before code is written. It overturned five things:

| The plan said | V0 found | So |
|---|---|---|
| gemmi reads mode 2 only (its docstring says so) | It reads all five MRC2014 density modes, 0, 1, 2, 6 and 12, correctly (table 4) | One of decision 6's two accepted limits does not exist; V5a shrinks to oversized maps |
| An entry with no map returns an HTML page under a 200 | PDBe returns an honest **404** (4HHB, 1HVR); the earlier note came from `curl` saving a 404's body without checking its status | The app words the 404 as "no map for this entry"; the magic-byte check stays, against proxies and captive portals |
| Periodicity can be read from the header (`N == M`, zero start) | An EM box is indistinguishable from a P1 crystal's whole cell: EMD-3488 has ISPG 1, no symmetry records, `N == M` and a zero start | **ISPG 2–230 is always a crystal and wraps; ISPG 1 is decided by the structure's method**; outside a box that does not wrap is empty, never edge-extended |
| Cap the declared data (the stored grid, N) | gemmi's `setup()` expands a map to the cell's grid, M: an honest file with a small N and a huge M passed an N-only check, and gemmi then asked for 238 GiB (table 5, `cell_lie`) | **The cap is on the float32 size of the larger of N and M** |
| Compare against mrcfile and scikit-image | An independent header parser from the MRC2014 specification and **analytic maps** are stronger: the right answer is exact | Neither package is installed or needed |

## Sources

Every URL in the plan's table was fetched on 2026-12-09:
- PDBe `{id}.ccp4` and `{id}_diff.ccp4`: maps for 1O08, 3EIY and 6LU7;
- EMDB `emd_3488.map.gz`;
- PDBe for 4HHB and 1HVR: **404**, both deposited without structure factors;
- `edmaps.rcsb.org`: did not respond within 25 s (RCSB has announced its shutdown; whether it
  fails by DNS or by timeout was not checked).

PDB and EMDB data are CC0, so nothing here is blocked by a license. The bench downloads through
`chemsuite.core.download.fetch_bytes`, so it obeys the app's own network policy (HTTPS only,
the machine's IT policy, the audit log).

## Measurements

### 1. The real maps, read by gemmi and by the independent parser

| Map | N | M | whole cell | axes | angles | mode | header RMS | σ | RMS vs σ | read ms | MB | NaN after setup |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `1o08.ccp4` | 64, 96, 180 | same | yes | 1, 2, 3 | 90, 90, 90 | 2 | 0.4630 | 0.4630 | 0 | 2.85 | 4.42 | 0 |
| `1o08_diff.ccp4` | 64, 96, 180 | same | yes | 1, 2, 3 | 90, 90, 90 | 2 | 0.1523 | 0.1523 | 0 | 5.3 | 4.42 | 0 |
| `3eiy.ccp4` | 90, 90, 108 | same | yes | 1, 2, 3 | 90, 90, **120** | 2 | 0.1951 | 0.1951 | 0 | 2.18 | 3.5 | 0 |
| `6lu7.ccp4` | 96, 80, 50 | same | yes | 1, 2, 3 | 90, **114.55**, 90 | 2 | 0.2560 | 0.2560 | 0 | 2.29 | 1.54 | 0 |
| `emd_3488.map.gz` | 100, 100, 100 | same | yes | 1, 2, 3 | 90, 90, 90 | 2 | 0.0371 | 0.0371 | 0 | 6.22 | 4.0 | 0 |

On all five, gemmi's cell agrees with the independent parser's to 1e-3, its grid after `setup()`
is the header's `M`, and the array is a zero-copy view of gemmi's buffer. The header RMS equals
the full standard deviation exactly every time; even so, computing σ costs a millisecond, so the
app will not trust the header for it. gemmi reads the gzipped EMDB file directly.

The space-group fields are where X-ray and cryo-EM part, and where they do not:

| Map | ISPG | NSYMBT |
|---|---|---|
| 1o08, 1o08_diff | 19 | 320 |
| 3eiy | 182 | 960 |
| 6lu7 | 5 | 320 |
| emd_3488 | **1** | **0** |

ISPG 1 with no symmetry records is also what a P1 crystal's map looks like, so this cannot
decide periodicity on its own: the structure's method does.

### 2. Contouring speed, with the existing surface nets

At 1.5 σ; the box is 10 Å each way around the middle of the map, wrapped as an X-ray cell is.

| Map | box (grid points) | box ms | box vertices | whole map ms | whole map vertices |
|---|---|---|---|---|---|
| `1o08` | 37³ | 10.5 | 8,736 | 382 | 214,882 |
| `1o08_diff` | 37³ | 15.7 | 11,237 | 403 | 250,341 |
| `3eiy` | 19 × 19 × 21 | 3.1 | 2,674 | 277 | 161,532 |
| `6lu7` | 21 × 23 × 21 | 3.4 | 2,444 | 115 | 80,856 |
| `emd_3488` | 21³ | 5.1 | 4,940 | 107 | 60,080 |

Surface nets alone leave six times the headroom under a 100 ms budget for a whole re-contour.
The rest of the pipeline (`to_world`, normals, carve, upload) is V1's code and is not measured
here.

### 3. The node test, on analytic maps

A Gaussian of width 1.6 Å at fractional (½, ½, ½), written by the bench's own CCP4 writer (not
gemmi's), in a monoclinic cell and a triclinic one, with axes in order and permuted. At every
grid node within 6 Å of the peak:
- *stored vs analytic*: the value gemmi holds after `setup()`;
- *interpolated at nodes*: gemmi's `interpolate_value` at the Cartesian position **our own**
  PDB-convention orthogonalization matrix gives for that node;
- *naive read*: the same file read as if its axes were 1, 2, 3, which a reader that ignores
  `MAPC/MAPR/MAPS` would do — the negative control.

| Synthetic | axes | cell angles | nodes | stored vs analytic | interp. at nodes | off-node max | off-node mean | peak offset Å | naive read max |
|---|---|---|---|---|---|---|---|---|---|
| `gauss_mono` | 1, 2, 3 | 90, 114.6, 90 | 2,897 | 0 | 0 | 6.2e-2 | 4.8e-3 | 0.000 | 0.000 |
| `gauss_mono_permuted` | 3, 1, 2 | 90, 114.6, 90 | 2,897 | 0 | 0 | 6.2e-2 | 4.8e-3 | 0.000 | **0.287** |
| `gauss_tri_permuted` | 2, 3, 1 | 80, 105, 95 | 3,301 | 0 | 0 | 5.6e-2 | 4.2e-3 | 0.000 | **0.239** |
| `gauss_mono_odd` | 1, 3, 2 | 90, 114.6, 90 | 2,897 | 0 | 0 | 6.2e-2 | 4.8e-3 | 0.000 | **0.246** |
| `gauss_tri_odd` | 3, 2, 1 | 80, 105, 95 | 3,301 | 0 | 0 | 5.6e-2 | 4.2e-3 | 0.000 | **0.213** |

gemmi places every value exactly where an independent derivation says it belongs, in a
triclinic cell, in even and odd axis orders alike, and its fractional-to-Cartesian conversion
agrees exactly with ours.

A consequence for winding: whatever order the file stores, gemmi's `setup()` hands back the
array in x, y, z order, so `to_world` is the orthogonalization matrix, whose determinant is
positive. The file's axis order therefore cannot turn the triangles inward once gemmi has read
it; gate 6 guards our own code against doing so. The test can fail: a transposed read is off by 0.24–0.29 of the peak, against exactly 0
for a correct one. The off-node column is trilinear interpolation error on a ~0.7 Å grid, as
expected, and is why the gate below is stated at nodes rather than at random points.

### 4. Every MRC2014 density mode

The triclinic, permuted Gaussian again, stored in each mode; integer modes are scaled across
their range. The residual is after the straight-line rescale an integer map needs.

| Mode | type | gemmi | as | correlation with analytic | max residual (peak = 1) |
|---|---|---|---|---|---|
| 0 | int8 | read | float32 | 0.99997119 | 2.1e-3 |
| 1 | int16 | read | float32 | 1.00000000 | 8.1e-6 |
| 6 | uint16 | read | float32 | 1.00000000 | 7.7e-6 |
| 12 | float16 | read | float32 | 0.99999998 | 2.5e-4 |

Each residual is on the scale of its mode's own rounding: about half a step for the integer
modes (a step is 1/254 of the range for int8, 1/65534 for int16 and 1/65535 for uint16), and
below float16's spacing near 1 (2⁻¹⁰). That is to say each read is right, with only the loss
the format itself imposes. gemmi's docstring for `read_ccp4_map` is out
of date.

### 5. Files that must be refused

| File | the pre-check V1 will run | gemmi on its own |
|---|---|---|
| `truncated.ccp4` | refuse: header declares 536,832 bytes, file has 268,928 | `RuntimeError: Failed to read all the data from the map file.` |
| `size_lie.ccp4` (N claimed 4000³) | refuse: would take 238 GiB in memory, past the cap | **`MemoryError: bad allocation`** — it asked first |
| `cell_lie.ccp4` (an honest N, M claimed 4000³) | refuse: would take 238 GiB in memory, past the cap | **`MemoryError: bad allocation`** — in `setup()` |
| `html.ccp4` (a web page) | refuse: no `MAP ` at byte 208 | `RuntimeError: Not a CCP4 map: <the full path>` |

The pre-check runs, in order: the magic bytes; the mode; the ISPG (0 is an image stack and
401–630 a volume stack, per the [MRC2014 specification](https://www.ccpem.ac.uk/?p=700), neither
of them one map); the float32 size of the larger of N and M against the cap; and the declared
size against the file's length. It accepted all five real maps and all four other-mode maps.

`cell_lie` is the case that matters most. **Its declared size agrees with its length**, so a check
on N alone — the first version of this pre-check — accepted it, and gemmi's `setup()` then asked
for 238 GiB to expand it to the claimed cell grid. An honest local map can do the same thing: a
map boxed around the model in a large, finely sampled cell. Hence the cap on the larger of N and M.

gemmi refuses all four, but for both lies it does so by **attempting the allocation**. On this
Windows machine that fails at once. That a smaller lie — a few GB, on a machine with that much
memory — would be allocated before the read fails is **inferred** from this behavior, not
measured. Either way the pre-check stops it first, and its messages are ours rather than gemmi's,
one of which carries a full path.

## Not measured in V0

Stated so they are not mistaken for passes:
- **A real map with permuted axes.** All five real maps are 1, 2, 3; the synthetic maps cover
  the case, and V1's tests use them.
- **A real cryo-EM map whose box does not cover the model**, and **one past the size cap.**
  Gates 7 and 8 are tested on synthetic files in V1; a real pair is fetched in V1 if one is
  found.
- **V1's own pipeline.** Gate 5's evidence is surface nets alone.

## Approved 2026-12-10 (frozen)

### The size cap

**1 GiB in memory**, measured as float32 on the larger of the stored grid (N) and the cell's grid
(M) — a 645³ box. Two reasons it is not the file's size: gemmi converts every mode to float32, so
a mode 0 file takes four times its size; and `setup()` expands a map to M (table 5). The X-ray
maps measured are 1.5–4.4 MB and EMD-3488 is 4 MB; typical cryo-EM boxes of 300–500³ are
0.1–0.5 GB. A map past the cap is refused with its size in the sentence. V5a would lift it with a
memory-mapped reader.

### The gates

| # | Gate | V0 evidence |
|---|---|---|
| 1 | **Header.** The `Map` reports the cell, grid and axis order the independent MRC2014 parser reads, on every real and synthetic map | gemmi agreed on 5 of 5 real maps |
| 2 | **σ.** The `Map`'s σ equals the whole array's standard deviation to 1e-6 relative, and carving, moving or following the selection never changes it | method shown; header RMS not used |
| 3 | **Node test.** At every grid node within 6 Å of the peak, `interpolate_value(to_world(node))` equals the stored value to 1e-6, for monoclinic and triclinic cells in all six axis orders; and the same test on a naive read of a permuted file fails by more than 0.1 | 0 with an independent matrix in five of the six orders, odd and even; 0.21–0.29 naive |
| 4 | **Mesh accuracy.** At a level *L* on a 3 Å Gaussian in a triclinic cell with permuted axes, the mean distance from the vertices to the analytic sphere *r* = 3√(−2 ln *L*) Å is under half a grid step, and the largest under one step | replaces scikit-image with exact truth |
| 5 | **Speed.** A whole re-contour of a 10 Å box (sub-box, surface nets, `to_world`, normals, carve) under 100 ms on every real map | surface nets alone 3.1–15.7 ms |
| 6 | **Winding.** A closed contour (a peak wholly inside the box) has `volume(mesh) > 0` in all six axis orders, the odd ones included | — (V1's code) |
| 7 | **Refusals.** A truncated file, a lying N, a lying M, a non-map, an image or volume stack, and a map past the cap are each refused by the pre-check with a sentence, **before gemmi allocates**; and a PDBe 404 reads "no map for this entry" | table 5 |
| 8 | **Periodicity.** A map with ISPG 2–230 wraps, whatever the structure's method. An ISPG 1 map wraps only on an X-ray structure. A map that does not wrap is **empty outside its box, never edge-extended**: carved at its box face, it shows no density past the face. | the EMD-3488 header, table 1; ISPG from the MRC2014 specification |

Gate 2b of the plan (trusting the header RMS where present) is dropped: the header matched σ
exactly on every map, but computing σ is cheap enough that there is nothing to gain by trusting
it. Gate 4 avoids vertex counts, enclosed volume and the density at each vertex, all of which
mislead for surface nets: a surface-nets vertex is the mean of a cell's edge crossings, near the
level set but not on it.
