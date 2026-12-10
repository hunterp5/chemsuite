# This file is part of chemsuite.
# Copyright (C) 2026 Hunter Picard
#
# chemsuite is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# chemsuite is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with chemsuite.  If not, see <https://www.gnu.org/licenses/>.
"""Density maps V0: the measurements behind the proposed gates (docs/DENSITY_PLAN.md).

Everything lives under ``samples/density/`` (local data, never committed or shipped: PDB and
EMDB data are CC0, but the app fetches maps on request, so none is kept in the tree):

- ``maps/`` the real maps, from PDBe and EMDB;
- ``synthetic/`` maps this script writes with its own CCP4 writer, where the right answer is
  analytic: a Gaussian at a known Cartesian point in a skewed cell, the same map with its axes
  permuted, and the files the app must refuse;
- ``out/v0.json`` what ``measure`` found.

Steps, each skipping work already done::

    python scripts/review/density_bench.py fetch
    python scripts/review/density_bench.py synth
    python scripts/review/density_bench.py measure
    python scripts/review/density_bench.py score   # tables to paste into the review

**gemmi is the engine** (DENSITY_PLAN decision 6), so it cannot be its own comparator. The
comparators here are a header parser and a writer written from the MRC2014 specification
(Cheng et al. 2015, *J Struct Biol* 192:146), independent of gemmi, and analytic maps whose
value at every point is known. mrcfile and scikit-image were considered and are not needed.

``measure`` imports ``look.surface._surface_nets``, a private name, to time contouring before
V1 promotes it; that is acceptable in a review script and nowhere in ``chemsuite/``.
"""

from __future__ import annotations

import argparse
import gzip
import json
import math
import struct
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
SAMPLES = ROOT / "samples" / "density"
MAPS = SAMPLES / "maps"
SYNTHETIC = SAMPLES / "synthetic"
OUT = SAMPLES / "out"

PDBE = "https://www.ebi.ac.uk/pdbe/entry-files/{id}.ccp4"
PDBE_DIFF = "https://www.ebi.ac.uk/pdbe/entry-files/{id}_diff.ccp4"
EMDB = "https://files.wwpdb.org/pub/emdb/structures/EMD-{n}/map/emd_{n}.map.gz"

#: the real maps: name -> URL
REAL = {
    "1o08": PDBE.format(id="1o08"),
    "1o08_diff": PDBE_DIFF.format(id="1o08"),
    "3eiy": PDBE.format(id="3eiy"),
    "6lu7": PDBE.format(id="6lu7"),
    "emd_3488": EMDB.format(n=3488),
}
#: entries with no map (no structure factors deposited): PDBe answers 404 with an HTML body
NO_MAP = {"4hhb": PDBE.format(id="4hhb"), "1hvr": PDBE.format(id="1hvr")}
#: what a proxy or captive portal might hand back under a 200: the magic check must catch it
HTML = b"<!DOCTYPE html><html><head><title>Sign in</title></head><body>Wi-Fi</body></html>\n"

HEADER = 1024
MAGIC = b"MAP "
#: each MRC2014 data mode the bench writes: its numpy type, and the integer range it is scaled
#: into (None for the float modes). 0 int8, 1 int16, 2 float32, 6 uint16, 12 float16.
MODES = {
    0: ("<i1", (-127, 127)),
    1: ("<i2", (-32767, 32767)),
    2: ("<f4", None),
    6: ("<u2", (0, 65535)),
    12: ("<f2", None),
}
MODE_BYTES = {mode: np.dtype(kind).itemsize for mode, (kind, _span) in MODES.items()}
#: the proposed size cap: what the map takes in memory once gemmi has read it, as float32,
#: on the larger of the stored grid (N) and the cell's grid (M), which setup() expands to
CAP = 1 << 30
FLOAT32 = 4

#: the synthetic cell: monoclinic like 6lu7, and a triclinic one that skews every axis
MONOCLINIC = (40.0, 36.0, 32.0, 90.0, 114.6, 90.0)
TRICLINIC = (38.0, 34.0, 30.0, 80.0, 105.0, 95.0)
GRID = (56, 52, 46)  # even, so frac 0.5 falls on a node
SIGMA_A = 1.6  # Å, the Gaussian's width
NEAR = 6.0  # Å, the radius the node test covers

LEVEL_SIGMA = 1.5
CARVE = 10.0  # Å, the half-width of gate 5's box
RUNS = 7


# --- an independent CCP4/MRC header reader and writer (MRC2014) -------------------------------


def _raw(path: Path, n: int | None = None) -> bytes:
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as f:
        return f.read() if n is None else f.read(n)


def header(path: Path) -> dict:
    """The header fields, read with struct from the file's own byte order. ``ok`` is False,
    with a ``reason``, when the file is not a map."""
    head = _raw(path, HEADER)
    if len(head) < HEADER:
        return {"ok": False, "reason": f"only {len(head)} bytes, shorter than a header"}
    if head[208:212] != MAGIC:
        return {"ok": False, "reason": f"no 'MAP ' at byte 208 (found {head[208:212]!r})"}
    order = ">" if head[212:214] == b"\x11\x11" else "<"
    i = struct.unpack(order + "10i", head[:40])
    cell = struct.unpack(order + "6f", head[40:64])
    mapc = struct.unpack(order + "3i", head[64:76])
    dmin, dmax, dmean = struct.unpack(order + "3f", head[76:88])
    ispg, nsymbt = struct.unpack(order + "2i", head[88:96])
    origin = struct.unpack(order + "3f", head[196:208])
    (rms,) = struct.unpack(order + "f", head[216:220])
    n = i[0:3]
    mode = i[3]
    out = {
        "ok": True,
        "order": "big" if order == ">" else "little",
        "n": list(n),
        "mode": mode,
        "start": list(i[4:7]),
        "m": list(i[7:10]),
        "cell": [round(c, 4) for c in cell],
        "axes": list(mapc),
        "dmin": dmin,
        "dmax": dmax,
        "dmean": dmean,
        "ispg": ispg,
        "nsymbt": nsymbt,
        "origin": list(origin),
        "rms": rms,
        "whole_cell": list(n) == list(i[7:10]) and list(i[4:7]) == [0, 0, 0],
    }
    if mode not in MODE_BYTES:
        out["declared_bytes"] = None
    else:
        out["declared_bytes"] = HEADER + nsymbt + int(np.prod(n, dtype=np.int64)) * MODE_BYTES[mode]
    return out


def write_ccp4(
    path: Path,
    grid: np.ndarray,
    cell: tuple[float, ...],
    axes: tuple[int, int, int] = (1, 2, 3),
    mode: int = 2,
    lie: tuple[int, int, int] | None = None,
    keep: float = 1.0,
    cell_lie: tuple[int, int, int] | None = None,
) -> None:
    """Write *grid* (indexed by the cell's x, y, z) as a CCP4 map whose columns, rows and
    sections run along *axes*. *lie* writes those counts into the header instead of the real
    ones; *keep* writes only that share of the data (a truncated file); *cell_lie* claims the
    cell is sampled on that grid (M), which ``setup()`` would expand the map to."""
    mapc, mapr, maps = axes
    data = np.transpose(grid, (maps - 1, mapr - 1, mapc - 1))  # (sections, rows, columns)
    ns, nr, nc = data.shape
    if mode not in MODES:
        raise ValueError(f"the bench writes modes {sorted(MODES)}, not {mode}")
    kind, span = MODES[mode]
    if span is None:
        payload = np.ascontiguousarray(data, dtype=kind)
    else:
        low, high = span
        unit = (data - data.min()) / max(float(np.ptp(data)), 1e-12)
        payload = np.ascontiguousarray((low + unit * (high - low)).round(), dtype=kind)
    counts = lie or (nc, nr, ns)
    head = bytearray(HEADER)
    struct.pack_into("<10i", head, 0, *counts, mode, 0, 0, 0, *(cell_lie or grid.shape))
    struct.pack_into("<6f", head, 40, *cell)
    struct.pack_into("<3i", head, 64, mapc, mapr, maps)
    struct.pack_into("<3f", head, 76, float(data.min()), float(data.max()), float(data.mean()))
    struct.pack_into("<2i", head, 88, 1, 0)  # P1, no symmetry records
    struct.pack_into("<3f", head, 196, 0.0, 0.0, 0.0)
    head[208:212] = MAGIC
    head[212:216] = b"\x44\x41\x00\x00"  # little-endian
    struct.pack_into("<f", head, 216, float(data.std()))
    body = payload.tobytes()
    path.write_bytes(bytes(head) + body[: int(len(body) * keep)])


def orthogonalization(cell: tuple[float, ...] | list[float]) -> np.ndarray:
    """Fractional -> Cartesian (Å), the PDB convention (a along x, b in the xy plane), written
    out here rather than taken from gemmi so that it can check gemmi."""
    a, b, c, alpha, beta, gamma = cell
    ca, cb, cg = (math.cos(math.radians(x)) for x in (alpha, beta, gamma))
    sg = math.sin(math.radians(gamma))
    volume = a * b * c * math.sqrt(1 - ca * ca - cb * cb - cg * cg + 2 * ca * cb * cg)
    return np.array(
        [
            [a, b * cg, c * cb],
            [0.0, b * sg, c * (ca - cb * cg) / sg],
            [0.0, 0.0, volume / (a * b * sg)],
        ]
    )


def gaussian(cell, shape=GRID) -> tuple[np.ndarray, np.ndarray]:
    """A Gaussian of width SIGMA_A centered at fractional (0.5, 0.5, 0.5), sampled on the cell's
    grid (indexed x, y, z), and its center in Å."""
    m = orthogonalization(cell)
    axes = [np.arange(k) / k for k in shape]
    frac = np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1)
    delta = frac - 0.5
    delta -= np.round(delta)  # the nearest image, though the cell is far larger than the peak
    r2 = np.sum((delta @ m.T) ** 2, axis=-1)
    return np.exp(-r2 / (2 * SIGMA_A**2)).astype(np.float32), m @ np.full(3, 0.5)


# --- steps ------------------------------------------------------------------------------------


def fetch(_args) -> None:
    from chemsuite.core.download import DownloadError, fetch_bytes

    MAPS.mkdir(parents=True, exist_ok=True)
    for name, url in REAL.items():
        target = MAPS / (name + (".map.gz" if url.endswith(".gz") else ".ccp4"))
        if target.is_file():
            print(f"have  {target.name}")
            continue
        try:
            data = fetch_bytes(url, purpose="density bench")
        except DownloadError as err:
            print(f"FAIL  {name}: {err}")
            continue
        target.write_bytes(data)
        print(f"got   {target.name}  {len(data) / 1e6:.1f} MB")
    for name, url in NO_MAP.items():
        try:
            fetch_bytes(url, purpose="density bench")
        except DownloadError as err:
            print(f"none  {name}: {err}")
        else:
            print(f"UNEXPECTED  {name}: PDBe served a file for an entry thought to have no map")


#: the synthetic files: name -> (cell, axes, mode, lie, keep)
SYNTHS = {
    "gauss_mono": (MONOCLINIC, (1, 2, 3), 2, None, 1.0),
    "gauss_mono_permuted": (MONOCLINIC, (3, 1, 2), 2, None, 1.0),
    "gauss_tri_permuted": (TRICLINIC, (2, 3, 1), 2, None, 1.0),
    # odd permutations, which reverse handedness if a reader gets them wrong
    "gauss_mono_odd": (MONOCLINIC, (1, 3, 2), 2, None, 1.0),
    "gauss_tri_odd": (TRICLINIC, (3, 2, 1), 2, None, 1.0),
    **{f"mode{m}": (TRICLINIC, (2, 3, 1), m, None, 1.0) for m in MODES if m != 2},
    "truncated": (MONOCLINIC, (1, 2, 3), 2, None, 0.5),
    "size_lie": (MONOCLINIC, (1, 2, 3), 2, (4000, 4000, 4000), 1.0),
}


def synth(_args) -> None:
    SYNTHETIC.mkdir(parents=True, exist_ok=True)
    for name, (cell, axes, mode, lie, keep) in SYNTHS.items():
        target = SYNTHETIC / f"{name}.ccp4"
        grid, _center = gaussian(cell)
        write_ccp4(target, grid, cell, axes, mode, lie, keep)
        print(f"wrote {target.name}  axes {axes}  mode {mode}")
    (SYNTHETIC / "html.ccp4").write_bytes(HTML * 20)  # past a header's length
    print("wrote html.ccp4  (a web page with a map's name)")
    # an honest stored grid in a cell claimed to be sampled 4000 ways each way: the file and its
    # declared size agree, so only a cap on the expanded grid stops it
    grid, _center = gaussian(MONOCLINIC)
    write_ccp4(SYNTHETIC / "cell_lie.ccp4", grid, MONOCLINIC, cell_lie=(4000, 4000, 4000))
    print("wrote cell_lie.ccp4  (a small map in a cell claimed to be sampled 4000³)")


def _gemmi_attempt(path: Path) -> dict:
    """What gemmi does with *path*, in a child process (a lying header must not take this one
    down with it): its result, or how it failed, and how long it took."""
    code = (
        "import sys, gemmi, numpy as np\n"
        "m = gemmi.read_ccp4_map(sys.argv[1])\n"
        "m.setup(float('nan'))\n"
        "a = np.array(m.grid, copy=False)\n"
        "print('READ', a.shape, a.dtype)\n"
    )
    began = time.perf_counter()
    try:
        done = subprocess.run(
            [sys.executable, "-I", "-c", code, str(path)],
            capture_output=True,
            text=True,
            timeout=120,
        )
    except subprocess.TimeoutExpired:
        return {"outcome": "timed out after 120 s", "seconds": 120.0}
    seconds = round(time.perf_counter() - began, 2)
    if done.returncode == 0:
        return {"outcome": done.stdout.strip(), "seconds": seconds}
    last = (done.stderr.strip().splitlines() or ["(no message)"])[-1]
    return {"outcome": f"exit {done.returncode}: {last}", "seconds": seconds}


def _precheck(path: Path) -> str:
    """What V1's own pre-check (header only, before gemmi) would say about *path*."""
    h = header(path)
    if not h["ok"]:
        return f"refuse: {h['reason']}"
    if h["mode"] not in MODES:
        return f"refuse: mode {h['mode']} is not an MRC2014 density mode"
    if h["ispg"] == 0 or h["ispg"] > 400:
        return f"refuse: ISPG {h['ispg']} is an image or volume stack, not one map"
    in_memory = max(math.prod(h["n"]), math.prod(h["m"])) * FLOAT32
    if in_memory > CAP:
        return f"refuse: would take {in_memory / 2**30:,.0f} GiB in memory, past the cap"
    size = path.stat().st_size if path.suffix != ".gz" else len(_raw(path))
    if h["declared_bytes"] != size:
        return f"refuse: header declares {h['declared_bytes']:,} bytes, file has {size:,}"
    return "accept"


def _contour_times(array: np.ndarray, step: np.ndarray, level: float) -> dict:
    """Median seconds to contour the whole map, and a box CARVE Å each way around its middle
    (wrapping, as an X-ray cell does)."""
    from chemsuite.macromolecule.look.surface import _surface_nets

    half = np.ceil(CARVE / step).astype(int)
    middle = np.array(array.shape) // 2
    index = [np.arange(c - h, c + h + 1) for c, h in zip(middle, half, strict=True)]
    box = np.take(np.take(np.take(array, index[0], 0, mode="wrap"), index[1], 1, mode="wrap"),
                  index[2], 2, mode="wrap")  # fmt: skip

    def median(grid: np.ndarray) -> tuple[float, int]:
        times, vertices = [], 0
        for _ in range(RUNS):
            began = time.perf_counter()
            v, _q = _surface_nets(grid, level)
            times.append(time.perf_counter() - began)
            vertices = len(v)
        return float(np.median(times)), vertices

    whole_s, whole_v = median(array)
    box_s, box_v = median(box)
    return {
        "box_shape": list(box.shape),
        "box_ms": round(box_s * 1e3, 2),
        "box_vertices": box_v,
        "whole_ms": round(whole_s * 1e3, 1),
        "whole_vertices": whole_v,
    }


def _real(path: Path) -> dict:
    import gemmi

    h = header(path)
    row = {"file": path.name, "header": h, "precheck": _precheck(path)}
    if not h["ok"] or h["mode"] != 2:
        row["gemmi"] = _gemmi_attempt(path)
        return row
    began = time.perf_counter()
    m = gemmi.read_ccp4_map(str(path))
    raw = np.array(m.grid, copy=False)
    sigma_raw = float(raw.std())
    m.setup(float("nan"))
    read_s = time.perf_counter() - began
    a = np.array(m.grid, copy=False)
    uc = m.grid.unit_cell
    cell = [uc.a, uc.b, uc.c, uc.alpha, uc.beta, uc.gamma]
    expanded = int(np.isnan(a).sum())
    sigma = float(np.nanstd(a))
    row["gemmi"] = {
        "read_ms": round(read_s * 1e3, 2),
        "grid": [m.grid.nu, m.grid.nv, m.grid.nw],
        "spacegroup": m.grid.spacegroup.hm if m.grid.spacegroup else None,
        "cell_agrees": bool(np.allclose(cell, h["cell"], atol=1e-3)),
        "grid_is_m": [m.grid.nu, m.grid.nv, m.grid.nw] == h["m"],
        "owns_data": bool(a.flags.owndata),
        "mbytes": round(a.nbytes / 1e6, 2),
        "nan_after_setup": expanded,
        "sigma_raw": sigma_raw,
        "sigma_after_setup": sigma,
        "header_rms": h["rms"],
        "rms_vs_sigma_rel": abs(h["rms"] - sigma_raw) / sigma_raw if sigma_raw else None,
    }
    if not expanded:
        step = np.array(cell[:3]) / np.array(a.shape)
        row["contour"] = _contour_times(a, step, LEVEL_SIGMA * sigma_raw)
    return row


def _synthetic(name: str, path: Path) -> dict:
    """The node test (gate 3): at every grid node within NEAR Å of the peak, gemmi's value and
    its interpolation at our own Cartesian position for that node agree with the analytic
    Gaussian. And a negative control: the same test on the same file, read naively as if its
    axes were 1, 2, 3, must fail by a wide margin, or the test proves nothing."""
    import gemmi

    cell, axes, _mode, _lie, _keep = SYNTHS[name]
    truth, center = gaussian(cell)
    m = gemmi.read_ccp4_map(str(path))
    m.setup(float("nan"))
    a = np.array(m.grid, copy=False)
    ortho = orthogonalization(cell)
    shape = np.array(a.shape)
    nodes = np.argwhere(np.ones(a.shape, bool))
    cart = (nodes / shape) @ ortho.T
    near = np.linalg.norm(cart - center, axis=1) < NEAR
    nodes, cart = nodes[near], cart[near]
    stored = a[tuple(nodes.T)]
    expected = truth[tuple(nodes.T)]
    interpolated = np.array([m.grid.interpolate_value(gemmi.Position(*p)) for p in cart])

    rng = np.random.default_rng(0)
    off = center + rng.uniform(-1, 1, (10_000, 3)) * NEAR / math.sqrt(3)
    analytic = np.exp(-np.sum((off - center) ** 2, axis=1) / (2 * SIGMA_A**2))
    sampled = np.array([m.grid.interpolate_value(gemmi.Position(*p)) for p in off])

    # the negative control: the file's data taken as if columns, rows, sections were x, y, z,
    # each node placed in the cell on that naive grid and checked against the analytic value
    h = header(path)
    raw = np.frombuffer(_raw(path)[HEADER + h["nsymbt"] :], "<f4").reshape(h["n"][::-1])
    naive = np.transpose(raw, (2, 1, 0))
    naive_nodes = np.argwhere(np.ones(naive.shape, bool))
    naive_frac = naive_nodes / np.array(naive.shape)
    delta = naive_frac - 0.5
    delta -= np.round(delta)
    naive_cart = delta @ ortho.T
    close = np.linalg.norm(naive_cart, axis=1) < NEAR
    naive_truth = np.exp(-np.sum(naive_cart[close] ** 2, axis=1) / (2 * SIGMA_A**2))
    naive_error = float(np.abs(naive[tuple(naive_nodes[close].T)] - naive_truth).max())
    peak = np.unravel_index(int(np.nanargmax(a)), a.shape)
    return {
        "file": path.name,
        "axes": list(axes),
        "cell": list(cell),
        "nodes_tested": int(len(nodes)),
        "stored_vs_analytic_max": float(np.abs(stored - expected).max()),
        "interpolated_at_nodes_max": float(np.abs(interpolated - expected).max()),
        "off_node_interpolation_max": float(np.abs(sampled - analytic).max()),
        "off_node_interpolation_mean": float(np.abs(sampled - analytic).mean()),
        "peak_offset_A": float(np.linalg.norm((np.array(peak) / shape) @ ortho.T - center)),
        "naive_read_error_max": naive_error,
    }


def _mode(name: str, path: Path) -> dict:
    """Whether gemmi reads a map stored in another MRC2014 mode, and reads it right: its values
    against the analytic Gaussian, after the straight-line rescale the integer modes need. The
    files are triclinic with permuted axes, so a misplaced value shows up here as well."""
    import gemmi

    cell, _axes, mode, _lie, _keep = SYNTHS[name]
    truth, _center = gaussian(cell)
    row = {"file": path.name, "mode": mode, "precheck": _precheck(path)}
    try:
        m = gemmi.read_ccp4_map(str(path))
        m.setup(float("nan"))
    except (RuntimeError, ValueError) as err:
        row["gemmi"] = f"refused: {err}"
        return row
    stored = np.array(m.grid, copy=False)
    if stored.shape != truth.shape:
        row["gemmi"] = f"read, but shaped {stored.shape}"
        return row
    x = truth.astype(np.float64).ravel()
    y = stored.astype(np.float64).ravel()
    slope, intercept = np.polyfit(x, y, 1)
    row["gemmi"] = "read"
    row["dtype"] = str(stored.dtype)
    row["correlation"] = float(np.corrcoef(x, y)[0, 1])
    row["max_residual"] = float(np.abs((y - intercept) / slope - x).max())  # of a peak of 1
    return row


def measure(_args) -> None:
    import gemmi

    OUT.mkdir(parents=True, exist_ok=True)
    result = {"gemmi": gemmi.__version__, "numpy": np.__version__, "real": [], "synthetic": [],
              "modes": [], "refusals": []}  # fmt: skip
    for path in sorted(MAPS.glob("*")):
        if path.suffix == ".part" or path.stem in NO_MAP:
            continue
        print(f"real       {path.name}")
        result["real"].append(_real(path))
    synthetic = ("gauss_mono", "gauss_mono_permuted", "gauss_tri_permuted", "gauss_mono_odd",
                 "gauss_tri_odd")  # fmt: skip
    for name in synthetic:
        path = SYNTHETIC / f"{name}.ccp4"
        print(f"synthetic  {path.name}")
        result["synthetic"].append(_synthetic(name, path))
    for mode in sorted(m for m in MODES if m != 2):
        path = SYNTHETIC / f"mode{mode}.ccp4"
        print(f"mode       {path.name}")
        result["modes"].append(_mode(f"mode{mode}", path))
    refusals = [SYNTHETIC / f"{n}.ccp4" for n in ("truncated", "size_lie", "cell_lie", "html")]
    for path in refusals:
        print(f"refusal    {path.name}")
        result["refusals"].append(
            {"file": path.name, "precheck": _precheck(path), "gemmi": _gemmi_attempt(path)}
        )
    target = OUT / "v0.json"
    target.write_text(json.dumps(result, indent=2), encoding="utf-8")
    print(f"wrote {target}")


def score(_args) -> None:
    data = json.loads((OUT / "v0.json").read_text(encoding="utf-8"))
    print(f"gemmi {data['gemmi']}, numpy {data['numpy']}\n")
    print("| Map | N | M | whole cell | axes | angles | mode | header RMS | σ | RMS vs σ | "
          "read ms | MB | NaN after setup |")  # fmt: skip
    print("|---|---|---|---|---|---|---|---|---|---|---|---|---|")
    for row in data["real"]:
        h, g = row["header"], row["gemmi"]
        if not h["ok"]:
            print(f"| `{row['file']}` | — not a map: {h['reason']} |")
            continue
        if "read_ms" not in g:
            print(f"| `{row['file']}` | {h['n']} | mode {h['mode']}: {g['outcome']} |")
            continue
        rel = g["rms_vs_sigma_rel"]
        print(
            f"| `{row['file']}` | {h['n']} | {h['m']} | {h['whole_cell']} | {h['axes']} | "
            f"{h['cell'][3:]} | {h['mode']} | {h['rms']:.4f} | {g['sigma_raw']:.4f} | "
            f"{rel:.1e} | {g['read_ms']} | {g['mbytes']} | {g['nan_after_setup']:,} |"
        )
    print("\n| Map | cell agrees | grid = M | zero-copy | box shape | box ms | box vertices | "
          "whole ms | whole vertices |")  # fmt: skip
    print("|---|---|---|---|---|---|---|---|---|")
    for row in data["real"]:
        g, c = row["gemmi"], row.get("contour")
        if "read_ms" not in g:
            continue
        cells = (f"{c['box_shape']} | {c['box_ms']} | {c['box_vertices']:,} | {c['whole_ms']} | "
                 f"{c['whole_vertices']:,}") if c else "— | — | — | — | —"  # fmt: skip
        print(f"| `{row['file']}` | {g['cell_agrees']} | {g['grid_is_m']} | "
              f"{not g['owns_data']} | {cells} |")  # fmt: skip
    print("\n| Synthetic | axes | cell angles | nodes | stored vs analytic | interp. at nodes | "
          "off-node max | off-node mean | peak offset Å | naive read max |")  # fmt: skip
    print("|---|---|---|---|---|---|---|---|---|---|")
    for s in data["synthetic"]:
        naive = f"{s['naive_read_error_max']:.3f}"
        print(
            f"| `{s['file']}` | {s['axes']} | {s['cell'][3:]} | {s['nodes_tested']:,} | "
            f"{s['stored_vs_analytic_max']:.1e} | {s['interpolated_at_nodes_max']:.1e} | "
            f"{s['off_node_interpolation_max']:.1e} | {s['off_node_interpolation_mean']:.1e} | "
            f"{s['peak_offset_A']:.3f} | {naive} |"
        )
    print("\n| Mode | file | gemmi | as | correlation with analytic | max residual (peak = 1) |")
    print("|---|---|---|---|---|---|")
    for r in data["modes"]:
        if r["gemmi"] != "read":
            print(f"| {r['mode']} | `{r['file']}` | {r['gemmi']} | — | — | — |")
            continue
        print(f"| {r['mode']} | `{r['file']}` | read | {r['dtype']} | "
              f"{r['correlation']:.8f} | {r['max_residual']:.1e} |")  # fmt: skip
    print("\n| File | V1 pre-check | gemmi on its own | seconds |")
    print("|---|---|---|---|")
    for r in data["refusals"]:
        print(f"| `{r['file']}` | {r['precheck']} | {r['gemmi']['outcome']} | "
              f"{r['gemmi']['seconds']} |")  # fmt: skip


def main() -> None:
    sys.stdout.reconfigure(encoding="utf-8")  # σ and Å on a Windows console
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    steps = {"fetch": fetch, "synth": synth, "measure": measure, "score": score}
    parser.add_argument("step", choices=steps)
    args = parser.parse_args()
    steps[args.step](args)


if __name__ == "__main__":
    main()
