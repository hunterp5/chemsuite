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
"""How true chemsuite's molecular surfaces are, and what they cost (docs/SURFACE_DETAIL_PLAN.md).

    python scripts/review/surface_bench.py check    # the exact reference against known answers
    python scripts/review/surface_bench.py shapes   # one, two and three atoms
    python scripts/review/surface_bench.py pockets  # pockets of 1ATP and of samples/*.cif
    python scripts/review/surface_bench.py proteins

The reference is exact, not a finer grid. A point is on the solvent-excluded surface (SES) when
it is inside the solvent-accessible one (SAS) and the probe's radius from it. The nearest point
of the SAS is on one of the atoms' grown spheres, on the circle where two of them meet, or at a
corner where three do, and it is inside no other sphere: each is tried (after Quan & Stamm,
"Mathematical analysis and calculation of molecular surfaces", J. Comput. Phys. 2016).

Scored, in Å: how far the mesh's vertices are from the true surface (RMS, 99th percentile,
worst); the detail missed, which is how far points of the true surface are from the mesh; and
the angle between the mesh's normals and the true ones (95th percentile). Each build is timed
in a process of its own, whose peak memory over what it held before is reported.
"""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
import time
from pathlib import Path

import numba
import numpy as np
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT), str(Path(__file__).resolve().parent)]

from chemsuite.apps.viewer.look import skin, surface  # noqa: E402
from chemsuite.apps.viewer.look.mesh import Mesh  # noqa: E402
from chemsuite.apps.viewer.structure import io  # noqa: E402
from chemsuite.apps.viewer.structure.model import AMINO, NUCLEIC, Structure  # noqa: E402
from chemsuite.chem.molview.elements import vdw_radii  # noqa: E402

PROBE = surface.PROBE
ATP = ROOT / "tests" / "data" / "protein" / "1atp.cif.gz"
SAMPLES = ROOT / "samples"
#: file, and the ligand whose pocket it is (the first copy)
POCKETS = [(ATP, "ATP"), (SAMPLES / "4agc.cif", "AXI"), (SAMPLES / "5GNK.cif", "80U"),
           (SAMPLES / "3QRI.cif", "919"), (SAMPLES / "5C03.cif", "AGS")]  # fmt: skip
PROTEINS = [ATP, SAMPLES / "8se3.cif"]
#: the settings there are, then finer grids by the same method, without its limit on voxels
TODAY = ("coarse", "normal", "fine")
FINER = (0.25, 0.15)
#: a sphere may touch a point of the surface: how far inside counts as buried
EPS = 1e-7
#: at most this many points are scored, evenly taken: all of a pocket's, some of a protein's
SCORED = 60_000


# -- the exact reference --------------------------------------------------------------------------
@numba.njit(cache=True)
def _buried(q, centres, radii, near):
    for a in near:
        dx, dy, dz = q[0] - centres[a, 0], q[1] - centres[a, 1], q[2] - centres[a, 2]
        r = radii[a] - EPS
        if dx * dx + dy * dy + dz * dz < r * r:
            return True
    return False


@numba.njit(cache=True)
def _corners(centres, radii, starts, neighbors):
    """Where three spheres meet, in no other: (k, 3)."""
    out = []
    for i in range(len(centres)):
        near = neighbors[starts[i] : starts[i + 1]]
        for j in near:
            if j <= i:
                continue
            ex = centres[j] - centres[i]
            d = np.sqrt((ex * ex).sum())
            if d >= radii[i] + radii[j] or d < 1e-6:
                continue
            ex = ex / d
            for k in near:
                if k <= j:
                    continue
                w = centres[k] - centres[i]
                m = (ex * w).sum()
                ey = w - m * ex
                n = np.sqrt((ey * ey).sum())
                if n < 1e-9:
                    continue
                ey = ey / n
                x = (radii[i] ** 2 - radii[j] ** 2 + d * d) / (2 * d)
                y = (radii[i] ** 2 - radii[k] ** 2 + m * m + n * n - 2 * m * x) / (2 * n)
                h = radii[i] ** 2 - x * x - y * y
                if h < 0:
                    continue
                ez = np.cross(ex, ey)
                for sign in (-1.0, 1.0):
                    q = centres[i] + x * ex + y * ey + sign * np.sqrt(h) * ez
                    if not _buried(q, centres, radii, near):
                        out.append((q[0], q[1], q[2]))
    return out


@numba.njit(cache=True, parallel=True)
def _nearest(points, best, foot, centres, radii, starts, neighbors):
    """Improves *best*, each point's distance to the surface so far, and its *foot* there, by
    the spheres and the circles of its neighbors."""
    for p in numba.prange(len(points)):
        x = points[p]
        near = neighbors[starts[p] : starts[p + 1]]
        for i in near:
            v = x - centres[i]
            d = np.sqrt((v * v).sum())
            if d > 1e-9 and abs(radii[i] - d) < best[p]:
                q = centres[i] + v * (radii[i] / d)
                if not _buried(q, centres, radii, near):
                    best[p], foot[p] = abs(radii[i] - d), q
        for i in near:
            for j in near:
                if j <= i:
                    continue
                axis = centres[j] - centres[i]
                d = np.sqrt((axis * axis).sum())
                if d >= radii[i] + radii[j] or d <= abs(radii[i] - radii[j]) or d < 1e-6:
                    continue
                axis = axis / d
                t = (radii[i] ** 2 - radii[j] ** 2 + d * d) / (2 * d)
                ring = np.sqrt(max(radii[i] ** 2 - t * t, 0.0))
                middle = centres[i] + t * axis
                v = x - middle
                along = (v * axis).sum()
                if abs(along) >= best[p]:
                    continue
                side = v - along * axis
                off = np.sqrt((side * side).sum())
                if off < 1e-9:  # on the axis every point of the circle is as near: try four
                    helper = np.zeros(3)
                    helper[1 if abs(axis[0]) > 0.9 else 0] = 1.0
                    one = np.cross(axis, helper)
                    one = one / np.sqrt((one * one).sum())
                    two = np.cross(axis, one)
                    tries = ((one, 1.0), (one, -1.0), (two, 1.0), (two, -1.0))
                else:
                    side = side / off
                    tries = ((side, 1.0), (side, 1.0), (side, 1.0), (side, 1.0))
                far = np.sqrt(along * along + (ring - off) ** 2)
                if far >= best[p]:
                    continue
                for way, sign in tries:
                    q = middle + sign * ring * way
                    if not _buried(q, centres, radii, near):
                        best[p], foot[p] = far, q
                        break


def _lists(tree: cKDTree, points: np.ndarray, reach: float) -> tuple[np.ndarray, np.ndarray]:
    found = tree.query_ball_point(points, reach, workers=-1)
    starts = np.concatenate([[0], np.cumsum([len(f) for f in found])]).astype(np.int64)
    flat = np.concatenate([np.asarray(f, np.int64) for f in found]) if starts[-1] else starts[:0]
    return starts, flat


class Exact:
    """The union of spheres *centres*, *radii*: how far points are from its boundary."""

    def __init__(self, centres: np.ndarray, radii: np.ndarray) -> None:
        self.centres, self.radii = centres.astype(np.float64), radii.astype(np.float64)
        self.tree, self.most = cKDTree(self.centres), float(radii.max())
        lists = _lists(self.tree, self.centres, 2 * self.most)
        corners = _corners(self.centres, self.radii, *lists)
        self.corners = cKDTree(np.array(corners)) if corners else None

    def distance(self, points: np.ndarray, bound: float = 3.0) -> tuple[np.ndarray, np.ndarray]:
        """The distance to the boundary, negative outside, and the nearest point of it; for
        points within *bound* of it (else infinite)."""
        points = points.astype(np.float64)
        best = np.full(len(points), bound)
        foot = np.full(points.shape, np.nan)
        if self.corners is not None:
            far, which = self.corners.query(points, distance_upper_bound=bound, workers=-1)
            hit = np.isfinite(far)
            best[hit], foot[hit] = far[hit], self.corners.data[which[hit]]
        # a foot within *bound* of the point can be buried only by spheres this near
        starts, near = _lists(self.tree, points, self.most + bound)
        _nearest(points, best, foot, self.centres, self.radii, starts, near)
        best[np.isnan(foot[:, 0])] = np.inf
        rows = np.repeat(np.arange(len(points)), np.diff(starts))
        apart = np.linalg.norm(points[rows] - self.centres[near], axis=1) - self.radii[near]
        inside = np.zeros(len(points), bool)
        inside[rows[apart < 0]] = True
        return np.where(inside, best, -best), foot


class Truth:
    """The true surface of *kind* over some atoms."""

    def __init__(self, centres: np.ndarray, vdw: np.ndarray, kind: str = surface.SES) -> None:
        self.kind = kind
        self.exact = Exact(centres, vdw + (0.0 if kind == surface.VDW else PROBE))
        self.depth = PROBE if kind == surface.SES else 0.0

    def error(self, points: np.ndarray) -> np.ndarray:
        """How far outside the true surface each point is (inside: negative)."""
        return self.depth - self.exact.distance(points)[0]

    def outward(self, points: np.ndarray) -> np.ndarray:
        """The true surface's normals at (SES) points on it."""
        way = self.exact.distance(points)[1] - points
        return way / np.maximum(np.linalg.norm(way, axis=1, keepdims=True), 1e-12)

    def on_it(self, points: np.ndarray) -> np.ndarray:
        """Points of the true SES near *points*: those that can be moved straight onto it."""
        _, foot = self.exact.distance(points)
        moved = foot - self.depth * self.outward(points)
        moved = moved[np.isfinite(moved).all(axis=1)]
        return moved[np.abs(self.error(moved)) < 1e-6]


# -- the scores -----------------------------------------------------------------------------------
def to_triangles(points: np.ndarray, mesh: Mesh, tries: int = 16) -> np.ndarray:
    """Each point's distance to the mesh: to the nearest of the *tries* triangles whose centers
    are nearest."""
    corners = mesh.positions.astype(np.float64)[mesh.triangles.astype(np.int64)]
    tries = min(tries, len(corners))
    _, which = cKDTree(corners.mean(axis=1)).query(points, k=tries, workers=-1)
    out = np.full(len(points), np.inf)
    for k in range(tries):
        out = np.minimum(out, _to_triangle(points, corners[which[:, k]]))
    return out


def _to_triangle(p: np.ndarray, corners: np.ndarray) -> np.ndarray:
    a, b, c = corners[:, 0], corners[:, 1], corners[:, 2]
    n = np.cross(b - a, c - a)
    n /= np.maximum(np.linalg.norm(n, axis=1, keepdims=True), 1e-15)
    inside = np.ones(len(p), bool)
    out = np.full(len(p), np.inf)
    for u, v in ((a, b), (b, c), (c, a)):
        edge = v - u
        inside &= np.einsum("ij,ij->i", np.cross(edge, p - u), n) >= 0
        t = np.einsum("ij,ij->i", p - u, edge) / np.maximum((edge**2).sum(axis=1), 1e-15)
        away = np.linalg.norm(p - u - np.clip(t, 0, 1)[:, None] * edge, axis=1)
        out = np.minimum(out, away)
    plane = np.abs(np.einsum("ij,ij->i", p - a, n))
    return np.where(inside, plane, out)


def area(mesh: Mesh) -> float:
    a, b, c = mesh.positions.astype(np.float64)[mesh.triangles.astype(np.int64)].swapaxes(0, 1)
    return float(np.linalg.norm(np.cross(b - a, c - a), axis=1).sum() / 2)


def score(mesh: Mesh, truth: Truth, reference: np.ndarray | None) -> str:
    some = slice(None, None, len(mesh) // SCORED + 1)
    positions, normals = mesh.positions[some], mesh.normals[some]
    off = np.abs(truth.error(positions))
    lost = int((~np.isfinite(off)).sum())
    off = off[np.isfinite(off)]
    said = (
        f"rms {np.sqrt((off**2).mean()):.3f}  p99 {np.percentile(off, 99):.3f}  max {off.max():.3f}"
    )
    if truth.kind == surface.SES:
        cosine = np.einsum("ij,ij->i", truth.outward(positions), normals)
        angle = np.degrees(np.arccos(np.clip(cosine[np.isfinite(cosine)], -1, 1)))
        said += f"  normals {np.percentile(angle, 95):4.1f}°"
    if reference is not None:
        missed = to_triangles(reference, mesh)
        said += f"  missed p99 {np.percentile(missed, 99):.3f} max {missed.max():.3f}"
    return said + (f"  ({lost} vertices far off)" if lost else "")


# -- what is measured -----------------------------------------------------------------------------
def heavy(s: Structure) -> np.ndarray:
    return np.flatnonzero(np.isin(s.atom_kind, (AMINO, NUCLEIC)) & (s.element != 1))


def site(s: Structure, ligand: str) -> np.ndarray:
    residue = np.flatnonzero(s.res_name == ligand)[0]
    return s.xyz(0)[(s.residue_of == residue) & (s.element != 1)].astype(np.float64)


def options(setting: str | float, **more) -> surface.SurfaceOptions:
    """The options of a quality there is, or of a spacing in Å (its limit on voxels lifted)."""
    if isinstance(setting, str):
        return surface.SurfaceOptions(quality=setting, **more)
    surface.QUALITIES["trial"] = setting
    surface.MAX_FIELD_VOXELS = 10**9
    return surface.SurfaceOptions(quality="trial", **more)


def child(path: str, ligand: str, setting: str, out: str) -> None:
    """Build one surface, in this process only: its mesh to *out*, its cost to stdout."""
    from memlib import counters

    s = io.read(Path(path))
    atoms, near = heavy(s), site(s, ligand) if ligand else None
    chosen = options(setting if setting in TODAY else float(setting))
    skin.build(s, atoms[:20], 0, options("coarse"))  # what is imported on first use
    before = counters()[0]
    start = time.perf_counter()
    mesh = skin.build(s, atoms, 0, chosen, near)
    seconds = time.perf_counter() - start
    print(json.dumps({"seconds": seconds, "mb": max(counters()[1] - before, 0)}))
    np.savez(out, vertices=mesh.vertices, triangles=mesh.triangles, owner=mesh.owner)


def built(path: Path, ligand: str, setting: str | float) -> tuple[Mesh, dict]:
    with tempfile.TemporaryDirectory() as folder:
        out = str(Path(folder) / "mesh.npz")
        ran = subprocess.run([sys.executable, __file__, "child", str(path), ligand, str(setting),
                              out], capture_output=True, text=True, check=True)  # fmt: skip
        with np.load(out) as saved:
            mesh = Mesh(saved["vertices"], saved["triangles"], saved["owner"])
    return mesh, json.loads(ran.stdout.splitlines()[-1])


def measure(path: Path, ligand: str, settings: tuple) -> None:
    if not path.is_file():
        print(f"{path.name}: not here")
        return
    s = io.read(path)
    atoms = heavy(s)
    centres, vdw = s.xyz(0)[atoms].astype(np.float64), vdw_radii(s.element[atoms])
    if ligand:
        close = cKDTree(site(s, ligand)).query(centres)[0] < skin.REACH + 12
        centres, vdw = centres[close], vdw[close]
    truth = Truth(centres, vdw)
    print(f"\n{path.name.split('.')[0].upper()} {ligand or 'whole'} ({len(atoms):,} atoms)")
    meshes = [(setting, *built(path, ligand, setting)) for setting in settings]
    finest = meshes[-1][0]
    last = meshes[-1][1].positions
    reference = truth.on_it(last[:: len(last) // SCORED + 1])
    if ligand:  # away from the cut's edge, where a coarser mesh ends elsewhere
        reference = reference[cKDTree(site(s, ligand)).query(reference)[0] < skin.REACH - 1]
    reference = reference[:: len(reference) // SCORED + 1]
    low, high = s.xyz(0)[atoms].min(axis=0), s.xyz(0)[atoms].max(axis=0)
    for setting, mesh, cost in meshes:
        name = str(setting)
        if setting in TODAY and not ligand:  # the grid is widened to stay under the limit
            wanted = options(setting).spacing
            reach = float(vdw.max()) + PROBE + 3 * wanted
            step = surface._grid(np.array([low, high]), reach, wanted, 8_000_000)[1]
            name = f"{setting} {step:.2f}"
        missed = None if setting == finest else reference
        print(f"  {name:12} {len(mesh):8,} v {cost['seconds']:6.2f} s {cost['mb']:5} MB  "
              f"{score(mesh, truth, missed)}", flush=True)  # fmt: skip


def lone(*xyz: tuple[float, float, float]) -> Structure:
    lines = [f"HETATM{i + 1:5d}  C{i + 1}  UNL A   1    {x:8.3f}{y:8.3f}{z:8.3f}  1.00  0.00"
             "           C" for i, (x, y, z) in enumerate(xyz)]  # fmt: skip
    return io.parse("\n".join([*lines, "END"]) + "\n", "pdb")


APART = 3.6
SHAPES = {
    "one": lone((0, 0, 0)),
    "two": lone((0, 0, 0), (APART, 0, 0)),
    "three": lone((0, 0, 0), (APART, 0, 0), (APART / 2, 3.118, 0)),
}


def shape_areas() -> dict[str, float]:
    """The SES areas known in closed form: a sphere; two spheres and the saddle between."""
    r, p = float(vdw_radii(np.array([6]))[0]), PROBE
    cosine = APART / 2 / (r + p)
    ring, turn = np.sqrt((r + p) ** 2 - (APART / 2) ** 2), np.arcsin(cosine)
    saddle = 4 * np.pi * p * (ring * turn - p * np.sin(turn))
    return {"one": 4 * np.pi * r * r, "two": 4 * np.pi * r * r * (1 + cosine) + saddle}


def truth_of(s: Structure, kind: str = surface.SES) -> Truth:
    return Truth(s.xyz(0).astype(np.float64), vdw_radii(s.element), kind)


def shapes() -> None:
    areas = shape_areas()
    for name, s in SHAPES.items():
        print(f"\n{name}")
        for kind in (surface.SES, surface.SAS, surface.VDW):
            for setting in (*TODAY, *FINER):
                mesh = surface.build(s, np.arange(s.n_atoms), 0, options(setting, kind=kind))
                said = score(mesh, truth_of(s, kind), None)
                if kind == surface.SES and name in areas:
                    said += f"  area {100 * (area(mesh) / areas[name] - 1):+.2f}%"
                print(f"  {kind} {setting!s:7} {said}")


def check() -> None:
    """The reference against a closed form, and against the SAS sampled densely."""
    rng = np.random.default_rng(1)
    r, p = float(vdw_radii(np.array([6]))[0]), PROBE
    points = rng.uniform((-3, -3, -3), (APART + 3, 3, 3), (200_000, 3))
    exact = truth_of(SHAPES["two"])
    depth = exact.exact.distance(points)[0]
    x = np.abs(points[:, 0] - APART / 2)
    y = np.hypot(points[:, 1], points[:, 2])
    ring = np.sqrt((r + p) ** 2 - (APART / 2) ** 2)
    # the crease is nearest between the lines from an atom's center through it
    crease = np.hypot(x, y - ring)
    ball = r + p - np.hypot(x - APART / 2, y)
    between = x * ring < (APART / 2) * (ring - y) + 1e-12
    inside = np.isfinite(depth) & (depth > 0)
    known = np.where(between, crease, ball)
    print(f"two atoms, closed form: worst difference "
          f"{np.abs(depth - known)[inside].max():.2e} Å over {inside.sum():,} points")  # fmt: skip
    s = io.read(ATP)
    atoms = heavy(s)
    centres = s.xyz(0)[atoms].astype(np.float64)
    radii = vdw_radii(s.element[atoms]).astype(np.float64) + PROBE
    exact = Exact(centres, radii)
    middle = site(s, "ATP").mean(axis=0)
    points = middle + rng.uniform(-9, 9, (20_000, 3))
    depth, foot = exact.distance(points)
    inside = np.isfinite(depth) & (depth > 0)
    close = np.flatnonzero(np.linalg.norm(centres - middle, axis=1) < 9 * 3**0.5 + 8)
    n = 20_000  # points on each sphere, evenly (a Fibonacci spiral)
    up = 1 - 2 * (np.arange(n) + 0.5) / n
    turn = np.pi * (1 + 5**0.5) * np.arange(n)
    ball = np.stack([np.sqrt(1 - up**2) * np.cos(turn), np.sqrt(1 - up**2) * np.sin(turn), up], 1)
    free = []
    for a in close:
        shell = centres[a] + radii[a] * ball
        near = np.array([b for b in exact.tree.query_ball_point(centres[a], 2 * radii.max())
                         if b != a])  # fmt: skip
        for b in near[np.argsort(np.linalg.norm(centres[near] - centres[a], axis=1))]:
            shell = shell[((shell - centres[b]) ** 2).sum(axis=1) >= radii[b] ** 2]
        free.append(shell)
    sampled = cKDTree(np.concatenate(free)).query(points[inside], workers=-1)[0]
    over = sampled - depth[inside]
    print(f"1ATP, SAS sampled: sampled less exact {over.min():.4f} to {over.max():.4f} Å, "
          f"mean {over.mean():.4f}, over {inside.sum():,} points")  # fmt: skip
    on = np.linalg.norm(foot[inside][:, None] - centres[None, close], axis=2) - radii[close]
    print(f"1ATP, nearest points on the SAS: within {np.abs(on.min(axis=1)).max():.1e} Å")


def _named(cases: list, names: list[str]) -> list:
    return [c for c in cases if not names or c[0].name.split(".")[0].lower() in names]


def main(argv: list[str]) -> None:
    what = argv[0] if argv else ""
    if what == "child":
        child(*argv[1:])
    elif what == "check":
        check()
    elif what == "shapes":
        shapes()
    elif what == "pockets":  # or those named: "pockets 1atp 5gnk"
        for path, ligand in _named(POCKETS, argv[1:]):
            measure(path, ligand, (*TODAY, *FINER))
    elif what == "proteins":
        for path, _ in _named([(path, "") for path in PROTEINS], argv[1:]):
            measure(path, "", (*TODAY, FINER[0]))
    else:
        print(__doc__)


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8")
    main(sys.argv[1:])
