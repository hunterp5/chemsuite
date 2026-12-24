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
"""The surface kinds (SES, SAS, vdW), their options, and the mesh helpers for the styles."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.spatial import cKDTree

from chemsuite.apps.viewer.look import blocks, mesh, surface
from chemsuite.apps.viewer.look.surface import SurfaceOptions
from chemsuite.apps.viewer.structure.model import Structure
from chemsuite.apps.viewer.structure.select import select
from chemsuite.chem.molview.elements import vdw_radii

from .test_mesh import edge_counts, normals_agree, volume

KINDS = (surface.SES, surface.SAS, surface.VDW)


def _area(m: mesh.Mesh) -> float:
    p = m.positions.astype(np.float64)
    t = m.triangles.astype(np.int64)
    return float(0.5 * np.linalg.norm(np.cross(p[t[:, 1]] - p[t[:, 0]],
                                               p[t[:, 2]] - p[t[:, 0]]), axis=1).sum())  # fmt: skip


@pytest.mark.parametrize("kind", KINDS)
def test_every_kind_is_closed_faces_out_and_belongs_to_its_atoms(kinase, kind) -> None:
    atoms = np.flatnonzero(select(kinase, "ligand"))
    m = surface.build(kinase, atoms, 0, SurfaceOptions(kind=kind))
    counts = edge_counts(m)
    assert (counts % 2 == 0).all()  # closed (an edge where the skin touches itself: four)
    assert (counts == 2).mean() > 0.99
    assert volume(m) > 0 and normals_agree(m) > 0.99
    assert np.isin(m.owner, atoms).all()


# measured at Normal quality (0.5 Å) with Low smoothing: the mean radius comes within 0.03 Å
# and the area within 4% (vdW), 1.5% (SAS) and 2% (SES)
@pytest.mark.parametrize(("kind", "probe", "area"), [(surface.VDW, 0.0, 0.05),
                                                     (surface.SAS, 1.4, 0.02),
                                                     (surface.SES, 0.0, 0.03)])  # fmt: skip
def test_a_lone_atom_is_a_sphere_of_the_right_size(kinase, kind, probe, area) -> None:
    (ion,) = np.flatnonzero(select(kinase, "ion"))[:1]
    radius = float(vdw_radii(kinase.element[[ion]])[0]) + probe
    m = surface.build(kinase, np.array([ion]), 0, SurfaceOptions(kind=kind))
    distance = np.linalg.norm(m.positions - kinase.coords[0][ion], axis=1)
    assert distance.mean() == pytest.approx(radius, abs=0.05)
    assert np.abs(distance - radius).max() < 0.15
    assert _area(m) == pytest.approx(4 * np.pi * radius**2, rel=area)


def test_the_grid_s_distances_are_the_true_ones_near_the_surface(lysozyme: Structure) -> None:
    """The grid's nearest atom comes from centers rounded to it, which can only report a
    point further from the surface than it is. Deep inside the protein that reads as
    "outside", and those were the false bubbles the surface had before 2026-12-23.
    """
    atoms = np.flatnonzero((lysozyme.element != 1) & select(lysozyme, "protein"))
    centers = lysozyme.xyz(0)[atoms].astype(np.float64)
    radii = vdw_radii(lysozyme.element[atoms]).astype(np.float64) + surface.PROBE
    spacing = 0.5
    reach = float(radii.max()) + 3 * spacing
    origin, step, shape = surface._grid(centers, reach, spacing, surface.MAX_FIELD_VOXELS)
    field = surface._signed_distance(centers, radii, origin, step, np.zeros(3, int), shape)
    band = np.abs(field) < 2 * step  # near enough to the surface to decide where it runs
    points = origin + np.stack(np.nonzero(band), axis=1) * step
    true = np.full(len(points), np.inf)
    for radius in np.unique(radii):  # the true distance: no rounding anywhere
        away, _ = cKDTree(centers[radii == radius]).query(points, workers=-1)
        np.minimum(true, away - radius, out=true)
    # the grid rounds radii to 0.05 Å, which is its own half of that and no more
    assert np.abs(field[band] - true).max() < 0.03
    assert (np.sign(field[band]) == np.sign(true)).mean() > 0.9999


@pytest.mark.parametrize("kind", KINDS)
def test_a_surface_built_in_blocks_is_the_one_built_in_one_piece(kinase, monkeypatch, kind):
    """The whole point of the blocks: a grid too big to hold is contoured a piece at a time,
    and gives back what holding all of it would have. Every cell belongs to one block, so
    the vertices come out in the same order as well, and nothing is stitched."""
    atoms = np.flatnonzero(select(kinase, "ligand"))
    options = SurfaceOptions(kind=kind)
    whole = surface.build(kinase, atoms, 0, options)
    monkeypatch.setattr(blocks, "BLOCK_POINTS", 16**3)  # many blocks over the same grid
    edge = blocks.edge(surface._margin(options, options.spacing))
    assert len(list(blocks.spans(np.array([40, 40, 40]), edge))) > 20
    piecemeal = surface.build(kinase, atoms, 0, options)
    assert np.array_equal(whole.vertices, piecemeal.vertices)
    assert np.array_equal(whole.owner, piecemeal.owner)
    assert np.array_equal(
        np.unique(np.sort(whole.triangles, axis=1), axis=0),
        np.unique(np.sort(piecemeal.triangles, axis=1), axis=0),
    )
    assert (edge_counts(piecemeal) % 2 == 0).all()  # closed, with no seam


def test_a_cancelled_build_stops_between_blocks(kinase) -> None:
    class Enough(Exception):
        pass

    seen = []

    def stop() -> None:
        seen.append(1)
        if len(seen) > 2:
            raise Enough

    atoms = np.flatnonzero(select(kinase, "protein") & (kinase.element != 1))
    with pytest.raises(Enough):
        surface.build(kinase, atoms, 0, SurfaceOptions(quality="ultra"), stop=stop)
    assert len(seen) == 3


def test_the_ses_lies_between_the_atoms_and_the_probe_s_reach(lysozyme: Structure) -> None:
    heavy = np.flatnonzero((lysozyme.element != 1) & select(lysozyme, "protein"))
    volumes = {kind: volume(surface.build(lysozyme, heavy, 0, SurfaceOptions(kind=kind)))
               for kind in KINDS}  # fmt: skip
    assert volumes[surface.VDW] < volumes[surface.SES] < volumes[surface.SAS]


def _two_atoms(gap: float) -> Structure:
    from chemsuite.apps.viewer.structure.io import parse

    lines = [
        f"HETATM{i + 1:5d}  C{i + 1}  UNL A   1    {x:8.3f}   0.000   0.000  1.00  0.00           C"
        for i, x in enumerate((0.0, gap))
    ]
    return parse("\n".join([*lines, "END"]) + "\n", "pdb")


def test_the_ses_fills_the_cleft_between_two_atoms() -> None:
    pair = _two_atoms(3.6)
    atoms = np.arange(pair.n_atoms)

    def waist(kind: str) -> float:
        m = surface.build(pair, atoms, 0, SurfaceOptions(kind=kind, smoothing="off"))
        middle = np.abs(m.positions[:, 0] - 1.8) < 0.3
        return float(np.linalg.norm(m.positions[middle][:, 1:], axis=1).min())

    # the vdW spheres (1.7 Å) pinch to about 0.8 Å between them; a 1.4 Å probe cannot get in
    assert waist(surface.VDW) < 1.1
    assert waist(surface.SES) > waist(surface.VDW) + 0.5


def test_smoothing_keeps_the_surface_closed_and_close(kinase: Structure) -> None:
    atoms = np.flatnonzero(select(kinase, "ligand"))
    rough = surface.build(kinase, atoms, 0, SurfaceOptions(smoothing="off"))
    smooth = surface.build(kinase, atoms, 0, SurfaceOptions(smoothing="high"))
    assert np.array_equal(rough.triangles, smooth.triangles)  # the same mesh, moved
    moved = np.linalg.norm(smooth.positions - rough.positions, axis=1)
    assert moved.mean() > 0 and moved.max() < 0.3
    assert (edge_counts(smooth) % 2 == 0).all()


def test_options_are_checked_and_saved() -> None:
    with pytest.raises(ValueError):
        SurfaceOptions(kind="nope")
    with pytest.raises(ValueError):
        SurfaceOptions(probe=0.1)
    options = SurfaceOptions(kind=surface.SAS, probe=1.6, quality="fine", smoothing="off")
    assert SurfaceOptions.from_state(options.state()) == options
    # a surface saved before there were kinds, or a damaged one, is the old Gaussian
    assert SurfaceOptions.from_state(None) == surface.BLOB_OPTIONS
    assert SurfaceOptions.from_state({"kind": "nope"}) == surface.BLOB_OPTIONS
    assert SurfaceOptions().kind == surface.SES  # new surfaces are molecular surfaces
    assert surface.BLOB_OPTIONS.spacing == surface.SPACING


def test_edges_dots_and_carving(kinase: Structure) -> None:
    atoms = np.flatnonzero(select(kinase, "ligand"))
    m = surface.build(kinase, atoms, 0, SurfaceOptions())
    lines = mesh.edges(m)
    assert len(lines) == len(np.unique(np.sort(lines, axis=1), axis=0))
    assert len(lines) == pytest.approx(1.5 * len(m.triangles), rel=0.01)  # closed: 3 per 2
    dotted = mesh.dots(m)
    assert 0 < len(dotted) // 6 < len(m) and len(dotted.triangles) == 8 * (len(dotted) // 6)
    assert np.isin(dotted.owner, m.owner).all()
    center = m.positions.mean(axis=0)
    carved = mesh.carve(m, center[None], 6.0)
    assert 0 < len(carved.triangles) < len(m.triangles)
    assert (np.linalg.norm(carved.positions - center, axis=1) <= 6.0).all()
    assert int(carved.triangles.max()) < len(carved)
    assert len(mesh.carve(m, np.zeros((0, 3)), 6.0)) == 0


def test_wire_frames_chunk_as_lines(kinase: Structure) -> None:
    m = surface.build(kinase, np.flatnonzero(select(kinase, "ligand")), 0, SurfaceOptions())
    lines = mesh.edges(m)
    parts = mesh.chunks(m, 300, indices=lines)
    assert all(c.triangles.shape[1] == 2 and len(c.vertex_map) <= 300 for c in parts)
    together = np.concatenate([c.vertex_map[c.triangles.astype(np.int64)] for c in parts])
    assert len(together) == len(lines)
    assert np.array_equal(np.unique(np.sort(together, axis=1), axis=0), lines.astype(np.int64))
