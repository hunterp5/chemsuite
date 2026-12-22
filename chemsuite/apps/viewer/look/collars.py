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
"""Torsion collars in the protein view: a short, wider closed cylinder around the middle of
each graded bond, in its grade's color, as the Browser's torsion mode draws them
(:mod:`chemsuite.chem.molview.collars`, whose span and widening these share).

A collar covers the middle of the bond only, so the atoms and the bond's order stay visible,
and its radius follows the bond's own as drawn, so a wire's collar is thinner than a stick's.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from chemsuite.chem.molview.collars import PICKED, SPAN

from . import mesh as meshes

SIDES = 16
MIN_RADIUS = 0.12  # Å: a collar on the thinnest bond is still seen
#: the Editor pane's collar for each bond order (:data:`~..structure.model.AROMATIC` is 4)
ORDER_COLORS = {
    1: (0.62, 0.64, 0.67),
    2: (0.18, 0.72, 0.64),
    3: (0.27, 0.51, 0.88),
    4: (0.69, 0.47, 0.86),
}


def radius(bond_radius: np.ndarray) -> np.ndarray:
    """A collar's radius for bonds drawn *bond_radius* wide: clearly wider than the bond."""
    return np.maximum(np.asarray(bond_radius, np.float64) * 1.9 + 0.03, MIN_RADIUS)


def collars(
    a: np.ndarray, b: np.ndarray, bond_radius: np.ndarray, picked: int = -1
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """For bonds from *a* to *b* (k, 3), drawn *bond_radius* (k,) wide: each collar's two ends
    and radius, the *picked* one wider."""
    a, b = np.asarray(a, np.float64).reshape(-1, 3), np.asarray(b, np.float64).reshape(-1, 3)
    middle, half = (a + b) / 2, (b - a) * SPAN / 2
    radii = radius(bond_radius).reshape(-1)
    if 0 <= picked < len(radii):
        radii[picked] *= PICKED
    return middle - half, middle + half, radii


def bond_radii(geometry, ends: np.ndarray) -> np.ndarray:
    """Each bond's radius as the scene draws it, for bonds given as pairs of global atom
    indices *ends* (either way round); 0 for a bond the scene does not draw."""
    n = np.int64(max(int(geometry.ends.max(initial=0)), int(ends.max(initial=0))) + 1)
    drawn = np.minimum(geometry.ends[:, 0], geometry.ends[:, 1]) * n + np.maximum(
        geometry.ends[:, 0], geometry.ends[:, 1]
    )
    wanted = ends.min(axis=1) * n + ends.max(axis=1)
    radius = dict(zip(drawn.tolist(), geometry.cylinders[:, 3].tolist(), strict=True))
    return np.array([radius.get(k, 0.0) for k in wanted.tolist()])


def cylinders(starts: np.ndarray, ends: np.ndarray, radii: np.ndarray, sides: int = SIDES):
    """A closed cylinder from each of *starts* to *ends* (k, 3), *radii* (k,) wide: a vertex's
    owner is its cylinder's index (one with no length is left out)."""
    starts = np.asarray(starts, np.float64).reshape(-1, 3)
    ends = np.asarray(ends, np.float64).reshape(-1, 3)
    radii = np.asarray(radii, np.float64).reshape(-1)
    axis = ends - starts
    length = np.linalg.norm(axis, axis=1)
    keep = np.flatnonzero(length > 1e-9)
    if not len(keep):
        return meshes.Mesh.empty()
    a, b, r = starts[keep], ends[keep], radii[keep]
    d = axis[keep] / length[keep, None]
    helper = np.where(np.abs(d[:, :1]) < 0.9, [[1.0, 0.0, 0.0]], [[0.0, 1.0, 0.0]])
    u = np.cross(d, helper)
    u /= np.linalg.norm(u, axis=1, keepdims=True)
    v = np.cross(d, u)  # u × v = d: the ring runs counter-clockwise seen from b's end
    angles = np.linspace(0.0, 2 * np.pi, sides, endpoint=False)
    ring = np.cos(angles)[None, :, None] * u[:, None] + np.sin(angles)[None, :, None] * v[:, None]
    k, s = len(keep), sides
    rim_a, rim_b = a[:, None] + r[:, None, None] * ring, b[:, None] + r[:, None, None] * ring
    back = np.broadcast_to(-d[:, None], (k, s, 3))
    front = np.broadcast_to(d[:, None], (k, s, 3))
    # per cylinder: the side's two rings, then each cap's ring and its center
    positions = np.concatenate([rim_a, rim_b, rim_a, a[:, None], rim_b, b[:, None]], axis=1)
    normals = np.concatenate([ring, ring, back, -d[:, None], front, d[:, None]], axis=1)
    vertices = np.concatenate([positions, normals], axis=2).reshape(-1, meshes.VERTEX_FLOATS)
    j = np.arange(s)
    nxt = (j + 1) % s
    cap_a, center_a = 2 * s, 3 * s
    cap_b, center_b = 3 * s + 1, 4 * s + 1
    faces = np.concatenate([
        np.stack([j, nxt, s + nxt], 1),
        np.stack([j, s + nxt, s + j], 1),
        np.stack([np.full(s, center_a), cap_a + nxt, cap_a + j], 1),
        np.stack([np.full(s, center_b), cap_b + j, cap_b + nxt], 1),
    ])  # fmt: skip
    per = 4 * s + 2
    triangles = (faces[None] + (per * np.arange(k))[:, None, None]).reshape(-1, 3)
    return meshes.Mesh(
        vertices.astype(np.float32),
        triangles.astype(np.uint32),
        np.repeat(keep, per).astype(np.int64),
    )


NO_OWNER = -1  # the drawn collars own no atom, so hovering an atom never lights them


def drawn(
    starts: np.ndarray,
    ends: np.ndarray,
    radii: np.ndarray,
    rgb: Sequence[tuple[float, float, float]],
) -> tuple[meshes.Mesh, np.ndarray]:
    """The collars (:func:`collars`) as one mesh owning no atom, and its look: ``r g b a
    flags`` per vertex, each collar opaque in its color."""
    made = cylinders(starts, ends, radii)
    look = np.zeros((len(made), meshes.LOOK_FLOATS), np.float32)
    if len(made):
        look[:, :3] = np.asarray(rgb, np.float32).reshape(-1, 3)[made.owner]
        look[:, 3] = 1.0
    unowned = meshes.Mesh(made.vertices, made.triangles, np.full(len(made), NO_OWNER, np.int64))
    return unowned, look


#: an interaction's strength collar: its length at strength 1 (Å), the most of its line it
#: covers, and its radius
STRENGTH_LENGTH = 0.9
STRENGTH_SHARE = 0.45
STRENGTH_RADIUS = 0.12


def strength_collars(
    starts: np.ndarray, ends: np.ndarray, strength: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """For interaction lines from *starts* to *ends* (k, 3): a collar around each line's middle
    whose length is its *strength* (0 to 1) times :data:`STRENGTH_LENGTH`, never more than
    :data:`STRENGTH_SHARE` of the line, so a stronger interaction wears a longer collar. Each
    collar's two ends and radius; one of strength 0 has no length, and :func:`cylinders` leaves
    it out."""
    a = np.asarray(starts, np.float64).reshape(-1, 3)
    b = np.asarray(ends, np.float64).reshape(-1, 3)
    axis = b - a
    length = np.linalg.norm(axis, axis=1)
    want = np.clip(np.asarray(strength, np.float64).reshape(-1), 0.0, 1.0) * STRENGTH_LENGTH
    span = np.minimum(want, length * STRENGTH_SHARE)
    half = axis / np.maximum(length, 1e-9)[:, None] * (span / 2)[:, None]
    middle = (a + b) / 2
    return middle - half, middle + half, np.full(len(a), STRENGTH_RADIUS)
