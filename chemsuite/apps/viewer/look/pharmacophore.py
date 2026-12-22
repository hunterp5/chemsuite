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
"""A pharmacophore drawn in the pocket: one translucent mesh.

A feature is a sphere as wide as its tolerance, in its type's color
(:data:`chemsuite.apps.viewer.pharmacophore.model.COLORS`); a directed feature has a cone from its
sphere along its direction; an exclusion volume is a small gray sphere. :func:`drawn` builds them
all as one :class:`~.mesh.Mesh` with the look (``r g b a flags``) of every vertex, which the viewer
hands to ``set_mesh`` as its own layer.

The mesh owns no atom or residue: every vertex's owner is :data:`NO_OWNER`, so the view's hover
— which lights the vertices of a hovered atom or residue — can never light a feature by the
number it happens to have. A feature the chemist has selected in the Pharmacophores panel is
lit through the look's flags instead (:data:`~.scene.SELECTED`), so selecting rebuilds no mesh.
"""

from __future__ import annotations

from collections.abc import Collection, Sequence
from dataclasses import dataclass, field

import numpy as np

from chemsuite.apps.viewer.pharmacophore.annotate import Annotation
from chemsuite.apps.viewer.pharmacophore.model import COLORS, REACH, Hypothesis

from . import mesh as meshes
from .scene import SELECTED

#: no atom and no residue: the view's hover matches no vertex of this mesh
NO_OWNER = -1
#: a direction cone: this long from the feature's center, this wide at its base
CONE_LENGTH = 1.6
CONE_RADIUS = 0.3
#: how solid a feature's sphere and an exclusion volume are drawn
FEATURE_ALPHA = 0.45
EXCLUSION_ALPHA = 0.3
#: an exclusion volume's color: gray, so it reads as the receptor and not as a feature
EXCLUSION_RGB = (0.55, 0.55, 0.58)
#: the smallest sphere drawn, so a tiny tolerance is still visible
MIN_RADIUS = 0.3
#: a feature's sphere is drawn rougher than an atom's, since a pocket holds few of them
DIVISIONS = 2

#: the exclusion volumes of a hypothesis, as a feature index in :func:`drawn`'s *selected*
EXCLUSIONS = -1

#: an annotation point: this much wider than the atom it sits on, so it shows around the atom in
#: ball and stick and in spacefill alike, and never smaller than :data:`ANNOTATION_MIN`
ANNOTATION_MARGIN = 0.15
ANNOTATION_MIN = 0.45
ANNOTATION_ALPHA = 0.85
#: a projected point (where a partner would sit) is smaller and fainter, with a thin cone back
#: to its atom
PROJECTED_RADIUS = 0.3
PROJECTED_ALPHA = 0.7
LEASH_RADIUS = 0.06
#: a point that is more than one type (a hydroxyl is a donor and an acceptor) is white
MIXED_RGB = (0.95, 0.95, 0.95)


@dataclass(frozen=True)
class Shown:
    """One hypothesis to draw: the *id* that *selected* names its features by, the hypothesis
    itself, and the features of it the chemist has hidden. Whose hypotheses these are and
    which of them are shown at all is the caller's to decide (the viewer draws the visible
    proteins' visible ones), so this package stays clear of the document's store."""

    id: str
    hypothesis: Hypothesis
    hidden: frozenset[int] = field(default_factory=frozenset)

    def shows(self, index: int) -> bool:
        return index not in self.hidden


def drawn(
    shown: Sequence[Shown], selected: Collection[tuple[str, int]] = ()
) -> tuple[meshes.Mesh, np.ndarray]:
    """Every feature and exclusion volume of *shown* as one mesh, and its look.

    *selected* names what is lit: ``(hypothesis id, feature index)`` pairs, the index
    :data:`EXCLUSIONS` standing for a hypothesis's exclusion volumes.
    """
    lit = set(selected)
    centers: list[tuple[float, float, float]] = []
    radii: list[float] = []
    colors: list[tuple[float, float, float, float]] = []
    flags: list[float] = []
    bases: list[np.ndarray] = []
    tips: list[np.ndarray] = []
    cone_colors: list[tuple[float, float, float, float]] = []
    cone_flags: list[float] = []
    for one in shown:
        for index, feature in enumerate(one.hypothesis.features):
            if not one.shows(index):
                continue
            rgb = COLORS.get(feature.kind, (0.8, 0.8, 0.8))
            flag = SELECTED if (one.id, index) in lit else 0.0
            centers.append(feature.center)
            radii.append(max(feature.tolerance, MIN_RADIUS))
            colors.append((*rgb, FEATURE_ALPHA))
            flags.append(flag)
            vector = feature.vector if feature.directed else None  # switched off: no cone
            if vector is not None:
                bases.append(feature.point)
                tips.append(feature.point + CONE_LENGTH * vector)
                cone_colors.append((*rgb, 1.0))
                cone_flags.append(flag)
            elif feature.projected and feature.vector is not None:
                # a projected feature points back at the atom it was projected from
                bases.append(feature.point)
                tips.append(feature.point - REACH[feature.kind] * feature.vector)
                cone_colors.append((*rgb, PROJECTED_ALPHA))
                cone_flags.append(flag)
        flag = SELECTED if (one.id, EXCLUSIONS) in lit else 0.0
        for sphere in one.hypothesis.exclusions:
            centers.append(sphere.center)
            radii.append(max(sphere.radius, MIN_RADIUS))
            colors.append((*EXCLUSION_RGB, EXCLUSION_ALPHA))
            flags.append(flag)
    balls = meshes.spheres(_array(centers, 3), np.array(radii or [], float), DIVISIONS)
    spikes = meshes.cones(
        _array(bases, 3), _array(tips, 3), np.full(len(bases), CONE_RADIUS), meshes.CONE_SIDES
    )
    look = np.concatenate(
        [
            _look(balls, colors, flags),
            _look(spikes, cone_colors, cone_flags),
        ]
    )
    made = meshes.join([balls, spikes])
    return _unowned(made), look


def _array(points: Sequence, width: int) -> np.ndarray:
    return np.array(points, float).reshape(-1, width) if points else np.zeros((0, width))


def _look(mesh: meshes.Mesh, colors: Sequence, flags: Sequence) -> np.ndarray:
    """``r g b a flags`` per vertex of *mesh*, whose owners number the shapes it was built
    from (:func:`.mesh.spheres` and :func:`.mesh.cones` own their shape's index)."""
    if not len(mesh):
        return np.zeros((0, meshes.LOOK_FLOATS), np.float32)
    rgba = np.array(colors, np.float32).reshape(-1, 4)
    out = np.empty((len(mesh), meshes.LOOK_FLOATS), np.float32)
    out[:, :4] = rgba[mesh.owner]
    out[:, 4] = np.array(flags, np.float32)[mesh.owner]
    return out


def _unowned(mesh: meshes.Mesh) -> meshes.Mesh:
    """The same mesh owning no atom and no residue (:data:`NO_OWNER`)."""
    return meshes.Mesh(mesh.vertices, mesh.triangles, np.full(len(mesh), NO_OWNER, np.int64))


def annotation_radii(points: Sequence[Annotation], atom_radius: Sequence[float]) -> np.ndarray:
    """How big each of *points* is drawn and picked: *atom_radius* is the drawn radius of the
    first atom each point sits on (0 where it is drawn as none)."""
    radii = np.empty(len(points))
    for k, (point, radius) in enumerate(zip(points, atom_radius, strict=True)):
        if point.projected:
            radii[k] = PROJECTED_RADIUS
        else:
            radii[k] = max(float(radius) + ANNOTATION_MARGIN, ANNOTATION_MIN)
    return radii


def annotations_drawn(
    points: Sequence[Annotation], radii: np.ndarray, lit: Collection[int] = ()
) -> tuple[meshes.Mesh, np.ndarray]:
    """*points* as one mesh and its look: a sphere each (*radii*, from
    :func:`annotation_radii`) in its type's color, white where it is more than one type, and a
    thin cone from each projected point back to the atom it came from. *lit* numbers the points
    drawn selected (hovered, or already placed)."""
    on = set(lit)
    colors: list[tuple[float, float, float, float]] = []
    flags: list[float] = []
    bases: list[np.ndarray] = []
    tips: list[np.ndarray] = []
    leash_colors: list[tuple[float, float, float, float]] = []
    leash_flags: list[float] = []
    for k, point in enumerate(points):
        kinds = point.kinds
        rgb = COLORS.get(kinds[0], (0.8, 0.8, 0.8)) if len(kinds) == 1 else MIXED_RGB
        alpha = PROJECTED_ALPHA if point.projected else ANNOTATION_ALPHA
        flag = SELECTED if k in on else 0.0
        colors.append((*rgb, alpha))
        flags.append(flag)
        first = point.features[0]
        if point.projected and first.vector is not None:
            bases.append(first.point - REACH[first.kind] * first.vector)
            tips.append(first.point)
            leash_colors.append((*rgb, alpha))
            leash_flags.append(flag)
    centers = _array([p.center for p in points], 3)
    balls = meshes.spheres(centers, np.asarray(radii, float), DIVISIONS)
    leashes = meshes.cones(
        _array(bases, 3), _array(tips, 3), np.full(len(bases), LEASH_RADIUS), meshes.CONE_SIDES
    )
    look = np.concatenate([_look(balls, colors, flags), _look(leashes, leash_colors, leash_flags)])
    return _unowned(meshes.join([balls, leashes])), look
