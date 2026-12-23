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

"""The pharmacophore a screened row was fitted to, drawn beside its pose in the Browser (H11).

A feature is a see-through sphere as wide as its tolerance, in its type's color
(:data:`chemsuite.chem.pharmacophore.model.COLORS`, the same colors the viewer draws it in); a
directed feature has a thin stick from its center along its direction; an exclusion sphere is a
small gray one. The spheres are see-through so the pose can be read through them, and they are a
part with **no atoms**, so picking, labels and the captions still see only the molecule.

The viewer draws the same pharmacophore as one translucent triangle mesh
(``apps/viewer/look/pharmacophore.py``), because its view is built on meshes; the Browser's is
built on spheres and cylinders (:mod:`chemsuite.chem.molview.geometry`), so the drawing is made
again here rather than shared. What *is* shared is the chemistry and the colors, which is what
makes the two read as the same pharmacophore.
"""

from __future__ import annotations

import numpy as np

from chemsuite.chem.molview.geometry import cylinder_part, join_parts, sphere_part
from chemsuite.chem.pharmacophore.model import COLORS, Hypothesis

#: how see-through a feature's sphere is: enough to read a pose through a stack of them
FEATURE_ALPHA = 0.33

#: and an exclusion sphere, which there are many of and which say less
EXCLUSION_ALPHA = 0.22
EXCLUSION_RGB = (0.55, 0.55, 0.58)

#: a feature whose tolerance is smaller than this is still drawn this wide, or it would vanish
MIN_RADIUS = 0.35

#: a direction's stick: how long from the feature's center, and how thin
STICK_LENGTH = 1.5
STICK_RADIUS = 0.07

#: a stick is drawn in its feature's color, dimmed so the sphere stays the brighter of the two
STICK_DIM = 0.8


def drawn(hypothesis: Hypothesis, exclusions: bool = True):
    """*hypothesis* as one part of marks, or None when there is nothing to draw.

    With *exclusions* false the pocket's walls are left out, which is what a small pane wants
    when a pose is what the chemist is looking at.
    """
    parts = []
    features = hypothesis.enabled
    if features:
        centers = np.array([f.center for f in features], np.float32)
        radii = np.maximum([f.tolerance for f in features], MIN_RADIUS)
        rgb = np.array([COLORS.get(f.kind, (0.8, 0.8, 0.8)) for f in features], np.float32)
        parts.append(_sticks(features, centers, rgb))
        parts.append(sphere_part(centers, radii, rgb, FEATURE_ALPHA))
    if exclusions and hypothesis.exclusions:
        walls = np.array([sphere.center for sphere in hypothesis.exclusions], np.float32)
        radii = np.maximum([sphere.radius for sphere in hypothesis.exclusions], MIN_RADIUS)
        colors = np.tile(np.array(EXCLUSION_RGB, np.float32), (len(walls), 1))
        parts.append(sphere_part(walls, radii, colors, EXCLUSION_ALPHA))
    kept = [part for part in parts if len(part.spheres) or len(part.cylinders)]
    return join_parts(kept) if kept else None


def _sticks(features, centers: np.ndarray, rgb: np.ndarray):
    """A stick along each directed feature's direction, from its center outwards.

    The sticks are solid, so they are built as their own part and come **before** the
    see-through spheres: a scene draws the see-through ones last, in one blended pass
    (:attr:`~chemsuite.chem.molview.geometry.Scene.translucent`).
    """
    starts, ends, colors = [], [], []
    for index, feature in enumerate(features):
        if feature.direction is None:
            continue
        along = np.array(feature.direction, np.float32)
        length = float(np.linalg.norm(along))
        if length < 1e-6:
            continue
        starts.append(centers[index])
        ends.append(centers[index] + along / length * STICK_LENGTH)
        colors.append(rgb[index] * STICK_DIM)
    if not starts:
        return cylinder_part(np.zeros((0, 3)), np.zeros((0, 3)), np.zeros(0), np.zeros((0, 3)))
    return cylinder_part(
        np.array(starts, np.float32),
        np.array(ends, np.float32),
        np.full(len(starts), STICK_RADIUS, np.float32),
        np.array(colors, np.float32),
    )
