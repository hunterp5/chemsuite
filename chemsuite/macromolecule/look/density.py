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
"""How a density map is drawn: its contour as a mesh owning no atom, and the mesh's colors.

A map draws one contour at its level in σ; a difference map draws two, green at +n σ (density
the model lacks) and red at −n σ (model where there is no density), as Coot and PyMOL draw them.
The mesh owns no atom (:data:`~chemsuite.macromolecule.density.contour.NO_OWNER`), so it never
goes through ``Scene``: ``Scene`` shifts owners by an atom offset and ``mesh.look`` takes colors
by owner, where −1 would silently take the last atom's. Each map is a layer of its own in the
view, outside :class:`~.display.Display`.

The style is how the view draws the layer: *mesh*, its edges (the classic density look);
*solid*, opaque faces; *transparent*, see-through faces.
"""

from __future__ import annotations

import numpy as np

from ..density import contour
from ..density.grid import Map
from . import mesh as meshes

MESH, SOLID, TRANSPARENT = "mesh", "solid", "transparent"
STYLES = {MESH: "Mesh", SOLID: "Solid", TRANSPARENT: "Transparent"}
#: the levels offered, in σ
LEVELS = (1.0, 1.5, 2.0, 3.0)
#: a map's color, and a difference map's two
BLUE = (0.30, 0.55, 1.0)
GREEN = (0.15, 0.80, 0.20)
RED = (0.95, 0.20, 0.20)
#: the transparent style's opacity
ALPHA = 0.45


def drawn(
    found: Map,
    sigmas: float,
    around: np.ndarray | None,
    reach: float,
    color: tuple[float, float, float] = BLUE,
    difference: bool = False,
    alpha: float = 1.0,
) -> tuple[meshes.Mesh, np.ndarray]:
    """The contour of *found* at *sigmas* σ within *reach* Å of the points *around* (the whole
    map when None), and its ``r g b a flags`` per vertex. A *difference* map adds its negative
    contour, in red, and its positive one is green whatever *color* says.
    :class:`~chemsuite.macromolecule.density.contour.TooLarge` when the block is too big."""
    if difference:
        level = abs(sigmas)
        plus = contour.contour(found, found.level(level), around, reach)
        minus = contour.contour(found, found.level(-level), around, reach, negative=True)
        parts = [(plus, GREEN), (minus, RED)]
    else:
        parts = [(contour.contour(found, found.level(sigmas), around, reach), color)]
    looks = [_look(len(mesh), rgb, alpha) for mesh, rgb in parts]
    return meshes.join([mesh for mesh, _rgb in parts]), np.concatenate(looks)


def _look(count: int, rgb: tuple[float, float, float], alpha: float) -> np.ndarray:
    out = np.zeros((count, meshes.LOOK_FLOATS), np.float32)
    out[:, :3] = rgb
    out[:, 3] = alpha
    return out
