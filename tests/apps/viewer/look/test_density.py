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
"""A density map's mesh: owning no atom, in its colors, two contours for a difference map."""

from __future__ import annotations

import numpy as np

from chemsuite.apps.viewer.density import read
from chemsuite.apps.viewer.look import contour
from chemsuite.apps.viewer.look import density as looks
from chemsuite.apps.viewer.look import mesh as meshes

from ..density.maps import MONOCLINIC, gaussian, write


def test_a_map_draws_one_contour_in_its_color(tmp_path):
    truth, center = gaussian(MONOCLINIC)
    found = read.read(write(tmp_path / "m.ccp4", truth, MONOCLINIC), xray=True)
    mesh, look = looks.drawn(found, 2.0, center, 6.0, (0.2, 0.4, 0.6), alpha=0.5)
    assert len(mesh) and look.shape == (len(mesh), meshes.LOOK_FLOATS)
    assert (mesh.owner == contour.NO_OWNER).all()
    assert np.allclose(look[:, :4], (0.2, 0.4, 0.6, 0.5)) and not look[:, 4].any()


def test_a_difference_map_draws_green_above_and_red_below(tmp_path):
    truth, center = gaussian(MONOCLINIC)
    shifted = center + [8.0, 0.0, 0.0]
    m = truth - np.roll(truth, 12, axis=0)  # a positive peak and a negative one beside it
    found = read.read(write(tmp_path / "d.ccp4", m, MONOCLINIC), xray=True)
    mesh, look = looks.drawn(found, 3.0, np.array([center, shifted]), 12.0, difference=True)
    green = np.isclose(look[:, :3], looks.GREEN).all(axis=1)
    red = np.isclose(look[:, :3], looks.RED).all(axis=1)
    assert green.any() and red.any() and (green | red).all()
    assert len(mesh) == len(look)
