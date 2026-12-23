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
"""Electron density and cryo-EM maps (``docs/DENSITY_PLAN.md``): Qt-free.

- :mod:`.read` checks a CCP4/MRC file's header before gemmi reads it, and refuses with a
  sentence what it cannot draw;
- :mod:`.grid` holds the :class:`~.grid.Map`: the values indexed x, y, z, σ, whether it wraps,
  and the 4×4 from grid index to Å.

A map is contoured in :mod:`~chemsuite.apps.viewer.look.contour`, with the surfaces' own mesher.
"""
