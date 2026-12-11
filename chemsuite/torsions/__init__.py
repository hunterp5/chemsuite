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
"""Torsions checked against crystal statistics (Qt-free, docs/TORSION_PLAN.md).

Each rotatable bond (:mod:`.bonds`) gets an environment key at four levels, most specific first
(:mod:`.keys`); a library of smoothed angle histograms mined from the Crystallography Open
Database (:mod:`.histogram`, :mod:`.library`) says how often crystal structures show the bond's
angle, and :mod:`.score` turns that into green, amber or red.
"""
