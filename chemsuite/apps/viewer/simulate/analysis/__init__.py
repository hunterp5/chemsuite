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

"""Trajectory Analysis: the measures a chemist picks, run over an MD run's frames
(``docs/MD_ANALYSIS_PLAN.md``).

- :mod:`.engine`: measures read on the structure and run frame by frame into series and
  profiles;
- :mod:`.rmsd`: RMSD and RMSF of any atoms fitted on any others;
- :mod:`.geometry`: distances, angles and dihedrals between atoms or centroids.

Qt-free.
"""
