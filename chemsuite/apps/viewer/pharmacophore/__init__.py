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
"""The parts of a 3D pharmacophore that need a protein structure.

The engine itself is shared chemistry (:mod:`chemsuite.chem.pharmacophore`: the model, perception,
matching, the fit score and the file formats). What is left here reads a
:class:`~chemsuite.apps.viewer.structure.model.Structure`, which only the viewer has:

- :mod:`.receptor`: a hypothesis from a complex, from the interactions a bound ligand makes;
- :mod:`.annotate`: the feature points drawn on a ligand for a chemist to click.
"""

from __future__ import annotations
