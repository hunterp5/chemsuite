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
"""Pocket detection: where a ligand could bind, found from the protein's geometry alone.

The method is alpha spheres, as fpocket's (Le Guilloux, Schmidtke & Tuffery, *BMC
Bioinformatics* 10:168, 2009), written from the paper: chemsuite reads none of fpocket's code,
and fpocket is the benchmark's comparator alone (`docs/DECISIONS.md`). A sphere that touches
four atoms and holds none of them is small inside the protein and large in open solvent; the
ones in between line a cavity, and a cluster of them is a pocket.

- :mod:`.alpha` finds the spheres, :mod:`.cluster` groups them into pockets,
  :mod:`.descriptors` measures each and :mod:`.find` is the whole of it on a
  :class:`~chemsuite.apps.viewer.structure.model.Structure`.
- Nothing here draws, and nothing here knows about the session: a result is plain arrays and
  the uids of the atoms that line each pocket, so an edit elsewhere leaves it on the same atoms.

The milestones are `docs/POCKET_PLAN.md`; P0 is the engine and its measured gate
(`docs/pockets/p0-review.md`), with nothing in the app.
"""

from .find import find_pockets
from .model import Options, Pocket, Pockets

__all__ = ["Options", "Pocket", "Pockets", "find_pockets"]
