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
"""3D pharmacophores: hypotheses, how they are made, and what matches them.

chemsuite's own engine (``docs/PHARMACOPHORE_PLAN.md``), Qt-free and on numpy, scipy, numba and
RDKit for perception only. CDPKit is the benchmark comparator in
``scripts/review/pharm_bench.py`` and is never imported here.

- :mod:`.model`: :class:`~.model.Feature`, :class:`~.model.Exclusion` and
  :class:`~.model.Hypothesis`, with versioned JSON;
- :mod:`.perceive`: features of a ligand or one of its conformers;
- :mod:`.receptor`: a hypothesis from a complex, from the interactions a bound ligand makes;
- :mod:`.match`: aligning a molecule's features onto a hypothesis (G3PS's design);
- :mod:`.score`: the fit score and the enrichment metrics.
"""

from __future__ import annotations
