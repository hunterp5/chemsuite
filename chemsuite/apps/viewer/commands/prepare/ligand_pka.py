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

"""The ligand pKa model Prepare and Inspect run with: chemsuite pKa, shipped with chemsuite."""

from __future__ import annotations

from chemsuite.apps.viewer.prepare.ligand_pka import LigandPka, ModelStates
from chemsuite.apps.viewer.prepare.pipeline import Options
from chemsuite.chem.ionization.unipka import weights


def ligand_pka(options: Options) -> LigandPka | None:
    """For a background job: chemsuite pKa when *options* give ligands their forms (the
    weights load once per process, about 190 MB), else None."""
    return ModelStates(weights.predictor()) if options.ligand_states else None
