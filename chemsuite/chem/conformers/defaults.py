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
"""The conformer settings every part of the app starts from, in one place.

The numbers come from the crystal-pose benchmark (``docs/conformers/bench.md``,
``docs/HISTORY.md`` §7.0b):
CONFORGE reproduces bioactive poses best, an energy window throws away conformers close to the
crystal pose, and for CONFORGE fifty conformers cost no more time than ten. Generate Conformers,
shape alignment and docking all read their defaults from here, so the policy cannot drift apart
between them again.
"""

from __future__ import annotations

from chemsuite.chem.conformers import conforge
from chemsuite.chem.conformers.etkdg import ConformerSettings

#: the conformers asked for by default. CONFORGE's median is 0.02 s a molecule at 10 and at 50,
#: and 50 is 0.18 Å closer to the crystal pose (AMR-R 0.661 Å against 0.837 Å).
DEFAULT_COUNT = 50


def default_settings(count: int = DEFAULT_COUNT) -> ConformerSettings:
    """*count* conformers with no energy window, by CONFORGE where ``cdpkit`` is installed and
    by ETKDG otherwise: the closest to crystal poses the benchmark measured.

    The energy window is off because it drops poses close to the crystal one (CONFORGE 0.661
    against 0.677 Å at 50 conformers, 0.582 against 0.622 Å at 250). ETKDG keeps its MMFF94
    clean-up: with pruning at 0.5 Å it is the more accurate of the two windowless ETKDG
    variants, and its energies are what the ΔE and population columns report.
    """
    method = "conforge" if conforge.available() else "etkdg"
    return ConformerSettings(count=count, energy_window=None, method=method)
