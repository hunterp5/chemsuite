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
"""The red-white-green scale analysis panels color numbers by."""

from __future__ import annotations

import math

from PySide6.QtGui import QColor

LOW = QColor(214, 96, 77)
MID = QColor(247, 247, 247)
HIGH = QColor(77, 172, 120)


def heat(value: float, low: float, high: float, higher_is_better: bool = True) -> QColor:
    """Red (worst) through white to green (best)."""
    if not math.isfinite(value) or high <= low:
        return MID
    t = (value - low) / (high - low) * 2 - 1
    if not higher_is_better:
        t = -t
    end = HIGH if t > 0 else LOW
    t = min(1.0, abs(t))
    mix = [round(a + (b - a) * t) for a, b in zip(MID.getRgb()[:3], end.getRgb()[:3], strict=True)]
    return QColor(*mix)
