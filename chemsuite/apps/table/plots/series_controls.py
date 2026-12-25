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
"""The settings of what a scatter or line plot draws for each point, made for
:class:`~.controls.PlotControls`."""

from __future__ import annotations

from dataclasses import dataclass

from PySide6.QtWidgets import QComboBox

from chemsuite.ui.widgets.flow_layout import compact


@dataclass(frozen=True)
class SeriesControls:
    shape: QComboBox


def make_series_controls() -> SeriesControls:
    shape = QComboBox()
    shape.setToolTip(
        "Give the most frequent values of this column a marker shape each (up to seven; the "
        "others share one)"
    )
    compact(shape, chars=16)
    return SeriesControls(shape)
