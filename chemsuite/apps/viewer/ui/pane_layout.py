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
"""How a pane beside the 3D view is laid out: its lists run to the pane's edges, so the pane
starts and ends where the view does, and only its rows of controls are inset."""

from __future__ import annotations

from PySide6.QtWidgets import (
    QAbstractItemView,
    QFrame,
    QLayout,
    QSplitter,
    QVBoxLayout,
    QWidget,
)

#: px around a pane's rows of controls
PAD = 4


def fill_pane(pane: QWidget, *parts: QWidget | QLayout) -> None:
    """Lay *parts* out in *pane*, top to bottom. A list (or a splitter of lists) loses its
    frame, meets the pane's edges and takes the height to spare; the controls between two
    lists are inset together."""
    layout = QVBoxLayout(pane)
    layout.setContentsMargins(0, 0, 0, 0)
    layout.setSpacing(0)
    controls: QVBoxLayout | None = None
    for part in parts:
        if isinstance(part, (QAbstractItemView, QSplitter)):
            lists = [part] if isinstance(part, QAbstractItemView) else _lists(part)
            for each in lists:
                each.setFrameShape(QFrame.Shape.NoFrame)
            layout.addWidget(part, 1)
            controls = None
            continue
        if controls is None:
            controls = QVBoxLayout()
            controls.setContentsMargins(PAD, PAD, PAD, PAD)
            controls.setSpacing(PAD)
            layout.addLayout(controls)
        if isinstance(part, QLayout):
            controls.addLayout(part)
        else:
            controls.addWidget(part)


def _lists(split: QSplitter) -> list[QAbstractItemView]:
    held = [split.widget(i) for i in range(split.count())]
    return [widget for widget in held if isinstance(widget, QAbstractItemView)]
