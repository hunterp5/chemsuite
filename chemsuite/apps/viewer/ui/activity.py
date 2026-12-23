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
"""The mark at the right of a row in the structures list, beside its eye: whether what the row
stands for is included in Prepare, Minimize and Dock.

It stands where a tick box used to, at the row's left, so that it lines up with the eye
whatever the row's indent, and so that a structure and a group of structures can be left out
whole as a chain or a ligand can. Including a part is an undoable edit of the document; its
eye is a look. Drawn by the list's delegate (:class:`~.regions.RowDelegate`), as the eye is.

Full: all of it is included. Half: some of it. Empty: none, and the row's name is gray.
"""

from __future__ import annotations

from PySide6.QtCore import QPoint, QPointF, QRect, QRectF, Qt
from PySide6.QtGui import QPainter, QPalette, QPen

from . import eyes

#: a row's mark, held in its cell under this role: ALL, SOME or NONE; absent for a row that
#: stands for no atoms (an annotation, a residue group). The roles up to +14 are taken
#: (:mod:`.tree`, :mod:`.regions`, :mod:`.residue_groups`, :mod:`.eyes`)
ACTIVE = Qt.ItemDataRole.UserRole + 15
NONE, SOME, ALL = 0, 1, 2
SIZE = 11  # the mark's box, px
GAP = 5  # between the mark and the eye
#: what the mark does, as its tooltip
TIP = ("Included in Prepare, Minimize and Dock. Left out, it stays on the screen with its "
       "name gray")  # fmt: skip


def state_of(item) -> int | None:
    """*item*'s mark, or None where it has none."""
    value = item.data(0, ACTIVE)
    return int(value) if isinstance(value, int) else None


def mark_rect(row: QRect) -> QRect:
    """Where the mark goes in a row's rectangle: left of the eye."""
    top = row.top() + (row.height() - SIZE) // 2
    return QRect(row.right() - eyes.room() - GAP - SIZE, top, SIZE, SIZE)


def room() -> int:
    """How much of a row's right edge the mark takes, beyond the eye's."""
    return SIZE + GAP


def paint(painter: QPainter, row: QRect, state: int, palette: QPalette, chosen: bool) -> None:
    """Draw the mark for *state* in *row*; *chosen* for a row that is highlighted."""
    if chosen:
        ink = palette.color(QPalette.ColorRole.HighlightedText)
    elif state == NONE:
        ink = palette.color(QPalette.ColorGroup.Disabled, QPalette.ColorRole.Text)
    else:
        ink = palette.color(QPalette.ColorRole.Text)
    box = QRectF(mark_rect(row))
    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setPen(QPen(ink, 1.2))
    painter.setBrush(Qt.BrushStyle.NoBrush)
    painter.drawEllipse(QPointF(box.center()), box.width() / 2 - 1, box.height() / 2 - 1)
    if state != NONE:
        painter.setBrush(ink)
        painter.setPen(Qt.PenStyle.NoPen)
        if state == SOME:  # half the disk: some of it is included
            painter.setClipRect(QRectF(box.left(), box.top(), box.width() / 2, box.height()))
        painter.drawEllipse(QPointF(box.center()), box.width() / 2 - 3, box.height() / 2 - 3)
    painter.restore()


def at(tree, index, where: QPoint) -> bool:
    """Whether *where* (in the viewport) is on the mark of the row at *index*."""
    return mark_rect(tree.visualRect(index)).adjusted(-3, -3, 3, 3).contains(where)
