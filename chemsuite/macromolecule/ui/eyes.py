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

"""The eye at the right of a row in the structures list: whether it is drawn.

A row's tick box says whether its part is *included* in Prepare, Minimize and Dock; its eye
says whether it is drawn. They are separate, so decluttering the view never changes a
calculation. The eye is drawn by the list's delegate (:class:`~.regions.RowDelegate`) rather
than as the row's icon, because the icon at the left is an annotation's or a residue group's
color swatch.

Open: all of it is drawn. Half: some of it. Struck through: none of it.
"""

from __future__ import annotations

from PySide6.QtCore import QPoint, QPointF, QRect, QRectF, Qt
from PySide6.QtGui import QPainter, QPainterPath, QPalette, QPen

#: a row's eye, held in its cell under this role: ALL, SOME or NONE; absent for a row with
#: no eye (an annotation, a residue group: those carry colors, not parts). The roles up to
#: +13 are taken (:mod:`.tree`, :mod:`.regions`, :mod:`.residue_groups`)
EYE = Qt.ItemDataRole.UserRole + 14
NONE, SOME, ALL = 0, 1, 2
SIZE = 14  # the eye's box, px
RIGHT = 3  # from the right edge of the row
#: what the eye does, as its tooltip
TIP = "Shown in the 3D view. This does not change what a calculation reads"


def state_of(item) -> int | None:
    """*item*'s eye, or None where it has none."""
    value = item.data(0, EYE)
    return int(value) if isinstance(value, int) else None


def eye_rect(row: QRect) -> QRect:
    """Where the eye goes in a row's rectangle."""
    top = row.top() + (row.height() - SIZE) // 2
    return QRect(row.right() - RIGHT - SIZE, top, SIZE, SIZE)


def room() -> int:
    """How much of a row's right edge the eye takes, which its residues keep clear of."""
    return SIZE + RIGHT + 2


def paint(painter: QPainter, row: QRect, state: int, palette: QPalette, chosen: bool) -> None:
    """Draw the eye for *state* in *row*; *chosen* for a row that is highlighted."""
    if chosen:
        ink = palette.color(QPalette.ColorRole.HighlightedText)
    elif state == NONE:
        ink = palette.color(QPalette.ColorGroup.Disabled, QPalette.ColorRole.Text)
    else:
        ink = palette.color(QPalette.ColorRole.Text)
    box = QRectF(eye_rect(row))
    painter.save()
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setPen(QPen(ink, 1.2))
    painter.setBrush(Qt.BrushStyle.NoBrush)
    if state == NONE:
        painter.drawPath(_lid(box))  # an eye closed: the lid alone, no pupil to see with
    else:
        painter.drawPath(_almond(box))
        painter.setBrush(ink)
        if state == SOME:
            painter.setClipRect(QRectF(box.left(), box.top(), box.width() / 2, box.height()))
        painter.drawEllipse(QPointF(box.center()), box.width() * 0.13, box.width() * 0.13)
    painter.restore()


def _almond(box: QRectF) -> QPainterPath:
    """An eye open: two arcs meeting at the corners."""
    left, right = _corners(box)
    lift = box.height() * 0.50
    path = QPainterPath(left)
    path.quadTo(QPointF(box.center().x(), box.center().y() - lift), right)
    path.quadTo(QPointF(box.center().x(), box.center().y() + lift), left)
    return path


def _lid(box: QRectF) -> QPainterPath:
    """An eye closed: one arc, bowed down, with nothing to see with."""
    left, right = _corners(box)
    drop = box.height() * 0.34
    path = QPainterPath(QPointF(left.x(), left.y() - drop * 0.6))
    path.quadTo(QPointF(box.center().x(), box.center().y() + drop),
                QPointF(right.x(), right.y() - drop * 0.6))  # fmt: skip
    return path


def _corners(box: QRectF) -> tuple[QPointF, QPointF]:
    inset = box.width() * 0.08
    return (QPointF(box.left() + inset, box.center().y()),
            QPointF(box.right() - inset, box.center().y()))  # fmt: skip


def at(tree, index, where: QPoint) -> bool:
    """Whether *where* (in the viewport) is on the eye of the row at *index*."""
    return eye_rect(tree.visualRect(index)).adjusted(-3, -3, 3, 3).contains(where)
