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

"""The row the Browser shows, marked in the table: outlined and lightly tinted in the
highlight color, so it stands out without being selected."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import QRect, Qt
from PySide6.QtGui import QColor, QPainter, QPen
from PySide6.QtWidgets import QTableView

if TYPE_CHECKING:
    from .table_model import TableModel
    from .table_view import TableView

#: how strongly the marked row is tinted
TINT = 0.12
#: the outline's width, in pixels
OUTLINE = 2


def set_row_mark(view: TableView, oid: int | None) -> None:
    """Mark *oid*'s row in *view* and its frozen overlays (None clears the mark)."""
    model = view.table_model
    if model.marked_oid == oid:
        return
    model.marked_oid = oid
    view.viewport().update()
    for overlay in view.findChildren(QTableView):
        overlay.viewport().update()


def marked_row(model: TableModel) -> int:
    """The display row of *model*'s marked row; -1 when none is marked or it is hidden."""
    oid = model.marked_oid
    if oid is None:
        return -1
    return int(model.rows_of_oids([oid])[0])


def paint_row_mark(view: QTableView, row: int, *, closed: bool = True) -> None:
    """Draw the mark over display *row* in *view*'s viewport (after the cells are painted).

    A frozen-columns overlay leaves the outline open on the right (*closed* False), where the
    rest of the row carries on in the table beside it. The outline's ends are the row's own, out
    of sight when they are scrolled away: scrolling moves what is drawn, so ends kept at the
    viewport's edges would be left behind as stripes.
    """
    if row < 0:
        return
    top, height = view.rowViewportPosition(row), view.rowHeight(row)
    viewport = view.viewport()
    if height <= 0 or top + height < 0 or top > viewport.height():
        return
    left = -view.horizontalOffset()  # the first column's edge, and the last one's
    right = left + view.horizontalHeader().length()
    if right <= 0:
        return
    left, right = max(left, -2 * OUTLINE), min(right, viewport.width() + 2 * OUTLINE)
    rect = QRect(left, top, right - left, height)
    color = view.palette().highlight().color()
    tint = QColor(color)
    tint.setAlphaF(TINT)
    painter = QPainter(viewport)
    painter.fillRect(rect, tint)
    pen = QPen(color, OUTLINE)
    pen.setCapStyle(Qt.PenCapStyle.SquareCap)
    painter.setPen(pen)
    half = OUTLINE // 2
    inner = rect.adjusted(half, half, -half, -half)
    edge = inner.right() if closed else rect.right()
    painter.drawLine(inner.left(), inner.top(), edge, inner.top())
    painter.drawLine(inner.left(), inner.bottom(), edge, inner.bottom())
    painter.drawLine(inner.left(), inner.top(), inner.left(), inner.bottom())
    if closed:
        painter.drawLine(inner.right(), inner.top(), inner.right(), inner.bottom())
    painter.end()
