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

"""The table window's layout: the Layout menu, and saving the window's arrangement.

Panes (plots, the Browser) dock left of, right of or below the table, side by side, stacked or
as tabs; moving them is the window's :class:`~chemsuite.app.widgets.docking.dock_host.DockHost`
(``window.tool_panels``), which also keeps Filters pinned at the right edge at a fixed width
(``FILTER_WIDTH``) and Advanced Search in a window of its own.

The **Layout** menu (at the right of the menu bar; Window ▸ Layout on macOS) lays out every
docked pane at once: as tabs, side by side, stacked or in a grid; right of, left of or below
the table; and with the table or the panes given more of the window (:class:`Arrangement`).
The last choice is kept with the document.

The arrangement is saved in the document with the column widths and the search bar, as a
:class:`~chemsuite.core.layout.WindowLayout` naming each pane by its dock's uid. Documents
saved before that hold Qt's own ``saveState`` under ``docks``, which still opens.
"""

from __future__ import annotations

import base64
from dataclasses import asdict, dataclass, replace
from typing import TYPE_CHECKING, Any

from PySide6.QtCore import QByteArray, QLineF, QRectF, Qt
from PySide6.QtGui import QIcon, QPainter, QPalette, QPen, QPixmap
from PySide6.QtWidgets import QMenu, QWidget

from chemsuite.core import layout
from chemsuite.core.layout import GRID, SIDE, STACKED, TABS

from ..table import highlights
from ..widgets.docking import dock_host
from ..widgets.docking.dock_host import PanePolicy

if TYPE_CHECKING:
    from .main_window import MainWindow

#: the pinned Filters pane's width
FILTER_WIDTH = 320
#: the Advanced Search window's first size
SEARCH_SIZE = (780, 560)
FILTERS = PanePolicy(pinned=dock_host.RIGHT, width=FILTER_WIDTH)
ADVANCED_SEARCH = PanePolicy(float_only=True, size=SEARCH_SIZE)
LAYOUT_KEY = "layout"
LAYOUT_VERSION = 1  # QMainWindow.saveState version tag of documents saved before the tree
ARRANGEMENTS = (
    (TABS, "As Tabs"),
    (SIDE, "Side by Side"),
    (STACKED, "Stacked"),
    (GRID, "Grid"),
)
LEFT, RIGHT, BELOW = "left", "right", "below"
SIDES = (
    (RIGHT, "Right of the Table"),
    (LEFT, "Left of the Table"),
    (BELOW, "Below the Table"),
)
SIDE_AREAS = {LEFT: dock_host.LEFT, RIGHT: dock_host.RIGHT, BELOW: dock_host.BOTTOM}
#: the panes' share of the window
SHARES = (
    (1 / 3, "Table Focus"),
    (1 / 2, "Balanced"),
    (2 / 3, "Pane Focus"),
)


@dataclass(frozen=True)
class Arrangement:
    """How the Layout menu lays out the panes."""

    how: str = TABS
    side: str = RIGHT
    share: float = 1 / 2

    @classmethod
    def from_saved(cls, saved: object) -> Arrangement:
        if not isinstance(saved, dict):
            return cls()
        how, side, share = saved.get("how"), saved.get("side"), saved.get("share")
        default = cls()
        ok_share = isinstance(share, int | float) and 0.1 <= share <= 0.9
        return cls(
            how if how in dict(ARRANGEMENTS) else default.how,
            side if side in SIDE_AREAS else default.side,
            float(share) if ok_share else default.share,
        )


def apply_arrangement(window: MainWindow, choice: Arrangement, *, gather: bool = False) -> int:
    """Remember *choice* as the window's arrangement and lay the panes out by it; *gather*
    docks the floating panels too."""
    window.arrangement = choice
    host = window.tool_panels
    docks = host.arrangeable() + (host.floating_panels() if gather else [])
    return host.arrange(choice.how, docks, SIDE_AREAS[choice.side], choice.share)


# -- the Layout menu ---------------------------------------------------------------------------
def fill_layout_menu(menu: QMenu, window: MainWindow) -> None:
    """The Layout menu (rebuilt each time it opens): how, where and how large the panes are.
    Each choice keeps the other two and lays the panes out at once."""
    menu.clear()
    menu.setToolTipsVisible(True)
    current = window.arrangement
    host = window.tool_panels
    has_panes = bool(host.arrangeable() or host.floating_panels())
    groups = (
        [(replace(current, how=how), title) for how, title in ARRANGEMENTS],
        [(replace(current, side=side), title) for side, title in SIDES],
        [(replace(current, share=share), title) for share, title in SHARES],
    )
    for k, group in enumerate(groups):
        if k:
            menu.addSeparator()
        for choice, title in group:
            action = menu.addAction(layout_icon(menu, choice), title)
            action.setCheckable(True)
            action.setChecked(choice == current)
            action.setEnabled(has_panes)
            action.triggered.connect(lambda _on=False, c=choice: apply_arrangement(window, c))
    menu.addSeparator()
    dock_all = menu.addAction(
        "Dock Floating Panes", lambda: apply_arrangement(window, current, gather=True)
    )
    dock_all.setEnabled(bool(host.floating_panels()))
    reset = menu.addAction(
        "Reset Layout", lambda: apply_arrangement(window, Arrangement(), gather=True)
    )
    reset.setToolTip("Every pane docked as tabs right of the table, half the window wide")
    reset.setEnabled(has_panes)


def layout_icon(widget: QWidget, choice: Arrangement) -> QIcon:
    """A small picture of *choice*: the window outlined, the panes filled."""
    width, height, ratio = 22, 16, widget.devicePixelRatioF()
    pixmap = QPixmap(round(width * ratio), round(height * ratio))
    pixmap.setDevicePixelRatio(ratio)
    pixmap.fill(Qt.GlobalColor.transparent)
    palette = widget.palette()
    painter = QPainter(pixmap)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    frame = QRectF(1.5, 1.5, width - 3, height - 3)
    if choice.side == BELOW:
        cut = frame.height() * choice.share
        panes = QRectF(frame.left(), frame.bottom() - cut, frame.width(), cut)
    else:
        cut = frame.width() * choice.share
        left = frame.left() if choice.side == LEFT else frame.right() - cut
        panes = QRectF(left, frame.top(), cut, frame.height())
    painter.fillRect(panes, palette.color(QPalette.ColorRole.Highlight))
    painter.setPen(QPen(palette.color(QPalette.ColorRole.HighlightedText), 1))
    for line in _pane_lines(panes, choice.how):
        painter.drawLine(line)
    painter.setPen(QPen(palette.color(QPalette.ColorRole.WindowText), 1))
    painter.setBrush(Qt.BrushStyle.NoBrush)
    painter.drawRoundedRect(frame, 1.5, 1.5)
    painter.end()
    return QIcon(pixmap)


def _pane_lines(r: QRectF, how: str) -> list[QLineF]:
    """The lines between the panes drawn inside *r* for each arrangement."""
    mid_x, mid_y = r.center().x(), r.center().y()
    vertical = QLineF(mid_x, r.top(), mid_x, r.bottom())
    horizontal = QLineF(r.left(), mid_y, r.right(), mid_y)
    if how == SIDE:
        return [vertical]
    if how == STACKED:
        return [horizontal]
    if how == GRID:
        return [vertical, horizontal]
    tab = min(4.0, r.height() / 3)  # As Tabs: a tab strip along the top
    return [
        QLineF(r.left(), r.top() + tab, r.right(), r.top() + tab),
        QLineF(mid_x, r.top(), mid_x, r.top() + tab),
    ]


# -- saving ------------------------------------------------------------------------------------
def capture(window: MainWindow) -> dict[str, Any]:
    """The window's arrangement, column widths, row height and search bar, as JSON-friendly
    data."""
    out: dict[str, Any] = {"tree": layout.to_json(window.tool_panels.capture())}
    if window.arrangement != Arrangement():
        out["arrangement"] = asdict(window.arrangement)
    widths = window.view.column_widths()
    if widths:
        out["widths"] = widths
    if window.view.frozen_count:
        out["frozen"] = window.view.frozen_count
    if window.view.frozen_row_count:
        out["frozen_rows"] = window.view.frozen_row_count
    row_height = window.view.row_sizer.saved()
    if row_height is not None:
        out["row_height"] = row_height
    alignments = window.view.alignments()
    if alignments:
        out["alignments"] = alignments
    atom_highlights = highlights.sources(window.view)
    if atom_highlights:
        out["atom_highlights"] = atom_highlights
    search = window.search
    if search.is_open or search.edit.text() or search.history:
        out["search"] = {
            "open": search.is_open,
            "text": search.edit.text(),
            "case": search.case.isChecked(),
            "whole": search.whole.isChecked(),
            "regex": search.regex.isChecked(),
            "column": search.column_name(),
            "history": list(search.history),
        }
    return out


def restore(window: MainWindow, saved: dict[str, Any]) -> None:
    """Apply what :func:`capture` saved; damaged parts are skipped."""
    if not isinstance(saved, dict):
        return
    window.arrangement = Arrangement.from_saved(saved.get("arrangement"))
    widths = saved.get("widths")
    if isinstance(widths, dict):
        window.view.set_column_widths(
            {str(k): int(v) for k, v in widths.items() if isinstance(v, int | float) and v > 0}
        )
    window.view.row_sizer.restore(saved.get("row_height"))
    frozen = saved.get("frozen")
    if isinstance(frozen, int) and not isinstance(frozen, bool) and frozen > 0:
        window.view.set_frozen(frozen)
    frozen_rows = saved.get("frozen_rows")
    if isinstance(frozen_rows, int) and not isinstance(frozen_rows, bool) and frozen_rows > 0:
        window.view.set_frozen_rows(frozen_rows)
    alignments = saved.get("alignments")
    if isinstance(alignments, dict):
        table = window.workspace.table
        for column, core in alignments.items():
            if isinstance(column, str) and isinstance(core, str) and column in table:
                window.view.set_alignment(column, core)
    marked = saved.get("atom_highlights")
    if isinstance(marked, dict):
        table = window.workspace.table
        for column, source in marked.items():
            named = isinstance(column, str) and isinstance(source, str)
            if named and column in table and source in table:
                highlights.set_source(window.view, column, source)
    search = saved.get("search")
    if isinstance(search, dict):
        bar = window.search
        for key, action in (("case", bar.case), ("whole", bar.whole), ("regex", bar.regex)):
            action.setChecked(bool(search.get(key)))
        column = search.get("column")
        bar.set_column(column if isinstance(column, str) else None)
        history = search.get("history")
        if isinstance(history, list):
            bar.history = [str(item) for item in history if isinstance(item, str) and item][:10]
        text = str(search.get("text") or "")
        if search.get("open") or text:
            bar.open()
        bar.edit.setText(text)
        bar.apply_now()
    restore_docks(window, saved)


def restore_docks(window: MainWindow, saved: dict[str, Any]) -> None:
    """Apply the saved pane arrangement and sizes only."""
    if not isinstance(saved, dict):
        return
    tree = layout.from_json(saved.get("tree"))
    if tree is not None:
        window.tool_panels.apply(tree)
        return
    docks = saved.get("docks")  # a document saved before the tree: Qt's own state
    if isinstance(docks, str):
        try:
            data = base64.b64decode(docks.encode("ascii"), validate=True)
        except (ValueError, UnicodeError):
            return
        window.restoreState(QByteArray(data), LAYOUT_VERSION)
        window.tool_panels.settle()  # it may have moved Filters or docked Advanced Search
