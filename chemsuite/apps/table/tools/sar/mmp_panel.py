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
"""The Matched Pairs pane: transformations drawn and ranked, the pairs behind the chosen ones
(laid out alike, the change highlighted), and how their activity shifts spread.

A transformation is summarized over its pairs: how many there are, the mean shift and its SD,
the largest shift either way (**Max |Δ|**) and **t**, the mean against its own spread
(``mean / (SD / √n)``), so one sort puts the changes that move activity most, or most
dependably, at the top. The pane's buttons sit on its title bar; the gear beside them holds
the view's own settings.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Sequence

import numpy as np
from PySide6.QtCore import QEvent, QItemSelectionModel, QPointF, QSize, Qt, Signal
from PySide6.QtGui import QAction, QColor, QMouseEvent, QPainter, QPaintEvent, QPen
from PySide6.QtWidgets import (
    QCheckBox,
    QLabel,
    QMenu,
    QSizePolicy,
    QStackedWidget,
    QToolBar,
    QVBoxLayout,
    QWidget,
)
from rdkit import Chem

from chemsuite.apps.table.document.tool_api import OptionsPopup, ToolContext, ToolPanel
from chemsuite.apps.table.model.depict import render_png
from chemsuite.apps.table.sar.mmp import Pair, Transform, pair_depiction, readable
from chemsuite.apps.table.sar.mmp_layout import group_layout
from chemsuite.apps.table.tools.shared.colors import HIGH, LOW
from chemsuite.apps.table.tools.shared.features import labels
from chemsuite.apps.table.widgets.result_table import Drawing, ResultTable
from chemsuite.ui.shell.glyphs import flat_buttons, glyph
from chemsuite.ui.shell.metrics import splitter as make_splitter

from .common import cell_mol

NO_ACTIVITY = "(none)"
TRANSFORM_ROW = 56  # px: room for a substituent drawing
PAIR_ROW = 130  # px: a compound drawing and its name
FRAGMENT_WIDTH = 110
COMPOUND_WIDTH = 200
#: the transformations table's columns
TRANSFORM_HEADS = ["From", "To", "Pairs", "Mean Δ", "SD", "Max |Δ|", "t", "Up", "Down"]
#: those of them that mean nothing without an activity column
TRANSFORM_DELTAS = range(3, 9)


def panel_title(activity: str) -> str:
    return "Matched Pairs" + (f": {activity}" if activity != NO_ACTIVITY else "")


def transform_rows(found: list[Transform]) -> list[list]:
    """The transformations table's cells, one list per transformation."""
    return [
        [
            readable(t.from_group),
            readable(t.to_group),
            t.count,
            t.mean,
            t.sd,
            t.max_abs,
            t.reliability,
            t.ups,
            t.downs,
        ]
        for t in found
    ]


def fragment_drawing(group: str, reference: str | None = None) -> Drawing:
    """A changing group drawn with its attachment point (a wavy line) on the left; a "to"
    group is given its "from" group as *reference*, so the two are drawn the same way round
    (:func:`group_layout`)."""

    def draw(width: int, height: int, scale: float, dark: bool) -> bytes | None:
        mol = group_layout(group, reference)
        if mol is None:
            return None
        return render_png(mol, width, height, scale=scale, dark=dark, attachments=True)

    return Drawing(readable(group), draw)


class DeltaStrip(QWidget):
    """One dot per pair on a Δ axis, with zero and the mean marked: how consistent a
    transformation's activity shift is."""

    #: a dot was clicked: the index of its pair in :meth:`set_deltas`'s list
    picked = Signal(int)

    MARGIN = 14
    RADIUS = 4.0

    def __init__(self) -> None:
        super().__init__()
        self.setMinimumHeight(48)
        self.setMaximumHeight(48)
        self.deltas = np.zeros(0)

    def set_deltas(self, deltas: Sequence[float]) -> None:
        self.deltas = np.asarray(deltas, dtype=np.float64)
        finite = self.deltas[np.isfinite(self.deltas)]
        self.setVisible(len(finite) > 0)
        if len(finite):
            sd = f", SD {finite.std(ddof=1):.2f}" if len(finite) > 1 else ""
            pairs = f"{len(finite)} pair{'s' if len(finite) != 1 else ''}"
            self.setToolTip(f"Δ over {pairs}: mean {finite.mean():+.2f}{sd}")
        self.update()

    def limit(self) -> float:
        finite = np.abs(self.deltas[np.isfinite(self.deltas)])
        top = float(finite.max()) if len(finite) else 0.0
        return top * 1.1 if top > 0 else 1.0

    def x_of(self, value: float) -> float:
        left, right = self.MARGIN, self.width() - self.MARGIN
        return left + (value + self.limit()) / (2 * self.limit()) * (right - left)

    def points(self) -> list[tuple[int, QPointF]]:
        """``(pair index, center)`` per finite Δ, nudged up and down so equal shifts show."""
        middle = (self.height() - 14) / 2
        out = []
        for i, value in enumerate(self.deltas.tolist()):
            if math.isfinite(value):
                offset = ((i * 7) % 5 - 2) * self.RADIUS
                out.append((i, QPointF(self.x_of(value), middle + offset)))
        return out

    def paintEvent(self, event: QPaintEvent) -> None:
        painter = QPainter(self)
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        palette = self.palette()
        text = palette.text().color()
        axis = self.height() - 14
        faint = QColor(text)
        faint.setAlpha(90)
        painter.setPen(QPen(faint, 1))
        painter.drawLine(QPointF(self.MARGIN, axis), QPointF(self.width() - self.MARGIN, axis))
        zero = self.x_of(0.0)
        painter.drawLine(QPointF(zero, 2), QPointF(zero, axis))
        finite = self.deltas[np.isfinite(self.deltas)]
        if len(finite):
            mean = self.x_of(float(finite.mean()))
            painter.setPen(QPen(text, 2))
            painter.drawLine(QPointF(mean, 2), QPointF(mean, axis))
        painter.setPen(Qt.PenStyle.NoPen)
        for i, center in self.points():
            value = self.deltas[i]
            painter.setBrush(HIGH if value > 0 else LOW if value < 0 else faint)
            painter.drawEllipse(center, self.RADIUS, self.RADIUS)
        painter.setPen(text)
        limit = self.limit()
        font = painter.font()
        font.setPointSizeF(font.pointSizeF() * 0.85)
        painter.setFont(font)
        box = self.rect().adjusted(self.MARGIN, axis + 1, -self.MARGIN, 0)
        painter.drawText(box, Qt.AlignmentFlag.AlignLeft, f"{-limit:+.2f}")
        painter.drawText(box, Qt.AlignmentFlag.AlignRight, f"{limit:+.2f}")
        painter.drawText(box, Qt.AlignmentFlag.AlignHCenter, "0")
        painter.end()

    def mousePressEvent(self, event: QMouseEvent) -> None:
        where = event.position()
        near = [
            (abs(c.x() - where.x()) + abs(c.y() - where.y()), i)
            for i, c in self.points()
            if abs(c.x() - where.x()) <= 2 * self.RADIUS
        ]
        if near:
            self.picked.emit(min(near)[1])


class MmpPanel(ToolPanel):
    """Transformations, and the pairs behind the chosen ones."""

    tool_id = "mmp"
    renamable = True

    def __init__(self, ctx: ToolContext, name: str, recipe=None):
        """The pane is built empty, so a reopened document's arrangement applies at once, and
        shows "Recalculating…" until :meth:`fill` hands it the transformations."""
        super().__init__()
        self.ctx = ctx
        self.recipe = dict(recipe or {})
        self.name = name
        self.oids = np.empty(0, dtype=np.int64)
        self.activity = np.empty(0)
        #: the transformations, once the analysis is done
        self.found: list[Transform] | None = None
        self.cells: dict[int, object] | None = None
        self.mols: dict[int, Chem.Mol | None] = {}
        self.names: list[str] = []
        self.index: dict[int, int] = {}
        self.by_row: dict[int, list[int]] | None = None  # input row → its transformations
        self.shown: list[int] = []  # the transformations listed (indices into found)
        self.rows: list[list] = []
        #: the rerun of a reopened document's analysis, canceled if the pane closes first
        self.job = None
        self._built = False  # a palette change can arrive while the pane is being built
        title = self.recipe.get("title")
        #: a title the user typed (None: "Matched Pairs: pIC50")
        self.custom_title: str | None = title.strip() or None if isinstance(title, str) else None
        self.transforms = ResultTable(
            TRANSFORM_HEADS,
            row_height=TRANSFORM_ROW,
            drawing_width=FRAGMENT_WIDTH,
        )
        self.transforms.setToolTip(
            f"Δ = {name} of the “to” compound minus the “from” compound. Max |Δ| is the largest "
            "shift either way; t is the mean against its own spread, mean / (SD / √pairs)."
            if name != NO_ACTIVITY
            else "No activity column was chosen."
        )
        self.strip = DeltaStrip()
        self.strip.hide()
        self.strip.picked.connect(self.pick_pair)
        self.shown_pairs: list[Pair] = []
        self.pairs = ResultTable(
            ["From compound", "To compound", "From", "To", "Δ", "|Δ|"],
            row_height=PAIR_ROW,  # 22 px in :meth:`fill` when there are no drawings
            drawing_width=COMPOUND_WIDTH,
        )
        self.pairs.setToolTip("Double-click a pair to go to its compound in the table.")
        self.pairs.cellDoubleClicked.connect(self.go_to)
        self.transforms.itemSelectionChanged.connect(self.show_pairs)
        for table in (self.transforms, self.pairs):
            table.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.transforms.customContextMenuRequested.connect(
            lambda pos: self._menu(self.transforms, pos)
        )
        self.pairs.customContextMenuRequested.connect(lambda pos: self._menu(self.pairs, pos))

        self._make_toolbar()
        self.options = OptionsPopup(self)
        self.current_only = QCheckBox("Only the current compound's")
        self.current_only.setToolTip(
            "List only the transformations of the table's current compound, following it as you "
            "move through the table"
        )
        self.current_only.setChecked(bool(self.recipe.get("current_only", False)))
        self.current_only.toggled.connect(lambda *_: self.refilter())
        self.options.form.addRow("Transformations", self.current_only)

        below = QWidget()
        below_layout = QVBoxLayout(below)
        below_layout.setContentsMargins(0, 0, 0, 0)
        below_layout.addWidget(self.strip)
        below_layout.addWidget(self.pairs, 1)
        split = make_splitter(Qt.Orientation.Vertical)
        split.addWidget(self.transforms)
        split.addWidget(below)
        self.waiting = QLabel("Recalculating…")
        self.waiting.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.waiting.setEnabled(False)
        self.stack = QStackedWidget()
        self.stack.addWidget(self.waiting)
        self.stack.addWidget(split)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.addWidget(self.stack, 1)
        self.toolbar.setEnabled(False)  # until there are transformations to act on
        self._hide_delta_columns()
        self.stop_watching: Callable[[], None] = ctx.watch_current(lambda _oid: self.on_current())
        self._built = True
        self._restyle()

    def fill(
        self,
        oids,
        activity,
        found: list[Transform],
        rows: list[list] | None = None,
        cells: Sequence | None = None,
    ) -> MmpPanel:
        """Show the transformations *found* among *oids*. *rows* are :func:`transform_rows` of
        *found*, made in the job (naming the groups is slow for thousands of transformations).
        *cells* are the structures the pairs were found in, by input row (none: the pairs are
        listed without drawings)."""
        self.oids = np.asarray(oids)
        self.activity = np.asarray(activity)
        self.found = found
        self.job = None
        # Only the structures of listed pairs are kept, for drawing them.
        self.cells = {r: cells[r] for t in found for r in t.rows()} if cells is not None else None
        self.names = labels(self.ctx, self.oids)
        self.index = {int(oid): i for i, oid in enumerate(self.oids.tolist())}
        self.by_row = None
        texts = rows if rows is not None else transform_rows(found)
        fragments: dict[tuple[str, str | None], Drawing] = {}

        def drawing(group: str, reference: str | None = None) -> Drawing:
            key = (group, reference)
            if key not in fragments:
                fragments[key] = fragment_drawing(group, reference)
            return fragments[key]

        self.rows = [
            [drawing(t.from_group), drawing(t.to_group, t.from_group), *text[2:]]
            for t, text in zip(found, texts, strict=True)
        ]
        if self.cells is None:
            self.pairs.verticalHeader().setDefaultSectionSize(22)
        self.stack.setCurrentIndex(1)
        self.toolbar.setEnabled(True)
        self.refilter()
        self.transforms.sortByColumn(2, Qt.SortOrder.DescendingOrder)
        return self

    # -- the chrome ---------------------------------------------------------------------------
    def _make_toolbar(self) -> None:
        """The pane's buttons, shown in its title bar: the chosen rows' compounds, and Copy."""
        self._glyphs: dict[QAction, str] = {}
        bar = QToolBar()
        bar.setIconSize(QSize(15, 15))
        bar.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonIconOnly)
        bar.setMovable(False)
        room = QWidget()  # the buttons sit at the right, as the other panes' do
        room.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        bar.addWidget(room)
        self.select_action = self._action(
            bar, "pointer", "Select Compounds",
            "select the compounds of the chosen pairs, or of the chosen transformations",
            lambda: self.select_rows(),
        )  # fmt: skip
        self.copy_action = self._action(
            bar, "copy", "Copy Transformations",
            "copy every listed transformation as text",
            lambda: self.transforms.copy_text(),
        )  # fmt: skip
        self.toolbar = bar

    def _action(self, bar: QToolBar, icon: str, text: str, tip: str, slot) -> QAction:
        action = bar.addAction(text)
        action.setToolTip(f"{text}: {tip}")
        action.triggered.connect(lambda *_: slot())
        self._glyphs[action] = icon
        return action

    def _menu(self, table: ResultTable, pos) -> None:
        """The title bar's buttons, also on a right click; Copy copies the table clicked."""
        menu = QMenu(table)
        menu.addAction(self.select_action.icon(), "Select Compounds", lambda: self.select_rows())
        what = "Transformations" if table is self.transforms else "Pairs"
        menu.addAction(self.copy_action.icon(), f"Copy {what}", lambda: table.copy_text())
        menu.exec(table.viewport().mapToGlobal(pos))

    def _hide_delta_columns(self) -> None:
        """Without an activity column there are no shifts to show: those columns go."""
        if self.name != NO_ACTIVITY:
            return
        for c in TRANSFORM_DELTAS:
            self.transforms.setColumnHidden(c, True)
        for c in (2, 3, 4, 5):
            self.pairs.setColumnHidden(c, True)

    def changeEvent(self, event: QEvent) -> None:
        super().changeEvent(event)
        if event.type() == QEvent.Type.PaletteChange and self._built:
            self._restyle()

    def _restyle(self) -> None:
        """The glyphs and the toolbar from the palette (again when the theme changes)."""
        palette = self.palette()
        ink = palette.text().color()
        for action, name in self._glyphs.items():
            action.setIcon(glyph(name, ink))
        style = "QToolBar { background: transparent; border: none; padding: 0px; spacing: 2px; }"
        self.toolbar.setStyleSheet(style + flat_buttons(palette))

    def title(self) -> str:
        return self.custom_title or panel_title(self.name)

    def set_custom_title(self, text: str | None) -> None:
        """The user renamed the pane; empty or None goes back to the automatic title."""
        self.custom_title = (text or "").strip() or None
        self.titleChanged.emit(self.title())

    # -- the transformations listed -----------------------------------------------------------
    def listed(self) -> list[int]:
        """The transformations shown: all, or those of the current compound."""
        if self.found is None:
            return []
        if not self.current_only.isChecked():
            return list(range(len(self.found)))
        current = self.ctx.current_oid()
        row = self.index.get(current) if current is not None else None
        if row is None:
            return []
        if self.by_row is None:
            self.by_row = {}
            for i, t in enumerate(self.found):
                for r in t.rows():
                    self.by_row.setdefault(r, []).append(i)
        return self.by_row.get(row, [])

    def on_current(self) -> None:
        # Moving along a row, or to a compound with the same transformations, changes nothing.
        if self.found is not None and self.current_only.isChecked() and self.listed() != self.shown:
            self.refilter()

    def chosen(self) -> set[int]:
        return {id(t) for t in self.transforms.selected_data() if t is not None}

    def refilter(self) -> None:
        """Fill the transformations table, keeping its sort and the chosen transformations
        that are still listed. The pairs are refilled only when the choice changes, so going
        to a pair's compound keeps the pair in view."""
        if self.found is None:  # the analysis is still running
            return
        chosen = self.chosen()
        header = self.transforms.horizontalHeader()
        column, order = header.sortIndicatorSection(), header.sortIndicatorOrder()
        shown = self.listed()
        self.shown = shown
        self.transforms.blockSignals(True)
        self.transforms.fill([self.rows[i] for i in shown], [self.found[i] for i in shown])
        if column >= 0:
            self.transforms.sortByColumn(column, order)
        selection = self.transforms.selectionModel()
        flags = QItemSelectionModel.SelectionFlag.Select | QItemSelectionModel.SelectionFlag.Rows
        for r in range(self.transforms.rowCount()):
            if id(self.transforms.row_data(r)) in chosen:
                selection.select(self.transforms.result_model.index(r, 0), flags)
        self.transforms.blockSignals(False)
        if self.chosen() != chosen:
            self.show_pairs()

    # -- the pairs behind them ----------------------------------------------------------------
    def compound_mol(self, row: int) -> Chem.Mol | None:
        if row not in self.mols:
            self.mols[row] = cell_mol(self.cells[row]) if self.cells is not None else None
        return self.mols[row]

    def compound(self, row: int, constant: str, group: str) -> Drawing | str:
        name = self.names[row]
        if self.cells is None:
            return name

        def draw(width: int, height: int, scale: float, dark: bool) -> bytes | None:
            mol = self.compound_mol(row)
            if mol is None:
                return None
            shown, atoms, bonds = pair_depiction(mol, constant, group)
            return render_png(
                shown,
                width,
                height,
                scale=scale,
                dark=dark,
                highlight_atoms=atoms,
                highlight_bonds=bonds,
            )

        return Drawing(name, draw, caption=name)

    def show_pairs(self) -> None:
        chosen = [t for t in self.transforms.selected_data() if t is not None]
        pairs = [p for t in chosen for p in t.pairs]
        self.shown_pairs = pairs
        heads = [
            "From compound",
            "To compound",
            f"From {self.name}",
            f"To {self.name}",
            "Δ",
            "|Δ|",
        ]
        self.pairs.setHorizontalHeaderLabels(heads)  # first: the columns are sized to fit them
        self.pairs.fill(
            [
                [
                    self.compound(p.a, p.constant, p.from_group),
                    self.compound(p.b, p.constant, p.to_group),
                    self.activity[p.a],
                    self.activity[p.b],
                    p.delta,
                    abs(p.delta),
                ]
                for p in pairs
            ],
            pairs,
        )
        self.strip.set_deltas([p.delta for p in pairs] if self.name != NO_ACTIVITY else [])

    def pick_pair(self, index: int) -> None:
        """Choose the pair of a dot in the Δ strip."""
        pair = self.shown_pairs[index]
        for r in range(self.pairs.rowCount()):
            if self.pairs.row_data(r) is pair:
                self.pairs.selectRow(r)
                self.pairs.scrollTo(self.pairs.result_model.index(r, 0))
                return

    def go_to(self, row: int, column: int) -> int | None:
        """Make the double-clicked pair's compound the table's current row: the "from"
        compound from its own columns, otherwise the "to" compound."""
        pair = self.pairs.row_data(row)
        if not isinstance(pair, Pair):
            return None
        oid = int(self.oids[pair.a if column in (0, 2) else pair.b])
        return oid if self.ctx.set_current_oid(oid) else None

    def select_rows(self) -> list[int]:
        pairs = [p for p in self.pairs.selected_data() if p is not None]
        if pairs:
            rows = {r for p in pairs for r in (p.a, p.b)}
        else:
            chosen = [t for t in self.transforms.selected_data() if t is not None]
            rows = set().union(*(t.rows() for t in chosen)) if chosen else set()
        oids = self.oids[sorted(rows)].tolist()
        if oids:
            self.ctx.selection.set(oids, "mmp")
        return oids

    def state(self) -> dict:
        return {
            **self.recipe,
            "current_only": self.current_only.isChecked(),
            "title": self.custom_title,
        }

    def close_panel(self) -> None:
        if self.job is not None and self.job.running:
            self.job.cancel()
        self.stop_watching()
