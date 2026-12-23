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

"""The Activity Cliffs pane: a SAS map of the similar pairs, or the pairs drawn side by side in
a table; a glyph on the pane's title bar switches between them.

The SAS map (structure–activity similarity map; Shanmugasundaram, V. and Maggiora, G. M.
(2001), "Characterizing property and activity landscapes using an information-theoretic
approach," 222nd ACS National Meeting, CINF-032; as used in Guha, R. and Van Drie, J. H.
(2008), *J. Chem. Inf. Model.* 48, 646–658) puts each pair at its similarity (x) and the size
of its activity difference (y), colored by SALI. Two guide lines split it: similar pairs with
very different activity (top right) are activity cliffs, similar pairs with similar activity
(bottom right) smooth SAR, dissimilar pairs with similar activity (bottom left) scaffold hops.

The pane is made at once (a reopened document's arrangement applies) and shows "Recalculating…"
until :meth:`SaliPanel.fill` hands it the pairs.
"""

from __future__ import annotations

import contextlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np
from PySide6.QtCore import QEvent, QItemSelection, QItemSelectionModel, QSize, Qt, Signal
from PySide6.QtGui import QAction, QActionGroup, QGuiApplication, QImage
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDoubleSpinBox,
    QFileDialog,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLineEdit,
    QMenu,
    QSizePolicy,
    QSpinBox,
    QStackedWidget,
    QToolBar,
    QVBoxLayout,
    QWidget,
)
from rdkit import Chem

from chemsuite.apps.table.document.tool_api import OptionsPopup, ToolContext, ToolPanel
from chemsuite.apps.table.model.depict import render_png
from chemsuite.apps.table.model.table.columns import STRUCTURE
from chemsuite.apps.table.plotdata.style import COLOR_MAPS, DEFAULT_MAP
from chemsuite.apps.table.sar.cliff_depiction import CliffDrawing, cliff_depiction
from chemsuite.apps.table.sar.sali import Cliffs
from chemsuite.apps.table.widgets.result_table import Drawing, ResultTable
from chemsuite.ui.shell.glyphs import flat_buttons, glyph

from .common import cell_mol

SALI_COLUMN = "Max SALI"
SHOWN_PAIRS = 2000  # in the table (the steepest)
MAX_MAP_PAIRS = 200_000  # on the map (the steepest past that)
PAIR_ROW = 112  # px: a compound drawing and its name
COMPOUND_WIDTH = 150
#: the quadrants, top left, top right, bottom left, bottom right
QUADRANTS = ("Nondescript", "Activity Cliffs", "Scaffold Hops", "Smooth SAR")
SIMILAR_AT = 0.7  # the default similarity guide (at least the run's own minimum)
MAX_DRAWN = 512  # pair drawings kept
#: what can color the map's pairs: key (saved) -> title (*name*: the activity column)
COLOR_BY = {
    "sali": "SALI",
    "similarity": "Similarity",
    "delta": "|Δ {name}|",
    "potency": "Higher {name}",
}
POINT_SIZE, OPACITY = 6, 80  # the map's points at first: pixels, percent
MAP, TABLE = "map", "table"  # the two views (saved as "view")
#: the view switch's glyph and tooltip, by the view shown (it offers the other one)
SWITCH = {
    MAP: ("table", "Show as Table: the pairs drawn side by side"),
    TABLE: ("scatter", "Show as SAS Map: similarity against activity difference"),
}


def _text(cell) -> str:
    """A table cell as copied text: a drawing's name, a number to four significant digits."""
    if isinstance(cell, Drawing):
        return cell.text
    if isinstance(cell, float | np.floating):
        return f"{cell:.4g}"
    return str(cell)


class SaliPanel(ToolPanel):
    tool_id = "sali"
    renamable = True
    #: a pair laid out in the background: (pair, its drawing)
    pair_laid_out = Signal(int, object)

    def __init__(self, ctx: ToolContext, name: str, recipe: dict | None = None) -> None:
        super().__init__()
        self._built = False  # a palette change can arrive while it is being built
        self.ctx = ctx
        self.recipe = recipe or {}
        self.name = name
        self._origin = f"sali:{id(self)}"
        title = self.recipe.get("title")
        #: a title the user typed (None: "Activity Cliffs: pIC50")
        self.custom_title: str | None = title.strip() or None if isinstance(title, str) else None
        #: the rerun of a reopened document's analysis, canceled if the pane closes first
        self.job = None
        self.oids = np.empty(0, dtype=np.int64)
        self.activity = np.empty(0)
        self.cliffs: Cliffs | None = None
        self.names: list[str] = []
        self.cells: list | None = None
        self._mols: dict[int, Chem.Mol | None] = {}
        self._drawn: dict[int, CliffDrawing] = {}
        self._pending: set[int] = set()
        # the common part of a pair can take a second to find (RDKit's search lets go of
        # the interpreter meanwhile): pairs are laid out one at a time beside the window
        self._layouts = ThreadPoolExecutor(max_workers=1, thread_name_prefix="cliff-layout")
        self.pair_laid_out.connect(self._laid_out)
        self.heads = ["Compound A", "Compound B", "Similarity", f"{name} A", f"{name} B", "SALI"]

        self._make_toolbar()
        self.options = OptionsPopup(self)
        self._make_options()
        self.waiting = QLabel("Recalculating…")
        self.waiting.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.waiting.setEnabled(False)
        self.stack = QStackedWidget()
        self.stack.addWidget(self.waiting)
        self.map_page = self._make_map()  # after the options: its card rows go there too
        self.table_page = self._make_table()
        self.stack.addWidget(self.map_page)
        self.stack.addWidget(self.table_page)
        self.view = TABLE if self.recipe.get("view") == TABLE else MAP
        self._set_enabled(False)
        self.mode_buttons["zoom"].setChecked(True)

        self._layout = QVBoxLayout(self)
        self._layout.setContentsMargins(0, 0, 0, 0)
        self._layout.setSpacing(0)
        self._layout.addWidget(self.toolbar)
        self._layout.addWidget(self.stack, 1)
        self._unsubscribe = ctx.selection.subscribe(self._on_selection)
        self._built = True
        self._restyle()

    # -- the chrome -------------------------------------------------------------------------------
    def _make_toolbar(self) -> None:
        """The pane's buttons (shown in its title bar). The view's own come first: on the map
        its modes, Reset View and Export; on the table Select Compounds and Copy. The switch
        between the two views stays in one place at the right."""
        self._glyphs: dict[QAction, str] = {}
        self.mode_buttons: dict[str, QAction] = {}
        self.map_bar = self._bar()
        modes = QActionGroup(self)
        for mode, icon, text, tip in (
            ("zoom", "pan", "Pan and Zoom",
             "Drag to pan, scroll or right-drag to zoom; click a pair to select its compounds"),
            ("box", "box", "Box Select",
             "Drag a rectangle to select the pairs' compounds (Shift adds, ⌘/Ctrl toggles)"),
            ("lasso", "lasso", "Lasso Select",
             "Draw around pairs to select their compounds (Shift adds, ⌘/Ctrl toggles)"),
        ):  # fmt: skip
            action = self._action(self.map_bar, icon, text, tip)
            action.setCheckable(True)
            modes.addAction(action)
            action.toggled.connect(lambda on, m=mode: on and self.set_mode(m))
            self.mode_buttons[mode] = action
        self.map_bar.addSeparator()
        self._action(self.map_bar, "fit", "Reset View", "fit the map to the pairs",
                     lambda: self.map.reset_view())  # fmt: skip
        self._action(self.map_bar, "export", "Export…", "save the map as PNG or SVG",
                     self.export_dialog)  # fmt: skip

        self.table_bar = self._bar()
        room = QWidget()  # the table's buttons sit at the right, beside the switch
        room.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
        self.table_bar.addWidget(room)
        self.select_action = self._action(
            self.table_bar, "pointer", "Select Compounds",
            "select both compounds of the chosen pairs (or double-click a pair)",
            lambda: self.select_pairs(),
        )  # fmt: skip
        self.copy_action = self._action(
            self.table_bar, "copy", "Copy",
            "copy the chosen pairs as text (all when none is chosen)",
            lambda: self.copy_pairs(),
        )  # fmt: skip
        self.views = QStackedWidget()
        self.views.addWidget(self.map_bar)
        self.views.addWidget(self.table_bar)
        switch_bar = self._bar()
        self.switch = switch_bar.addAction("Switch View", self.toggle_view)
        self.toolbar = QWidget()
        row = QHBoxLayout(self.toolbar)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(2)
        row.addWidget(self.views)
        self.divider = QFrame()
        self.divider.setFrameShape(QFrame.Shape.VLine)
        self.divider.setFixedHeight(14)
        row.addWidget(self.divider)
        row.addWidget(switch_bar)
        self._bars = (self.map_bar, self.table_bar, switch_bar)

    def _bar(self) -> QToolBar:
        bar = QToolBar()
        bar.setIconSize(QSize(15, 15))
        bar.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonIconOnly)
        bar.setMovable(False)
        return bar

    def _action(self, bar: QToolBar, icon: str, text: str, tip: str, slot=None) -> QAction:
        action = bar.addAction(text)
        action.setToolTip(f"{text}: {tip}")
        if slot is not None:
            action.triggered.connect(lambda *_: slot())
        self._glyphs[action] = icon
        return action

    def _make_options(self) -> None:
        """The gear popup: the two guide lines and the map's colors (the card rows follow, with
        the map)."""
        floor = float(self.recipe.get("min_similarity", 0.0) or 0.0)
        form = self.options.form
        self.plot_title = QLineEdit(str(self.recipe.get("plot_title", "") or ""))
        self.plot_title.setToolTip("A title drawn above the map, saved with an exported picture")
        form.addRow("Title:", self.plot_title)
        self.similar_at = QDoubleSpinBox()
        self.similar_at.setRange(0.0, 1.0)
        self.similar_at.setSingleStep(0.05)
        self.similar_at.setDecimals(2)
        self.similar_at.setValue(float(self.recipe.get("similar_at", max(floor, SIMILAR_AT))))
        self.similar_at.setToolTip("Pairs at least this similar count as similar (right half)")
        form.addRow("Similar at:", self.similar_at)
        self.cliff_delta = QDoubleSpinBox()
        self.cliff_delta.setRange(0.0, 1e6)
        self.cliff_delta.setSingleStep(0.1)
        self.cliff_delta.setDecimals(2)
        self.cliff_delta.setValue(float(self.recipe.get("cliff_delta", 1.0)))
        self.cliff_delta.setToolTip(
            f"A difference in {self.name} at least this large counts as large (top half); at "
            "first the standard deviation of the activities"
        )
        form.addRow(f"Large Δ {self.name}:", self.cliff_delta)
        self.colors = QComboBox()
        for key, (title, _anchors) in COLOR_MAPS.items():
            self.colors.addItem(title, key)
        at = self.colors.findData(self.recipe.get("colors", DEFAULT_MAP))
        self.colors.setCurrentIndex(max(at, 0))
        self.colors.setToolTip("The color scale of the map's points")
        self.color_by = QComboBox()
        for key, title in COLOR_BY.items():
            self.color_by.addItem(title.format(name=self.name), key)
        at = self.color_by.findData(self.recipe.get("color_by", "sali"))
        self.color_by.setCurrentIndex(max(at, 0))
        self.color_by.setToolTip(
            f"What colors each pair: its SALI, its similarity, its difference in {self.name}, "
            f"or the higher {self.name} of its two compounds (are the cliffs among the best "
            "compounds?)"
        )
        form.addRow("Color by:", self.color_by)
        self.log_colors = QCheckBox("Log scale")
        self.log_colors.setChecked(bool(self.recipe.get("log_colors", False)))
        self.log_colors.setToolTip(
            "Color by the value's base-10 logarithm: SALI is skewed by nearly identical pairs, "
            "and a log scale keeps the steepest few from washing out the rest (values at or "
            "below zero are gray)"
        )
        form.addRow("Colors:", self.colors)
        form.addRow("", self.log_colors)
        self.show_guides = QCheckBox("Guides and quadrants")
        self.show_guides.setChecked(bool(self.recipe.get("guides", True)))
        self.show_guides.setToolTip(
            "The two dashed lines, and each quadrant's name with how many pairs it holds"
        )
        form.addRow("", self.show_guides)
        self.point_size = QSpinBox()
        self.point_size.setRange(2, 20)
        self.point_size.setSuffix(" px")
        self.point_size.setValue(int(self.recipe.get("point_size", POINT_SIZE)))
        self.point_size.setToolTip("How big each pair's point is")
        form.addRow("Point size:", self.point_size)
        self.opacity = QSpinBox()
        self.opacity.setRange(5, 100)
        self.opacity.setSingleStep(5)
        self.opacity.setSuffix(" %")
        self.opacity.setValue(int(self.recipe.get("opacity", OPACITY)))
        self.opacity.setToolTip(
            "How solid the points are: fainter points show where thousands of pairs crowd"
        )
        form.addRow("Opacity:", self.opacity)
        for spin in (self.point_size, self.opacity):
            spin.valueChanged.connect(lambda *_: self._point_style())
        self.plot_title.editingFinished.connect(lambda: self.map.set_title(self.plot_title.text()))
        for spin in (self.similar_at, self.cliff_delta):
            spin.valueChanged.connect(lambda *_: self._guides())
        self.show_guides.toggled.connect(lambda *_: self._guides())
        self.colors.currentIndexChanged.connect(
            lambda *_: self.map.set_color_map(self.colors.currentData())
        )
        self.color_by.currentIndexChanged.connect(lambda *_: self._recolor())
        self.log_colors.toggled.connect(lambda *_: self._recolor())

    def _make_map(self) -> QWidget:
        self.map = self.ctx.pair_scatter()
        self.map.set_axes("Similarity", f"|Δ {self.name}|")
        self.map.card_source = self.card_parts
        self.map.set_title(self.plot_title.text())
        self._point_style()
        # the Plot panel's card rows; a clicked pair keeps its card at first
        self.map.add_card_controls(self.options.form, lambda: self.ctx.table.column_names)
        self.map.set_card_state(self.recipe.get("cards", {"when": "both"}))
        self.map.picked.connect(self.pick)
        self.map.chosen.connect(self.choose)
        return self.map

    def _make_table(self) -> QWidget:
        self.table = ResultTable(self.heads, row_height=PAIR_ROW, drawing_width=COMPOUND_WIDTH)
        self.table.doubleClicked.connect(lambda *_: self.select_pairs())
        self.table.itemSelectionChanged.connect(self._table_chosen)
        # the toolbar's two table buttons, also on a right click
        self.table.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.table.customContextMenuRequested.connect(self._table_menu)
        return self.table

    def _table_menu(self, pos) -> None:
        menu = QMenu(self.table)
        menu.addAction(self.select_action.icon(), "Select Compounds", lambda: self.select_pairs())
        menu.addAction(self.copy_action.icon(), "Copy", lambda: self.copy_pairs())
        menu.exec(self.table.viewport().mapToGlobal(pos))

    def _set_enabled(self, ready: bool) -> None:
        self.views.setEnabled(ready)
        self.switch.setEnabled(ready)

    # -- the result -------------------------------------------------------------------------------
    def fill(self, oids, activity, cliffs: Cliffs, names: list[str], cells: list | None = None):
        """Show the pairs *cliffs* found among *oids* (*cells*: their structures, for drawing
        each pair; None draws names only)."""
        self.oids = np.asarray(oids, dtype=np.int64)
        self.activity = np.asarray(activity, dtype=np.float64)
        self.cliffs, self.names, self.cells = cliffs, names, cells
        self.job = None
        if "cliff_delta" not in self.recipe:  # at first the activities' standard deviation
            finite = self.activity[np.isfinite(self.activity)]
            spread = float(finite.std()) if len(finite) > 1 else 1.0
            self.cliff_delta.blockSignals(True)
            self.cliff_delta.setValue(round(spread, 2))
            self.cliff_delta.blockSignals(False)
        drawn = cells is not None
        self.table.verticalHeader().setDefaultSectionSize(PAIR_ROW if drawn else 22)
        shown = min(len(cliffs), SHOWN_PAIRS)
        self.table.fill([self.row(i) for i in range(shown)], list(range(shown)))
        which = (
            f"The {shown:,} steepest of {len(cliffs):,}"
            if shown < len(cliffs)
            else f"All {len(cliffs):,}"
        )
        self.table.setToolTip(f"{which} similar pairs")
        self._compact(self.table)
        on_map = min(len(cliffs), MAX_MAP_PAIRS)
        self.map.set_pairs(
            cliffs.similarity[:on_map],
            np.abs(cliffs.delta[:on_map]),
            self.color_values(),
            cmap=self.colors.currentData(),
            title=self.color_title(),
        )
        self._guides()
        self._set_enabled(True)
        self.show_view(self.view)
        self._on_selection(self.ctx.selection.oids, "")
        return self

    # -- the two views ----------------------------------------------------------------------------
    def show_view(self, view: str) -> None:
        """Show the SAS map (:data:`MAP`) or the table (:data:`TABLE`)."""
        self.view = view
        if self.cliffs is not None:
            self.stack.setCurrentWidget(self.map_page if view == MAP else self.table_page)
        self.views.setCurrentWidget(self.map_bar if view == MAP else self.table_bar)
        icon, tip = SWITCH[view]
        self.switch.setToolTip(tip)
        self._glyphs[self.switch] = icon
        self.switch.setIcon(glyph(icon, self.palette().text().color()))

    def toggle_view(self) -> None:
        self.show_view(TABLE if self.view == MAP else MAP)

    def set_mode(self, mode: str) -> None:
        self.map.set_mode(mode)
        if not self.mode_buttons[mode].isChecked():
            self.mode_buttons[mode].setChecked(True)

    def export_dialog(self) -> None:
        kinds = "PNG image (*.png);;SVG drawing (*.svg)"
        path, _ = QFileDialog.getSaveFileName(self, "Export Plot", f"{self.title()}.png", kinds)
        if path:
            self.map.export(Path(path))

    # -- the table --------------------------------------------------------------------------------
    def row(self, i: int) -> list:
        """The table's cells for pair *i*."""
        cliffs = self.cliffs
        a, b = int(cliffs.a[i]), int(cliffs.b[i])
        return [
            self.compound(i, a, first=True),
            self.compound(i, b, first=False),
            cliffs.similarity[i],
            self.activity[a],
            self.activity[b],
            cliffs.sali[i],
        ]

    def compound(self, i: int, row: int, *, first: bool) -> Drawing | str:
        """One compound of pair *i*, drawn the same way round as the other (or its name)."""
        name = self.names[row]
        if self.cells is None:
            return name

        def draw(width: int, height: int, scale: float, dark: bool) -> bytes | None:
            pair = self.pair_drawing(i)
            if pair is None:
                return None
            mol, atoms, bonds = (
                (pair.a, pair.a_atoms, pair.a_bonds)
                if first
                else (pair.b, pair.b_atoms, pair.b_bonds)
            )
            return render_png(
                mol,
                width,
                height,
                scale=scale,
                dark=dark,
                highlight_atoms=atoms,
                highlight_bonds=bonds,
            )

        return Drawing(name, draw, caption=name)

    def compound_mol(self, row: int) -> Chem.Mol | None:
        if row not in self._mols:
            self._mols[row] = cell_mol(self.cells[row]) if self.cells is not None else None
        return self._mols[row]

    def pair_drawing(self, i: int) -> CliffDrawing | None:
        """Pair *i* laid out alike (the last :data:`MAX_DRAWN` pairs are kept), or None while
        it is laid out in the background (its cells show the names meanwhile)."""
        if i in self._drawn:
            return self._drawn[i]
        if i not in self._pending:
            a = self.compound_mol(int(self.cliffs.a[i]))
            b = self.compound_mol(int(self.cliffs.b[i]))
            if a is not None and b is not None:
                self._pending.add(i)
                self._layouts.submit(self._lay_out, i, Chem.Mol(a), Chem.Mol(b))
        return None

    def _lay_out(self, i: int, a: Chem.Mol, b: Chem.Mol) -> None:
        """In the layout thread: lay pair *i* out and hand it to the window's thread."""
        drawn = cliff_depiction(a, b)
        with contextlib.suppress(RuntimeError):  # the panel has gone
            self.pair_laid_out.emit(i, drawn)

    def _laid_out(self, i: int, drawn: CliffDrawing) -> None:
        self._pending.discard(i)
        if len(self._drawn) >= MAX_DRAWN:
            self._drawn.pop(next(iter(self._drawn)))
        self._drawn[i] = drawn
        self.table.viewport().update()
        self.map.refresh_card(i)

    def _compact(self, table: ResultTable) -> None:
        """Columns only as wide as they need: the drawings at their width, the numbers at
        their header's (with room for the sort arrow)."""
        metrics = table.horizontalHeader().fontMetrics()
        drawn = self.cells is not None
        for c, head in enumerate(self.heads):
            text = metrics.horizontalAdvance(head) + 22
            table.setColumnWidth(c, max(COMPOUND_WIDTH + 4, text) if c < 2 and drawn else text)

    def copy_pairs(self) -> str:
        """Copy the chosen pairs as tab-separated text (every listed pair when none is
        chosen)."""
        chosen = set(self.chosen())
        model = self.table.result_model
        rows = [
            r for r in range(model.rowCount()) if not chosen or self.table.row_data(r) in chosen
        ]
        lines = ["\t".join(self.heads)]
        for r in rows:
            cells = (model.value(r, c) for c in range(len(self.heads)))
            lines.append("\t".join(_text(cell) for cell in cells))
        text = "\n".join(lines)
        QGuiApplication.clipboard().setText(text)
        return text

    def chosen(self) -> list[int]:
        """The pairs chosen in the table."""
        return [i for i in self.table.selected_data() if isinstance(i, int)]

    def select_pairs(self, pairs=None, modifiers=None) -> list[int]:
        """Select both compounds of *pairs* (default: those chosen in the table) in the table
        of compounds: Shift adds them to the selection, ⌘/Ctrl toggles them."""
        cliffs = self.cliffs
        if cliffs is None:
            return []
        chosen = np.asarray(self.chosen() if pairs is None else pairs, dtype=np.int64)
        rows = np.unique(np.concatenate([cliffs.a[chosen], cliffs.b[chosen]]))
        oids = set(self.oids[rows].tolist())
        current = set(self.ctx.selection.oids)
        held = modifiers if modifiers is not None else Qt.KeyboardModifier.NoModifier
        if held & Qt.KeyboardModifier.ShiftModifier:
            oids |= current
        elif held & (Qt.KeyboardModifier.ControlModifier | Qt.KeyboardModifier.MetaModifier):
            oids ^= current
        elif not oids:
            return []
        self.ctx.selection.set(sorted(oids), self._origin)
        return sorted(oids)

    def _table_chosen(self) -> None:
        self.map.show_picked(self.chosen())

    def _choose_in_table(self, pairs) -> None:
        """Choose *pairs* among the table's rows (those listed), quietly."""
        wanted = {int(i) for i in pairs}
        rows = [r for r in range(self.table.rowCount()) if self.table.row_data(r) in wanted]
        chosen = QItemSelection()
        model = self.table.model()
        for row in rows:
            chosen.select(model.index(row, 0), model.index(row, model.columnCount() - 1))
        selection = self.table.selectionModel()
        selection.blockSignals(True)
        selection.select(chosen, QItemSelectionModel.SelectionFlag.ClearAndSelect)
        selection.blockSignals(False)
        self.table.viewport().update()
        if rows:
            self.table.scrollTo(model.index(rows[0], 0))

    # -- the map ----------------------------------------------------------------------------------
    def _guides(self) -> None:
        if not self.show_guides.isChecked():
            self.map.set_guides(None, None)
            return
        x, y = self.similar_at.value(), self.cliff_delta.value()
        self.map.set_guides(x, y, self.quadrant_labels())

    def quadrant_counts(self) -> list[int]:
        """How many of the map's pairs fall in each quadrant: top left, top right, bottom
        left, bottom right (on a line counts as similar, or as large)."""
        if self.cliffs is None:
            return [0, 0, 0, 0]
        on_map = min(len(self.cliffs), MAX_MAP_PAIRS)
        similar = self.cliffs.similarity[:on_map] >= self.similar_at.value()
        large = np.abs(self.cliffs.delta[:on_map]) >= self.cliff_delta.value()
        return [
            int(np.count_nonzero(~similar & large)),
            int(np.count_nonzero(similar & large)),
            int(np.count_nonzero(~similar & ~large)),
            int(np.count_nonzero(similar & ~large)),
        ]

    def quadrant_labels(self) -> list[str]:
        """The quadrants' names with their pair counts: "Activity Cliffs (37)"."""
        counts = self.quadrant_counts()
        return [f"{name} ({count:,})" for name, count in zip(QUADRANTS, counts, strict=True)]

    def color_values(self) -> np.ndarray:
        """What colors the map's pairs (:data:`COLOR_BY`), as a log if asked (values at or
        below zero: NaN, drawn gray)."""
        cliffs = self.cliffs
        on_map = min(len(cliffs), MAX_MAP_PAIRS)
        key = self.color_by.currentData()
        if key == "similarity":
            values = cliffs.similarity[:on_map]
        elif key == "delta":
            values = np.abs(cliffs.delta[:on_map])
        elif key == "potency":
            a, b = cliffs.a[:on_map], cliffs.b[:on_map]
            values = np.fmax(self.activity[a], self.activity[b])
        else:
            values = cliffs.sali[:on_map]
        values = np.asarray(values, dtype=np.float64)
        if self.log_colors.isChecked():
            positive = values > 0
            values = np.where(positive, np.log10(np.where(positive, values, 1.0)), np.nan)
        return values

    def color_title(self) -> str:
        """The color bar's title: "SALI", "log₁₀ SALI", "Higher pIC50"…"""
        title = COLOR_BY.get(self.color_by.currentData(), COLOR_BY["sali"])
        title = title.format(name=self.name)
        return f"log₁₀ {title}" if self.log_colors.isChecked() else title

    def _point_style(self) -> None:
        self.map.set_point_style(self.point_size.value(), self.opacity.value() / 100)

    def _recolor(self) -> None:
        if self.cliffs is not None:
            self.map.set_values(self.color_values(), self.color_title())

    def card_parts(self, i: int, options, size: QSize | None):
        """Pair *i*'s card, as *options* (the map's card options) say: its title, lines and
        two drawings, each at most *size* (None: no drawings)."""
        cliffs = self.cliffs
        a, b = int(cliffs.a[i]), int(cliffs.b[i])
        title = f"{self.names[a]} – {self.names[b]}" if options.label else ""
        lines = []
        if options.values:
            lines += [
                f"Similarity {cliffs.similarity[i]:.2f}",
                f"{self.name} {self.activity[a]:g} → {self.activity[b]:g}",
                f"SALI {cliffs.sali[i]:.2f}",
            ]
        table = self.ctx.table
        pair = self.oids[[a, b]]
        for name in options.columns:
            if name in table and table.kind(name) != STRUCTURE:
                first, second = self.ctx.texts(name, pair)
                lines.append(f"{name}: {first} → {second}")
        images = self.card_pictures(i, size) if size is not None else []
        return title, lines, images

    def card_pictures(self, i: int, size: QSize) -> list[QImage | None]:
        """Pair *i*'s two compounds, each at most *size*: laid out alike and highlighted once
        the layout is done (asked for here), plain drawings until then."""
        dark = self.palette().base().color().lightness() < 128
        pair = self.pair_drawing(i)
        if pair is not None:
            ratio = self.devicePixelRatioF()
            images = []
            for mol, atoms, bonds in (
                (pair.a, pair.a_atoms, pair.a_bonds),
                (pair.b, pair.b_atoms, pair.b_bonds),
            ):
                png = render_png(
                    mol, round(size.width() * ratio), round(size.height() * ratio),
                    scale=ratio, dark=dark, highlight_atoms=atoms, highlight_bonds=bonds,
                )  # fmt: skip
                image = QImage.fromData(png, "PNG")
                image.setDevicePixelRatio(ratio)
                images.append(image)
            return images
        column = self.recipe.get("structure")
        if not column:
            return []
        rows = (int(self.cliffs.a[i]), int(self.cliffs.b[i]))
        return [self.ctx.structure_image(column, int(self.oids[r]), size, fit=True) for r in rows]

    def pick(self, i: int) -> None:
        """A map point was clicked: ring it (its card stays beside it, if the card options
        say so), choose it in the table and select its two compounds."""
        self.map.show_picked([i])
        self._choose_in_table([i])
        self.select_pairs([i])

    def choose(self, pairs, modifiers) -> None:
        """Pairs were boxed or lassoed on the map: select their compounds."""
        self._choose_in_table(pairs)
        self.select_pairs(pairs, modifiers)

    def _on_selection(self, oids: frozenset[int], origin: str) -> None:
        """Rows selected elsewhere: ring the pairs whose two compounds are both selected."""
        cliffs = self.cliffs
        if origin == self._origin or cliffs is None:
            return
        on_map = min(len(cliffs), MAX_MAP_PAIRS)
        selected = np.isin(self.oids, np.fromiter(oids, dtype=np.int64, count=len(oids)))
        both = selected[cliffs.a[:on_map]] & selected[cliffs.b[:on_map]]
        self.map.show_picked(np.flatnonzero(both))

    # -- the pane ---------------------------------------------------------------------------------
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
        for bar in self._bars:
            bar.setStyleSheet(style + flat_buttons(palette))
        self.divider.setStyleSheet(f"color: {palette.mid().color().name()};")
        self.show_view(self.view)

    def title(self) -> str:
        return self.custom_title or f"Activity Cliffs: {self.name}"

    def set_custom_title(self, text: str | None) -> None:
        """The user renamed the pane; empty or None goes back to the automatic title."""
        self.custom_title = (text or "").strip() or None
        self.titleChanged.emit(self.title())

    def state(self) -> dict:
        return {
            **self.recipe,
            "similar_at": round(self.similar_at.value(), 3),
            "cliff_delta": round(self.cliff_delta.value(), 4),
            "colors": self.colors.currentData(),
            "color_by": self.color_by.currentData(),
            "log_colors": self.log_colors.isChecked(),
            "guides": self.show_guides.isChecked(),
            "plot_title": self.plot_title.text().strip(),
            "point_size": self.point_size.value(),
            "opacity": self.opacity.value(),
            "cards": self.map.card_state(),
            "view": self.view,
            "title": self.custom_title,
        }

    def close_panel(self) -> None:
        if self.job is not None and self.job.running:
            self.job.cancel()
        self._unsubscribe()
        self._layouts.shutdown(wait=False, cancel_futures=True)
