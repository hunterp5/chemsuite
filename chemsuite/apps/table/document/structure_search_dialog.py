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
"""Edit ▸ Structure Search: the dialog that asks for a query and what to do with the matches
(filter, select or add to a list), run by the window's :class:`StructureSearcher`."""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QDialog,
    QDoubleSpinBox,
)

from chemsuite.apps.table.descriptors.fingerprints import DEFAULT_KIND, KINDS
from chemsuite.apps.table.model.lists import ListError
from chemsuite.apps.table.structures.structure_search import (
    MODES,
    QueryError,
    SearchResult,
    StructureQuery,
    parse_query,
)
from chemsuite.ui.widgets.dialogs import FIELD_WIDTH, RowsChoice, Segmented, ToolDialog

from ..grid.structure_search import QueryInput, describe_query, highlight_for, structure_columns

if TYPE_CHECKING:
    from .main_window import MainWindow

ACTIONS = {"show": "Filter", "select": "Select", "list": "Add to List"}


class StructureSearchDialog(ToolDialog):
    """Asks for a query and what to do with the matches; the search runs after OK."""

    def __init__(self, window: MainWindow, last: StructureQuery | None = None) -> None:
        super().__init__(window, "Structure Search", guide="structure-search-ctrlshiftm")
        self.window_ = window
        workspace = window.workspace
        self.table = workspace.table

        inputs = self.section("Input")
        self.column = QComboBox()
        self.column.addItems(structure_columns(self.table))
        current = window.current_column_name()
        if current in structure_columns(self.table):
            self.column.setCurrentText(current)
        inputs.row("Structures", self.column)
        self.query = QueryInput(self._current_structure, compact=True)
        self.query.setFixedWidth(FIELD_WIDTH)
        inputs.row(
            "Query",
            self.query,
            help="SMILES or SMARTS: type it, draw it, or use the structure in the current row.",
        )
        self.rows = inputs.row(
            "Rows",
            RowsChoice(workspace),
            help="A filter applies to every row (with the other filters), so it has no rows "
            "choice.",
        )
        self._inputs = inputs

        method = self.section("Method")
        self.mode = QComboBox()
        for key, title in MODES.items():
            self.mode.addItem(title, key)
        method.row("Search for", self.mode)
        self.stereo = QCheckBox("Match stereochemistry")
        method.row("Stereo", self.stereo)
        self.threshold = QDoubleSpinBox()
        self.threshold.setRange(0.05, 1.0)
        self.threshold.setSingleStep(0.05)
        self.threshold.setValue(0.7)
        method.row("At least", self.threshold, help="The lowest similarity that counts as a match.")
        self.fingerprint = QComboBox()
        for kind in KINDS.values():
            if kind.listed:
                self.fingerprint.addItem(kind.title, kind.key)
        self.fingerprint.setCurrentIndex(self.fingerprint.findData(DEFAULT_KIND))
        method.row("Fingerprint", self.fingerprint)
        self._method = method

        output = self.section("Output")
        self.then = Segmented(tuple(ACTIONS.items()))
        self.actions = self.then.buttons
        output.row(
            "Matches",
            self.then,
            help="Filter: show only the matches (adds a structure filter). Select: select "
            "them. Add to List: add them to a named list.",
        )
        self.list_name = QComboBox()
        self.list_name.setEditable(True)
        self.list_name.addItems(workspace.lists.names)
        self.list_name.setCurrentText(workspace.lists.names[0] if len(workspace.lists) else "")
        self.list_name.lineEdit().setPlaceholderText("List name")
        output.row("List", self.list_name)
        self.highlight = QCheckBox("Matched atoms in the table")
        self.highlight.setChecked(True)
        output.row("Highlight", self.highlight)
        self._output = output

        if last is not None:
            self.set_query(last)
        elif window.current_structure_text():
            self.query.use_current_row()
        self.query.changed.connect(self._update)
        self.mode.currentIndexChanged.connect(lambda _i: self._update())
        self.then.changed.connect(lambda _k: self._update())
        self.rows.changed.connect(lambda _k: self._update())
        self.column.currentIndexChanged.connect(lambda _i: self._update())
        self.list_name.editTextChanged.connect(lambda _t: self._update())
        self._update()

    def _current_structure(self) -> str:
        return self.window_.current_structure_text(self.column.currentText())

    # -- state --------------------------------------------------------------------------------
    def current_query(self) -> StructureQuery:
        return StructureQuery(
            self.query.text(),
            self.mode.currentData(),
            stereo=self.stereo.isChecked(),
            threshold=self.threshold.value(),
            fingerprint=self.fingerprint.currentData(),
        )

    def set_query(self, query: StructureQuery) -> None:
        self.query.set_text(query.text)
        self.mode.setCurrentIndex(self.mode.findData(query.mode))
        self.stereo.setChecked(query.stereo)
        self.threshold.setValue(query.threshold)
        index = self.fingerprint.findData(query.fingerprint)
        if index >= 0:
            self.fingerprint.setCurrentIndex(index)

    def action(self) -> str:
        return self.then.value()

    def _update(self) -> None:
        mode = self.mode.currentData()
        similar = mode == "similarity"
        self._method.set_row_visible(self.stereo, not similar)
        self._method.set_row_visible(self.threshold, similar)
        self._method.set_row_visible(self.fingerprint, similar)
        # A filter applies to every row (ANDed with the other filters), so no row choice.
        self._inputs.set_row_visible(self.rows, self.action() != "show")
        self._output.set_row_visible(self.list_name, self.action() == "list")
        self._output.set_row_visible(self.highlight, mode == "substructure")
        info, ok = describe_query(self.current_query())
        self.query.edit.setToolTip(info if ok else "")
        self.refresh()

    def problem(self) -> str:
        if not self.column.count():
            return "The table has no structure column."
        info, ok = describe_query(self.current_query())
        if not ok:
            return info
        if self.action() == "list" and not self.list_name.currentText().strip():
            return "Name the list to add the matches to."
        return ""

    def verb(self) -> str:
        if self.action() == "show":
            return "Search"
        return f"Search {len(self.rows.oids()):,} Rows"

    # -- running ------------------------------------------------------------------------------
    def accept(self) -> None:
        if self._problem():
            self.refresh()
            return
        if self.start():
            QDialog.accept(self)

    def start(self) -> bool:
        """Start the search; False (dialog stays open) when the query cannot be searched."""
        query = self.current_query()
        column = self.column.currentText()
        window = self.window_
        try:
            parse_query(query)
        except QueryError as err:
            self.report(str(err))
            return False
        window.remember_structure_query(query)
        highlight = self.highlight.isChecked() and query.mode == "substructure"
        action = self.action()
        if action == "show":
            card = window.filter_column(column, "structure")
            card.set_query(query, highlight=highlight)
            self.job = card.job
            return True
        workspace = window.workspace
        oids = None if self.rows.value() == "all" else self.rows.oids()
        list_name = self.list_name.currentText().strip()
        searcher = window.structure_searcher

        def done(searched: np.ndarray, result: SearchResult) -> None:
            hits = searched[result.hits]
            if highlight:
                searcher.highlight(column, highlight_for(query))
            if action == "select":
                workspace.selection.set(hits.tolist(), "structure search")
                message = f"Selected {len(hits):,} match(es) for {query.describe()}"
            else:
                try:
                    workspace.lists.add(list_name, hits)
                except ListError as err:
                    window.show_message(f"Could not add to “{list_name}”: {err}")
                    return
                message = f"Added {len(hits):,} match(es) for {query.describe()} to “{list_name}”"
            window.show_message(message, 8000)
            if self.job is not None:
                self.job.set_summary(message)

        self.job = searcher.start(column, query, done, oids=oids)
        return True


def open_structure_search(
    window: MainWindow, last: StructureQuery | None
) -> StructureSearchDialog | None:
    """Open the dialog, or say why not (the table has no structure column)."""
    table = window.workspace.table
    if not structure_columns(table):
        window.show_message("The table has no structure column")
        return None
    dialog = StructureSearchDialog(window, last)
    dialog.finished.connect(lambda _r: dialog.deleteLater())
    dialog.open()
    return dialog
