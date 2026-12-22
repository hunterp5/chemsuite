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

"""Data ▸ Lists: save selections under a name, bring them back, and manage the names."""

from __future__ import annotations

from collections.abc import Callable

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QDialog,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QMenu,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.apps.table.model.lists import RowLists
from chemsuite.apps.table.model.selection import Selection
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table.filters import OidFilter
from chemsuite.core.wording import plural
from chemsuite.ui.shell import ask

FILTER_KEY = "list"
ORIGIN = "lists"
LEFT = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
RIGHT = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter


class ListActions:
    """The commands behind the Lists menu, for one workspace."""

    def __init__(
        self,
        parent: QWidget,
        table: Table,
        selection: Selection,
        lists: RowLists,
        show_message: Callable[[str], None],
        visible: Callable[[], np.ndarray] | None = None,
    ) -> None:
        self.parent = parent
        self.table = table
        self.selection = selection
        self.lists = lists
        self.show_message = show_message
        #: the rows the table shows (after filters, searches and Show Only a List)
        self.visible = visible or (lambda: np.asarray(table.oids))

    # -- commands -----------------------------------------------------------------------------
    def add_selected(self) -> str | None:
        """Ask for a list name (new or existing) and add the selected rows to it."""
        oids = self.selection.as_array()
        if not len(oids):
            self.show_message("Select some rows first")
            return None
        return self._add(oids, "Selected")

    def add_visible(self) -> str | None:
        """Ask for a list name (new or existing) and add the rows the table shows to it."""
        oids = np.asarray(self.visible())
        if not len(oids):
            self.show_message("No rows are shown")
            return None
        return self._add(oids, "Visible")

    def _add(self, oids: np.ndarray, which: str) -> str | None:
        name = ask.choose(
            self.parent,
            "Add to List",
            "List",
            self.lists.names,
            action=f"Add {plural(len(oids), f'{which} Row')}",
            new=True,
            help="Pick a list, or type a name to make a new one",
        )
        if name is None:
            return None
        added = self.lists.add(name, oids)
        self.show_message(f"Added {added:,} row(s) to “{name}” ({self.lists.count(name):,} rows)")
        return name

    def remove_selected(self) -> str | None:
        oids = self.selection.as_array()
        if not len(oids) or not len(self.lists):
            self.show_message("Select some rows first" if len(self.lists) else "No lists yet")
            return None
        name = ask.choose(
            self.parent,
            "Remove from List",
            "List",
            self.lists.names,
            action=f"Remove {plural(len(oids), 'Selected Row')}",
        )
        if name is None:
            return None
        removed = self.lists.remove(name, oids)
        self.show_message(f"Removed {removed:,} row(s) from “{name}”")
        return name

    def select(self, name: str, *, extend: bool = False) -> None:
        oids = self.lists.oids(name)
        if extend:
            self.selection.add(oids.tolist(), ORIGIN)
        else:
            self.selection.set(oids.tolist(), ORIGIN)
        shown = self.table.oids[self.table.view()]
        hidden = len(oids) - int(np.isin(oids, shown).sum())
        message = f"Selected {len(oids):,} row(s) from “{name}”"
        self.show_message(message + (f"; {hidden:,} hidden by filters" if hidden else ""))

    def show_only(self, name: str) -> None:
        oids = frozenset(self.lists.oids(name).tolist())
        self.table.set_filter(FILTER_KEY, OidFilter(oids, label=name))
        self.show_message(f"Showing only “{name}”")

    def show_all(self) -> None:
        if FILTER_KEY in self.table.filters:
            self.table.set_filter(FILTER_KEY, None)

    def manage(self) -> ManageListsDialog:
        dialog = ManageListsDialog(self, self.parent)
        dialog.open()
        return dialog

    # -- menu ---------------------------------------------------------------------------------
    def fill_menu(self, menu: QMenu, add_actions, remove_action) -> None:
        """Rebuild *menu* (called just before it shows): *add_actions* (Add Selected, Add
        Visible), then *remove_action*, then the lists."""
        menu.clear()
        menu.addActions(list(add_actions))
        menu.addAction(remove_action)
        remove_action.setEnabled(bool(len(self.lists)))
        menu.addSeparator()
        if not len(self.lists):
            menu.addAction("No lists").setEnabled(False)
        for name in self.lists.names:
            sub = menu.addMenu(f"{name} ({self.lists.count(name):,})")
            sub.addAction("Select Rows").triggered.connect(lambda _c=False, n=name: self.select(n))
            sub.addAction("Add to Selection").triggered.connect(
                lambda _c=False, n=name: self.select(n, extend=True)
            )
            sub.addAction("Show Only These Rows").triggered.connect(
                lambda _c=False, n=name: self.show_only(n)
            )
        menu.addSeparator()
        if FILTER_KEY in self.table.filters:
            menu.addAction("Stop Showing Only a List").triggered.connect(
                lambda _c=False: self.show_all()
            )
        manage = menu.addAction("Manage Lists…")
        manage.setEnabled(bool(len(self.lists)))
        manage.triggered.connect(lambda _c=False: self.manage())


class ManageListsDialog(QDialog):
    def __init__(self, actions: ListActions, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Manage Lists")
        self.actions = actions
        self.lists = actions.lists
        self.view = QTableWidget(0, 2)
        for column, (title, align) in enumerate((("List", LEFT), ("Rows", RIGHT))):
            heading = QTableWidgetItem(title)
            heading.setTextAlignment(align)
            self.view.setHorizontalHeaderItem(column, heading)
        self.view.verticalHeader().hide()
        self.view.verticalHeader().setDefaultSectionSize(26)
        self.view.setShowGrid(False)
        self.view.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.view.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.view.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.view.setTabKeyNavigation(False)
        header = self.view.horizontalHeader()
        header.setHighlightSections(False)
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        header.setSectionResizeMode(1, QHeaderView.ResizeMode.Fixed)
        header.resizeSection(1, 90)
        self.rename_button = QPushButton("Rename…")
        self.delete_button = QPushButton("Delete")
        self.select_button = QPushButton("Select Rows")
        close = QPushButton("Close")
        buttons = QVBoxLayout()
        buttons.setSpacing(8)
        for button in (self.select_button, self.rename_button, self.delete_button):
            button.setAutoDefault(False)
            buttons.addWidget(button)
        buttons.addStretch(1)
        across = QHBoxLayout()
        across.setSpacing(12)
        across.addWidget(self.view, 1)
        across.addLayout(buttons)
        rule = QFrame()
        rule.setFrameShape(QFrame.Shape.HLine)
        rule.setFrameShadow(QFrame.Shadow.Plain)
        rule.setEnabled(False)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(20, 20, 20, 16)
        layout.setSpacing(12)
        layout.addLayout(across, 1)
        layout.addWidget(rule)
        layout.addWidget(close, 0, Qt.AlignmentFlag.AlignRight)
        self.resize(460, 340)

        self.rename_button.clicked.connect(self.rename_current)
        self.delete_button.clicked.connect(self.delete_current)
        self.select_button.clicked.connect(self.select_current)
        self.view.itemDoubleClicked.connect(lambda *_: self.select_current())
        self.view.currentItemChanged.connect(lambda *_: self._update_buttons())
        close.clicked.connect(self.accept)
        self._unsubscribe = self.lists.subscribe(self.reload)
        self.finished.connect(lambda _r: self._unsubscribe())
        self.reload()

    def reload(self) -> None:
        current = self.current_name()
        names = self.lists.names
        self.view.setRowCount(len(names))
        for row, name in enumerate(names):
            count = QTableWidgetItem(f"{self.lists.count(name):,}")
            count.setTextAlignment(RIGHT)
            self.view.setItem(row, 0, QTableWidgetItem(name))
            self.view.setItem(row, 1, count)
        if names:
            self.view.selectRow(names.index(current) if current in names else 0)
        self._update_buttons()

    def current_name(self) -> str | None:
        item = self.view.item(self.view.currentRow(), 0)
        return None if item is None else item.text()

    def _update_buttons(self) -> None:
        on = self.current_name() is not None
        for button in (self.rename_button, self.delete_button, self.select_button):
            button.setEnabled(on)

    def rename_current(self) -> None:
        old = self.current_name()
        if old is None:
            return

        def problem(new: str) -> str:
            taken = new != old and new in self.lists
            return f"There is already a list “{new}”." if taken else ""

        new = ask.text(self, "Rename List", "Name", old, action="Rename", problem=problem)
        if new is not None:
            self.lists.rename(old, new)
            self._select_name(new)

    def delete_current(self) -> None:
        name = self.current_name()
        if name is None:
            return
        if ask.confirm(
            self,
            "Delete List",
            f"Delete the list “{name}”?",
            "Delete",
            detail="Its rows stay in the table.",
            risky=True,
        ):
            self.lists.delete(name)

    def select_current(self) -> None:
        name = self.current_name()
        if name is not None:
            self.actions.select(name)

    def _select_name(self, name: str) -> None:
        if name in self.lists:
            self.view.selectRow(self.lists.names.index(name))
