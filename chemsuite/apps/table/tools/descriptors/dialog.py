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
"""The Calculate Descriptors dialog."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QHBoxLayout,
    QLineEdit,
    QListWidget,
    QListWidgetItem,
    QPushButton,
    QTreeWidget,
    QTreeWidgetItem,
    QTreeWidgetItemIterator,
)

from chemsuite.apps.table.descriptors.catalog import (
    CATALOG,
    GROUPS,
    PKA_KEYS,
    SHAPE_GROUP,
    in_group,
)
from chemsuite.apps.table.descriptors.compute import compute_descriptors, pool_min_rows
from chemsuite.apps.table.document.tools import ToolContext
from chemsuite.core.jobs import Cancelled
from chemsuite.core.wording import plural
from chemsuite.ui.widgets.dialogs import (
    FIELD_WIDTH,
    Field,
    RowsChoice,
    ToolDialog,
    column_field,
)

KEY_ROLE = Qt.ItemDataRole.UserRole
#: the one group shown open; the others start folded
OPEN_GROUP = "Physicochemical"

#: what is ticked the first time the dialog opens in a session: nothing
DEFAULT_KEYS: tuple[str, ...] = ()
_last_keys: tuple[str, ...] = DEFAULT_KEYS  # remembered for the session


class DescriptorDialog(ToolDialog):
    def __init__(self, ctx: ToolContext) -> None:
        super().__init__(
            ctx.parent, "Calculate Descriptors", guide="calculate-descriptors-ctrlshiftd"
        )
        self.ctx = ctx
        stage = self.workbench()

        inputs = self.section("Input")
        self.structure = QComboBox()
        self.structure.addItems(ctx.structure_columns())
        default = ctx.default_structure_column()
        if default:
            self.structure.setCurrentText(default)
        inputs.row("Structures", self.structure)
        self.rows = inputs.row("Rows", RowsChoice(ctx))

        chosen = self.section("Descriptors")
        self.selected = QListWidget()
        self.selected.setFixedSize(FIELD_WIDTH, 260)
        self.selected.setUniformItemSizes(True)
        chosen.row(
            "Selected",
            self.selected,
            help="The descriptors ticked in the list. Double-click one to untick it.",
        )

        self.search = QLineEdit()
        self.search.setPlaceholderText("Find a descriptor")
        self.search.setClearButtonEnabled(True)
        self.tree = QTreeWidget()
        self.tree.setHeaderHidden(True)
        self.tree.setUniformRowHeights(True)
        self.tree.setMinimumSize(380, 360)
        self._fill_tree()
        row = QHBoxLayout()
        row.setSpacing(8)
        row.addWidget(self.search, 1)
        everything = QPushButton("All")
        everything.setToolTip("Tick every descriptor")
        none = QPushButton("None")
        none.setToolTip("Untick every descriptor")
        for button in (everything, none):
            button.setAutoDefault(False)
            row.addWidget(button)
        stage.addLayout(row)
        stage.addWidget(self.tree, 1)

        everything.clicked.connect(lambda: self.set_checked(CATALOG))
        none.clicked.connect(lambda: self.set_checked(()))
        self.search.textChanged.connect(self._filter)
        self.tree.itemChanged.connect(lambda *_: self._ticked())
        self.selected.itemDoubleClicked.connect(self._untick)
        self.rows.changed.connect(self.refresh)
        self.structure.currentIndexChanged.connect(lambda _i: self.refresh())
        self.recordable(
            structure=column_field(self.structure),
            rows=self.rows,
            descriptors=Field(self.chosen_keys, self.set_checked),
        )
        self.set_checked(_last_keys)

    # -- the list -----------------------------------------------------------------------------
    def _fill_tree(self) -> None:
        for group in GROUPS:
            parent = QTreeWidgetItem(self.tree, [group])
            parent.setFlags(
                parent.flags() | Qt.ItemFlag.ItemIsAutoTristate | Qt.ItemFlag.ItemIsUserCheckable
            )
            for spec in in_group(group):
                item = QTreeWidgetItem(parent, [spec.title])
                item.setData(0, KEY_ROLE, spec.key)
                item.setFlags(item.flags() | Qt.ItemFlag.ItemIsUserCheckable)
                item.setCheckState(0, Qt.CheckState.Unchecked)
                if spec.help:
                    item.setToolTip(0, spec.help)
            parent.setExpanded(group == OPEN_GROUP)

    def _items(self):
        iterator = QTreeWidgetItemIterator(self.tree)
        while iterator.value():
            item = iterator.value()
            if item.data(0, KEY_ROLE):
                yield item
            iterator += 1

    def set_checked(self, keys) -> None:
        wanted = set(keys)
        self.tree.blockSignals(True)
        for item in self._items():
            state = (
                Qt.CheckState.Checked
                if item.data(0, KEY_ROLE) in wanted
                else Qt.CheckState.Unchecked
            )
            item.setCheckState(0, state)
        self.tree.blockSignals(False)
        self._ticked()

    def _ticked(self) -> None:
        """Show what is ticked, whatever group is folded or filtered out."""
        self.selected.clear()
        for key in self.chosen_keys():
            item = QListWidgetItem(CATALOG[key].title, self.selected)
            item.setData(KEY_ROLE, key)
            item.setToolTip(CATALOG[key].help)
        self.refresh()

    def _untick(self, item: QListWidgetItem) -> None:
        gone = item.data(KEY_ROLE)
        self.set_checked([key for key in self.chosen_keys() if key != gone])

    def chosen_keys(self) -> list[str]:
        return [
            item.data(0, KEY_ROLE)
            for item in self._items()
            if item.checkState(0) == Qt.CheckState.Checked
        ]

    def _filter(self, text: str) -> None:
        needle = text.strip().casefold()
        for i in range(self.tree.topLevelItemCount()):
            group = self.tree.topLevelItem(i)
            shown = 0
            for j in range(group.childCount()):
                item = group.child(j)
                match = not needle or needle in (item.text(0) + " " + item.toolTip(0)).casefold()
                item.setHidden(not match)
                shown += match
            group.setHidden(shown == 0)
            # a search opens every group with a match; clearing it folds them again
            group.setExpanded(bool(shown) if needle else group.text(0) == OPEN_GROUP)

    # -- what will happen ---------------------------------------------------------------------
    def _rows(self) -> int:
        return len(self.rows.oids())

    def problem(self) -> str:
        if not self.structure.currentText():
            return "There is no structure column to calculate from."
        if not self.chosen_keys():
            return "Tick at least one descriptor."
        return ""

    def verb(self) -> str:
        count = len(self.chosen_keys())
        what = "Descriptor" if count == 1 else f"{count} Descriptors"
        return f"Calculate {what} for {self._rows():,} Rows"

    # -- running ------------------------------------------------------------------------------
    def run(self):
        return self.calculate(self.chosen_keys())

    def keep_settings(self) -> None:
        global _last_keys
        _last_keys = tuple(self.chosen_keys())

    def calculate(self, keys: list[str]):
        ctx = self.ctx
        name = self.structure.currentText()
        oids = self.rows.oids()
        # Workers parse unparsed cells; only the 3D shape descriptors need every conformer.
        if any(CATALOG[key].group == SHAPE_GROUP for key in keys):
            cells = ctx.structure_inputs(name, oids)
        else:
            cells = ctx.flat_structure_inputs(name, oids)
        pka = bool(PKA_KEYS.intersection(keys))

        def work(job):
            """``(rows done, {column: values})``."""
            executor = ctx.workers_for(len(cells), pool_min_rows(pka))
            try:
                columns = compute_descriptors(
                    cells, keys, executor=executor, progress=job.report, cancel=job.cancel_token
                )
            except Cancelled as stopped:  # keep the descriptors of the first rows
                if stopped.partial is None:
                    raise
                columns = stopped.partial
                first = len(next(iter(columns.values())))
                raise Cancelled((first, {CATALOG[k].title: columns[k] for k in keys})) from None
            return len(cells), {CATALOG[key].title: columns[key] for key in keys}

        def done(result) -> None:
            finished, columns = result  # fewer rows after a cancel
            done_oids = oids[:finished]
            names = ctx.apply_results(
                {name: (done_oids, values) for name, values in columns.items()},
                label=f"Calculate {plural(len(columns), 'descriptor')}",
            )
            ctx.show_message(
                f"Added {plural(len(names), 'column')} for {plural(len(done_oids), 'row')}"
            )

        return ctx.run("Calculating descriptors…", work, done, keep_partial=True, counted=True)
