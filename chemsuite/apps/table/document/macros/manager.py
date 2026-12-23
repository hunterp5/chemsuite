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
"""Data ▸ Macros ▸ Manage Macros…: the saved macros, and the steps of the one chosen.

Every change is saved as it is made. The dialog shows what the library holds, and reads it again
whenever any window changes it."""

from __future__ import annotations

import re
from collections.abc import Iterable
from dataclasses import replace
from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtCore import QSignalBlocker, QSize, Qt
from PySide6.QtGui import QIcon, QKeySequence, QShortcut
from PySide6.QtWidgets import (
    QAbstractItemView,
    QDialogButtonBox,
    QFileDialog,
    QListWidget,
    QListWidgetItem,
    QPushButton,
)

from chemsuite.apps.table.macros.columns import misplaced
from chemsuite.apps.table.macros.files import FILE_KINDS, files_of
from chemsuite.apps.table.macros.library import SHARED, write_shared
from chemsuite.apps.table.macros.model import ANY, Macro, Step
from chemsuite.ui.shell import ask
from chemsuite.ui.shell.glyphs import glyph
from chemsuite.ui.shell.look import control_height, warning_color
from chemsuite.ui.widgets.dialogs import ToolDialog, Unfit, inline

from .file_settings import StepFilesDialog
from .runner import knows
from .step_settings import edit_step

if TYPE_CHECKING:
    from .menu import Macros

FILE_FILTER = f"chemsuite macros (*{SHARED})"
#: a macro's id, and where in the macro as shown a step was
ROLE = Qt.ItemDataRole.UserRole
CHECK = Qt.ItemDataRole.CheckStateRole
#: columns named in a step's line before it says how many more there are
NAMED = 3


def made(step: Step) -> list[str]:
    """What the columns *step* adds are called."""
    return [step.called.get(name, name) for name in step.outputs if name not in step.inputs]


def line(at: int, step: Step) -> str:
    names = made(step)
    more = f" and {len(names) - NAMED} more" if len(names) > NAMED else ""
    return f"{at + 1}. {step.title}" + (f" → {', '.join(names[:NAMED])}{more}" if names else "")


class ManageMacrosDialog(ToolDialog):
    def __init__(self, macros: Macros) -> None:
        super().__init__(macros.window, "Manage Macros", guide="macros")
        self.macros = macros
        self.found: dict[str, Macro] = {}
        self.shown: Macro | None = None  # as the list of steps has it

        stage = self.workbench()
        section = self.section("")
        self.list = QListWidget()
        self.list.setMinimumHeight(260)
        section.wide(self.list)
        self.rename_button = self._button("Rename…", self.rename)
        self.export_button = self._button("Export…", self.export)
        self.delete_button = self._button("Delete", self.delete)
        of_macro = (self.rename_button, self.export_button, self.delete_button)
        section.wide(inline(*of_macro))

        self.steps = QListWidget()
        self.steps.setMinimumSize(420, 260)
        self.steps.setDragDropMode(QAbstractItemView.DragDropMode.InternalMove)
        stage.addWidget(self.steps, 1)
        self.edit_button = self._button("Edit Settings…", self.edit)
        self.files_button = self._button("Files…", self.edit_files)
        self.files_button.setToolTip("Choose the step's files, or ask for them on each run")
        self.remove_button = self._button("Delete Step", self.remove)
        of_step = (self.edit_button, self.files_button, self.remove_button)
        stage.addWidget(inline(*of_step, width=None))

        self.buttons.button(QDialogButtonBox.StandardButton.Cancel).setText("Close")
        for view, slot in ((self.list, self.delete), (self.steps, self.remove)):
            key = QShortcut(QKeySequence.StandardKey.Delete, view)
            key.setContext(Qt.ShortcutContext.WidgetShortcut)
            key.activated.connect(slot)
        self.list.currentItemChanged.connect(lambda *_: self._show_steps())
        self.steps.currentItemChanged.connect(lambda *_: self._update_buttons())
        self.steps.itemChanged.connect(self._ticked)
        self.steps.itemDoubleClicked.connect(lambda _item: self.edit())
        self.steps.model().rowsMoved.connect(self._moved)
        macros.changed.connect(self.reload)
        self.finished.connect(lambda _r: macros.changed.disconnect(self.reload))
        self.reload()

    @staticmethod
    def _button(text: str, slot) -> QPushButton:
        button = QPushButton(text)
        button.setAutoDefault(False)
        button.clicked.connect(lambda _c=False: slot())
        return button

    # -- showing the library ---------------------------------------------------------------------
    def reload(self) -> None:
        """Show what the library holds now, on the same macro and step."""
        chosen = self.macro_id()
        self.found = self.macros.saved_macros()
        ids = list(self.found)
        with QSignalBlocker(self.list):
            _resize(self.list, len(ids))
            for row, macro_id in enumerate(ids):
                self.list.item(row).setText(self.found[macro_id].name)
                self.list.item(row).setData(ROLE, macro_id)
            row = ids.index(chosen) if chosen in ids else min(self.list.currentRow(), len(ids) - 1)
            self.list.setCurrentRow(max(row, 0) if ids else -1)
        self._show_steps()

    def _show_steps(self) -> None:
        """The items are changed in place: this also runs from their own signals."""
        self.shown = self.found.get(self.macro_id() or "")
        steps = self.shown.steps if self.shown is not None else ()
        early = misplaced(steps)
        with QSignalBlocker(self.steps):
            _resize(self.steps, len(steps))
            for at, step in enumerate(steps):
                item = self.steps.item(at)
                item.setText(line(at, step))
                item.setData(ROLE, at)
                item.setFlags(
                    Qt.ItemFlag.ItemIsEnabled
                    | Qt.ItemFlag.ItemIsSelectable
                    | Qt.ItemFlag.ItemIsUserCheckable
                    | Qt.ItemFlag.ItemIsDragEnabled
                )
                on = Qt.CheckState.Checked if step.enabled else Qt.CheckState.Unchecked
                item.setData(CHECK, on)
                wrong = self._wrong(step, steps, early.get(at, {}))
                icon = glyph("warning", warning_color(self.palette())) if wrong else QIcon()
                item.setIcon(icon)
                item.setToolTip("\n".join(wrong or _columns(step)))
            if steps and self.steps.currentRow() < 0:
                self.steps.setCurrentRow(0)
        self._update_buttons()

    def _wrong(self, step: Step, steps: Iterable[Step], early: dict[str, int]) -> list[str]:
        if not knows(step, self.macros.find_tool):
            return ["This version of chemsuite has no such step"]
        steps = tuple(steps)
        return [
            f"“{steps[at].called.get(name, name)}” is made by step {at + 1}, which "
            + ("comes later" if steps[at].enabled else "is turned off")
            for name, at in early.items()
        ]

    def _update_buttons(self) -> None:
        for button in (self.rename_button, self.export_button, self.delete_button):
            button.setEnabled(self.shown is not None)
        step = self.step()
        self.remove_button.setEnabled(step is not None)
        self.edit_button.setEnabled(step is not None and self.editable(step))
        own = step is not None and step.kind in FILE_KINDS  # its settings are its files
        self.files_button.setEnabled(step is not None and not own and bool(files_of(step)))
        self.refresh()

    # -- what is chosen ----------------------------------------------------------------------------
    def macro_id(self) -> str | None:
        item = self.list.currentItem()
        return None if item is None else item.data(ROLE)

    def step(self) -> Step | None:
        at = self.steps.currentRow()
        steps = self.shown.steps if self.shown is not None else ()
        return steps[at] if 0 <= at < len(steps) else None

    def editable(self, step: Step) -> bool:
        known = bool(step.tool_id) and knows(step, self.macros.find_tool)
        return known or step.kind in FILE_KINDS

    # -- the macros --------------------------------------------------------------------------------
    def rename(self) -> None:
        macro_id, macro = self.macro_id(), self.shown
        if macro_id is None or macro is None:
            return

        def problem(name: str) -> str:
            same = name.casefold() == macro.name.casefold()
            return "" if same else self.macros.taken(name)

        name = ask.text(self, "Rename Macro", "Name", macro.name, action="Rename", problem=problem)
        if name is not None:
            self.macros.save(macro.renamed(name), macro_id)

    def delete(self) -> None:
        macro_id, macro = self.macro_id(), self.shown
        if macro_id is None or macro is None:
            return
        question = f"Delete the macro “{macro.name}”?"
        if ask.confirm(self, "Delete Macro", question, "Delete", risky=True):
            self.macros.forget(macro_id)

    def export(self) -> None:
        """The macro as a file for others, without the folders its files are in."""
        macro = self.shown
        if macro is None:
            return
        name = re.sub(r'[<>:"/\\|?*\x00-\x1f]', "_", macro.name)
        start = str(Path(self.macros.window._start_folder()) / f"{name}{SHARED}")
        text, _ = QFileDialog.getSaveFileName(self, "Export Macro", start, FILE_FILTER)
        if not text:
            return
        path = Path(text)
        if path.suffix.lower() != SHARED:
            path = path.with_name(f"{path.name}{SHARED}")
            replace_it = f"{path.name} already exists. Replace it?"
            if path.exists() and not ask.confirm(
                self, "Export Macro", replace_it, "Replace", risky=True
            ):
                return
        try:
            write_shared(path, macro)
        except OSError as err:
            ask.tell(self, "Export Macro", "The macro was not exported.", detail=str(err))
            return
        self.macros.say(f"Exported “{macro.name}” to {path.name}")

    # -- the steps ---------------------------------------------------------------------------------
    def _keep(self, steps: Iterable[Step]) -> None:
        """Save the macro shown with *steps*; one that is not saved is shown as it was."""
        macro_id, macro = self.macro_id(), self.shown
        if macro_id is None or macro is None:
            return
        if not self.macros.save(replace(macro, steps=tuple(steps)), macro_id):
            self.reload()

    def _ticked(self, item: QListWidgetItem) -> None:
        at, steps = self.steps.row(item), self.shown.steps if self.shown is not None else ()
        on = item.checkState() == Qt.CheckState.Checked
        if at < len(steps) and steps[at].enabled != on:
            self._keep(replace(s, enabled=on) if i == at else s for i, s in enumerate(steps))

    def _moved(self, *_args) -> None:
        steps = self.shown.steps if self.shown is not None else ()
        order = [self.steps.item(row).data(ROLE) for row in range(self.steps.count())]
        if sorted(order) == list(range(len(steps))):
            self._keep([steps[at] for at in order])

    def remove(self) -> None:
        step, at = self.step(), self.steps.currentRow()
        if step is None or self.shown is None:
            return
        question = f"Delete step {at + 1}, {step.title}?"
        if ask.confirm(self, "Delete Step", question, "Delete", risky=True):
            self._keep(s for i, s in enumerate(self.shown.steps) if i != at)

    def edit(self) -> None:
        step = self.step()
        if step is None or not self.editable(step):
            return
        if step.kind in FILE_KINDS:
            self.edit_files()
            return
        tool = self.macros.find_tool(step.tool_id)
        assert tool is not None and self.shown is not None
        others = {n: k for s in self.shown.steps for n, k in s.inputs.items() if k != ANY}
        try:
            dialog = edit_step(self.macros.window, tool, step, self._saver(step), others)
        except Unfit as err:
            title = f"The settings of {step.title} cannot be shown."
            ask.tell(self, "Edit Settings", title, detail=str(err))
            return
        self.macros.window.show_dialog(dialog)

    def edit_files(self) -> None:
        step = self.step()
        if step is not None and files_of(step):
            window = self.macros.window
            window.show_dialog(StepFilesDialog(window, step, self._saver(step)))

    def _saver(self, old: Step):
        """Puts a changed step where *old* is by then: the macro can change, and this dialog
        show another or be closed, while the step's own dialog is open."""
        macro_id, at = self.macro_id(), self.steps.currentRow()

        def save(new: Step) -> None:
            macro = self.macros.saved_macros().get(macro_id or "")
            steps = list(macro.steps) if macro is not None else []
            places = [i for i, step in enumerate(steps) if step == old]
            if macro is None or not places:
                text = f"{old.title} was changed or deleted meanwhile, so it was not saved."
                ask.tell(self.macros.window, "Save Step", text)
                return
            steps[at if at in places else places[0]] = new
            self.macros.save(replace(macro, steps=tuple(steps)), macro_id)

        return save

    # -- running it --------------------------------------------------------------------------------
    def problem(self) -> str:
        if self.shown is None:
            return "There are no macros." if not self.found else "Choose a macro."
        if self.macros.recorder.active:
            return "Stop the recording first."
        if self.macros.runner is not None:
            return "A macro is running."
        if not any(step.enabled for step in self.shown.steps):
            return "No step is turned on."
        return ""

    def verb(self) -> str:
        return "Run"

    def run(self):
        self.macros.run_saved(self.macro_id())


def _resize(view: QListWidget, count: int) -> None:
    while view.count() > count:
        view.takeItem(view.count() - 1)
    while view.count() < count:
        item = QListWidgetItem()
        item.setSizeHint(QSize(0, control_height()))  # no width of its own: long text is elided
        view.addItem(item)


def _columns(step: Step) -> list[str]:
    names = {"Uses": list(step.inputs), "Makes": made(step)}
    return [f"{word} {', '.join(found)}" for word, found in names.items() if found]


__all__ = ["FILE_FILTER", "ManageMacrosDialog"]
