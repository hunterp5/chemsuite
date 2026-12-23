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
"""Data ▸ Macros in a document's window: recording, running and the saved macros, and what the
status bar shows of them."""

from __future__ import annotations

import logging
import weakref
from collections.abc import Callable, Iterable, Mapping
from pathlib import Path
from typing import TYPE_CHECKING

import shiboken6
from PySide6.QtCore import QObject, Qt, Signal
from PySide6.QtGui import QAction
from PySide6.QtWidgets import QDialog, QFileDialog, QHBoxLayout, QLabel, QMenu, QToolButton, QWidget

from chemsuite.apps.table.macros.files import questions
from chemsuite.apps.table.macros.library import Library, read_shared
from chemsuite.apps.table.macros.model import Macro, MacroError
from chemsuite.apps.table.model.table import Table
from chemsuite.core.wording import plural
from chemsuite.ui.shell import ask, commands
from chemsuite.ui.shell.log_button import dot
from chemsuite.ui.shell.look import error_color
from chemsuite.ui.shell.settings_hub import config_folder, settings_hub
from chemsuite.ui.widgets.dialogs import ToolDialog

from ..column_dialogs import COLUMN_TOOLS
from ..tool_api import Tool
from .manager import FILE_FILTER, ManageMacrosDialog
from .recorder import Recorder
from .run_dialog import RunMacroDialog, missing
from .runner import DONE, ERROR, MacroRunner, Outcome, knows

if TYPE_CHECKING:
    from ..main_window import MainWindow

log = logging.getLogger(__name__)
#: what a saved macro's command id starts with
COMMAND = "macro."
#: the name of a recording its window was closed on
KEPT = "Unfinished Recording"
#: how long a macro's result stays in the status bar (ms)
RESULT_MS = 10_000

#: every window's, so a macro saved in one is in the others' menus
_open: weakref.WeakSet[Macros] = weakref.WeakSet()


def library() -> Library:
    return Library(config_folder() / "macros")


def refresh_all() -> None:
    """Every open window's menu, after the library changed."""
    for macros in list(_open):
        if shiboken6.isValid(macros):
            macros.refresh()
        else:  # its window was destroyed without being closed
            _open.discard(macros)


class MacroStrip(QWidget):
    """In the status bar: the recording (a click stops it), or the running step."""

    def __init__(self, stop: Callable[[], None], cancel: Callable[[], None]) -> None:
        super().__init__()
        row = QHBoxLayout(self)
        row.setContentsMargins(0, 0, 0, 0)
        row.setSpacing(6)
        self.recording = QToolButton()
        self.step = QLabel()
        self.cancel = QToolButton()
        self.cancel.setText("Cancel")
        self.cancel.setToolTip("Stop the macro, keeping the finished steps")
        self.recording.clicked.connect(stop)
        self.cancel.clicked.connect(cancel)
        for button in (self.recording, self.cancel):
            button.setAutoRaise(True)
            button.setFixedHeight(self.fontMetrics().height() + 2)
        for widget in (self.recording, self.step, self.cancel):
            row.addWidget(widget)
        self.show_nothing()

    def show_nothing(self) -> None:
        self.hide()

    def _show(self, recording: bool) -> None:
        self.recording.setVisible(recording)
        self.step.setVisible(not recording)
        self.cancel.setVisible(not recording)
        self.show()

    def show_recording(self, recorder: Recorder) -> None:
        titles = [step.title for step in recorder.steps()]
        self.recording.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextBesideIcon)
        self.recording.setIcon(dot(error_color(self.palette()), self))
        self.recording.setEnabled(not recorder.stopping)
        self.recording.setText(
            "Finishing the last steps…" if recorder.stopping else f"Recording ({len(titles)})"
        )
        lines = ["Stop recording", *(f"{i}. {title}" for i, title in enumerate(titles, 1))]
        skipped = recorder.not_recorded()
        if skipped:
            lines.append(f"Not recorded: {', '.join(skipped)}")
        self.recording.setToolTip("\n".join(lines))
        self._show(True)

    def show_step(self, text: str) -> None:
        self.step.setText(text)
        self._show(False)


class Macros(QObject):
    """The macros of one document's window. *action* makes a registered command."""

    #: the library, or whether something records or runs here
    changed = Signal()

    def __init__(self, window: MainWindow, menu: QMenu, action: Callable[..., QAction]) -> None:
        super().__init__(window)
        self.window = window
        self.menu = menu
        self.recorder = Recorder(window)
        self.runner: MacroRunner | None = None
        self._stopped: MacroRunner | None = None  # the run Continue goes on with
        self.saved: dict[str, QAction] = {}
        self._names: dict[str, str] = {}
        #: the last problem's box (kept so it is not deleted while shown)
        self.problem_box: QDialog | None = None
        self.strip = MacroStrip(self.toggle_recording, self.cancel)
        window.statusBar().add_left(self.strip)

        self._record = action("macros.record", "Start &Recording", self.toggle_recording)
        self._discard = action("macros.discard", "&Discard Recording", self.discard)
        self._continue = action("macros.continue", "&Continue", self.carry_on)
        self._manage = action("macros.manage", "&Manage Macros…", self.manage)
        self._import = action("macros.import", "&Import…", self.import_file)
        menu.addActions([self._record, self._discard, self._continue])
        menu.addSeparator()
        menu.addActions([self._manage, self._import])
        self._end_of_saved = menu.addSeparator()
        menu.aboutToShow.connect(self.refresh)
        self.recorder.changed.connect(self._update)
        self.recorder.finished.connect(self._name_recording)
        _open.add(self)
        self.refresh()

    # -- the window tells ----------------------------------------------------------------------
    def attach(self, table: Table) -> None:
        self._stopped = None  # it was another document's
        self.recorder.attach(table)
        self._update()

    def watch(self, tool: Tool, opened: object) -> None:
        if isinstance(opened, ToolDialog):
            self.recorder.watch(tool, opened)

    def window_closing(self) -> None:
        """A recording is never lost with its window: it is saved under a name of its own."""
        steps = self.recorder.steps() if self.recorder.active else []
        if self.runner is not None:
            self.runner.cancel()
        self.recorder.discard()
        if steps:
            self.save(Macro(self._free_name(KEPT), tuple(steps)))
        _open.discard(self)

    # -- the menu --------------------------------------------------------------------------------
    def refresh(self) -> None:
        """Bring the saved macros in the menu up to date with the library."""
        found = library().macros()
        for macro_id in [i for i in self.saved if i not in found]:
            gone = self.saved.pop(macro_id)
            self.window._commands.pop(COMMAND + macro_id, None)
            commands.unregister(COMMAND + macro_id)
            self.menu.removeAction(gone)
            gone.deleteLater()
        self._names = {macro_id: macro.name for macro_id, macro in found.items()}
        for macro_id, name in self._names.items():
            commands.register(COMMAND + macro_id, name, "Data ▸ Macros")
            action = self.saved.get(macro_id)
            if action is None:
                action = self.saved[macro_id] = QAction(self.window)
                action.triggered.connect(lambda _c=False, i=macro_id: self.run_saved(i))
                self.window._commands[COMMAND + macro_id] = action
                commands.apply_shortcuts({COMMAND + macro_id: action}, settings_hub().settings)
            action.setText(name.replace("&", "&&"))
            self.menu.insertAction(self._end_of_saved, action)  # moves it there, in name order
        self._update()

    def _update(self) -> None:
        recording, running = self.recorder.active, self.runner is not None
        self._record.setText("Stop &Recording" if recording else "Start &Recording")
        self._record.setEnabled(not running and not self.recorder.stopping)
        self._discard.setVisible(recording)
        stopped = self._stopped
        self._continue.setVisible(stopped is not None)
        if stopped is not None and stopped.outcome is not None:
            step = stopped.outcome.step + 1
            self._continue.setText(f"&Continue “{stopped.macro.name}” from Step {step}")
        busy = recording or running
        for action in (self._continue, self._import, *self.saved.values()):
            action.setEnabled(not busy)
        self._manage.setEnabled(bool(self.saved) and not busy)
        if recording:
            self.strip.show_recording(self.recorder)
        elif not running:
            self.strip.show_nothing()
        self.changed.emit()

    # -- recording -------------------------------------------------------------------------------
    def toggle_recording(self) -> None:
        if self.recorder.active:
            self.recorder.stop()
        elif self.runner is None:
            self.recorder.start()

    def discard(self) -> None:
        if not self.recorder.steps() or ask.confirm(
            self.window, "Discard Recording", "Discard the recorded steps?", "Discard", risky=True
        ):
            self.recorder.discard()

    def _name_recording(self) -> None:
        steps, skipped = self.recorder.steps(), self.recorder.not_recorded()
        left_out = f"; not recorded: {', '.join(dict.fromkeys(skipped))}" if skipped else ""
        if not steps:
            self.recorder.discard()
            self.say(f"No steps were recorded{left_out}")
            return
        name = ask.text(self.window, "Save Macro", "Name", action="Save", problem=self.taken)
        if name is None:
            self.recorder.resume()
            return
        self.recorder.discard()
        if self.save(Macro(name, tuple(steps))):
            self.say(f"Saved “{name}”: {plural(len(steps), 'step')}{left_out}")

    # -- the library -----------------------------------------------------------------------------
    def taken(self, name: str) -> str:
        return f"There is already a macro named “{name}”." if self._has(name) else ""

    def _has(self, name: str) -> bool:
        return name.casefold() in {n.casefold() for n in self._names.values()}

    def _free_name(self, name: str) -> str:
        n, free = 2, name
        while self._has(free):
            n, free = n + 1, f"{name} ({n})"
        return free

    def save(self, macro: Macro, macro_id: str | None = None) -> bool:
        try:
            library().save(macro, macro_id)
        except OSError as err:
            log.warning("could not save the macro %r: %s", macro.name, err)
            ask.tell(self.window, "Save Macro", "The macro was not saved.", detail=str(err))
            return False
        refresh_all()
        return True

    def saved_macros(self) -> dict[str, Macro]:
        return library().macros()

    def forget(self, macro_id: str) -> None:
        library().delete(macro_id)
        refresh_all()

    def manage(self) -> None:
        for dialog in self.window._dialogs:
            if isinstance(dialog, ManageMacrosDialog):
                dialog.raise_()
                dialog.activateWindow()
                return
        self.window.show_dialog(ManageMacrosDialog(self))

    def import_file(self) -> None:
        """Add a macro from a file to the library; nothing in it is run."""
        path, _ = QFileDialog.getOpenFileName(
            self.window, "Import Macro", self.window._start_folder(), FILE_FILTER
        )
        if not path:
            return
        try:
            macro = read_shared(Path(path))
            unknown = [step.title for step in macro.steps if not knows(step, self.find_tool)]
            if unknown:
                raise MacroError(f"This version of chemsuite has no step “{unknown[0]}”.")
        except (OSError, MacroError) as err:
            title = f"{Path(path).name} was not imported."
            ask.tell(self.window, "Import Macro", title, detail=str(err))
            return
        macro = macro.renamed(self._free_name(macro.name))
        if self.save(macro):
            self.say(f"Imported “{macro.name}”: {plural(len(macro.steps), 'step')}")

    # -- running ---------------------------------------------------------------------------------
    def run_saved(self, macro_id: str) -> None:
        macro = library().macros().get(macro_id)
        if macro is None:
            self.refresh()
            self.say("That macro is no longer there")
            return
        self.run(macro)

    def run(self, macro: Macro) -> None:
        """Run *macro* here, asking first for the columns and files it needs."""
        if self.runner is not None or self.recorder.active:
            return
        table = self.window.workspace.table
        wanted = missing(macro, table)
        files = questions(macro)
        if wanted or files:
            self.window.show_dialog(
                RunMacroDialog(self.window, macro, wanted, table, files, self.begin)
            )
        else:
            self.begin(macro, {})

    def begin(self, macro: Macro, names: Mapping[str, str], replace: Iterable[Path] = ()) -> None:
        self._go(MacroRunner(self.window, macro, self.find_tool, names=names, replace=replace))

    def carry_on(self) -> None:
        """Go on with the run that stopped, at the step it stopped at."""
        stopped = self._stopped
        if stopped is not None and stopped.here():
            self._go(stopped.onward())

    def cancel(self) -> None:
        if self.runner is not None:
            self.runner.cancel()

    @staticmethod
    def find_tool(tool_id: str) -> Tool | None:
        from ..main_window import registered_tools

        tools = (*registered_tools(), *COLUMN_TOOLS)
        return next((tool for tool in tools if tool.id == tool_id), None)

    def _go(self, runner: MacroRunner) -> None:
        if self.runner is not None or self.recorder.active:
            return
        self.runner, self._stopped = runner, None
        runner.stepStarted.connect(self._step)
        runner.ended.connect(self._ended)
        log.info("running the macro %r", runner.macro.name)
        self._update()
        runner.start()

    def _step(self, at: int) -> None:
        if self.runner is not None:
            self.strip.show_step(self._where(self.runner.macro, at))

    @staticmethod
    def _where(macro: Macro, at: int) -> str:
        return f"Step {at + 1} of {len(macro.steps)}: {macro.steps[at].title}"

    def _ended(self, outcome: Outcome) -> None:
        runner, self.runner = self.runner, None
        if runner is None:
            return
        macro = runner.macro
        if outcome.state == DONE:
            text = f"“{macro.name}” finished: {plural(len(macro.steps), 'step')}"
        else:
            text = f"“{macro.name}” stopped at step {outcome.step + 1} of {len(macro.steps)}"
            if runner.here():
                self._stopped = runner
        log.info("%s%s", text, f": {outcome.problem}" if outcome.problem else "")
        self._update()
        self.say(text)
        if outcome.state == ERROR and not outcome.told:
            title = macro.steps[outcome.step].title
            box = ask.tell_prompt(
                self.window,
                "Macro Stopped",
                f"{text}, {title}.",
                detail=outcome.problem,
            )
            self.problem_box = box
            box.open()

    def say(self, text: str) -> None:
        self.window.show_message(text, RESULT_MS)


__all__ = ["MacroStrip", "Macros", "library"]
