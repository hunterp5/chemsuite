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

"""An application of one window (the Protein Viewer, extractor) as a program: its start-up, its
window, and what a window needs (jobs, dialogs, panes, settings). Which application it is and what
it shows are handed to it: this module knows no command."""

from __future__ import annotations

import logging
from collections.abc import Callable, Sequence
from pathlib import Path
from typing import Any

import shiboken6
from PySide6.QtCore import QUrl
from PySide6.QtGui import QCloseEvent, QDesktopServices, QGuiApplication
from PySide6.QtWidgets import QDialog, QMenuBar, QStatusBar, QWidget

from chemsuite.core import layout
from chemsuite.core.suite import App
from chemsuite.ui.shell import ask, quitting, recent
from chemsuite.ui.shell.job_host import JobHost
from chemsuite.ui.shell.jobs import QUEUE, Job, JobRunner
from chemsuite.ui.shell.settings_hub import PAGES, cache_folder, settings_hub
from chemsuite.ui.shell.settings_tools import ToolsPage
from chemsuite.ui.widgets.panel import ToolPanel
from chemsuite.ui.widgets.panel_dock import PanelDock
from chemsuite.ui.widgets.panel_states import GEOMETRY, LAYOUT, UID, place, window_states
from chemsuite.ui.widgets.panel_window import PanelWindow

log = logging.getLogger(__name__)

RESULT_MS = 8000  # how long a finished job's message stays at the foot


class ProgramWindow(PanelWindow):
    """The program's one window: closing it asks first, then ends the program."""

    may_close: Callable[[], bool] = staticmethod(lambda: True)
    closed: Callable[[], None] = staticmethod(lambda: None)

    def closeEvent(self, event: QCloseEvent) -> None:
        if not self.may_close():
            event.ignore()
            return
        super().closeEvent(event)
        self.closed()


class Program:
    """The window's jobs, dialogs and panes, for the application *app*. *current* is what jobs
    work on: a result is dropped when it has changed meanwhile. *name* is the open document's,
    *recents* where the settings keep its recent files, and *tools* gives its External page."""

    def __init__(
        self,
        runner: JobRunner,
        app: App,
        *,
        recents: str,
        current: Callable[[], object],
        name: Callable[[], str],
        tools: Callable[[], type[ToolsPage]] = lambda: ToolsPage,
    ) -> None:
        self.app = app
        self.recents = recents
        self._tools = tools
        self.runner = runner
        #: owns the jobs and stands in for the window until there is one; never shown
        self.anchor = QWidget()
        self.anchor.setGeometry(QGuiApplication.primaryScreen().availableGeometry())
        self.jobs = JobHost(self.anchor, runner, current=current, name=name, message=None)
        self.window: ProgramWindow | None = None
        self._dialogs: list[QDialog] = []
        self._finishing: Job | None = None

    # -- jobs ---------------------------------------------------------------------------------
    def run(
        self,
        label: str,
        work: Callable[[Job], Any],
        on_done: Callable[[Any], None],
        *,
        lane: str = QUEUE,
        keep_partial: bool = False,
        background: bool = False,
        counted: bool | None = None,
    ) -> Job:
        holder: list[Job] = []

        def finish(result: Any) -> None:
            self._finishing = holder[0]
            try:
                on_done(result)
            finally:
                self._finishing = None

        # what is made ahead to draw checks for itself that it is still wanted
        job = self.jobs.run(label, work, finish, lane=lane, guard=not background,
                            keep_partial=keep_partial,
                            counted=keep_partial if counted is None else counted)  # fmt: skip
        job.background = background
        holder.append(job)
        return job

    def show_message(self, text: str) -> None:
        self.jobs.message(text, RESULT_MS)
        if self._finishing is not None:
            self._finishing.set_summary(text)

    # -- windows ------------------------------------------------------------------------------
    def front(self) -> QWidget:
        window = self.window
        return window if window is not None and shiboken6.isValid(window) else self.anchor

    def show_dialog(self, dialog: QDialog) -> QDialog:
        """Show a dialog without blocking the window; it closes with the document."""
        dialog.setModal(False)
        self._dialogs.append(dialog)
        dialog.finished.connect(
            lambda _r=0: dialog in self._dialogs and self._dialogs.remove(dialog)
        )
        dialog.show()
        dialog.raise_()
        dialog.activateWindow()
        return dialog

    def close_dialogs(self) -> None:
        for dialog in list(self._dialogs):
            if shiboken6.isValid(dialog):
                dialog.reject()
        self._dialogs.clear()

    def find_panel(self, tool_id: str, *, front: bool = True) -> QWidget | None:
        window = self.window
        if window is None or not shiboken6.isValid(window):
            return None
        shown = window.panel
        if isinstance(shown, ToolPanel) and shown.tool_id == tool_id:
            if front:
                window.bring_forward()
            return shown
        return window.find_panel(tool_id, front=front)

    def add_panel(self, widget: QWidget, title: str) -> PanelDock:
        assert self.window is not None
        return self.window.add_panel(widget, title)

    def add_window(
        self,
        widget: QWidget,
        title: str,
        *,
        menu_bar: QMenuBar | None,
        on_close: Callable[[], None] | None,
        status: QStatusBar | None,
        name: Callable[[], str],
        modified: Callable[[], bool] | None,
    ) -> ProgramWindow:
        before = self.window
        self.window = ProgramWindow(widget, title, name=name, menu_bar=menu_bar,
                                    on_close=on_close, status=status,
                                    modified=modified)  # fmt: skip
        if menu_bar is not None:
            self._add_menus(menu_bar)
        self.window.show()
        if before is not None and shiboken6.isValid(before):  # a program has one window
            before.may_close = lambda: True
            before.closed = lambda: None
            before.close()
        return self.window

    def panel_states(self) -> list[dict]:
        """What is saved of the window: its place, its panes and how they are arranged."""
        window = self.window
        return window_states(window) if window is not None and shiboken6.isValid(window) else []

    def restore_panels(
        self, saved: list, reopen: Callable[[str, dict], object], *, move: bool = False
    ) -> None:
        """Close the panes, then have *reopen* show each of *saved* (from :meth:`panel_states`)
        and arrange them as they were. With *move*, the window goes where it was too; else it
        keeps its place on the screen."""
        window = self.window
        if window is None or not shiboken6.isValid(window):
            return
        self.close_dialogs()
        window.panels.close_docks()
        arrangement = None
        for entry in saved:
            if not isinstance(entry, dict) or not isinstance(entry.get("tool"), str):
                continue
            there = list(window.docks)
            try:
                reopen(entry["tool"], dict(entry.get("state") or {}))
            except (KeyError, ValueError, TypeError):  # a damaged or outdated entry
                log.exception("failed to restore panel %r", entry)
                continue
            arrangement = layout.from_json(entry.get(LAYOUT)) or arrangement
            if move and isinstance(entry.get(GEOMETRY), str):
                place(window, entry[GEOMETRY])
            added = [dock for dock in window.docks if dock not in there]
            if added and isinstance(entry.get(UID), str):
                added[-1].setObjectName(entry[UID])
        if arrangement is not None:
            window.panels.apply(arrangement)

    def _add_menus(self, bar: QMenuBar) -> None:
        settings = bar.addMenu("Settings")
        for page in self.app.settings:
            settings.addAction(f"{PAGES[page]}…", lambda p=page: self.open_settings(p))
        about = bar.addMenu("Help")
        about.addAction("User Guide", self.open_guide)
        about.addAction("About chemsuite", self.show_about)

    def open_settings(self, page: str = "general") -> QDialog:
        from chemsuite.ui.shell.settings_dialog import SettingsDialog

        dialog = SettingsDialog(self.front(), self.jobs, page, app=self.app, tools=self._tools())
        dialog.open()
        return dialog

    def open_guide(self) -> None:
        from chemsuite.ui.widgets.dialogs.kit import GUIDE

        if GUIDE.exists():
            QDesktopServices.openUrl(QUrl.fromLocalFile(str(GUIDE)))
        else:
            self.show_message("The user guide is not installed with this copy of chemsuite")

    def show_about(self) -> None:
        ask.about(self.front())

    # -- the user's settings ------------------------------------------------------------------
    @staticmethod
    def options(key: str) -> dict:
        return dict(settings_hub().user.tool_options.get(key, {}))

    @staticmethod
    def set_options(key: str, values: dict) -> None:
        settings_hub().update_quietly(lambda s: s.tool_options.update({key: dict(values)}))

    def remember_files(self, paths: Sequence[str | Path]) -> None:
        recent.remember(self.recents, paths)

    @staticmethod
    def cache_folder(name: str) -> Path:
        return cache_folder() / name


def run(
    argv: list[str],
    app: App,
    start: Callable[[JobRunner, list[Path]], ProgramWindow],
    at_end: Callable[[], None] = lambda: None,
) -> int:
    """Run *app*'s program: *start* makes its window and opens the files *argv* names; *at_end*
    ends what the application itself keeps running."""
    from chemsuite.ui.shell.startup import bootstrap, finish

    qt, runner = bootstrap(argv, app.id)
    qt.setQuitOnLastWindowClosed(False)
    window = start(runner, [Path(arg) for arg in argv[1:] if not arg.startswith("-")])
    window.closed = quitting.close_everything  # the Log and any dialog go with it
    code = qt.exec()
    at_end()
    return finish(runner, code)
