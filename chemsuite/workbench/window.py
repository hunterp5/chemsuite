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
"""A standalone viewer window: one session document, the workbench panel over it, its panels
docked beside it, and its own File, Settings and Help entries.

Each window is one session file (or an untitled one). Opening a session opens a new window, in
place of an empty one; closing a window with unsaved changes asks to save them; the app quits
with the last window (:func:`chemsuite.app.shell.startup.run`).
"""

from __future__ import annotations

import base64
import logging
from collections.abc import Callable, Iterable
from pathlib import Path

import shiboken6
from PySide6.QtCore import QByteArray, QUrl
from PySide6.QtGui import QAction, QCloseEvent, QDesktopServices
from PySide6.QtWidgets import QFileDialog, QMessageBox, QWidget

from chemsuite.app.shell import quitting
from chemsuite.app.shell.job_host import JobHost
from chemsuite.app.shell.jobs import QUICK, JobRunner
from chemsuite.app.widgets.docking.panel_window import PanelWindow
from chemsuite.app.widgets.panel import ToolPanel
from chemsuite.core import layout
from chemsuite.macromolecule.ui import menubar
from chemsuite.macromolecule.ui.panel import MacromoleculePanel
from chemsuite.macromolecule.workspace import file as session_file
from chemsuite.tools.macromolecule import common

from .document import ViewerDocument
from .host import StandaloneHost

log = logging.getLogger(__name__)

TITLE = "Macromolecule Viewer"
SESSION_FILTER = "Sessions (*.cspx)"
#: the window entry a session file keeps (see ``macromolecule/workspace/file.py``)
GEOMETRY, LAYOUT, PANELS, VIEWER = "geometry", "layout", "panels", "viewer"
#: the panel state the window keeps: the viewer's own columns and Sequence window
VIEWER_KEYS = ("columns", "sequence")

_windows: list[ViewerWindow] = []


def windows() -> list[ViewerWindow]:
    """The open viewer windows, oldest first."""
    return [w for w in _windows if shiboken6.isValid(w)]


def new_window(runner: JobRunner, document: ViewerDocument | None = None) -> ViewerWindow:
    """Open a window on *document* (a new, untitled one by default) and show it."""
    window = ViewerWindow(runner, document or ViewerDocument())
    _windows.append(window)
    window.show()
    window.restore_window()
    return window


class ViewerWindow(PanelWindow):
    def __init__(self, runner: JobRunner, document: ViewerDocument) -> None:
        # one document per window: the title reads it from the start (ToolWindow retitles)
        super().__init__(QWidget(), TITLE, name=lambda: f"{document.name}[*]")
        self.runner = runner
        self.document = document
        self.jobs = JobHost(
            self,
            runner,
            current=lambda: self.document,
            name=lambda: self.document.name,
            message=lambda text, ms: self.statusBar().showMessage(text, ms),
        )
        self.host = StandaloneHost(self)
        self._opening = 0  # session files being read for this window
        self._opened = False  # one of them opened (in a window of its own)
        was_modified = document.modified
        workspace = document.workspace
        self.panel = MacromoleculePanel(
            document.store,
            session=workspace.session(),
            commands=self._commands(),
            run=lambda label, work, done: self.host.run(
                label, work, done, lane=QUICK, background=True
            ),  # fmt: skip
            alignments=workspace.alignments,
            pharmacophores=workspace.pharmacophores,
        )
        self.setCentralWidget(self.panel)
        self.setMenuBar(self.panel.menu_bar)
        self.panel.menu_bar.show()
        _add_app_menus(self)
        self.panel.set_view_state(workspace.view)
        workspace.view_source = self.panel.view_state
        signals = self.panel.signals
        for signal in (signals.proteinsChanged, signals.sceneChanged):
            signal.connect(self.update_title)
        self._stops = [
            workspace.alignments.changed.connect(self.update_title),
            workspace.pharmacophores.changed.connect(self.update_title),
            workspace.runsChanged.connect(lambda *_: self.update_title()),
        ]
        self.statusBar()
        document.attached(was_modified)
        self.update_title()
        self.panel.setFocus()

    # -- the menu commands --------------------------------------------------------------------
    def _commands(self) -> dict[str, Callable[..., object]]:
        commands = common.commands(self.host)
        commands |= {
            menubar.NEW_WINDOW: lambda: new_window(self.runner),
            menubar.OPEN: self.open_dialog,
            menubar.RECENT: self._recent,
            menubar.SAVE_SESSION: self.save,
            menubar.SAVE_SESSION_AS: self.save_as,
            menubar.CLOSE_WINDOW: self.close,
        }
        return commands

    def _recent(self) -> list[tuple[str, Callable[[], object]]]:
        from chemsuite.app.shell.settings_hub import settings_hub

        paths = settings_hub().user.files.recent_sessions
        return [(Path(p).name, lambda p=p: self.open_paths([p])) for p in paths]

    def update_title(self, *_args) -> None:
        if shiboken6.isValid(self):
            self.retitle()
            self.setWindowModified(self.document.modified)

    # -- opening ------------------------------------------------------------------------------
    def open_dialog(self) -> None:
        both = f"Structures and sessions ({_patterns(common.FILE_FILTER)} *.cspx)"
        paths, _ = QFileDialog.getOpenFileNames(
            self, "Open", "", f"{both};;{common.FILE_FILTER};;{SESSION_FILTER}"
        )
        self.open_paths(paths)

    def open_paths(self, paths: Iterable[str | Path]) -> None:
        """Open each session file in a window of its own (this one, when it is empty) and add
        each structure file to this window's session."""
        paths = [str(p) for p in paths]
        others = [p for p in paths if not session_file.is_session(p)]
        for path in paths:
            if session_file.is_session(path):
                self.open_session(path)
        if others:
            common.open_protein(self.host, others)

    def open_session(self, path: str) -> None:
        """Read *path* in the background, then show it in a new window; a session already open
        is brought forward instead. An empty window closes once the sessions it was opening
        are all open (not before: closing it would cancel those still being read)."""
        for shown in windows():
            same = shown.document.path is not None and _same(shown.document.path, Path(path))
            if same:
                shown.bring_forward()
                return

        def work(job) -> ViewerDocument | str:
            try:
                return ViewerDocument.read(path)
            except (session_file.SessionFileError, OSError) as error:
                return str(error)

        def done(found: ViewerDocument | str) -> None:
            self._opening -= 1
            if isinstance(found, str):
                self.host.show_message(f"Could not open {Path(path).name}: {found}")
            else:
                _remember(path)
                new_window(self.runner, found)
                self._opened = True
            if self._opening == 0 and self._opened and self.document.empty:
                self.close()

        self._opening += 1
        self.jobs.run(f"Opening {Path(path).name}…", work, done)

    def restore_window(self) -> None:
        """Put the window back as the session file left it: size and place, its panels and
        their arrangement, the viewer's columns and Sequence window."""
        saved = self.document.window
        if not saved:
            return
        geometry = saved.get(GEOMETRY)
        if isinstance(geometry, str):
            try:
                self.restoreGeometry(QByteArray(base64.b64decode(geometry, validate=True)))
            except ValueError:
                log.warning("ignored a damaged window size in %s", self.document.name)
        viewer = saved.get(VIEWER)
        if isinstance(viewer, dict):
            self.panel.set_state({k: v for k, v in viewer.items() if k in VIEWER_KEYS})
        for entry in saved.get(PANELS) or []:
            self._restore_panel(entry)
        arrangement = layout.from_json(saved.get(LAYOUT))
        if arrangement is not None:
            self.panels.apply(arrangement)

    def _restore_panel(self, entry: object) -> None:
        if not isinstance(entry, dict):
            return
        reopen = _reopeners().get(str(entry.get("tool")))
        if reopen is None:
            return
        before = list(self.docks)
        try:
            reopen(self.host, dict(entry.get("state") or {}))
        except (KeyError, ValueError, TypeError):  # a damaged or outdated entry
            log.exception("failed to restore panel %r", entry)
            return
        added = [d for d in self.docks if d not in before]
        uid = entry.get("uid")
        if added and isinstance(uid, str) and uid:
            added[-1].setObjectName(uid)

    # -- saving -------------------------------------------------------------------------------
    def window_state(self) -> dict:
        """What the session file keeps of this window (see :meth:`restore_window`)."""
        panels = []
        for dock in self.docks:
            widget = dock.widget()
            if isinstance(widget, ToolPanel) and widget.tool_id in _reopeners():
                panels.append({"tool": widget.tool_id, "state": widget.state(),
                               "uid": dock.objectName()})  # fmt: skip
        viewer = {k: v for k, v in self.panel.state().items() if k in VIEWER_KEYS}
        geometry = base64.b64encode(bytes(self.saveGeometry().data())).decode("ascii")
        return {GEOMETRY: geometry, LAYOUT: layout.to_json(self.panels.capture()),
                PANELS: panels, VIEWER: viewer}  # fmt: skip

    def save(self, *, wait: bool = False) -> bool:
        """Save to the document's file (asked for when it has none). False when cancelled."""
        if self.document.path is None:
            return self.save_as(wait=wait)
        return self._save_to(self.document.path, wait=wait)

    def save_as(self, *, wait: bool = False) -> bool:
        start = str(self.document.path or "session.cspx")
        path, _ = QFileDialog.getSaveFileName(self, "Save Session As", start, SESSION_FILTER)
        if not path:
            return False
        if not session_file.is_session(path):
            path += session_file.SUFFIX
        return self._save_to(Path(path), wait=wait)

    def _save_to(self, path: Path, *, wait: bool) -> bool:
        workspace = self.document.workspace
        if workspace.view_source is not None:
            workspace.set_view(workspace.view_source())
        snapshot = self.document.capture(self.window_state())
        saved: list[bool] = []

        def work(job) -> None:
            ViewerDocument.write(path, snapshot, job.cancel_token)

        def done(_result) -> None:
            self.document.mark_saved(path, snapshot)
            _remember(str(path))
            self.update_title()
            self.host.show_message(f"Saved {path.name}")
            saved.append(True)

        self.jobs.run(f"Saving {path.name}…", work, done, wait=wait)
        return bool(saved) or not wait

    # -- closing ------------------------------------------------------------------------------
    def closeEvent(self, event: QCloseEvent) -> None:
        if not self._may_close():
            event.ignore()
            return
        self.host.close_dialogs()
        workspace = self.document.workspace
        if workspace.view_source == self.panel.view_state:
            workspace.view_source = None
        for stop in self._stops:
            stop()
        self.panel.close_panel()
        self.runner.cancel_all(self)
        if self in _windows:
            _windows.remove(self)
        super().closeEvent(event)
        self.document.close()
        quitting.window_closed(lambda: not windows())

    def _may_close(self) -> bool:
        question = quitting.jobs_question(self.runner, self, last=len(windows()) <= 1)
        if question is not None and not quitting.confirm(self, question):
            return False
        if not self.document.modified:
            return True
        answer = QMessageBox.question(
            self,
            TITLE,
            f"Save changes to {self.document.name} before closing?",
            QMessageBox.StandardButton.Save
            | QMessageBox.StandardButton.Discard
            | QMessageBox.StandardButton.Cancel,
            QMessageBox.StandardButton.Save,
        )
        if answer == QMessageBox.StandardButton.Save:
            return self.save(wait=True) and not self.document.modified
        return answer == QMessageBox.StandardButton.Discard


def _reopeners() -> dict[str, Callable[..., object]]:
    """The panels a session file reopens, by tool id: each takes the host and the saved state."""
    from chemsuite.tools.macromolecule import inspect_dialog, pharmacophore, prepare_dialog

    return {
        common.PREPARE_ID: prepare_dialog.open_report,
        common.INSPECT_ID: inspect_dialog.open_saved,
        common.PHARMACOPHORES_ID: pharmacophore.restore_pharmacophores,
    }


def _add_app_menus(window: ViewerWindow) -> None:
    """Settings and Help, which the table window has in its own menu bar."""
    from chemsuite.app.shell.error_report import show_log_folder
    from chemsuite.app.shell.settings_hub import PAGES

    bar = window.panel.menu_bar
    settings = bar.addMenu("Settings")
    for page, title in PAGES.items():
        action = settings.addAction(f"{title}…", lambda p=page: _open_settings(window, p))
        if page == "appearance":
            action.setShortcut("Ctrl+,")
    settings.addSeparator()
    settings.addAction("Log", lambda: _show_log(window.runner))
    settings.addAction("Log Folder", show_log_folder)
    help_menu = bar.addMenu("Help")
    help_menu.addAction("User Guide", lambda: _open_guide(window))
    about = help_menu.addAction("About", lambda: _about(window))
    about.setMenuRole(QAction.MenuRole.AboutRole)


def _open_settings(window: ViewerWindow, page: str) -> None:
    from chemsuite.app.shell.settings_dialog import SettingsDialog

    SettingsDialog(window, window.jobs, page).open()


_log_window: list = []


def _show_log(runner: JobRunner) -> None:
    from chemsuite.app.shell.log_window import LogWindow

    if not _log_window or not shiboken6.isValid(_log_window[0]):
        _log_window[:] = [LogWindow(runner)]
    _log_window[0].show()
    _log_window[0].raise_()


def _open_guide(window: ViewerWindow) -> None:
    from chemsuite.app.widgets.dialogs.kit import GUIDE

    if GUIDE.exists():
        QDesktopServices.openUrl(QUrl.fromLocalFile(str(GUIDE)))
    else:
        window.host.show_message("The user guide is not installed with this copy of chemsuite")


def _about(window: ViewerWindow) -> None:
    import chemsuite

    QMessageBox.about(
        window,
        f"About {TITLE}",
        f"<b>chemsuite {chemsuite.__version__}: {TITLE}</b><br>"
        "Structures, binding modes, preparation and docking.<br><br>"
        "Free software under the GNU General Public License, version 3 or later.<br>"
        "Built on RDKit, gemmi, Qt (PySide6) and NumPy.",
    )


def _remember(path: str) -> None:
    from chemsuite.app.shell.settings_hub import settings_hub
    from chemsuite.core.settings import add_recent_session

    settings_hub().update_quietly(lambda s: add_recent_session(s, str(Path(path).resolve())))


def _patterns(dialog_filter: str) -> str:
    return dialog_filter[dialog_filter.index("(") + 1 : dialog_filter.rindex(")")]


def _same(a: Path, b: Path) -> bool:
    try:
        return a.resolve() == b.resolve()
    except OSError:
        return False
