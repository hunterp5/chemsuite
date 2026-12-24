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

"""extractor's menu bar: File, Edit, Review, Extract, and the Log at the far right (in a
Window menu on macOS). The program adds Settings and Help."""

from __future__ import annotations

from collections.abc import Callable, Mapping
from typing import TYPE_CHECKING

from PySide6.QtCore import Qt
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import QMenuBar

from chemsuite.core.settings import EXTRACTOR_RECENT
from chemsuite.ui.shell import recent
from chemsuite.ui.shell.log_button import LogButton, as_menu_title
from chemsuite.ui.shell.log_window import show_log

if TYPE_CHECKING:
    from .panel import ExtractorPanel

NEW, OPEN, SAVE, SAVE_AS = "new", "open", "save", "save_as"
FIND, INSTALL = "find", "install"
EXPORT, TO_TABLE = "export", "to_table"
OPEN_FILES = "open_files"  # files dropped on the window, or chosen in Open Recent: (paths)
#: Accept, Reject, Clear Review, Edit Structure, Next and Previous. In the list, A, R and E do.
REVIEW_KEYS = ("Ctrl+Shift+Return", "Ctrl+Shift+Backspace", "Ctrl+Shift+U", "Ctrl+E", "Ctrl+Down",
               "Ctrl+Up")  # fmt: skip
Commands = Mapping[str, Callable[..., object]]


def build(panel: ExtractorPanel, commands: Commands) -> QMenuBar:
    bar = QMenuBar(panel)
    bar.hide()  # the window shows it
    menu = bar.addMenu("File")
    keys = QKeySequence.StandardKey
    menu.addAction("New", commands[NEW]).setShortcut(keys.New)
    menu.addAction("Open…", commands[OPEN]).setShortcut(keys.Open)
    before = menu.addMenu("Open Recent")
    before.aboutToShow.connect(
        lambda: recent.fill(
            before, EXTRACTOR_RECENT, lambda path: commands[OPEN_FILES]([str(path)])
        )
    )
    menu.addSeparator()
    save = menu.addAction("Save", commands[SAVE])
    save.setShortcut(keys.Save)
    save_as = menu.addAction("Save As…", commands[SAVE_AS])
    save_as.setShortcut(QKeySequence("Ctrl+Shift+S"))
    menu.addSeparator()
    export = menu.addAction("Export…", commands[EXPORT])
    export.setShortcut(QKeySequence("Ctrl+Shift+E"))
    to_table = menu.addAction("Open in Table…", commands[TO_TABLE])
    review = panel.review
    edit = bar.addMenu("Edit")
    undo = edit.addAction("Undo", review.undo)
    undo.setShortcut(keys.Undo)
    redo = edit.addAction("Redo", review.redo)
    redo.setShortcut(keys.Redo)
    checks = bar.addMenu("Review")
    steps = [checks.addAction(title, slot) for title, slot in (
        ("Accept", review.accept), ("Reject", review.reject), ("Clear Review", review.clear_review),
        ("Edit Structure", review.edit), ("Next Structure", review.go_next),
        ("Previous Structure", review.go_back))]  # fmt: skip
    for action, key in zip(steps, REVIEW_KEYS, strict=True):
        action.setShortcut(QKeySequence(key))
    checks.insertSeparator(steps[3])
    extract = bar.addMenu("Extract")
    find = extract.addAction("Find Structures", commands[FIND])
    find.setShortcut(QKeySequence("Ctrl+Return"))
    extract.addSeparator()
    extract.addAction("Install Models from Folder…", commands[INSTALL])

    def refresh() -> None:
        for action in (save, save_as, find):
            action.setEnabled(panel.document.source is not None)
        for action in (*steps, export, to_table):
            action.setEnabled(bool(panel.document.findings.structures))
        history = panel.document.history
        undo.setText(f"Undo {history.undo_label}" if history.can_undo else "Undo")
        undo.setEnabled(history.can_undo)
        redo.setText(f"Redo {history.redo_label}" if history.can_redo else "Redo")
        redo.setEnabled(history.can_redo)

    panel.document.watch(refresh)
    refresh()
    log = QAction("Log", bar)
    log.triggered.connect(lambda: show_log(panel.jobs.runner))
    if bar.isNativeMenuBar():
        bar.addMenu("Window").addAction(log)
    else:
        button = LogButton(log, panel.jobs_indicator)
        button.setParent(bar)  # else nothing owns it, and it is gone with this function
        as_menu_title(button)
        bar.setCornerWidget(button, Qt.Corner.TopRightCorner)
    return bar
