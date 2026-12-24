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

"""One extractor: its document, its window and its jobs."""

from __future__ import annotations

from typing import TYPE_CHECKING

from chemsuite.apps.extractor.ui import menubar
from chemsuite.apps.extractor.ui.panel import ExtractorPanel
from chemsuite.apps.extractor.workspace.document import Document
from chemsuite.core.settings import EXTRACTOR_RECENT
from chemsuite.core.suite import EXTRACTOR
from chemsuite.ui.widgets.program import Program, ProgramWindow

from . import draw, export, files, find

if TYPE_CHECKING:
    from chemsuite.ui.shell.jobs import Job, JobRunner

TITLE = "Extractor"
#: the window: this share of the screen, centered on it
SHARE = 0.85


class ExtractorHost:
    def __init__(self, runner: JobRunner) -> None:
        self.document = Document()
        self.finding: Job | None = None  # the last search for structures
        self.drawing: Job | None = None  # the last page asked for
        self.program = Program(runner, EXTRACTOR, recents=EXTRACTOR_RECENT,
                               current=lambda: self.document.generation,
                               name=lambda: self.document.name)  # fmt: skip

    def open(self) -> ProgramWindow:
        commands = {
            menubar.NEW: lambda: files.new(self),
            menubar.OPEN: lambda: files.ask_and_open(self),
            menubar.OPEN_FILES: lambda paths: files.open_files(self, paths),
            menubar.SAVE: lambda: files.save(self),
            menubar.SAVE_AS: lambda: files.save_as(self),
            menubar.EXPORT: lambda: export.ask_and_export(self),
            menubar.TO_TABLE: lambda: export.ask_and_open(self),
            menubar.FIND: lambda: find.find(self),
            menubar.INSTALL: lambda: find.install(self),
        }
        panel = ExtractorPanel(self.document, self.program.jobs, commands,
                               lambda place, then: draw.draw(self, place, then))  # fmt: skip
        window = self.program.add_window(panel, TITLE, menu_bar=panel.menu_bar,
                                         on_close=panel.close_panel, status=panel.status,
                                         name=lambda: self.document.name,
                                         modified=lambda: self.document.modified)  # fmt: skip
        self.document.watch(window.retitle)
        frame = self.program.anchor.geometry()
        size = frame.size() * SHARE
        window.resize(size)
        window.move(frame.center() - window.rect().center())
        window.may_close = self._may_close
        return window

    def is_finding(self) -> bool:
        return self.finding in self.program.runner.active_jobs

    def _may_close(self) -> bool:
        if not files.may_leave(self):
            return False
        self.program.close_dialogs()
        for job in self.program.runner.active_jobs:
            job.cancel()
        self.document.close()
        return True

    def say(self, text: str) -> None:
        self.program.show_message(text)
