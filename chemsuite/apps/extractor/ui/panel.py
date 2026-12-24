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

"""What extractor's window holds: a page to open a file from, then the article or patent that is
open; and its own status bar."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtWidgets import QLabel, QPushButton, QVBoxLayout, QWidget

from chemsuite.apps.extractor.pages.source import KINDS, is_source
from chemsuite.apps.extractor.workspace.document import Document
from chemsuite.apps.extractor.workspace.file import is_extraction
from chemsuite.ui.shell.job_host import JobHost
from chemsuite.ui.shell.jobs_ui import JobsIndicator
from chemsuite.ui.shell.log_window import JOBS, show_log
from chemsuite.ui.shell.look import mark_primary
from chemsuite.ui.widgets.file_stack import FileStack
from chemsuite.ui.widgets.panel import ToolPanel
from chemsuite.ui.widgets.status_strip import StatusStrip

from . import menubar


class Pages(FileStack):
    def takes(self, path: str) -> bool:
        return is_source(path) or is_extraction(path)


class ExtractorPanel(ToolPanel):
    tool_id = "extractor"

    def __init__(self, document: Document, jobs: JobHost, commands: menubar.Commands) -> None:
        super().__init__()
        self.document = document
        self.jobs = jobs
        self.status = StatusStrip()
        self.jobs_indicator = JobsIndicator(jobs.runner)
        self.jobs_indicator.clicked.connect(lambda: show_log(jobs.runner, JOBS))
        self.status.set_jobs(self.jobs_indicator)
        jobs.attach(self, lambda text, _ms: self.status.setText(text))
        self.open_button = QPushButton("Open…")
        self.open_button.setToolTip("An article's PDF, or a patent's zip from the USPTO")
        mark_primary(self.open_button)
        self.open_button.clicked.connect(lambda: commands[menubar.OPEN]())
        self.title_label = QLabel()
        self.title_label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        self.pages = Pages()
        self.pages.setAcceptDrops(True)
        self.pages.filesDropped.connect(lambda paths: commands[menubar.OPEN_FILES](paths))
        self.pages.addWidget(_centered(self.open_button))
        self.pages.addWidget(_centered(self.title_label))
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addWidget(self.pages, 1)
        layout.addWidget(self.status)
        self.menu_bar = menubar.build(self, commands)
        document.watch(self.refresh)
        self.refresh()

    def refresh(self) -> None:
        source = self.document.source
        self.pages.setCurrentIndex(0 if source is None else 1)
        self.title_label.setText(source.name if source is not None else "")
        self.status.set_detail(KINDS[source.kind] if source is not None else "")

    def close_panel(self) -> None:
        self.jobs.detach(self)
        super().close_panel()


def _centered(widget: QWidget) -> QWidget:
    page = QWidget()
    QVBoxLayout(page).addWidget(widget, 0, Qt.AlignmentFlag.AlignCenter)
    return page
