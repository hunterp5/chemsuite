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
"""The viewer's middle, where the 3D view (or what stands in for it) shows: files dropped on it
from a file manager open as File ▸ Open… opens them."""

from __future__ import annotations

from PySide6.QtCore import QMimeData, Qt, Signal
from PySide6.QtWidgets import QStackedWidget

from chemsuite.apps.viewer.structure import io
from chemsuite.apps.viewer.workspace.file import is_session


def openable(mime: QMimeData) -> list[str]:
    """The structure and session files in what is dragged."""
    if not mime.hasUrls():
        return []
    paths = [url.toLocalFile() for url in mime.urls() if url.isLocalFile()]
    return [path for path in paths if is_session(path) or io.readable([path])]


class ViewStack(QStackedWidget):
    """The view's pages, which take dropped files. The pages take no drops of their own, so Qt
    hands this widget what is dragged over any of them."""

    #: the paths (list[str]) of the files dropped, those the viewer can open only
    filesDropped = Signal(list)

    def dragEnterEvent(self, event) -> None:
        if openable(event.mimeData()):
            # always a copy: a file manager may delete the file after a move
            event.setDropAction(Qt.DropAction.CopyAction)
            event.accept()
        else:
            event.ignore()

    def dropEvent(self, event) -> None:
        paths = openable(event.mimeData())
        if not paths:
            event.ignore()
            return
        event.setDropAction(Qt.DropAction.CopyAction)
        event.accept()
        self.filesDropped.emit(paths)
