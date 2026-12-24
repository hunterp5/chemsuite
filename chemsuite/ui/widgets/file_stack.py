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

"""The pages of a program's one window, which take files dragged in from a file manager."""

from __future__ import annotations

from PySide6.QtCore import QMimeData, Qt, Signal
from PySide6.QtWidgets import QStackedWidget


class FileStack(QStackedWidget):
    """The pages take no drops of their own, so Qt hands this widget what is dragged over any of
    them. A subclass says which files it opens (:meth:`takes`)."""

    #: the paths (list[str]) of the files dropped, those the program can open only
    filesDropped = Signal(list)

    def takes(self, path: str) -> bool:
        raise NotImplementedError

    def _openable(self, mime: QMimeData) -> list[str]:
        if not mime.hasUrls():
            return []
        paths = [url.toLocalFile() for url in mime.urls() if url.isLocalFile()]
        return [path for path in paths if self.takes(path)]

    def dragEnterEvent(self, event) -> None:
        if self._openable(event.mimeData()):
            # always a copy: a file manager may delete the file after a move
            event.setDropAction(Qt.DropAction.CopyAction)
            event.accept()
        else:
            event.ignore()

    def dropEvent(self, event) -> None:
        paths = self._openable(event.mimeData())
        if not paths:
            event.ignore()
            return
        event.setDropAction(Qt.DropAction.CopyAction)
        event.accept()
        self.filesDropped.emit(paths)
