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

"""extractor's document: one article or patent, and the file it is saved in."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

from chemsuite.apps.extractor.pages.source import Source
from chemsuite.core.held_file import HeldFile


class Document:
    def __init__(self) -> None:
        self.source: Source | None = None
        self.file = HeldFile()
        #: which document this is: work begun on an earlier one is not applied to it
        self.generation = 0
        self._watchers: list[Callable[[], None]] = []

    @property
    def name(self) -> str:
        if self.file.path is not None:
            return self.file.path.name
        return self.source.name if self.source is not None else "Untitled"

    def watch(self, changed: Callable[[], None]) -> None:
        """Call *changed* when another article takes its place, or it is saved."""
        self._watchers.append(changed)

    def open(self, source: Source | None, path: Path | None) -> None:
        """Put *source* in place of what is here; *path* is the ``.csxt`` file it came from."""
        self.generation += 1
        self.source = source
        self._settled(path)

    def saved(self, path: Path) -> None:
        self._settled(path)

    def _settled(self, path: Path | None) -> None:
        self.file.settle(path)
        for changed in self._watchers:
            changed()

    def close(self) -> None:
        self._watchers.clear()
        self.file.settle(None)
