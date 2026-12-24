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

"""The file a document is opened from or saved to, held so that no other document takes it."""

from __future__ import annotations

from pathlib import Path

from .locks import FileLock, lock_for


class HeldFile:
    """A document's own file (:attr:`path`, None for a new one), locked while it is."""

    def __init__(self) -> None:
        self.path: Path | None = None
        self._locks: dict[Path, FileLock] = {}

    def claim(self, path: Path) -> bool:
        """Take *path*, to open it or to save to it: False when another document has it, in this
        program or any other. It is held until :meth:`settle` or :meth:`unclaim`."""
        key = path.resolve()
        if key not in self._locks:
            lock = lock_for(path)
            if not lock.acquire():
                return False
            self._locks[key] = lock
        return True

    def unclaim(self) -> None:
        """Let go of what was claimed but neither opened nor saved to."""
        self.settle(self.path)

    def settle(self, path: Path | None) -> None:
        """*path* is the document's file now, and the only one it holds."""
        if path is not None:
            self.claim(path)
        self.path = path
        kept = path.resolve() if path is not None else None
        for key in [k for k in self._locks if k != kept]:
            self._locks.pop(key).release()
