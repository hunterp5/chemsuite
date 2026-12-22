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

"""The viewer's document: its structures, how they look and what was worked out about them, with
an undo stack and a session file (``.cspx``, :mod:`.file`) of their own."""

from __future__ import annotations

from collections.abc import Callable, Collection, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from chemsuite.core.assets import Asset, AssetStore, PutAsset
from chemsuite.core.locks import FileLock, lock_for

from .events import Event
from .file import Session
from .workspace import VERSION, MacromoleculeWorkspace


@dataclass(frozen=True, eq=False)
class Snapshot:
    """A document as it is now, to write in the background, and what marks it as saved."""

    assets: tuple[Asset, ...]
    state: Any
    checkpoint: object
    changes: int
    view: dict


class ViewerDocument:
    """*relabel* and *count_named* are the :class:`~.session.WorkbenchSession`'s."""

    def __init__(
        self,
        *,
        relabel: Callable[[str, Mapping[str, str], str], None] | None = None,
        count_named: Callable[[str, Collection[str]], int] | None = None,
        found: Session | None = None,
        path: Path | None = None,
    ) -> None:
        self.store = AssetStore()
        if found is not None:
            self.store.set_assets(found.assets)
        self.workspace = MacromoleculeWorkspace(
            self.store,
            found.state if found is not None else None,
            relabel=relabel,
            count_named=count_named,
        )
        #: the session file it was opened from or saved to, locked while it is
        self.path: Path | None = None
        self._locks: dict[Path, FileLock] = {}
        if path is not None and self.claim(path):
            self.path = path
        #: which document this is: work begun on an earlier one is not applied to it
        self.generation = 0
        #: emitted when it is saved, or another takes its place
        self.changed = Event()
        self._saved = self.workspace.changes

    @property
    def name(self) -> str:
        return self.path.name if self.path is not None else "Untitled"

    @property
    def is_empty(self) -> bool:
        """New and untouched: opening a file here loses nothing."""
        return self.path is None and not self.store.assets and not self.store.history.can_undo

    @property
    def is_modified(self) -> bool:
        """Changes worth saving (a new document's view settings alone are not)."""
        if self.is_empty:
            return False
        return not self.store.history.is_clean or self.workspace.revision != self._saved

    # -- its file -----------------------------------------------------------------------------
    def claim(self, path: Path) -> bool:
        """Take the file *path*, to open it here or to save to it: False when another document
        has it, in this program or any other. It is let go when another is opened or saved to,
        or by :meth:`unclaim`."""
        key = path.resolve()
        if key not in self._locks:
            lock = lock_for(path)
            if not lock.acquire():
                return False
            self._locks[key] = lock
        return True

    def unclaim(self) -> None:
        """Let go of what was claimed but neither opened nor saved to."""
        self._settle(self.path)

    def _settle(self, path: Path | None) -> None:
        """*path* is the document's file, and the only one it holds."""
        if path is not None:
            self.claim(path)
        self.path = path
        kept = path.resolve() if path is not None else None
        for key in [k for k in self._locks if k != kept]:
            self._locks.pop(key).release()

    def open(self, found: Session, path: Path | None) -> None:
        """Put what *found* holds in place of everything here, under *path*."""
        self.generation += 1  # first: what the viewer starts to build meanwhile is this one's
        here = dict(self.store.assets)
        self.workspace.clear()
        gone = [PutAsset(id, asset, None) for id, asset in here.items()]
        self.store.edit("Open", [*gone, *(PutAsset(a.id, None, a) for a in found.assets)])
        self.workspace.take(found.state or {"version": VERSION}, replace=True)
        self.store.history.clear()
        self._settle(path)
        self._saved = self.workspace.changes
        self.changed.emit()

    def snapshot(self) -> Snapshot:
        workspace = self.workspace
        return Snapshot(tuple(self.store.assets.values()), workspace.capture(),
                        self.store.history.checkpoint(), workspace.changes,
                        dict(workspace.live_view()))  # fmt: skip

    def mark_saved(self, saved: Snapshot, path: Path) -> None:
        """*saved* is now the file at *path*; what changed since stays unsaved."""
        self.store.history.mark_clean(saved.checkpoint)
        self._saved = saved.changes
        self.workspace.view = saved.view
        self._settle(path)
        self.changed.emit()

    def close(self) -> None:
        self._settle(None)
        self.workspace.close()
