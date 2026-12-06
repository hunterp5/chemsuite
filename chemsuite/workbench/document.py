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
"""One standalone viewer document: its structures, its protein workspace and the session file
it was opened from or saved to.

Qt-free: the window (:mod:`.window`) shows it, and saving runs in a job, the state captured on
the GUI thread first (:meth:`ViewerDocument.capture`).
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Any

from chemsuite.core.assets import Asset, AssetStore
from chemsuite.core.jobs import CancelToken
from chemsuite.macromolecule.workspace import file as session_file
from chemsuite.macromolecule.workspace.workspace import MacromoleculeWorkspace

KIND = "protein"
UNTITLED = "Untitled"


@dataclass(frozen=True)
class Snapshot:
    """What a save writes, taken on the GUI thread: the structures and the workspace's state."""

    assets: tuple[Asset, ...]
    state: Any
    window: dict[str, Any] | None
    revision: int
    checkpoint: object


class ViewerDocument:
    """The structures (an :class:`AssetStore` with its own undo stack) and the workspace."""

    def __init__(self, found: session_file.Session | None = None, path: Path | None = None):
        self.store = AssetStore()
        if found is not None:
            self.store.set_assets(a for a in found.assets if a.kind == KIND)
        self.workspace = MacromoleculeWorkspace(self.store, found.state if found else None)
        #: the window as the file saved it (geometry, panels), None when it saved none
        self.window: dict[str, Any] | None = found.window if found is not None else None
        #: the session file this document is, None until it is saved
        self.path = path
        self._saved_revision = self.workspace.revision
        self.store.history.mark_clean()

    @classmethod
    def read(cls, path: str | Path) -> ViewerDocument:
        """The session file at *path*. Raises ``SessionFileError`` or ``OSError``."""
        return cls(session_file.read(path), Path(path))

    @property
    def name(self) -> str:
        return self.path.name if self.path is not None else UNTITLED

    @property
    def empty(self) -> bool:
        """Nothing open and nothing to save: a new window's document, which an Open replaces."""
        return not self.store.assets and not self.modified

    @property
    def modified(self) -> bool:
        """Changed since it was opened or last saved: a structure edit, or a change to how they
        look, the reports, poses, alignments or pharmacophores."""
        return not self.store.history.is_clean or self.workspace.revision != self._saved_revision

    def attached(self, was_modified: bool) -> None:
        """A window has attached to the workspace (which counts as a change to it): unless the
        document had changes before, it is still as opened."""
        if not was_modified:
            self._saved_revision = self.workspace.revision

    def capture(self, window: dict[str, Any] | None = None) -> Snapshot:
        """What a save writes now (on the GUI thread: the workspace is not thread-safe)."""
        assets = tuple(a for a in self.store.assets.values() if a.kind == KIND)
        revision, checkpoint = self.workspace.revision, self.store.history.checkpoint()
        return Snapshot(assets, self.workspace.capture(), window, revision, checkpoint)

    @staticmethod
    def write(path: str | Path, snapshot: Snapshot, cancel: CancelToken | None = None) -> None:
        """Write *snapshot* to *path* (in a job)."""
        session_file.save(path, snapshot.assets, snapshot.state, cancel, window=snapshot.window)

    def mark_saved(self, path: str | Path, snapshot: Snapshot) -> None:
        """The save of *snapshot* to *path* is done: the document is that file, unchanged
        unless it changed while the save ran."""
        self.path = Path(path)
        self.window = snapshot.window
        self._saved_revision = snapshot.revision
        self.store.history.mark_clean(snapshot.checkpoint)

    def close(self) -> None:
        self.workspace.close()
