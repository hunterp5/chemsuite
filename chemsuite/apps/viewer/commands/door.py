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
"""The viewer's side of meeting a table (:mod:`.meeting`)."""

from __future__ import annotations

import logging
import secrets
from collections.abc import Callable
from typing import TYPE_CHECKING

from PySide6.QtCore import QTimer

from chemsuite.apps.viewer.structure.components import CcdCache
from chemsuite.bridge import claims
from chemsuite.bridge.front import let_come_forward
from chemsuite.bridge.link import BridgeClosed, Link
from chemsuite.bridge.local_socket import Listener
from chemsuite.bridge.meeting import Starting
from chemsuite.bridge.protocols import LigandRef, PharmRef, ViewerBridge
from chemsuite.bridge.remote import FORWARD, OPEN, SESSION, RemoteTable, viewer_calls
from chemsuite.core import suite
from chemsuite.core.jobs import children
from chemsuite.core.mols import mol_to_blob

if TYPE_CHECKING:
    from .viewer_host import ViewerHost

log = logging.getLogger(__name__)


class HostLigands(ViewerBridge):
    """What a viewer that is a program of its own lets a table read: its ligands, and the
    pharmacophores its document keeps (which the table screens its rows by, H9)."""

    def __init__(self, host: ViewerHost) -> None:
        self._host = host

    def is_empty(self) -> bool:
        return self._host.document.is_empty

    def ligand_refs(self) -> list[LigandRef]:
        from .viewer_ligands import refs_in

        return refs_in(self._host.store.assets)

    def ligand(self, protein: str, label: str) -> bytes | None:
        from .viewer_ligands import mol_in

        ccd = CcdCache(self._host.cache_folder("ccd"), offline=True)
        found = mol_in(self._host.store.assets, LigandRef(protein, "", label), ccd)
        return mol_to_blob(found) if found is not None else None

    def pharmacophore_refs(self) -> list[PharmRef]:
        from .viewer_pharmacophores import refs_in

        return refs_in(self._host.workspace.pharmacophores, self._host.store.assets)

    def pharmacophore(self, protein: str, id: str) -> str | None:
        from .viewer_pharmacophores import json_in

        return json_in(self._host.workspace.pharmacophores, protein, id)


class Door:
    """Where a table comes in to *host*, one at a time. *id* is what the table that started this
    viewer calls it."""

    def __init__(self, host: ViewerHost, id: str = "") -> None:
        self._host = host
        self._started = claims.is_id(id)  # by a table, whose window it came up beside
        self._claim = claims.Waiting(id if self._started else secrets.token_hex(16))
        self._starting = Starting()
        self._listener: Listener | None = None
        self._table: Link | None = None
        self._session = self._named()
        self._ended = False
        host.document.changed.connect(self._renamed)
        host.start_table = self.start_table
        self.open()

    def open(self) -> None:
        """Wait for a table."""
        if self._ended or self._table is not None or self._listener is not None:
            return
        try:
            self._listener = Listener(self._link, self._met)
            self._claim.publish(self._listener.address, self._session)
        except (BridgeClosed, OSError) as error:  # it works alone all the same
            log.warning("no table can find this viewer: %s", error)

    def end(self) -> None:
        self._ended = True
        self._starting.stop()
        self._shut()
        self._claim.end()

    def _shut(self) -> None:
        self._claim.withdraw()
        if self._listener is not None:
            self._listener.close()
            self._listener = None

    def _link(self, password: str) -> Link:
        return Link(viewer_calls(HostLigands(self._host)), password=password)

    def _met(self, link: Link) -> None:
        self._table = link
        link.on_close.append(self._gone)
        table = RemoteTable(link)  # hearing from now on: its first wish may be here already
        table.when_told(FORWARD, self._forward)
        table.when_told(OPEN, self._open)
        # (once its greeting is dealt with)
        QTimer.singleShot(0, lambda: None if link.closed else self._attach(table))

    def _attach(self, table: RemoteTable) -> None:
        self._shut()
        link = table.link
        link.tell(SESSION, self._session)
        self._starting.stop()
        self._host.bridge.attach(table)
        self._host.table_came()

    def start_table(self, failed: Callable[[str], None]) -> None:
        """Start the table's program, which comes here; *failed* is told why it did not."""
        self.open()
        if self._listener is None:
            failed("The table cannot be reached from this viewer: its log file says why")
            return
        let_come_forward()
        try:
            process = children.start_sibling(suite.TABLE.module, f"--tool=protein:{self._claim.id}")
        except OSError as error:
            failed(f"The table did not start: {error}")
            return
        self._starting.start(process, lambda: False,
                             lambda: failed("The table did not start: its log file says "
                                            "why"))  # fmt: skip

    def _gone(self) -> None:
        self._table = None
        if self._ended:
            return
        window = self._host.program.window
        if self._started and self._host.document.is_empty and window is not None:
            QTimer.singleShot(0, window.close)  # nothing was opened in it: it ends with its table
            return
        QTimer.singleShot(0, self._reopen)

    def _reopen(self) -> None:
        self._shut()  # (one who left before it was attached: its door is used up)
        self.open()

    def _named(self) -> str:
        path = self._host.document.path
        return str(path) if path is not None else ""

    def _renamed(self) -> None:
        session = self._named()
        if session == self._session or self._ended:
            return
        self._session = session
        if self._table is not None:
            self._table.tell(SESSION, session)
        elif self._listener is not None:
            try:
                self._claim.publish(self._listener.address, session)
            except OSError as error:
                log.warning("no table can find this viewer: %s", error)

    def _forward(self) -> None:
        window = self._host.program.window
        if window is not None:
            window.bring_forward()

    def _open(self, path: str) -> None:
        from .session_files import open_session

        self._forward()
        if path and path != self._session:
            open_session(self._host, path)
