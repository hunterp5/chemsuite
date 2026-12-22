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

"""The table and the viewer as two programs finding each other.

A viewer with no table waits for one (:class:`Door`): it listens on a local socket and says where in
a claim (``claims.py``). A table (:class:`Companion`) comes to the viewer that has its session open,
or starts one and comes to that. Either may close, or die, without the other: the table then has no
viewer, and the viewer waits for a table again.
"""

from __future__ import annotations

import logging
import os
import secrets
import subprocess
import sys
import time
from collections.abc import Callable
from pathlib import Path
from typing import TYPE_CHECKING

from PySide6.QtCore import QTimer

from chemsuite.core.jobs import children
from chemsuite.core.mols import mol_to_blob
from chemsuite.macromolecule.structure.components import CcdCache

from . import claims
from .bridge import LigandRef, ViewerBridge
from .link import BridgeClosed, Link
from .local_socket import Listener, connect
from .remote import FORWARD, OPEN, SESSION, RemoteTable, RemoteViewer, viewer_calls

if TYPE_CHECKING:
    from .viewer_host import ViewerHost

log = logging.getLogger(__name__)

PROGRAM = "chemsuite.tools.macromolecule.program"
TABLE_PROGRAM = "chemsuite.app.main"
#: how a table names the viewer it starts
MEET = "--meet="
LOOK_MS = 100
#: how long a viewer may take to start (s): the first time after an update is slow
START_SECONDS = 90


# -- the viewer's side ---------------------------------------------------------------------------
class HostLigands(ViewerBridge):
    """The ligands of a viewer that is a program of its own."""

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


class Door:
    """Where a table comes in to *host*, one at a time. *id* is what the table that started this
    viewer calls it."""

    def __init__(self, host: ViewerHost, id: str = "") -> None:
        self._host = host
        self._started = claims.is_id(id)  # by a table, whose window it came up beside
        self._claim = claims.Waiting(id if self._started else secrets.token_hex(16))
        self._starting = _Wait()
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
            process = children.start_sibling(TABLE_PROGRAM, f"--tool=protein:{self._claim.id}")
        except OSError as error:
            failed(f"The table did not start: {error}")
            return
        self._starting.start(process, lambda: False,
                             lambda: failed("The table did not start: its log file says "
                                            "why"))  # fmt: skip

    def _gone(self) -> None:
        self._table = None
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


class _Wait:
    """Waits for a program just started: until *there*, or it has ended or takes too long."""

    def __init__(self) -> None:
        self._timer: QTimer | None = None

    @property
    def active(self) -> bool:
        return self._timer is not None

    def start(
        self,
        process: subprocess.Popen,
        there: Callable[[], bool],
        failed: Callable[[], None],
    ) -> None:
        self.stop()
        until = time.monotonic() + START_SECONDS
        timer = self._timer = QTimer()
        timer.setInterval(LOOK_MS)

        def look() -> None:
            if there():
                self.stop()
            elif process.poll() is not None or time.monotonic() > until:
                self.stop()
                failed()

        timer.timeout.connect(look)
        timer.start()

    def stop(self) -> None:
        if self._timer is not None:
            self._timer.stop()
            self._timer = None


# -- the table's side ----------------------------------------------------------------------------
def _launch(id: str) -> subprocess.Popen:
    """Start a viewer called *id*, a program that outlives this one."""
    return children.start_sibling(PROGRAM, MEET + id)


class Companion:
    """The viewer beside one table's document. *serve* makes the end of a link that answers for
    that table; *launch* starts a viewer with an id."""

    def __init__(
        self,
        serve: Callable[[], Link],
        *,
        launch: Callable[[str], subprocess.Popen] | None = None,
        changed: Callable[[], None] = lambda: None,
    ) -> None:
        self._serve = serve
        self._launch = launch or _launch
        self._changed = changed  # it came, went, or has another session file
        self.viewer: RemoteViewer | None = None
        #: the session file the viewer has open; kept once it is gone
        self.session = ""
        self._starting = _Wait()

    @property
    def is_starting(self) -> bool:
        return self._starting.active

    def find(self, session: str) -> bool:
        """Come to the viewer waiting with the file *session* open, if there is one."""
        wanted = _same(session)
        claim = next((c for c in claims.waiting() if c.session and _same(c.session) == wanted),
                     None)  # fmt: skip
        return claim is not None and self._come_to(claim)

    def start(self, failed: Callable[[str], None]) -> None:
        """Start a viewer and come to it once it is up; *failed* is told why it did not."""
        if self.viewer is not None or self.is_starting:
            return
        id = secrets.token_hex(16)
        try:
            process = self._launch(id)
        except OSError as error:
            failed(f"The Protein Viewer did not start: {error}")
            return

        def there() -> bool:
            if not any(claim.id == id for claim in claims.waiting()):
                return False
            if not self.meet(id):
                failed("The Protein Viewer started but does not answer")
            return True

        self._starting.start(process, there, lambda: failed(
            "The Protein Viewer did not start: its log file says why"))  # fmt: skip

    def meet(self, id: str) -> bool:
        """Come to the waiting viewer called *id*."""
        claim = next((c for c in claims.waiting() if c.id == id), None)
        return claim is not None and self._come_to(claim)

    def _come_to(self, claim: claims.Claim) -> bool:
        link = self._serve()
        try:
            connect(claim.address, link)
        except BridgeClosed as error:
            log.warning("could not come to the viewer: %s", error)
            link.close()
            return False
        self.join(link, claim.session)
        return True

    def join(self, link: Link, session: str) -> None:
        """The viewer is at the other end of *link*, with the file *session* open."""
        self._starting.stop()
        self.viewer = RemoteViewer(link, session=self._has_open)
        self.session = session
        link.on_close.append(self._gone)
        self._changed()

    def _has_open(self, session: str) -> None:
        if session != self.session:
            self.session = session
            self._changed()

    def _gone(self) -> None:
        self.viewer = None
        self._changed()

    def forward(self) -> None:
        """Bring the viewer's window to the front."""
        if self.viewer is not None:
            let_come_forward()
            self.viewer.link.tell(FORWARD)

    def open(self, session: str) -> None:
        """Have the viewer open the file *session*, asking there about what it has open."""
        if self.viewer is not None:
            let_come_forward()
            self.viewer.link.tell(OPEN, session)

    def close(self) -> None:
        """The table's document is closing: the viewer goes on without it."""
        self._starting.stop()
        if self.viewer is not None:
            self.viewer.link.close()


def _same(path: str) -> str:
    return os.path.normcase(str(Path(path).resolve()))


def let_come_forward() -> None:
    """Windows lets only the program in front put another there: let the next one that asks."""
    if sys.platform == "win32":
        import ctypes

        ctypes.windll.user32.AllowSetForegroundWindow(-1)  # any program
