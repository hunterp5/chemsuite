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
"""The table's side of meeting a viewer (:mod:`.meeting`)."""

from __future__ import annotations

import logging
import os
import secrets
import subprocess
from collections.abc import Callable
from pathlib import Path

from chemsuite.bridge import claims
from chemsuite.bridge.front import let_come_forward
from chemsuite.bridge.link import BridgeClosed, Link
from chemsuite.bridge.local_socket import connect
from chemsuite.bridge.meeting import MEET, Starting
from chemsuite.bridge.remote import FORWARD, OPEN, RemoteViewer
from chemsuite.core import suite
from chemsuite.core.jobs import children

log = logging.getLogger(__name__)


def _launch(id: str) -> subprocess.Popen:
    """Start a viewer called *id*, a program that outlives this one."""
    return children.start_sibling(suite.VIEWER.module, MEET + id)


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
        self._starting = Starting()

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
