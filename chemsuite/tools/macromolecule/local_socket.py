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

"""A :class:`~.link.Link` between two programs of one user, over a local socket.

One program listens (:class:`Listener`) and gives the other its *address*, a random name and a
password; the other one comes to it (:func:`connect`). Only this user's programs may open the
socket, and only the first to say the password is let in. The app does not listen yet: the table and
the viewer are still one program (``docs/ROADMAP.md`` §7.0l, S5).
"""

from __future__ import annotations

import logging
import secrets
from collections.abc import Callable

from PySide6.QtCore import QTimer
from PySide6.QtNetwork import QLocalServer, QLocalSocket

from .link import BridgeClosed, Carrier, Link

log = logging.getLogger(__name__)

CONNECT_MS = 5000


class SocketCarrier(Carrier):
    """*link*'s bytes over a connected *socket*."""

    def __init__(self, socket: QLocalSocket, link: Link) -> None:
        self._socket = socket
        self._link = link
        link.carry(self)
        socket.readyRead.connect(self._arrived)
        socket.disconnected.connect(self._lost)

    def send(self, data: bytes) -> None:
        self._socket.write(data)
        self._socket.flush()

    def wait(self, seconds: float) -> bool:
        socket = self._socket
        if not socket.bytesAvailable():
            if socket.state() != QLocalSocket.LocalSocketState.ConnectedState:
                return False
            if not socket.waitForReadyRead(int(seconds * 1000)):
                # (what the signal has read already, or a goodbye with its last words)
                return self._link.closed or bool(socket.bytesAvailable()) and self._read()
        return self._read()

    def later(self, run: Callable[[], None]) -> None:
        QTimer.singleShot(0, self._socket, run)

    def _read(self) -> bool:
        self._link.feed(self._socket.readAll().data())
        return True

    def _arrived(self) -> None:
        self._read()

    def _lost(self) -> None:
        if self._socket.bytesAvailable():
            self._read()
        self._link.close()

    def close(self) -> None:
        self._socket.disconnectFromServer()


class Listener:
    """Waits for one other program. *make* is given the password and makes this end's link;
    *met* is called with it once the other end has said the password."""

    def __init__(self, make: Callable[[str], Link], met: Callable[[Link], None]) -> None:
        self._make = make
        self._met = met
        self._password = secrets.token_hex(16)
        self._strangers: list[Link] = []
        self._server = QLocalServer()
        self._server.setSocketOptions(QLocalServer.SocketOption.UserAccessOption)
        self._server.newConnection.connect(self._visited)
        name = f"chemsuite-{secrets.token_hex(6)}"  # short: macOS allows about 100 characters
        if not self._server.listen(name):
            raise BridgeClosed(f"Could not open a local socket: {self._server.errorString()}")
        #: what the other program needs to come here
        self.address = f"{name}:{self._password}"

    def _visited(self) -> None:
        while self._server.hasPendingConnections():
            socket = self._server.nextPendingConnection()
            link = self._make(self._password)
            self._strangers.append(link)
            link.greeted = lambda link=link: self._let_in(link)
            link.on_close.append(lambda link=link: self._forget(link))
            SocketCarrier(socket, link)
            if socket.bytesAvailable():
                link.feed(socket.readAll().data())

    def _forget(self, link: Link) -> None:
        if link in self._strangers:
            self._strangers.remove(link)

    def _let_in(self, link: Link) -> None:
        self._forget(link)
        self.close()
        self._met(link)

    def close(self) -> None:
        """Let nobody (else) in."""
        self._server.close()
        for link in list(self._strangers):
            link.close()


def connect(address: str, link: Link) -> None:
    """Carry *link* to the program listening at *address*. Raises BridgeClosed."""
    name, _, password = address.partition(":")
    socket = QLocalSocket()
    socket.connectToServer(name)
    if not socket.waitForConnected(CONNECT_MS):
        raise BridgeClosed(f"The other chemsuite window is not there: {socket.errorString()}")
    SocketCarrier(socket, link)
    link.greet(password)
