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
"""How the two chemsuite apps talk: each runs a local server, one per user, and asks the
other's.

A request is one line of JSON (``{"op": …, …}``) and so is its answer (``{"ok": true,
"result": …}`` or ``{"ok": false, "error": …}``). The server's name comes from the app's id and
its config folder, so a test with a config folder of its own never reaches a real app.

:func:`launch` starts the other app *detached*: it outlives the app that started it, so it does
not go through ``core.jobs.children`` (whose programs end when chemsuite quits).
"""

from __future__ import annotations

import hashlib
import json
import logging
import sys
from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any

from PySide6.QtCore import QObject, QProcess
from PySide6.QtNetwork import QLocalServer, QLocalSocket

log = logging.getLogger(__name__)

ASK_MS = 1500  # how long to wait for the other app: it answers from its event loop at once
MAX_LINE = 1 << 20  # a request is a path or two; anything this long is not one of ours
PING = "ping"

Handler = Callable[[Mapping[str, Any]], Any]


def server_name(app_id: str) -> str:
    """The local server's name for *app_id* and this user's config folder."""
    from .settings_hub import config_folder

    folder = str(config_folder().resolve()).encode()
    return f"{app_id}-{hashlib.sha256(folder).hexdigest()[:16]}"


class InstanceServer(QObject):
    """Answers the other app's requests: *handlers* by op, each given the request and
    returning what to answer (JSON-able). ``ping`` is answered by every server."""

    def __init__(self, app_id: str, handlers: Mapping[str, Handler], parent=None) -> None:
        super().__init__(parent)
        self.app_id = app_id
        self.handlers = {PING: lambda _request: app_id, **handlers}
        self._server = QLocalServer(self)
        self._server.setSocketOptions(QLocalServer.SocketOption.UserAccessOption)
        self._server.newConnection.connect(self._accept)
        self._buffers: dict[QLocalSocket, bytes] = {}

    def listen(self) -> bool:
        """Start answering. False when another instance of the app answers already (a name
        left by one that crashed is taken over)."""
        name = server_name(self.app_id)
        # asked first: on Windows a second process may listen under a name that is taken
        if ask(self.app_id, {"op": PING}) is not None:
            return False  # a live instance has the name
        if self._server.listen(name):
            return True
        QLocalServer.removeServer(name)  # a socket file left by an instance that crashed
        listening = self._server.listen(name)
        if not listening:
            log.warning("cannot listen as %s: %s", name, self._server.errorString())
        return listening

    @property
    def listening(self) -> bool:
        return self._server.isListening()

    def close(self) -> None:
        self._server.close()

    def _accept(self) -> None:
        while self._server.hasPendingConnections():
            socket = self._server.nextPendingConnection()
            self._buffers[socket] = b""
            socket.readyRead.connect(lambda s=socket: self._read(s))
            socket.disconnected.connect(lambda s=socket: self._forget(s))

    def _forget(self, socket: QLocalSocket) -> None:
        self._buffers.pop(socket, None)
        socket.deleteLater()

    def _read(self, socket: QLocalSocket) -> None:
        data = self._buffers.get(socket, b"") + bytes(socket.readAll().data())
        if b"\n" not in data:
            self._buffers[socket] = data
            if len(data) > MAX_LINE:
                socket.disconnectFromServer()
            return
        line = data.split(b"\n", 1)[0]
        self._buffers[socket] = b""
        socket.write(json.dumps(self._answer(line)).encode() + b"\n")
        socket.flush()
        socket.disconnectFromServer()

    def _answer(self, line: bytes) -> dict[str, Any]:
        try:
            request = json.loads(line)
        except ValueError:
            return {"ok": False, "error": "not JSON"}
        if not isinstance(request, dict):
            return {"ok": False, "error": "not a request"}
        handler = self.handlers.get(str(request.get("op")))
        if handler is None:
            return {"ok": False, "error": f"unknown op {request.get('op')!r}"}
        try:
            return {"ok": True, "result": handler(request)}
        except (OSError, ValueError, KeyError, TypeError) as error:  # a bad request: said
            log.exception("request %r failed", request.get("op"))
            return {"ok": False, "error": str(error)}


def ask(app_id: str, request: Mapping[str, Any], timeout_ms: int = ASK_MS) -> Any:
    """Send *request* to *app_id*'s server and return its result; None when the app is not
    running or does not answer in time. An answer saying the request failed raises
    ``RuntimeError``."""
    socket = QLocalSocket()
    socket.connectToServer(server_name(app_id))
    try:
        if not socket.waitForConnected(timeout_ms):
            return None
        socket.write(json.dumps(dict(request)).encode() + b"\n")
        if not socket.waitForBytesWritten(timeout_ms):
            return None
        data = b""
        while b"\n" not in data:
            if not socket.waitForReadyRead(timeout_ms) and not socket.bytesAvailable():
                return None
            data += bytes(socket.readAll().data())
            if len(data) > MAX_LINE:
                return None
        answer = json.loads(data.split(b"\n", 1)[0])
    except ValueError:
        return None
    finally:
        socket.abort()
    if not isinstance(answer, dict):
        return None
    if not answer.get("ok"):
        raise RuntimeError(str(answer.get("error") or "the other app refused the request"))
    return answer.get("result")


def launch(module: str, args: Sequence[str] = ()) -> bool:
    """Start ``python -m module args…`` with this interpreter, detached (it outlives this
    app). False when it could not be started."""
    started, _pid = QProcess.startDetached(str(gui_interpreter()), ["-m", module, *args])
    if not started:
        log.warning("could not start %s", module)
    return bool(started)


def gui_interpreter() -> Path:
    """This interpreter, as ``pythonw.exe`` on Windows when there is one (``python.exe``
    would open a console window beside the app)."""
    here = Path(sys.executable)
    if sys.platform == "win32" and here.name.lower() == "python.exe":
        windowed = here.with_name("pythonw.exe")
        if windowed.is_file():
            return windowed
    return here
