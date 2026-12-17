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
"""The table app's side of the bridge from the standalone viewer: it answers the viewer's
requests (which documents are open; take this file into one of them, or into a new one) and
opens files a tool takes (``Tool.opens``, such as session files) from File ▸ Open too.

The app never imports a tool: a file goes to the registered tool whose ``opens`` names its
suffix, and the tool's ``receive`` takes it.
"""

from __future__ import annotations

import logging
from collections.abc import Mapping
from pathlib import Path
from typing import TYPE_CHECKING, Any

import shiboken6

from ..shell import instance
from ..shell.startup import TABLE_APP
from .tools import Tool, ToolContext

if TYPE_CHECKING:
    from .main_window import MainWindow

log = logging.getLogger(__name__)

NEW = "new"  # a request's "into": a new document window

_server: list[instance.InstanceServer] = []


def serve() -> instance.InstanceServer:
    """Start answering the viewer (once per process). A second chemsuite running beside the
    first leaves the first to answer."""
    if not _server:
        server = instance.InstanceServer(TABLE_APP, {"documents": documents, "receive": take})
        if not server.listen():
            log.info("another chemsuite answers the viewer")
        _server.append(server)
    return _server[0]


def _windows() -> list[MainWindow]:
    from . import main_window

    return [w for w in main_window._windows if shiboken6.isValid(w)]


def window_id(window: MainWindow) -> str:
    return str(id(window))


def documents(_request: Mapping[str, Any] | None = None) -> list[dict[str, str]]:
    """The open document windows, as the viewer's Send menu lists them."""
    return [{"id": window_id(w), "name": w.document_name} for w in _windows()]


def take(request: Mapping[str, Any]) -> str:
    """``receive``: take the file at ``path`` into the window ``into`` names, or into a new
    window (``into`` is ``"new"``, or names a window that has closed). Returns the name of
    the document it went to."""
    path = Path(str(request["path"]))
    if not path.is_file():
        raise ValueError(f"no such file: {path.name}")
    windows = _windows()
    into = str(request.get("into") or NEW)
    target = next((w for w in windows if window_id(w) == into), None)
    if target is None:
        target = empty_window(windows)
    if not deliver(target, path):
        raise ValueError(f"chemsuite cannot take {path.name}")
    _raise(target)
    return target.document_name


def empty_window(windows: list[MainWindow]) -> MainWindow:
    """An empty, unchanged window to receive into: one that is open, else a new one."""
    for window in windows:
        if window.workspace.is_empty and not window.workspace.is_modified:
            return window
    return windows[0].new_window()


def tool_for(path: Path) -> Tool | None:
    """The registered tool that takes files like *path*, if any."""
    from .main_window import registered_tools

    suffix = path.suffix.lower()
    for tool in registered_tools():
        if suffix in tool.opens and tool.receive is not None and not tool.missing():
            return tool
    return None


def deliver(window: MainWindow, path: Path) -> bool:
    """Hand *path* to the tool that takes it, in *window*'s document; False when none does."""
    tool = tool_for(path)
    if tool is None or tool.receive is None:
        return False
    tool.receive(ToolContext(window), path)
    return True


def _raise(window: MainWindow) -> None:
    if window.isMinimized():
        window.showNormal()
    window.show()
    window.raise_()
    window.activateWindow()
