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

"""The table and the Protein Viewer together, for the tests that need both: the viewer beside a
table's window (:func:`tests.table_window.window`), joined to it as the two programs are."""

from __future__ import annotations

from tests.gui import destroy_now
from tests.table_window import joined

#: the viewers tests have opened: (the table's document, the viewer)
_viewers: list = []


def viewer_context(window):
    """The Protein Viewer beside the document in *window*: hosted as in its own program, and
    joined to the table by the messages the two programs send, all in this one."""
    from chemsuite.apps.table.document.tool_api import ToolContext
    from chemsuite.apps.table.tools.protein.table_host import linked_session
    from chemsuite.apps.viewer.commands.door import HostLigands
    from chemsuite.apps.viewer.commands.viewer_host import ViewerHost
    from chemsuite.bridge import link, remote
    from chemsuite.ui.shell.jobs import VIEWER, JobRunner

    for document, host in _viewers:
        if document is window.workspace:
            return host
    host = ViewerHost(JobRunner(origin=VIEWER))
    session = linked_session(ToolContext(window))
    served = remote.serve_table(session.bridge)
    end = link.loopback(served, remote.viewer_calls(HostLigands(host)))
    session.companion.join(served, "")
    host.bridge.attach(remote.RemoteTable(end))

    def renamed() -> None:
        end.tell(remote.SESSION, str(host.document.path or ""))

    host.document.changed.connect(renamed)
    _viewers.append((window.workspace, host))
    joined.append(lambda qtbot: _end_viewer(host, qtbot))
    return host


def _end_viewer(host, qtbot) -> None:
    """End a viewer's program: its window, its work and its document."""
    import shiboken6

    if all(there is not host for _document, there in _viewers):
        return  # the test ended it already
    _viewers[:] = [viewer for viewer in _viewers if viewer[1] is not host]
    host.bridge.detach()
    host.jobs.runner.cancel_all()
    qtbot.waitUntil(lambda: not host.jobs.runner.active_jobs, timeout=10_000)
    host.program.close_dialogs()
    window = host.program.window
    if window is not None and shiboken6.isValid(window):
        window.may_close = lambda: True
        window.close()
        if shiboken6.isValid(window):
            destroy_now(window)
    host.document.close()
    host.jobs.runner.shutdown()
    destroy_now(host.program.anchor)


def save_and_reopen(window, qtbot, folder) -> None:
    """Save the viewer's session and the table to files in *folder*, end the viewer, then open
    the table again in *window* and the session in a new viewer beside it."""
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.viewer.commands import session_files

    host, session = viewer_context(window), folder / "session.cspx"
    assert session_files.save_session(host, session)
    path = folder / "table.csd"
    assert window._save_to(path)
    _end_viewer(host, qtbot)
    window._install(Workspace(Table()))
    window.open_path(path)
    qtbot.waitUntil(lambda: window.workspace.path == path, timeout=10_000)
    again = viewer_context(window)
    again.open()
    session_files.open_session(again, str(session), session_files.REPLACE)
    qtbot.waitUntil(lambda: again.document.path == session, timeout=20_000)
    qtbot.wait(20)
