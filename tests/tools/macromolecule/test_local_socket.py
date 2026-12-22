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

"""The table and the viewer as two programs: this one holds the table, a second one the viewer."""

import subprocess
import sys

import pytest

from chemsuite.tools.macromolecule import remote
from chemsuite.tools.macromolecule.bridge import LigandRef
from chemsuite.tools.macromolecule.local_socket import Listener
from chemsuite.tools.macromolecule.table_host import TableBridge
from tests.gui import gui

pytestmark = gui

#: the other program: it comes to the address it is given, then runs a test's lines
VIEWER = """
import sys, time
import numpy as np
from PySide6.QtCore import QCoreApplication
from chemsuite.tools.macromolecule.bridge import LigandRef, ViewerBridge
from chemsuite.tools.macromolecule.link import BridgeClosed, Link
from chemsuite.tools.macromolecule.local_socket import connect
from chemsuite.tools.macromolecule.remote import RemoteTable, viewer_calls

app = QCoreApplication([])

class Viewer(ViewerBridge):
    def ligand_refs(self):
        return [LigandRef("1ATP", "kinase", "E/ATP 355")]
    def ligand(self, protein, label):
        return b"x" * 5_000_000

link = Link(viewer_calls(Viewer()))
connect(sys.argv[1], link)
table = RemoteTable(link)

def until(ready):
    for _ in range(2000):
        if ready():
            return
        app.processEvents()
        time.sleep(0.005)
    sys.exit("waited too long")
"""


@pytest.fixture
def viewer(window, qtbot, tmp_path):
    """``viewer(lines)`` starts the second program and returns it, and this end's link to it."""
    from chemsuite.app.document.tools import ToolContext

    started, links = [], []

    def start(lines: str):
        script = tmp_path / "viewer.py"
        script.write_text(VIEWER + lines, encoding="utf-8")
        table = TableBridge(ToolContext(window))
        listener = Listener(
            lambda password: remote.serve_table(table, password=password), links.append
        )
        process = subprocess.Popen([sys.executable, str(script), listener.address],
                                   stdout=subprocess.PIPE, stderr=subprocess.PIPE)  # fmt: skip
        started.append(process)
        qtbot.waitUntil(lambda: bool(links) or process.poll() is not None, timeout=30_000)
        assert links, process.communicate()[1].decode()
        return process, links[0]

    yield start
    for link in links:
        link.close()
    for process in started:
        if process.poll() is None:
            process.kill()
        process.communicate()


def ended(qtbot, process) -> str:
    qtbot.waitUntil(lambda: process.poll() is not None, timeout=30_000)
    out, err = process.communicate()
    assert process.returncode == 0, err.decode()
    return out.decode().strip()


def test_the_viewer_reads_and_changes_the_table_of_another_program(window, viewer, qtbot) -> None:
    process, _link = viewer("""
before = table.counts().all
table.add_rows({"Name": ["ethanol"], "Protein": ["1ATP"], "Ligand": ["CCO"],
                "Ligand ID": ["A/EOH 1"]}, "Add ethanol", structures=("Ligand",))
assert table.has_links() and table.linked_proteins() == {"1ATP"}  # its own change is there
(id,) = [int(i) for i in table.ids("all")][before:]
row = table.row(id)
assert (row.protein, row.label) == ("1ATP", "A/EOH 1")
table.relabel("1ATP", {"A/EOH 1": "A/EOH 2"}, "Rename")
print(table.naming("1ATP", ["A/EOH 2"]), table.counts().all - before)
""")
    assert ended(qtbot, process) == "1 1"
    table = window.workspace.table
    assert table.cell("Ligand ID", int(table.oids[-1])) == "A/EOH 2"
    assert [table.undo(), table.undo()] == ["Rename", "Add ethanol"]


def test_the_viewer_hears_of_the_current_row(window, viewer, qtbot) -> None:
    from chemsuite.app.document.tools import ToolContext

    process, _link = viewer("""
heard = []
stop = table.watch_current(heard.append)
table.tell("ready")
until(lambda: heard)
stop()
print(heard)
""")
    qtbot.waitUntil(lambda: "ready" in window.statusBar().currentMessage(), timeout=20_000)
    last = int(window.workspace.table.oids[-1])
    ToolContext(window).set_current_oid(last)
    assert ended(qtbot, process) == str([last])


def test_the_viewer_asks_about_each_row_as_it_hears_of_it(window, viewer, qtbot) -> None:
    """As the workbench does: it waits for an answer inside the news that made it ask."""
    from chemsuite.app.document.tools import ToolContext

    process, _link = viewer("""
heard = []
stop = table.watch_current(lambda id: heard.append(table.row(id).id))
table.tell("ready")
until(lambda: len(heard) == 1)
table.tell("again")
until(lambda: len(heard) == 2)
print(heard)
""")
    said = window.statusBar().currentMessage
    ids = [int(id) for id in window.workspace.table.oids[-2:]]
    qtbot.waitUntil(lambda: "ready" in said(), timeout=20_000)
    ToolContext(window).set_current_oid(ids[0])
    qtbot.waitUntil(lambda: "again" in said(), timeout=20_000)
    ToolContext(window).set_current_oid(ids[1])
    assert ended(qtbot, process) == str(ids)


def test_both_can_ask_at_once(window, viewer, qtbot) -> None:
    """The table waits for the viewer while the viewer waits for the table to add a row."""
    process, link = viewer("""
time.sleep(1.0)  # the table has asked by now, and nothing here has looked
table.add_rows({"Name": ["one more"]}, "Add")
print(table.counts().all)
""")
    rows = len(window.workspace.table)
    asked = remote.RemoteViewer(link)
    assert asked.ligand_refs() == [LigandRef("1ATP", "kinase", "E/ATP 355")]
    assert len(window.workspace.table) == rows  # not in the middle of the command that asked
    qtbot.waitUntil(lambda: len(window.workspace.table) == rows + 1, timeout=10_000)
    assert ended(qtbot, process) == str(rows + 1)


def test_large_molecules_cross(window, viewer, qtbot) -> None:
    process, link = viewer("""
table.add_rows({"Name": ["x" * 1000] * 30_000}, "Add many")
until(lambda: len(table.ids("all")) > 30_000)
print(table.counts().all)
""")
    assert len(remote.RemoteViewer(link).ligand("1ATP", "E/ATP 355")) == 5_000_000
    assert ended(qtbot, process) == str(len(window.workspace.table))


def test_the_table_closing_ends_what_the_viewer_waits_for(window, viewer, qtbot) -> None:
    process, link = viewer("""
until(lambda: link.closed)
try:
    table.counts()
except BridgeClosed as error:
    print("closed")
""")
    link.close()
    assert ended(qtbot, process) == "closed"


def test_a_viewer_that_dies_closes_the_link(window, viewer, qtbot) -> None:
    process, link = viewer("time.sleep(60)")
    process.kill()
    qtbot.waitUntil(lambda: link.closed, timeout=10_000)


def test_a_wrong_password_is_not_let_in_and_the_right_one_still_is(window, qtbot) -> None:
    from PySide6.QtNetwork import QLocalSocket

    from chemsuite.app.document.tools import ToolContext
    from chemsuite.tools.macromolecule.messages import pack

    met, made = [], []

    def make(password):
        made.append(remote.serve_table(TableBridge(ToolContext(window)), password=password))
        return made[-1]

    listener = Listener(make, met.append)
    name, _, password = listener.address.partition(":")
    sockets = []
    for said in ("guess", password):
        socket = QLocalSocket()
        socket.connectToServer(name)
        assert socket.waitForConnected(5000)
        socket.write(pack(["hello", said]))
        socket.flush()
        sockets.append(socket)
        qtbot.waitUntil(lambda: len(made) == len(sockets), timeout=5000)
        qtbot.waitUntil(lambda: made[-1].closed or bool(met), timeout=5000)
    assert made[0].closed and met == [made[1]] and not made[1].closed
    assert not listener._server.isListening()  # one viewer, and nobody after it
    made[1].close()


def test_a_link_never_reaches_the_next_document(window) -> None:
    from chemsuite.app.document.main_window import Workspace
    from chemsuite.core.table import Table
    from chemsuite.tools.macromolecule.link import BridgeError
    from tests.gui import viewer_context

    bridge = viewer_context(window).bridge
    assert bridge.counts().all == 3
    window._install(Workspace(Table()))
    with pytest.raises(BridgeError):
        bridge.add_rows({"Name": ["stray"]}, "Add")
    assert not len(window.workspace.table)
