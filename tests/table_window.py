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

"""The table's main window, for the tests that open one: a folder's ``conftest.py`` imports
:func:`window` beside the Qt setup (:mod:`tests.gui`)."""

from __future__ import annotations

from collections.abc import Callable

import pytest

from tests.gui import destroy_now

#: ends each program a test joined to its window (:mod:`tests.both_apps`), given ``qtbot``,
#: before the window closes
joined: list[Callable[..., None]] = []


@pytest.fixture
def window(qtbot):
    """A main window on a small table (ID, pIC50), closed without a save prompt, with every
    window the test opened from it (a new document, rows copied to one)."""
    from chemsuite.apps.table.document import main_window
    from chemsuite.apps.table.document.main_window import MainWindow, Workspace
    from chemsuite.apps.table.grid.cells import StructureImages
    from chemsuite.ui.shell.jobs import JobRunner

    runner = JobRunner()
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows({"ID": ["A", "B", "C"], "pIC50": ["5", "6", "7"]}, undoable=False)
    w = MainWindow(runner, StructureImages(), Workspace(table))
    # Not qtbot.addWidget: pytest-qt would close it before this fixture can mark it clean.
    yield w
    # a job still running (reading structures after an open, on a slow machine) would make
    # the close ask whether to cancel it
    runner.cancel_all(owner=w)
    qtbot.waitUntil(lambda: not runner.jobs_of(w), timeout=10_000)
    while joined:
        joined.pop()(qtbot)
    w.workspace.mark_saved(w.workspace.table.history.checkpoint(), w.workspace.lists.revision)
    w.close()
    # left open, a window stays in main_window._windows for the next test on this process
    for other in [x for x in main_window._windows if x is not w]:
        main_window._windows.remove(other)
        destroy_now(other)
    runner.shutdown()
    destroy_now(w)
