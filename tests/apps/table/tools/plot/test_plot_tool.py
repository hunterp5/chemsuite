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

"""Plots that are calculated first (network, TMAP, constellation) are docked only once drawn."""

from __future__ import annotations

from tests.gui import gui

pytestmark = gui


def _install(window) -> None:
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    smiles = ["c1ccccc1C(=O)NC", "c1ccccc1C(=O)NCC", "CCCCCCCCO", "CCCCCCCCCO", "c1ccncc1"]
    table.add_rows({"SMILES": smiles}, undoable=False)
    table.convert_column("SMILES", "structure")
    window._install(Workspace(table))


def test_a_network_is_docked_once_it_is_drawn(window, qtbot) -> None:
    _install(window)
    panel = window.open_tool("network")
    assert panel.waiting() and panel not in window.panels  # never shown blank
    qtbot.waitUntil(lambda: panel in window.panels, timeout=60_000)
    assert not panel.waiting() and panel.renderer.data is not None


def test_a_plot_drawn_at_once_is_docked_at_once(window) -> None:
    _install(window)
    panel = window.open_tool("scatter")
    assert not panel.waiting() and panel in window.panels


def test_a_canceled_network_is_never_docked(window, qtbot, monkeypatch) -> None:
    import threading

    import shiboken6

    from chemsuite.apps.table.plots.graph import GraphFinder

    started, release = threading.Event(), threading.Event()

    def stuck(self, spec, oids):
        def job(handle):  # stops when canceled, as the real work does
            started.set()
            while not release.wait(0.01):
                handle.cancel_token.raise_if_canceled()
            return None, "", None

        return job

    monkeypatch.setattr(GraphFinder, "work", stuck)
    _install(window)
    panel = window.open_tool("network")
    jobs = window.jobs.runner.active_jobs
    assert jobs
    try:
        assert started.wait(30)  # canceled in the middle of its work
        for job in jobs:
            job.cancel()
        qtbot.waitUntil(lambda: not shiboken6.isValid(panel), timeout=30_000)
    finally:
        release.set()
    assert window.panels == []


def test_a_network_whose_document_closed_is_never_docked(window, qtbot, monkeypatch) -> None:
    import threading

    import shiboken6

    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table
    from chemsuite.apps.table.plots.graph import GraphFinder

    release = threading.Event()
    real = GraphFinder.work

    def held(self, spec, oids):
        job = real(self, spec, oids)

        def wait_then_find(handle):
            release.wait(30)
            return job(handle)

        return wait_then_find

    monkeypatch.setattr(GraphFinder, "work", held)
    _install(window)
    panel = window.open_tool("network")
    window._install(Workspace(Table()))  # another document opens in the window meanwhile
    release.set()
    qtbot.waitUntil(lambda: not shiboken6.isValid(panel), timeout=30_000)
    assert window.panels == []
