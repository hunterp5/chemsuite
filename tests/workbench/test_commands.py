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
"""The workbench's structure commands run through the standalone host: no table, so no rows
to ask about, each change one undo step, and every dialog and panel opens."""

from __future__ import annotations

import pytest
from PySide6.QtWidgets import QInputDialog

from chemsuite.macromolecule.ui import menubar
from tests.macromolecule.workspace.test_session import _add

from .test_window import runner, viewer  # noqa: F401 (fixtures)


@pytest.fixture
def two(viewer):  # noqa: F811
    _add(viewer.document.store)
    _add(viewer.document.store, "1CRN", "1crn.cif.gz")
    return viewer


def test_delete_takes_the_structure_alone_in_one_undo_step(two) -> None:
    store = two.document.store
    two.panel.commands[menubar.REMOVE]("1ATP")
    assert list(store.assets) == ["1CRN"]
    store.undo()
    assert sorted(store.assets) == ["1ATP", "1CRN"]


def test_clear_session_asks_nothing_and_undoes_in_one_step(two) -> None:
    store = two.document.store
    assert two.panel.commands[menubar.CLEAR]() is True
    assert not store.assets
    store.undo()
    assert sorted(store.assets) == ["1ATP", "1CRN"]


def test_rename_and_duplicate(two, monkeypatch) -> None:
    monkeypatch.setattr(QInputDialog, "getText", lambda *a, **k: ("Kinase", True))
    assert two.panel.commands[menubar.RENAME]("1ATP")
    assert two.document.store.assets["1ATP"].name == "Kinase"
    copy = two.panel.commands[menubar.DUPLICATE]("1CRN")
    assert copy in two.document.store.assets and two.document.modified


@pytest.mark.parametrize(
    "key",
    [
        menubar.PREPARE,
        menubar.INSPECT,
        menubar.MINIMISE,
        menubar.ALIGN,
        menubar.SUPERPOSE,
        menubar.PHARMACOPHORE,
        menubar.PHARMACOPHORES,
    ],
)
def test_every_dialog_and_panel_opens_alone(two, key, qtbot) -> None:
    host = two.host
    before = (len(host._dialogs), len(two.docks))
    two.panel.commands[key]()
    qtbot.wait(20)
    assert (len(host._dialogs), len(two.docks)) != before, key


def test_the_host_reaches_settings_caches_and_the_status_line(viewer) -> None:  # noqa: F811
    host = viewer.host
    assert host.cache_folder("ccd").name == "ccd"
    assert isinstance(host.network_allowed(), bool)
    host.set_tool_options("viewer-test", {"a": 1})
    assert host.tool_options("viewer-test") == {"a": 1}
    host.show_message("hello")
    assert viewer.statusBar().currentMessage() == "hello"
    assert host.workspace() is viewer.document.workspace and host.store is viewer.document.store
