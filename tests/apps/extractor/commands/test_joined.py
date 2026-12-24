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

"""Going through the joined compounds: the tabs, the list, the pane and the menu together."""

from __future__ import annotations

import pytest

from chemsuite.apps.extractor.pages import source as sources
from chemsuite.apps.extractor.ui.joined_list import APART, FLAGGED
from chemsuite.apps.extractor.ui.review_view import JOINED, STRUCTURES
from chemsuite.apps.extractor.workspace import file as extraction
from chemsuite.apps.extractor.workspace.review import Contents, State
from tests.apps.extractor.made import joinable
from tests.gui import gui

from .conftest import opened

pytestmark = gui


@pytest.fixture
def view(host, article):
    host.document.open(Contents(sources.read(article), joinable()), None)
    view = host.program.window.panel.review
    view.tabs.setCurrentIndex(JOINED)
    return view


def states(view) -> str:
    return "".join(one.state.value[0] for one in view.joined.found.compounds)


def foot(host) -> str:
    return host.program.window.panel.status.text()


def test_the_joined_compounds_are_listed(host, view) -> None:
    assert view.tabs.isVisibleTo(view) and view.tabs.tabText(JOINED) == "Joined (3)"
    assert "3 joined" in host.program.window.panel.status.detail.text()
    first = view.joined.found.index(0).data()
    assert first.startswith("1 · Page 1") and "CCCl" in first
    assert "not understood" in view.joined.found.index(3).data()
    view.joined.only.setCurrentText(FLAGGED)
    assert view.joined.shown.rowCount() == 2
    view.joined.only.setCurrentText(APART)
    assert view.joined.shown.rowCount() == 1 and view.joined.row == 3
    pane = view.joined_pane
    assert pane.parts.item(1, 1).text() == "see text" and pane.data.table.rowCount() == 2


def test_a_compound_is_accepted_after_its_scaffold(host, view, qtbot) -> None:
    qtbot.keyClicks(view.joined.view, "a")
    assert states(view) == "uuuu" and "scaffold" in foot(host)
    assert not view.joined_pane.accept_button.isChecked()
    view.edit()  # goes to what has to be looked at
    assert view.tabs.currentIndex() == STRUCTURES and view.list.row == 0
    view.accept()
    view.tabs.setCurrentIndex(JOINED)
    qtbot.keyClicks(view.joined.view, "ar")
    assert states(view) == "aruu" and view.joined.row == 2
    view.go_next()
    view.accept()
    assert states(view) == "aruu" and "not joined" in foot(host)
    view.go_back()
    view.joined.view.selectAll()
    view.accept()
    assert "one at a time" in foot(host)


def test_undo_goes_back_to_the_compound(view) -> None:
    view.reject()
    view.show_structure(1)
    view.undo()
    assert view.is_joined and view.joined.row == 0 and states(view) == "uuuu"
    view.redo()
    assert states(view) == "ruuu"
    view.clear_review()
    assert view.joined.found.compounds[view.joined.row].state is State.UNREVIEWED


def test_a_part_is_corrected_in_place(view) -> None:
    view.joined.go_to(3)
    pane = view.joined_pane
    pane.parts.item(1, 1).setText("OMe")
    assert view.joined.current.joined.smiles == "CCOC"
    assert view.tabs.tabText(JOINED) == "Joined (4)"
    assert "see text" in pane.parts.item(1, 1).toolTip()
    pane.parts.item(1, 1).setText("see text")
    assert not view.document.texts


def test_the_scaffold_opens_from_its_row(view) -> None:
    pane = view.joined_pane
    assert pane.parts.item(0, 1).text() == "Unreviewed"
    pane.parts.cellDoubleClicked.emit(0, 0)
    assert not view.is_joined and view.list.row == 0


def test_a_document_with_none_shows_no_tabs(host, view, article) -> None:
    host.document.open(Contents(sources.read(article)), None)
    assert not view.tabs.isVisibleTo(view) and not view.is_joined


def test_it_reopens_as_it_was_reviewed(host, view, qtbot, tmp_path) -> None:
    host.document.set_state(host.document.findings.structures[:1], State.ACCEPTED)
    view.accept()
    path = tmp_path / "a.csxt"
    extraction.save(path, host.document.contents)
    host.document.saved(path, host.document.contents, host.document.history.checkpoint())
    host.document.open(Contents(), None)
    opened(host, qtbot, path)
    assert states(view) == "auuu"
