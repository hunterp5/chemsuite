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

"""Going through the structures: the list, the page, the drawing and the menu together."""

from __future__ import annotations

from dataclasses import replace

import pytest
from PySide6.QtCore import Qt

from chemsuite.apps.extractor.pages import source as sources
from chemsuite.apps.extractor.recognize.found import Findings, Structure
from chemsuite.apps.extractor.tables.table import Cell, Row, Table
from chemsuite.apps.extractor.ui.structure_list import ACCEPTED, FLAGGED, UNREVIEWED, WORST
from chemsuite.apps.extractor.workspace import file as extraction
from chemsuite.apps.extractor.workspace.review import Contents, State, smiles_of
from tests.apps.extractor.made import ETHANOL, png
from tests.gui import gui

from .conftest import opened

pytestmark = gui


@pytest.fixture
def review(host, qtbot, article):
    """Four structures on two pages: sound, unlike the patent's file, no molecule, marked."""
    ones = (
        Structure(0, (10, 10, 70, 100), png(), ETHANOL),
        Structure(0, (90, 10, 150, 100), png(), ETHANOL, filed="CCN"),
        Structure(2, (10, 10, 70, 100), png(), replace(ETHANOL, smiles="", labels=("C", "F", "O"),
                                                       bonds=((0, 1, 2), (1, 2, 1)))),
        Structure(2, (90, 10, 150, 100), png(), ETHANOL, marks=1),
    )  # fmt: skip
    host.document.open(Contents(sources.read(article), Findings(ones, frozenset({0, 1, 2}))), None)
    view = host.program.window.panel.review
    qtbot.waitUntil(lambda: bool(view.page.view.scene().items()), timeout=10_000)
    return view


def states(view) -> list[str]:
    ones = view.document.findings.structures
    return [view.document.review_of(one).state.value[0] for one in ones]


def boxes(view) -> list[int]:
    from chemsuite.apps.extractor.ui.page_pane import _Box

    items = view.page.view.scene().items()
    return sorted(item.row for item in items if isinstance(item, _Box))


def test_the_keys_go_through_the_list(host, review, qtbot) -> None:
    assert review.list.row == 0 and boxes(review) == [0, 1]
    qtbot.keyClicks(review.list.view, "ar")
    assert states(review) == ["a", "r", "u", "u"] and review.list.row == 2
    qtbot.waitUntil(lambda: boxes(review) == [2, 3], timeout=10_000)
    assert "1 accepted · 1 rejected" in host.program.window.panel.status.detail.text()
    review.accept()  # it is no molecule
    assert states(review) == ["a", "r", "u", "u"]
    assert not review.detail.accept_button.isChecked()
    assert "not a molecule" in host.program.window.panel.status.text()
    qtbot.keyClicks(review.list.view, "ra")
    assert states(review) == ["a", "r", "r", "a"]


def test_undo_goes_back_to_what_it_undoes(review, qtbot) -> None:
    qtbot.keyClicks(review.list.view, "rr")
    review.list.only.setCurrentText(UNREVIEWED)
    assert review.list.shown.rowCount() == 2 and review.list.row == 2
    review.undo()
    assert states(review) == ["r", "u", "u", "u"] and review.list.row == 1
    review.redo()
    assert states(review) == ["r", "r", "u", "u"]


def test_a_button_pressed_again_takes_the_review_back(review) -> None:
    review.detail.reject_button.click()
    review.list.go_to(0)
    assert review.detail.reject_button.isChecked()
    review.detail.reject_button.click()
    assert states(review)[0] == "u" and not review.detail.reject_button.isChecked()


def test_several_are_rejected_at_once_but_not_accepted(review) -> None:
    review.list.view.selectAll()
    review.accept()
    assert states(review) == ["u"] * 4
    review.reject()
    assert states(review) == ["r"] * 4
    review.undo()
    assert states(review) == ["u"] * 4


def test_the_patents_structure_can_be_taken(review) -> None:
    assert not review.detail.use_filed.isVisible()
    review.list.go_to(1)
    assert review.detail.use_filed.isVisible() and review.detail.filed_picture.isVisible()
    review.detail.use_filed.click()
    assert smiles_of(review.detail.canvas.sketch) == "CCN"
    assert "CCN" in review.list.found.data(review.list.found.index(1))
    assert not review.detail.use_filed.isVisible()
    assert review.document.history.undo_label == "Use Patent’s Structure"
    review.undo()
    assert smiles_of(review.detail.canvas.sketch) == "CCO" and review.detail.use_filed.isVisible()


def test_an_edit_in_the_sketcher_is_the_documents(review, qtbot) -> None:
    from chemsuite.chem.sketch import edits

    canvas = review.detail.canvas
    review.accept()
    review.list.go_to(0)
    review.edit()
    qtbot.waitUntil(canvas.hasFocus)
    oxygen = next(n for n, atom in canvas.sketch.atoms.items() if atom.symbol == "O")
    canvas.edit("Erase", lambda change: edits.erase(change, atoms={oxygen}))
    one = review.document.findings.structures[0]
    assert smiles_of(review.document.review_of(one).drawing) == "CC" and states(review)[0] == "u"
    canvas.edit("Erase", lambda change: edits.erase(change, atoms=set(canvas.sketch.atoms)))
    review.accept()  # there is nothing to accept
    assert states(review)[0] == "u"
    review.list.go_to(1)
    qtbot.keyClick(canvas, Qt.Key.Key_Z, Qt.KeyboardModifier.ControlModifier)
    qtbot.keyClick(canvas, Qt.Key.Key_Z, Qt.KeyboardModifier.ControlModifier)
    assert review.list.row == 0 and smiles_of(canvas.sketch) == "CCO"
    assert review.document.review_of(one).drawing is None and states(review)[0] == "a"


def test_the_worst_come_first_when_asked(review) -> None:
    order = review.list
    order.order.setCurrentText(WORST)

    def rows() -> list[int]:
        shown = order.shown
        return [shown.mapToSource(shown.index(i, 0)).row() for i in range(shown.rowCount())]

    assert rows() == [3, 1, 2, 0] and order.row == 0  # the one looked at stays
    order.only.setCurrentText(FLAGGED)
    assert rows() == [3, 1, 2] and order.row == 3
    order.only.setCurrentText(ACCEPTED)
    assert rows() == [] and order.row == -1 and not review.detail.isEnabled()


def test_a_box_on_the_page_picks_its_structure(review, qtbot) -> None:
    view = review.page.view
    at = view.mapFromScene(55, 120)
    qtbot.mouseClick(view.viewport(), Qt.MouseButton.LeftButton, pos=at)
    assert review.list.row == 1
    review.page.forward.click()
    review.page.forward.click()
    qtbot.waitUntil(lambda: boxes(review) == [2, 3], timeout=10_000)
    assert review.list.row == 1 and review.page.count.text() == "of 3"


def with_data(view) -> None:
    """The first structure is compound 5, with values in a table on the third page."""
    table = Table(2, "Table 1", ("Compound", "IC50", "LogD"),
                  (Row("5", (Cell("5"), Cell("12", (20, 30, 50, 90), 0.5),
                             Cell("2.1", (20, 200, 50, 260)))),
                   Row("6", (Cell("6"), Cell("40", (80, 30, 110, 90)), Cell("3")))))  # fmt: skip
    contents = view.document.contents
    ones = contents.findings.structures
    found = replace(contents.findings, structures=(replace(ones[0], name="5"), *ones[1:]),
                    tables=(table,))  # fmt: skip
    view.document.open(replace(contents, findings=found), None)


def values(view) -> list[tuple[str, str]]:
    table = view.detail.data.table
    return [(table.item(r, 0).text(), table.item(r, 1).text()) for r in range(table.rowCount())]


def test_a_compounds_values_and_where_they_are_printed(review, qtbot) -> None:
    from chemsuite.apps.extractor.ui.page_pane import _Mark

    with_data(review)
    pane = review.detail.data
    assert pane.label.text() == "5" and values(review) == [("⚠ IC50", "12"), ("LogD", "2.1")]
    pane.table.setCurrentCell(1, 1)
    scene = review.page.view.scene()
    qtbot.waitUntil(lambda: any(isinstance(i, _Mark) for i in scene.items()), timeout=10_000)
    assert review.page.place == 2 and review.list.row == 0
    review.list.clicked.emit(0)
    assert review.page.place == 0


def test_relinking_and_correcting_are_undone_and_saved(host, review, qtbot, tmp_path) -> None:
    from chemsuite.apps.extractor.commands import files
    from chemsuite.apps.extractor.ui.structure_list import UNNAMED

    with_data(review)
    pane = review.detail.data
    pane.table.item(0, 1).setText("<12")
    assert values(review)[0] == ("IC50", "<12")  # looked at, so no longer doubtful
    pane.label.setText("6")
    pane.label.editingFinished.emit()
    assert values(review) == [("IC50", "40"), ("LogD", "3")]
    assert review.list.found.data(review.list.found.index(0)).startswith("6 · Page 1")
    review.list.only.setCurrentText(UNNAMED)
    assert review.list.shown.rowCount() == 3
    assert files.write(host, tmp_path / "a.csxt")
    kept = extraction.read(tmp_path / "a.csxt")
    assert kept.findings == host.document.findings
    assert kept.texts == {(2, 0, 0, 1): "<12"}
    assert next(iter(kept.reviews.values())).label == "6"
    review.undo()
    assert review.list.row == 0 and pane.label.text() == "5"
    review.undo()
    assert values(review)[0] == ("⚠ IC50", "12") and not host.document.texts


def test_a_review_saves_and_reopens(host, review, qtbot, tmp_path) -> None:
    from chemsuite.apps.extractor.commands import files

    review.list.go_to(1)
    review.detail.use_filed.click()
    review.accept()
    review.reject()
    before = host.document.reviews
    assert files.write(host, tmp_path / "a.csxt") and not host.document.modified
    assert files.new(host) and not host.document.history.can_undo
    opened(host, qtbot, tmp_path / "a.csxt")
    assert host.document.reviews == before and not host.document.modified
    assert extraction.read(tmp_path / "a.csxt").reviews == before
    assert host.document.review_of(host.document.findings.structures[1]).state is State.ACCEPTED
