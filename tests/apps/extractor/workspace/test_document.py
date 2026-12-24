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

from __future__ import annotations

from dataclasses import replace
from pathlib import Path

import pytest

from chemsuite.apps.extractor.recognize.found import Findings, Structure
from chemsuite.apps.extractor.workspace.document import Document
from chemsuite.apps.extractor.workspace.review import UNTOUCHED, Contents, State, key_of
from chemsuite.chem.sketch import convert
from tests.apps.extractor.made import ETHANOL

ONE, OTHER = (Structure(place, (0, 0, 9, 9), b"", ETHANOL) for place in range(2))


@pytest.fixture
def document():
    made = Document()
    made.open(Contents(None, Findings((ONE, OTHER))), None)
    yield made
    made.close()


def test_every_step_is_undone_and_done_again(document) -> None:
    drawing = convert.from_text("CCN")
    document.redraw(ONE, drawing, "Add Atom")
    document.set_state([ONE, OTHER], State.ACCEPTED)
    assert document.history.undo_label == "Accept"
    assert document.review_of(ONE).drawing is drawing
    document.undo()
    assert document.review_of(OTHER) == UNTOUCHED
    assert document.review_of(ONE).state is State.UNREVIEWED
    assert document.undo() == key_of(ONE) and not document.reviews
    assert document.undo() is None
    document.redo()
    document.redo()
    assert document.review_of(ONE).state is State.ACCEPTED and document.redo() is None


def test_what_is_changed_has_to_be_accepted_again(document) -> None:
    document.set_state([ONE], State.ACCEPTED)
    document.redraw(ONE, convert.from_text("CCN"), "Add Atom")
    assert document.review_of(ONE).state is State.UNREVIEWED


def test_nothing_done_is_no_step(document) -> None:
    document.set_state([ONE], State.UNREVIEWED)
    assert not document.history.can_undo and not document.modified


def test_undoing_back_to_what_was_saved_leaves_nothing_to_save(document, tmp_path) -> None:
    path: Path = tmp_path / "a.csxt"
    document.set_state([ONE], State.ACCEPTED)
    document.saved(path, document.contents, document.history.checkpoint())
    assert not document.modified
    document.set_state([OTHER], State.REJECTED)
    assert document.modified
    document.undo()
    assert not document.modified


def test_what_is_done_while_it_saves_is_still_to_save(document, tmp_path) -> None:
    contents, checkpoint = document.contents, document.history.checkpoint()
    document.set_state([ONE], State.ACCEPTED)
    assert not contents.reviews  # what is being written does not change under the writer
    document.saved(tmp_path / "a.csxt", contents, checkpoint)
    assert document.modified


def test_searching_on_keeps_the_reviews(document) -> None:
    document.set_state([OTHER], State.REJECTED)
    before = Structure(0, (20, 20, 30, 30), b"", ETHANOL)
    document.found(Findings((ONE, before, replace(OTHER, marks=1))))
    assert document.review_of(OTHER).state is State.REJECTED
    assert document.review_of(before) == UNTOUCHED and document.modified
