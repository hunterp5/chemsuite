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

import numpy as np
import pytest

from chemsuite.apps.extractor.pages.source import PDF, USPTO, Source, SourceError
from chemsuite.apps.extractor.pages.words import Run
from chemsuite.apps.extractor.recognize import extract as job
from chemsuite.apps.extractor.recognize.extract import extract
from chemsuite.core.jobs import Canceled, CancelToken
from tests.apps.extractor import made
from tests.apps.extractor.conftest import PDF as ARTICLE

SOURCE = Source("a.pdf", PDF, ARTICLE)


@pytest.fixture(autouse=True)
def networks(monkeypatch):
    made.stand_in(monkeypatch)


def test_every_page_is_searched_and_every_drawing_read() -> None:
    told = []
    found = extract(SOURCE, None, progress=lambda done, total: told.append(done / total))
    assert [one.place for one in found.structures] == [0, 2]
    assert found.searched == {0, 1, 2} and not found.unread
    assert found.structures[0].reading.smiles == "CCO"
    assert found.structures[0].pixels().min() < 100
    assert told == sorted(told) and told[-1] < 1


def test_a_name_under_a_drawing_is_found_once(monkeypatch) -> None:
    looked = []
    first = extract(SOURCE, None).structures[0]
    left, low = first.box[1], first.box[2]

    class Names(made.LettersNone):
        def find(self, _picture, _cancel=None):
            looked.append(1)
            return [Run("12a", (low + 20, left, low + 50, left + 48))]

    monkeypatch.setattr(job, "Letters", Names)
    monkeypatch.setattr(job, "LITTLE", -1)
    found = extract(SOURCE, None)
    assert found.structures[0].name == "12a" and found.told == {0, 1, 2} and len(looked) == 3
    assert extract(SOURCE, None, found) == found and len(looked) == 3


def test_one_digit_is_enough_ink_to_be_read() -> None:
    # the 8 alone under a molecule of US12821930
    rest = np.full((60, 60, 3), 255, np.uint8)
    assert not job._has_text(rest)
    rest[20:41, 30:33] = 0  # a 1
    assert job._has_text(rest)


def test_a_patents_molecules_are_named_by_its_headings() -> None:
    data = made.patent((made.drawn(made.zigzag(20, 20, 5)), b""), heading="Example 4")
    assert [one.name for one in extract(Source("a.zip", USPTO, data), None).structures] == ["4"]


def test_canceled_it_keeps_what_it_has_and_goes_on_from_there(monkeypatch) -> None:
    token, read = CancelToken(), []

    class Stops(made.Reads):
        def read(self, picture, cancel=None):
            read.append(1)
            token.cancel()
            return super().read(picture)

    monkeypatch.setattr(job, "Reader", Stops)
    with pytest.raises(Canceled) as stopped:
        extract(SOURCE, None, cancel=token)
    kept = stopped.value.partial
    assert len(kept.structures) == 2 and kept.unread == 1

    class NotAgain(made.Detects):
        def __init__(self, _networks) -> None:
            raise AssertionError("searched again")

    monkeypatch.setattr(job, "Detector", NotAgain)
    token = CancelToken()
    whole = extract(SOURCE, None, kept)
    assert not whole.unread and len(read) == 2
    assert whole.structures[0] is kept.structures[0]


def test_a_page_that_cannot_be_drawn_does_not_lose_the_others(monkeypatch) -> None:
    drawn = job.Pdf.picture

    def picture(pdf, page):
        if page == 0:
            raise SourceError("page 1 cannot be drawn")
        return drawn(pdf, page)

    monkeypatch.setattr(job.Pdf, "picture", picture)
    assert [one.place for one in extract(SOURCE, None).structures] == [2]


def test_a_patents_drawings_are_split_by_their_files() -> None:
    one, other = made.zigzag(20, 20, 4), made.zigzag(120, 60, 6)
    both = made.drawn(one, other)
    data = made.patent((both, made.chemdraw(one, other)), (both, b""), (both, b"junk"))
    found = extract(Source("US1.zip", USPTO, data), None).structures
    assert [(s.place, s.filed) for s in found] == [(0, "CCCC"), (0, "CCCCCC"), (1, ""), (2, "")]
