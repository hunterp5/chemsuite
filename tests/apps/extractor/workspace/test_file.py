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

import pytest

from chemsuite.apps.extractor.compounds.join import RowKey
from chemsuite.apps.extractor.pages import source
from chemsuite.apps.extractor.recognize.found import Findings, Structure
from chemsuite.apps.extractor.workspace import file as extraction
from chemsuite.apps.extractor.workspace.review import Contents, Review, Settled, State, key_of
from chemsuite.chem.sketch.model import Atom, Bond, Sketch
from chemsuite.core import container
from tests.apps.extractor.made import ETHANOL


def test_a_document_reopens_with_its_article(article, tmp_path) -> None:
    before, path = source.read(article), tmp_path / "a.csxt"
    extraction.save(path, Contents(before))
    article.unlink()
    contents = extraction.read(path)
    assert contents.findings == Findings() and not contents.reviews
    after = contents.source
    assert (after.name, after.kind, after.data) == (before.name, before.kind, before.data)
    extraction.save(path, Contents())
    assert extraction.read(path) == Contents()


def test_what_was_found_reopens_exactly(article, tmp_path) -> None:
    read = Structure(2, (1, 2, 3, 4), b"png", ETHANOL, 1, "CCO")
    found = Findings((read, Structure(3, (5, 6, 7, 8), b"other")), frozenset({0, 2, 3}))
    path = tmp_path / "a.csxt"
    extraction.save(path, Contents(source.read(article), found))
    assert extraction.read(path).findings == found


def test_a_review_reopens_exactly(article, tmp_path) -> None:
    ones = tuple(Structure(n, (1, 2, 3, 4), b"png", ETHANOL) for n in range(4))
    changed = Sketch({3: Atom(0.1, 1 / 3, "N", charge=1), 4: Atom(1.1, 0.0)}, {5: Bond(3, 4)}, 9)
    reviews = {key_of(ones[0]): Review(State.ACCEPTED), key_of(ones[1]): Review(State.REJECTED),
               key_of(ones[2]): Review(State.ACCEPTED, changed)}  # fmt: skip
    path = tmp_path / "a.csxt"
    extraction.save(path, Contents(source.read(article), Findings(ones), reviews))
    assert extraction.read(path).reviews == reviews


def test_reviewed_joined_compounds_reopen(article, tmp_path) -> None:
    settled = {RowKey(3, 0, 1): Settled(State.ACCEPTED, "CCO"),
               RowKey(3, 0, 2): Settled(State.REJECTED, "")}  # fmt: skip
    path = tmp_path / "a.csxt"
    extraction.save(path, Contents(source.read(article), settled=settled))
    assert extraction.read(path).settled == settled


def test_other_files_are_refused(article, tmp_path) -> None:
    with pytest.raises(extraction.ExtractionFileError):
        extraction.read(article)
    session = tmp_path / "s.csxt"

    def write(connection) -> None:
        connection.executescript(container.META)
        container.write_meta(connection, {"format": b"something-else", "version": b"1"})

    container.atomic_save(session, write)
    with pytest.raises(extraction.ExtractionFileError, match="not a chemsuite extraction"):
        extraction.read(session)


def test_a_file_from_a_newer_chemsuite_is_refused(article, tmp_path, monkeypatch) -> None:
    path = tmp_path / "a.csxt"
    monkeypatch.setattr(extraction, "VERSION", extraction.VERSION + 1)
    extraction.save(path, Contents(source.read(article)))
    monkeypatch.undo()
    with pytest.raises(extraction.ExtractionFileError, match="newer"):
        extraction.read(path)
