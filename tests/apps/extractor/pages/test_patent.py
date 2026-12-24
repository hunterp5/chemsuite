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

import io
import zipfile

import pytest

from chemsuite.apps.extractor.pages.patent import Patent
from chemsuite.apps.extractor.pages.source import SourceError
from tests.apps.extractor.made import chemdraw, drawn, patent, zigzag

CHAIN = zigzag(20, 20, 4)


def test_its_drawings_come_with_their_chemdraw_files() -> None:
    held = Patent(patent((drawn(CHAIN), chemdraw(CHAIN)), (drawn(CHAIN), b"")))
    first, second = held.drawings
    assert (first.name, first.section) == ("US1-20261208-C00001", "Claims")
    assert first.chemdraw_file and not second.chemdraw_file
    assert held.picture(first).shape == (500, 900, 3)
    assert held.read(first.chemdraw_file) == chemdraw(CHAIN)


def _zipped(text: str) -> bytes:
    held = io.BytesIO()
    with zipfile.ZipFile(held, "w") as archive:
        archive.writestr("US1.XML", text)
    return held.getvalue()


@pytest.mark.parametrize(("data", "said"), [
    (b"PK not one", "damaged"),
    (_zipped("<a><b></a>"), "text is damaged"),
    (_zipped('<!DOCTYPE a [<!ENTITY x "y">]><a>&x;</a>'), "entities"),
])  # fmt: skip
def test_what_cannot_be_read_is_said(data, said) -> None:
    with pytest.raises(SourceError, match=said):
        Patent(data)


def test_files_too_large_or_missing_are_refused(monkeypatch) -> None:
    held = Patent(patent((drawn(CHAIN), b"")))
    with pytest.raises(SourceError, match="missing"):
        held.read("../../etc/passwd")
    monkeypatch.setattr("chemsuite.apps.extractor.pages.patent.MAX_PIXELS", 1000)
    with pytest.raises(SourceError, match="too large"):
        held.picture(held.drawings[0])
    monkeypatch.setattr("chemsuite.apps.extractor.pages.patent.MAX_FILE", 10)
    with pytest.raises(SourceError, match="too large"):
        held.picture(held.drawings[0])
