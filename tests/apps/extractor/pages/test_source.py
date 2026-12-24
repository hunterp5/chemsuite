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

from chemsuite.apps.extractor.pages import source
from tests.apps.extractor.conftest import PATENT, PDF, zipped


def test_an_article_and_a_patent_are_told_by_their_bytes(article, patent) -> None:
    found = source.read(article)
    assert (found.name, found.kind, found.data) == ("article.pdf", source.PDF, PDF)
    assert source.read(patent).kind == source.USPTO
    misnamed = article.with_name("really-a-patent.pdf")
    misnamed.write_bytes(PATENT)
    assert source.read(misnamed).kind == source.USPTO


@pytest.mark.parametrize(
    ("data", "why"),
    [
        (b"", "neither"),
        (b"<html>", "neither"),
        (b"PK\x03\x04 cut short", "damaged"),
        (zipped("notes.xml", "US1.MOL"), "not a patent"),
    ],
)
def test_what_is_neither_is_refused_with_the_reason(data, why) -> None:
    with pytest.raises(source.SourceError, match=why):
        source.kind_of(data)


def test_what_is_too_large_is_refused(article, monkeypatch) -> None:
    monkeypatch.setattr(source, "MAX_UNPACKED", 5)
    with pytest.raises(source.SourceError, match="more than a patent"):
        source.kind_of(PATENT)
    monkeypatch.setattr(source, "MAX_BYTES", 10)
    with pytest.raises(source.SourceError, match="larger"):
        source.read(article)
