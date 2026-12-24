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
from chemsuite.apps.extractor.workspace import file as extraction
from chemsuite.core import container


def test_a_document_reopens_with_its_article(article, tmp_path) -> None:
    before, path = source.read(article), tmp_path / "a.csxt"
    extraction.save(path, before)
    article.unlink()
    after = extraction.read(path)
    assert (after.name, after.kind, after.data) == (before.name, before.kind, before.data)
    extraction.save(path, None)
    assert extraction.read(path) is None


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
    monkeypatch.setattr(extraction, "VERSION", 2)
    extraction.save(path, source.read(article))
    monkeypatch.setattr(extraction, "VERSION", 1)
    with pytest.raises(extraction.ExtractionFileError, match="newer"):
        extraction.read(path)
