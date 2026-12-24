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

from chemsuite.apps.extractor.pages.pdf import Pdf
from chemsuite.apps.extractor.pages.source import SourceError
from tests.apps.extractor.conftest import PDF
from tests.apps.extractor.made import pdf


def test_a_page_is_drawn_at_300_dpi_in_color() -> None:
    with Pdf(pdf("1 0 0 rg 0 50 100 50 re f")) as held:
        assert held.pages == 1
        picture = held.picture(0)
    assert picture.shape[2] == 3 and abs(picture.shape[0] - 417) <= 1
    assert picture[20, 20].tolist() == [255, 0, 0]  # the top left, and red is red
    assert picture[400, 800].tolist() == [255, 255, 255]


def test_a_huge_page_is_drawn_smaller(monkeypatch) -> None:
    monkeypatch.setattr("chemsuite.apps.extractor.pages.pdf.MAX_PIXELS", 10_000)
    with Pdf(PDF) as held:
        assert held.picture(0).size <= 3 * 10_500


def test_a_damaged_file_is_said(monkeypatch) -> None:
    with pytest.raises(SourceError, match="damaged"):
        Pdf(b"%PDF-1.4 nothing")
    monkeypatch.setattr("chemsuite.apps.extractor.pages.pdf.MAX_PAGES", 2)
    with pytest.raises(SourceError, match="more than 2 pages"):
        Pdf(PDF)
