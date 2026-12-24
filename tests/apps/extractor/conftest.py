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

"""A small article (drawings on its first and third pages) and a small patent, made here."""

from __future__ import annotations

import io
import zipfile

import pytest

from .made import pdf

PDF = pdf("2 w 20 50 m 32 57 l 44 50 l S", "", "2 w 90 20 m 102 27 l 114 20 l S")


def zipped(*names: str) -> bytes:
    held = io.BytesIO()
    with zipfile.ZipFile(held, "w") as archive:
        for name in names:
            archive.writestr(name, b"<x/>")
    return held.getvalue()


PATENT = zipped("US1-20261208/US1-20261208.XML", "US1-20261208/US1-20261208-C00001.MOL")


@pytest.fixture
def article(tmp_path):
    path = tmp_path / "article.pdf"
    path.write_bytes(PDF)
    return path


@pytest.fixture
def patent(tmp_path):
    path = tmp_path / "US1-20261208.ZIP"
    path.write_bytes(PATENT)
    return path
