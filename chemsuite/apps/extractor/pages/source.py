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

"""The file a document is about, kept in it as it was: a PDF, or the zip the USPTO publishes a
patent as (its XML, pictures and drawings).

Files come from anywhere, so what one is is read from its bytes, never its name, and what is too
large to be an article or a patent is refused before it is unpacked. Nothing in a zip is ever
written to a path the zip names.
"""

from __future__ import annotations

import io
import zipfile
from dataclasses import dataclass
from pathlib import Path, PurePosixPath

PDF, USPTO = "pdf", "uspto"
KINDS = {PDF: "PDF", USPTO: "USPTO patent"}
SUFFIXES = (".pdf", ".zip")

MAX_BYTES = 256 * 1024**2
#: of a zip: its files, and their size together once unpacked
MAX_FILES, MAX_UNPACKED = 50_000, 2 * 1024**3
#: a PDF may begin with a few stray bytes; readers look this far
_HEAD = 1024


class SourceError(ValueError):
    """The file is not one extractor reads, and why."""


@dataclass(frozen=True, eq=False)
class Source:
    name: str  # the file's own, as the user knows it
    kind: str  # PDF or USPTO
    data: bytes


def read(path: str | Path) -> Source:
    """The article or patent at *path*. Raises :class:`SourceError`, or ``OSError``."""
    path = Path(path)
    if path.stat().st_size > MAX_BYTES:
        raise SourceError(f"it is larger than {MAX_BYTES // 1024**2} MB")
    data = path.read_bytes()
    return Source(path.name, kind_of(data), data)


def kind_of(data: bytes) -> str:
    if b"%PDF-" in data[:_HEAD]:
        return PDF
    if data.startswith(b"PK"):
        _check_patent(data)
        return USPTO
    raise SourceError("it is neither a PDF nor a patent's zip from the USPTO")


def _check_patent(data: bytes) -> None:
    try:
        with zipfile.ZipFile(io.BytesIO(data)) as archive:
            files = archive.infolist()
    except (zipfile.BadZipFile, NotImplementedError, UnicodeDecodeError) as error:
        raise SourceError("the zip is damaged") from error
    if len(files) > MAX_FILES or sum(file.file_size for file in files) > MAX_UNPACKED:
        raise SourceError("the zip holds more than a patent does")
    names = [PurePosixPath(file.filename).name.upper() for file in files]
    if not any(name.startswith("US") and name.endswith(".XML") for name in names):
        raise SourceError("the zip is not a patent's from the USPTO")


def is_source(path: str | Path) -> bool:
    """Whether *path* is named as a file :func:`read` may take."""
    return Path(path).suffix.lower() in SUFFIXES
