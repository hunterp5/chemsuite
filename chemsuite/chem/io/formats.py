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

"""File-type detection, transparent gzip, text-encoding detection and atomic writes."""

from __future__ import annotations

import codecs
import gzip
import io
import os
import tempfile
from collections.abc import Iterable, Iterator, Mapping, Sequence
from contextlib import contextmanager
from dataclasses import dataclass
from pathlib import Path
from typing import IO, Self


@dataclass(frozen=True, eq=False)
class ParsedCells:
    """A column's cells of one chunk, as read: each cell's text ("" for a blank) and, from a format
    read through RDKit, the blob it parsed to (``b""`` where it did not). Without *blobs* the
    texts are still to be parsed."""

    texts: Sequence[str]
    blobs: Sequence[bytes] | None = None

    def __len__(self) -> int:
        return len(self.texts)

    def inputs(self) -> list[bytes | str | None]:
        """Each cell as a worker process takes it: the blob, the text of one not parsed yet, or
        None for a blank."""
        if self.blobs is None:
            return [text or None for text in self.texts]
        return [b if t else None for b, t in zip(self.blobs, self.texts, strict=True)]

    def take(self, rows: Iterable[int]) -> Self:
        """The cells of *rows* alone."""
        rows = list(rows)
        blobs = None if self.blobs is None else [self.blobs[i] for i in rows]
        return type(self)([self.texts[i] for i in rows], blobs)


class Structures(ParsedCells):
    """Cells holding molecules."""


class Reactions(ParsedCells):
    """Cells holding reactions."""


#: One chunk of rows read from a file: column name -> values.
Batch = Mapping[str, Sequence[object] | ParsedCells]

SDF = "sdf"
CSV = "csv"
TSV = "tsv"
SMILES = "smiles"
XLSX = "xlsx"
RDF = "rdf"
RXN = "rxn"
MOL2 = "mol2"
CDXML = "cdxml"
CDX = "cdx"
MRV = "mrv"
MAE = "mae"
XYZ = "xyz"
INCHI = "inchi"

_SUFFIXES = {
    ".sdf": SDF,
    ".sd": SDF,
    ".mol": SDF,
    ".csv": CSV,
    ".tsv": TSV,
    ".tab": TSV,
    ".txt": TSV,
    ".smi": SMILES,
    ".smiles": SMILES,
    ".xlsx": XLSX,
    ".rdf": RDF,
    ".rd": RDF,
    ".rxn": RXN,
    ".mol2": MOL2,
    ".cdxml": CDXML,
    ".cdx": CDX,
    ".mrv": MRV,
    ".mae": MAE,
    ".xyz": XYZ,
    ".inchi": INCHI,
}
#: Suffixes that name a compressed file on their own (Maestro's ``.maegz``).
_GZIP_SUFFIXES = {".maegz": MAE}

#: The compound files chemsuite opens, for file dialogs: ``(label, patterns)``.
READ_TYPES = (
    ("SD files and molfiles", "*.sdf *.sd *.mol *.sdf.gz"),
    ("Mol2 files", "*.mol2 *.mol2.gz"),
    ("CSV/TSV", "*.csv *.tsv *.txt *.csv.gz *.tsv.gz"),
    ("SMILES", "*.smi *.smiles"),
    ("Excel", "*.xlsx"),
    ("ChemDraw", "*.cdxml *.cdx"),
    ("Marvin", "*.mrv"),
    ("Maestro", "*.mae *.maegz"),
    ("XYZ", "*.xyz"),
    ("InChI", "*.inchi"),
    ("Reactions: RD and RXN files", "*.rdf *.rd *.rxn *.rdf.gz"),
)


def read_filter(*, extra: Sequence[tuple[str, str]] = (), reactions: bool = True) -> str:
    """A Qt file-dialog filter: "All supported", then each type (*extra* first)."""
    types = [*extra, *(t for t in READ_TYPES if reactions or not t[0].startswith("Reactions"))]
    patterns = dict.fromkeys(p for _, ps in types for p in ps.split() if not p.endswith(".gz"))
    everything = " ".join([*patterns, "*.gz"])
    return ";;".join([f"All supported ({everything})", *(f"{n} ({p})" for n, p in types)])


#: Header names (case-insensitive) that mark a column of structures in tabular files.
STRUCTURE_HEADERS = frozenset(
    {"smiles", "smi", "structure", "mol", "molecule", "canonical_smiles", "isomeric_smiles"}
)


class UnsupportedFormat(ValueError):
    pass


def split_suffix(path: str | Path) -> tuple[str, bool]:
    """``(format, gzipped)`` for *path*: ``compounds.sdf.gz`` -> ``("sdf", True)``."""
    suffixes = [s.lower() for s in Path(path).suffixes]
    if suffixes and suffixes[-1] in _GZIP_SUFFIXES:
        return _GZIP_SUFFIXES[suffixes[-1]], True
    gzipped = bool(suffixes) and suffixes[-1] == ".gz"
    if gzipped:
        suffixes.pop()
    fmt = _SUFFIXES.get(suffixes[-1] if suffixes else "")
    if fmt is None:
        raise UnsupportedFormat(f"unsupported file type: {Path(path).name}")
    if gzipped and fmt in (XLSX, CDX):
        raise UnsupportedFormat(f"compressed {fmt.upper()} files are not supported")
    return fmt, gzipped


def readable(path: str | Path) -> bool:
    """Whether chemsuite can open *path* as a compound file (judged by its name)."""
    try:
        split_suffix(path)
    except UnsupportedFormat:
        return False
    return True


def guess_structure_column(headers: Sequence[str]) -> str | None:
    """The first header that names a structure column, else None (no structures)."""
    for header in headers:
        name = header.strip().lower()
        if name in STRUCTURE_HEADERS or name.endswith("smiles"):
            return header
    return None


#: How many filled cells of a column are checked when deciding whether it holds reactions.
REACTION_SAMPLE = 20


def reaction_columns(headers: Sequence[str], rows: Sequence[Sequence[object]]) -> set[str]:
    """Headers whose first filled cells (up to :data:`REACTION_SAMPLE`) are all reaction SMILES
    or RXN text, such as USPTO's ``rxn_smiles``. Decided from the file's first rows, so every
    batch of the file gets the same kinds."""
    from chemsuite.core.reactions import looks_like_reaction

    out: set[str] = set()
    for i, header in enumerate(headers):
        sample: list[object] = []
        for row in rows:
            value = row[i] if i < len(row) else None
            if value is not None and str(value).strip():
                sample.append(value)
                if len(sample) >= REACTION_SAMPLE:
                    break
        if sample and all(isinstance(v, str) and looks_like_reaction(v) for v in sample):
            out.add(header)
    return out


def unique_headers(headers: Sequence[str]) -> list[str]:
    """Non-empty, unique column names: blanks become ``Column N``, repeats get `` (2)``."""
    out: list[str] = []
    seen: set[str] = set()
    for i, header in enumerate(headers, start=1):
        base = header.strip() or f"Column {i}"
        name, n = base, 2
        while name in seen:
            name, n = f"{base} ({n})", n + 1
        seen.add(name)
        out.append(name)
    return out


@contextmanager
def open_binary(path: str | Path) -> Iterator[tuple[IO[bytes], IO[bytes]]]:
    """``(stream, raw)``: *stream* yields file content (decompressed for ``.gz``); *raw* is the
    file on disk, whose ``tell()`` measures progress against the file size."""
    _, gzipped = split_suffix(path)
    with open(path, "rb") as raw:
        if gzipped:
            with gzip.GzipFile(fileobj=raw) as stream:
                yield stream, raw
        else:
            yield raw, raw


def detect_encoding(sample: bytes) -> str:
    """UTF-8 (with or without BOM) when the sample decodes as UTF-8, else Windows-1252.

    Excel on Windows still writes CSV in the local code page; reading it as UTF-8 would turn
    every µ, ° or Å into an error.
    """
    if sample.startswith(b"\xef\xbb\xbf"):
        return "utf-8-sig"
    try:
        sample.decode("utf-8")
    except UnicodeDecodeError as err:
        if err.start < len(sample) - 3:  # not just a character cut off at the sample's end
            return "cp1252"
    return "utf-8"


#: The codec error handler that reads bytes which are not valid in the file's encoding as
#: Windows-1252 (Latin-1 for the five bytes Windows-1252 leaves undefined), so no character
#: of a file is ever lost: a UTF-8 file with a stray µ from another code page, or a
#: Windows-1252 file whose first accent comes after the sample :func:`detect_encoding` saw.
KEEP_BYTES = "chemsuite-keep-bytes"


def _keep_bytes(error: UnicodeError) -> tuple[str, int]:
    if not isinstance(error, UnicodeDecodeError):
        raise error
    bad = error.object[error.start : error.end]
    return bad.decode("cp1252", errors="ignore") or bad.decode("latin-1"), error.end


codecs.register_error(KEEP_BYTES, _keep_bytes)


def decode(data: bytes) -> str:
    """*data* as text: UTF-8, with any other bytes read as Windows-1252 (never lost)."""
    return data.decode("utf-8", errors=KEEP_BYTES)


@contextmanager
def open_text(path: str | Path) -> Iterator[tuple[IO[str], IO[bytes]]]:
    """``(text stream, raw file)`` with the encoding detected from the first 64 KB; bytes
    further on that do not fit it are read as Windows-1252 (see :data:`KEEP_BYTES`)."""
    with open_binary(path) as (stream, raw):
        buffered = io.BufferedReader(stream) if not hasattr(stream, "peek") else stream
        encoding = detect_encoding(buffered.peek(65536)[:65536])
        text = io.TextIOWrapper(buffered, encoding=encoding, errors=KEEP_BYTES, newline="")
        try:
            yield text, raw
        finally:
            text.detach()


@contextmanager
def atomic_write(path: str | Path, mode: str = "w", **kwargs) -> Iterator[IO]:
    """Write to a temporary file next to *path* and move it into place only on success.

    A crash or an exception mid-write never leaves a truncated file where the user's file was.
    """
    path = Path(path)
    fd, tmp_name = tempfile.mkstemp(dir=path.parent, prefix=f".{path.name}.", suffix=".tmp")
    tmp = Path(tmp_name)
    try:
        with os.fdopen(fd, mode, **kwargs) as handle:
            yield handle
            handle.flush()
            os.fsync(handle.fileno())
        os.replace(tmp, path)
    except BaseException:
        tmp.unlink(missing_ok=True)
        raise


def file_size(path: str | Path) -> int:
    return os.path.getsize(path)
