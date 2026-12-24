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

"""extractor's files (``.csxt``): the SQLite container every chemsuite file uses
(:mod:`chemsuite.core.container`), holding the article or patent itself, so a document opens
anywhere as it was saved."""

from __future__ import annotations

from pathlib import Path

from chemsuite import __version__
from chemsuite.apps.extractor.pages.source import KINDS, Source
from chemsuite.core import container
from chemsuite.core.assets import Asset
from chemsuite.core.jobs import CancelToken

FORMAT = "chemsuite-extraction"
VERSION = 1  # the newest format this version reads
SUFFIX = ".csxt"
WHAT = "chemsuite extraction"
#: the asset that is the article or patent; its meta says which kind of file it is
SOURCE = "source"
KIND = "kind"


class ExtractionFileError(container.ContainerError):
    """Not an extractor file, a damaged one, or one from a newer chemsuite."""


def save(path: str | Path, source: Source | None, cancel: CancelToken | None = None) -> None:
    """Write the document to *path*, replacing the file there in one step."""
    meta = {
        "format": FORMAT.encode(),
        "version": str(VERSION).encode(),
        "app_version": __version__.encode(),
    }
    assets = []
    if source is not None:
        assets.append(Asset(SOURCE, SOURCE, source.name, source.data, {KIND: source.kind}))

    def write(connection) -> None:
        connection.executescript(container.META)
        container.write_meta(connection, meta)
        container.write_assets(connection, assets, cancel=cancel)

    container.atomic_save(path, write)


def read(path: str | Path) -> Source | None:
    """The article or patent in the file at *path* (None: it was saved empty). Raises
    :class:`ExtractionFileError` for a file that is not one, is damaged, or was saved by a newer
    chemsuite."""

    def load(connection) -> Source | None:
        meta = container.read_meta(connection)
        container.check_version(meta, FORMAT, VERSION, error=ExtractionFileError, what=WHAT)
        for asset in container.read_assets(connection, error=ExtractionFileError):
            if asset.id == SOURCE:
                kind = asset.meta[KIND]
                if kind not in KINDS:
                    raise ExtractionFileError(f"damaged file: a source of kind {kind!r}")
                return Source(asset.name, kind, asset.data())
        return None

    return container.read_container(path, load, error=ExtractionFileError, what=WHAT)


def is_extraction(path: str | Path) -> bool:
    return Path(path).suffix.lower() == SUFFIX
