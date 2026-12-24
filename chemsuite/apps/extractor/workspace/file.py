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
(:mod:`chemsuite.core.container`), holding the article or patent itself and what was found in it,
so a document opens anywhere as it was saved."""

from __future__ import annotations

import json
from pathlib import Path

from chemsuite import __version__
from chemsuite.apps.extractor.pages.source import KINDS, Source
from chemsuite.apps.extractor.recognize.found import Findings, Structure
from chemsuite.apps.extractor.recognize.read import Reading
from chemsuite.core import container
from chemsuite.core.assets import Asset
from chemsuite.core.jobs import CancelToken

from . import drawing
from .review import UNTOUCHED, Contents, Review, State, key_of

FORMAT = "chemsuite-extraction"
VERSION = 2  # the newest format this version reads
SUFFIX = ".csxt"
WHAT = "chemsuite extraction"
#: the asset that is the article or patent; its meta says which kind of file it is
SOURCE = "source"
KIND = "kind"
SEARCHED = "searched"
#: one structure a row, in order: its picture, and the rest of it as JSON
STRUCTURES = """
CREATE TABLE structures (position INTEGER PRIMARY KEY, facts TEXT NOT NULL, picture BLOB NOT NULL);
"""


class ExtractionFileError(container.ContainerError):
    """Not an extractor file, a damaged one, or one from a newer chemsuite."""


def save(path: str | Path, contents: Contents, cancel: CancelToken | None = None) -> None:
    """Write *contents* to *path*, replacing the file there in one step."""
    source, findings = contents.source, contents.findings
    meta = {
        "format": FORMAT.encode(),
        "version": str(VERSION).encode(),
        "app_version": __version__.encode(),
        SEARCHED: json.dumps(sorted(findings.searched)).encode(),
    }
    assets = []
    if source is not None:
        assets.append(Asset(SOURCE, SOURCE, source.name, source.data, {KIND: source.kind}))

    def write(connection) -> None:
        connection.executescript(container.META)
        container.write_meta(connection, meta)
        container.write_assets(connection, assets, cancel=cancel)
        connection.execute(STRUCTURES)
        connection.executemany(
            "INSERT INTO structures VALUES (?, ?, ?)",
            [
                (i, json.dumps(_facts(s, contents.reviews.get(key_of(s), UNTOUCHED))), s.picture)
                for i, s in enumerate(findings.structures)
            ],  # fmt: skip
        )

    container.atomic_save(path, write)


def _facts(one: Structure, review: Review) -> dict:
    facts = {"place": one.place, "box": one.box, "marks": one.marks, "filed": one.filed}
    if one.reading is not None:
        read = one.reading
        facts["reading"] = {"labels": read.labels, "places": read.places, "bonds": read.bonds,
                            "smiles": read.smiles, "confidence": read.confidence}  # fmt: skip
    if review != UNTOUCHED:
        facts["state"] = review.state.value
    if review.drawing is not None:
        facts["drawing"] = drawing.to_plain(review.drawing)
    return facts


def _structure(facts: dict, picture: bytes) -> Structure:
    reading = None
    if (read := facts.get("reading")) is not None:
        reading = Reading(
            tuple(str(label) for label in read["labels"]),
            tuple((float(x), float(y)) for x, y in read["places"]),
            tuple((int(a), int(b), int(kind)) for a, b, kind in read["bonds"]),
            str(read["smiles"]),
            float(read["confidence"]),
        )
    top, left, low, right = (int(v) for v in facts["box"])
    return Structure(int(facts["place"]), (top, left, low, right), bytes(picture), reading,
                     int(facts["marks"]), str(facts["filed"]))  # fmt: skip


def _review(facts: dict) -> Review:
    drawn = facts.get("drawing")
    return Review(State(facts.get("state", State.UNREVIEWED.value)),
                  None if drawn is None else drawing.from_plain(drawn))  # fmt: skip


def read(path: str | Path) -> Contents:
    """What the file at *path* holds. Raises :class:`ExtractionFileError` for a file that is not
    one, is damaged, or was saved by a newer chemsuite."""

    def load(connection) -> Contents:
        meta = container.read_meta(connection)
        container.check_version(meta, FORMAT, VERSION, error=ExtractionFileError, what=WHAT)
        source = None
        for asset in container.read_assets(connection, error=ExtractionFileError):
            if asset.id == SOURCE:
                kind = asset.meta[KIND]
                if kind not in KINDS:
                    raise ExtractionFileError(f"damaged file: a source of kind {kind!r}")
                source = Source(asset.name, kind, asset.data())
        rows = connection.execute("SELECT facts, picture FROM structures ORDER BY position")
        structures, reviews = [], {}
        for text, picture in rows:
            facts = json.loads(text)
            structures.append(_structure(facts, picture))
            if (review := _review(facts)) != UNTOUCHED:
                reviews[key_of(structures[-1])] = review
        searched = frozenset(int(place) for place in json.loads(meta[SEARCHED]))
        return Contents(source, Findings(tuple(structures), searched), reviews)

    return container.read_container(path, load, error=ExtractionFileError, what=WHAT)


def is_extraction(path: str | Path) -> bool:
    return Path(path).suffix.lower() == SUFFIX
