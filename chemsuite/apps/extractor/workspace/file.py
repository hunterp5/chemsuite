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
from dataclasses import asdict
from pathlib import Path

from chemsuite import __version__
from chemsuite.apps.extractor.compounds.join import RowKey
from chemsuite.apps.extractor.pages.source import KINDS, Source
from chemsuite.apps.extractor.recognize.found import Findings, Structure
from chemsuite.apps.extractor.recognize.read import Reading
from chemsuite.apps.extractor.tables.table import Cell, Drawn, Row, Table
from chemsuite.core import container
from chemsuite.core.assets import Asset
from chemsuite.core.jobs import CancelToken

from . import drawing
from .review import UNTOUCHED, Contents, Review, Settled, State, key_of

FORMAT = "chemsuite-extraction"
VERSION = 4  # the newest format this version reads
SUFFIX = ".csxt"
WHAT = "chemsuite extraction"
#: the asset that is the article or patent; its meta says which kind of file it is
SOURCE = "source"
KIND = "kind"
SEARCHED = "searched"
TOLD = "told"
TABLES = "tables"
TEXTS = "texts"
SETTLED = "settled"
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
        TOLD: json.dumps(sorted(findings.told)).encode(),
        TABLES: json.dumps([asdict(table) for table in findings.tables]).encode(),
        TEXTS: json.dumps([[*key, text] for key, text in contents.texts.items()]).encode(),
        SETTLED: json.dumps(
            [[*key, one.state.value, one.smiles] for key, one in contents.settled.items()]
        ).encode(),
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
    facts = {"place": one.place, "box": one.box, "marks": one.marks, "filed": one.filed,
             "name": one.name}  # fmt: skip
    if one.reading is not None:
        read = one.reading
        facts["reading"] = {"labels": read.labels, "places": read.places, "bonds": read.bonds,
                            "smiles": read.smiles, "confidence": read.confidence}  # fmt: skip
    if review != UNTOUCHED:
        facts["state"] = review.state.value
    if review.label is not None:
        facts["label"] = review.label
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
                     int(facts["marks"]), str(facts["filed"]),
                     str(facts.get("name", "")))  # fmt: skip


def _table(plain: dict) -> Table:
    rows = tuple(Row(str(row["label"]), tuple(_cell(cell) for cell in row["cells"]))
                 for row in plain["rows"])  # fmt: skip
    heads = tuple(str(head) for head in plain["columns"])
    return Table(int(plain["place"]), str(plain["title"]), heads, rows, _drawn(plain["over"]))


def _cell(plain: dict) -> Cell:
    box = None
    if plain["box"] is not None:
        top, left, low, right = (int(v) for v in plain["box"])
        box = (top, left, low, right)
    return Cell(str(plain["text"]), box, float(plain["sure"]), _drawn(plain["drawn"]))


def _drawn(plain: list) -> tuple[Drawn, ...]:
    return tuple((int(place), int(number)) for place, number in plain)


def _review(facts: dict) -> Review:
    drawn, label = facts.get("drawing"), facts.get("label")
    return Review(State(facts.get("state", State.UNREVIEWED.value)),
                  None if drawn is None else drawing.from_plain(drawn),
                  None if label is None else str(label))  # fmt: skip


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
        told = frozenset(int(place) for place in json.loads(meta.get(TOLD, b"[]")))
        tables = tuple(_table(plain) for plain in json.loads(meta.get(TABLES, b"[]")))
        texts = {
            (int(place), int(number), int(row), int(column)): str(text)
            for place, number, row, column, text in json.loads(meta.get(TEXTS, b"[]"))
        }
        settled = {
            RowKey(int(place), int(number), int(row)): Settled(State(state), str(smiles))
            for place, number, row, state, smiles in json.loads(meta.get(SETTLED, b"[]"))
        }
        found = Findings(tuple(structures), searched, tables, told)
        return Contents(source, found, reviews, texts, settled)

    return container.read_container(path, load, error=ExtractionFileError, what=WHAT)


def is_extraction(path: str | Path) -> bool:
    return Path(path).suffix.lower() == SUFFIX
