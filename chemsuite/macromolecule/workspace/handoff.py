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
"""Hand-off files: rows the standalone viewer sends to a chemsuite table document.

A hand-off is the container every chemsuite file uses (:mod:`chemsuite.core.container`, format
``chemsuite-handoff``): ``meta`` holds the rows (column → values, as text), which columns hold
structures, which column names a structure (its asset id) and the undo label; ``assets`` holds
the structures the rows name. A whole session is sent as a session file instead
(:mod:`.file`). Files are written to a folder of their own, and the receiver deletes each one
once it has taken it; :func:`sweep` clears any left behind.

Taking rows into a document whose structures may clash is :func:`merge`: a structure the
document already holds, byte for byte, is reused; one whose id is taken is renamed, in the rows
too.
"""

from __future__ import annotations

import json
import time
import uuid
from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass, field
from pathlib import Path

from chemsuite import __version__
from chemsuite.core import container
from chemsuite.core.assets import Asset

from . import file as session_file

FORMAT = "chemsuite-handoff"
VERSION = 1
SUFFIX = ".cshandoff"
WHAT = "chemsuite hand-off"
FOLDER = "handoff"  # under the cache folder
MAX_AGE_S = 24 * 3600  # a hand-off nobody took is swept after a day


class HandoffError(container.ContainerError):
    """Not a hand-off file, a damaged one, or one from a newer chemsuite."""


@dataclass(frozen=True)
class Rows:
    """Rows to add to a table, and the structures they name."""

    cells: dict[str, list[str]]
    label: str
    structures: tuple[str, ...] = ()  # columns holding molecules (molfiles or SMILES)
    link: str = ""  # the column that names a structure by its asset id
    assets: tuple[Asset, ...] = field(default=())

    def __len__(self) -> int:
        return len(next(iter(self.cells.values()), []))


def write(path: str | Path, rows: Rows) -> None:
    """Write *rows* to a hand-off file at *path*, in one step."""
    body = {"cells": rows.cells, "label": rows.label, "structures": list(rows.structures),
            "link": rows.link}  # fmt: skip
    meta = {
        "format": FORMAT.encode(),
        "version": str(VERSION).encode(),
        "created_by": f"chemsuite {__version__}".encode(),
        "rows": json.dumps(body).encode(),
    }

    def fill(connection) -> None:
        connection.executescript(container.META)
        container.write_meta(connection, meta)
        container.write_assets(connection, rows.assets)

    container.atomic_save(path, fill)


def read(path: str | Path) -> Rows:
    """The hand-off at *path*. Raises :class:`HandoffError` or ``OSError``."""

    def take(connection) -> Rows:
        meta = container.read_meta(connection)
        container.check_version(meta, FORMAT, VERSION, error=HandoffError, what=WHAT)
        body = json.loads(meta["rows"])
        cells = {str(k): [str(v) for v in values] for k, values in body["cells"].items()}
        if len({len(v) for v in cells.values()}) > 1:
            raise HandoffError(f"{Path(path).name} is damaged (columns of different lengths)")
        assets = container.read_assets(connection, error=HandoffError)
        return Rows(cells, str(body.get("label") or "Received rows"),
                    tuple(str(s) for s in body.get("structures", ())), str(body.get("link", "")),
                    tuple(assets))  # fmt: skip

    return container.read_container(path, take, error=HandoffError, what=WHAT)


def is_handoff(path: str | Path) -> bool:
    return str(path).lower().endswith(SUFFIX)


# -- the folder ----------------------------------------------------------------------------------
def new_path(folder: Path, suffix: str = SUFFIX) -> Path:
    """A fresh file name in *folder* (made if needed)."""
    folder.mkdir(parents=True, exist_ok=True)
    return folder / f"{time.strftime('%Y%m%d-%H%M%S')}-{uuid.uuid4().hex[:8]}{suffix}"


def sweep(folder: Path, max_age: float = MAX_AGE_S, now: float | None = None) -> int:
    """Delete the hand-offs in *folder* older than *max_age* seconds; returns how many."""
    now = time.time() if now is None else now
    gone = 0
    if not folder.is_dir():
        return 0
    for path in folder.iterdir():
        if path.suffix.lower() not in (SUFFIX, session_file.SUFFIX):
            continue
        try:
            if now - path.stat().st_mtime > max_age:
                path.unlink()
                gone += 1
        except OSError:  # being written or read by the other app: next time
            continue
    return gone


def owned(path: str | Path, folder: Path) -> bool:
    """Whether *path* is a hand-off in *folder* (which the receiver deletes once taken)."""
    try:
        return Path(path).resolve().parent == folder.resolve()
    except OSError:
        return False


# -- taking rows into a document -----------------------------------------------------------------
@dataclass(frozen=True)
class Merged:
    """What :func:`merge` decided: the structures to add (under ids free in the document) and
    the rows with their links renamed to match."""

    added: tuple[Asset, ...]
    cells: dict[str, list[str]]
    reused: tuple[str, ...]  # the document's own structures the rows now name
    renamed: dict[str, str]  # incoming id → the id it was given


def merge(rows: Rows, held: Mapping[str, Asset], unique: Callable[[str], str]) -> Merged:
    """Fit *rows*' structures into a document holding *held*: one it holds with the same kind
    and bytes is reused (under its own id); any other whose id is taken gets a new one from
    *unique* (the store's ``unique_asset_id``). The rows' :attr:`Rows.link` cells follow."""
    by_bytes = {(a.kind, a.data()): a.id for a in held.values()}
    ids: dict[str, str] = {}
    reused: list[str] = []
    fresh: list[Asset] = []
    for asset in rows.assets:
        same = by_bytes.get((asset.kind, asset.data()))
        if same is not None:
            ids[asset.id] = same
            reused.append(same)
        else:
            fresh.append(asset)
    clashes = session_file.new_ids([a.id for a in fresh], unique)
    ids |= clashes
    added = tuple(session_file.remap_assets(fresh, clashes))
    cells = {k: list(v) for k, v in rows.cells.items()}
    if rows.link in cells:
        cells[rows.link] = [ids.get(v, v) for v in cells[rows.link]]
    renamed = {old: new for old, new in ids.items() if old != new}
    return Merged(added, cells, tuple(dict.fromkeys(reused)), renamed)


def proteins_named(rows: Mapping[str, Iterable[str]], link: str) -> list[str]:
    """The asset ids *rows*' *link* column names, each once, in order."""
    return list(dict.fromkeys(str(v) for v in rows.get(link, ()) if v))
