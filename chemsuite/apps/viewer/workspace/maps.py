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
"""The density maps a document shows over its proteins (``docs/DENSITY_PLAN.md``, V2 and V3).

A map is far too large for a document, so it stays where it was opened or fetched to and a
record here points to it by path, as an MD run's frames do (:mod:`.md_runs`):
:class:`MapRecord` keeps the file, where it came from and its credit, and how it is drawn — its
level in σ, style, color, and around what (the selection as it changes, chosen atoms, or the
whole protein) and how far. It says when the file has gone (:attr:`MapRecord.missing`: another
machine's document, or a cleared cache), and the map is then not drawn.

A map is in its protein's frame: when the protein is superposed, :attr:`MapRecord.transform`
(a 4×4, Å) takes the move too (``superpose.MoveMaps``), so the density stays on the atoms.

They are saved under ``maps`` of the protein workspace's state, in the order they were added. A
record keeps naming its protein while the protein is gone, so undoing a protein's removal
brings its maps back; those of proteins that are gone are left out only when the document is
saved. A damaged entry is left out and logged.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

import numpy as np

from ..look import density as looks
from .md_runs import Records

MAP, DIFFERENCE = "map", "difference"
KINDS = (MAP, DIFFERENCE)
#: around what a map is drawn: the selection as it changes (else the focused ligand, else the
#: protein's ligands, else the whole protein), the atoms chosen once, or the whole protein
FOLLOW, ATOMS, PROTEIN = "follow", "atoms", "protein"
AROUND = (FOLLOW, ATOMS, PROTEIN)
#: Å: the reaches offered (as Display ▸ Surface's carving), and a new map's
REACHES = (3.0, 5.0, 8.0, 12.0)
REACH = 5.0
#: σ: a new map's level, and a difference map's
LEVEL = {MAP: 1.5, DIFFERENCE: 3.0}
IDENTITY = tuple(float(x) for x in np.eye(4).ravel())


@dataclass(frozen=True)
class MapRecord:
    """One map kept with the document, over *protein*."""

    key: str  # unique in the document: m1, m2, …
    protein: str
    path: str  # the file, as text (a path on the machine that opened it)
    xray: bool  # whether its structure was solved by X-ray, which decides whether P1 wraps
    name: str = ""  # what menus call it: 1O08 2Fo-Fc, EMD-3488, the file's name
    kind: str = MAP
    source: str = ""  # PDBe, EMDB or File
    credit: str = ""
    level: float = LEVEL[MAP]  # σ
    style: str = looks.MESH
    color: tuple[float, float, float] = looks.BLUE
    around: str = FOLLOW
    atoms: tuple[tuple[str, int], ...] = ()  # (protein, atom uid) each, when around ATOMS
    reach: float = REACH
    visible: bool = True
    transform: tuple[float, ...] = IDENTITY  # 16 numbers, row by row

    @property
    def difference(self) -> bool:
        return self.kind == DIFFERENCE

    @property
    def missing(self) -> bool:
        """Whether its file is not on this machine."""
        return not Path(self.path).is_file()

    @property
    def matrix(self) -> np.ndarray:
        return np.array(self.transform, np.float64).reshape(4, 4)

    def keyed(self, key: str) -> MapRecord:
        return replace(self, key=key)

    def moved(self, transform: np.ndarray) -> MapRecord:
        """The same map after its protein was moved by *transform* (4×4, Å)."""
        moved = np.asarray(transform, np.float64) @ self.matrix
        return replace(self, transform=tuple(float(x) for x in moved.ravel()))

    def to_json(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "key": self.key,
            "protein": self.protein,
            "path": self.path,
            "xray": self.xray,
            "kind": self.kind,
            "level": self.level,
            "style": self.style,
            "color": list(self.color),
            "around": self.around,
            "reach": self.reach,
            "visible": self.visible,
        }
        optional = {
            "name": self.name,
            "source": self.source,
            "credit": self.credit,
            "atoms": [[protein, uid] for protein, uid in self.atoms],
            "transform": list(self.transform) if self.transform != IDENTITY else [],
        }
        out.update({name: value for name, value in optional.items() if value})
        return out

    @classmethod
    def from_json(cls, saved: Any) -> MapRecord:
        """The record *saved* holds; :exc:`ValueError` for anything that is not one. A field
        that is damaged but not needed falls back to its default."""
        if not isinstance(saved, dict):
            raise ValueError("a map must be an object")
        texts = {}
        for name in ("key", "protein", "path"):
            value = saved.get(name)
            if not isinstance(value, str) or not value:
                raise ValueError(f"a map must have its {name}")
            texts[name] = value
        kind = saved.get("kind") if saved.get("kind") in KINDS else MAP
        return cls(
            **texts,
            xray=saved.get("xray") is True,
            name=_text(saved.get("name")),
            kind=kind,
            source=_text(saved.get("source")),
            credit=_text(saved.get("credit")),
            level=_number(saved.get("level"), LEVEL[kind]),
            style=saved.get("style") if saved.get("style") in looks.STYLES else looks.MESH,
            color=_color(saved.get("color")),
            around=saved.get("around") if saved.get("around") in AROUND else FOLLOW,
            atoms=_atoms(saved.get("atoms")),
            reach=_number(saved.get("reach"), REACH, positive=True),
            visible=saved.get("visible") is not False,
            transform=_transform(saved.get("transform")),
        )


class Maps(Records[MapRecord]):
    """A document's density maps, in the order they were added."""

    def __init__(self) -> None:
        super().__init__(MapRecord.from_json, "map")

    def free_key(self) -> str:
        """A key no map here has: m1, m2, …"""
        n = 1
        while self.get(f"m{n}") is not None:
            n += 1
        return f"m{n}"

    def change(self, key: str, **changes: Any) -> bool:
        """Change how the map *key* is drawn; False when there is no such map or nothing
        changed."""
        record = self.get(key)
        return record is not None and self.put(replace(record, **changes))

    def move(self, keys: tuple[str, ...], transform: np.ndarray) -> None:
        """Move the maps *keys* by *transform*, those that are still kept (a map removed since
        stays removed when a superpose is undone)."""
        for key in keys:
            record = self.get(key)
            if record is not None:
                self.put(record.moved(transform))


def _text(value: Any) -> str:
    return value if isinstance(value, str) else ""


def _number(value: Any, default: float, positive: bool = False) -> float:
    if isinstance(value, bool) or not isinstance(value, int | float) or not math.isfinite(value):
        return default
    return default if positive and value <= 0 else float(value)


def _color(value: Any) -> tuple[float, float, float]:
    if isinstance(value, list) and len(value) == 3:
        channels = [_number(v, -1.0) for v in value]
        if all(0.0 <= c <= 1.0 for c in channels):
            return channels[0], channels[1], channels[2]
    return looks.BLUE


def _atoms(value: Any) -> tuple[tuple[str, int], ...]:
    if not isinstance(value, list):
        return ()
    return tuple(
        (pair[0], pair[1])
        for pair in value
        if isinstance(pair, list) and len(pair) == 2 and isinstance(pair[0], str)
        and isinstance(pair[1], int) and not isinstance(pair[1], bool)
    )  # fmt: skip


def _transform(value: Any) -> tuple[float, ...]:
    if not isinstance(value, list) or len(value) != 16:
        return IDENTITY
    numbers = [_number(v, math.nan) for v in value]
    return tuple(numbers) if all(math.isfinite(x) for x in numbers) else IDENTITY
