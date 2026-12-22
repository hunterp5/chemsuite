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

"""The restraints a document keeps on its proteins for molecular dynamics (Simulation ▸ Restraints).

Each :class:`Restraint` belongs to one protein and names its atoms by uid, so an edit elsewhere
in the protein leaves it on the same atoms; one whose atoms are gone is still kept, and Simulate
says so. Every run of the protein uses its restraints (``simulate.restraints``, which the bridge
maps these onto, so the workspace never imports the engine).

They are saved under ``md_restraints`` of the protein workspace's state, a list in the order
they were made. Those of proteins that are gone are left out only when the document is saved
(:meth:`MdRestraints.to_json`), so undoing a protein's removal brings them back.
"""

from __future__ import annotations

import logging
import math
from collections.abc import Collection, Iterator
from dataclasses import dataclass
from itertools import count
from typing import Any, Protocol

import numpy as np

from .events import Event

log = logging.getLogger(__name__)

#: the kinds, as ``simulate.restraints`` names them (a test keeps the two in step)
HOLD, FREEZE, DISTANCE = "hold", "freeze", "distance"
KINDS = (HOLD, FREEZE, DISTANCE)


@dataclass(frozen=True)
class Restraint:
    """One restraint: *k* in kcal/mol/Å², *target* and *tolerance* in Å (a distance's only)."""

    key: str  # unique in the document
    protein: str
    kind: str
    uids: tuple[int, ...]
    k: float
    target: float = 0.0
    tolerance: float = 0.0

    def to_json(self) -> dict[str, Any]:
        out: dict[str, Any] = {"key": self.key, "protein": self.protein, "kind": self.kind,
                               "uids": list(self.uids), "k": self.k}  # fmt: skip
        if self.kind == DISTANCE:
            out.update(target=self.target, tolerance=self.tolerance)
        return out

    @classmethod
    def from_json(cls, saved: Any) -> Restraint:
        """:exc:`ValueError` for anything that is not one."""
        if not isinstance(saved, dict):
            raise ValueError("a restraint must be an object")
        key, protein, kind = saved.get("key"), saved.get("protein"), saved.get("kind")
        if not (isinstance(key, str) and key and isinstance(protein, str) and protein):
            raise ValueError("a restraint must have its key and protein")
        if kind not in KINDS:
            raise ValueError(f"a restraint is {', '.join(KINDS)}, not {kind!r}")
        uids = saved.get("uids")
        if not isinstance(uids, list) or not uids or not all(type(u) is int for u in uids):
            raise ValueError("a restraint names its atoms by uid")
        if kind == DISTANCE and len(uids) != 2:
            raise ValueError("a distance restraint is between two atoms")
        numbers = []
        for name in ("k", "target", "tolerance"):
            value = saved.get(name, 0.0)
            if not isinstance(value, (int, float)) or isinstance(value, bool):
                raise ValueError(f"a restraint's {name} must be a number")
            if not math.isfinite(value) or value < 0:
                raise ValueError(f"a restraint's {name} must be a number not below 0")
            numbers.append(float(value))
        return cls(key, protein, kind, tuple(uids), *numbers)


class Drawn(Protocol):
    """What :func:`drawn` asks of the session: a protein's display, and the displays drawn."""

    def shown(self, id: str) -> Any: ...

    @property
    def scene(self) -> Any: ...


class MdRestraints:
    """A document's restraints for MD, in the order they were made."""

    def __init__(self) -> None:
        self._kept: dict[str, Restraint] = {}
        self._keys = count(1)
        #: emitted with a restraint's key when it is added, changed or removed ("" for many)
        self.changed = Event()

    def __iter__(self) -> Iterator[Restraint]:
        return iter(tuple(self._kept.values()))

    def __len__(self) -> int:
        return len(self._kept)

    def __bool__(self) -> bool:
        return bool(self._kept)

    def get(self, key: str) -> Restraint | None:
        return self._kept.get(key)

    def of(self, protein: str) -> tuple[Restraint, ...]:
        """*protein*'s restraints, oldest first."""
        return tuple(r for r in self._kept.values() if r.protein == protein)

    def new_key(self) -> str:
        """A key no restraint here has."""
        while True:
            key = f"r{next(self._keys)}"
            if key not in self._kept:
                return key

    # -- changing -------------------------------------------------------------------------------
    def add(self, restraint: Restraint) -> Restraint:
        """Keep *restraint*, under a new key if its own is taken or empty."""
        if not restraint.key or restraint.key in self._kept:
            restraint = Restraint(self.new_key(), *_fields(restraint)[1:])
        self._kept[restraint.key] = restraint
        self.changed.emit(restraint.key)
        return restraint

    def put(self, restraint: Restraint) -> bool:
        """Put *restraint* in place of the one with its key (a constant or target changed)."""
        if restraint.key not in self._kept or self._kept[restraint.key] == restraint:
            return False
        self._kept[restraint.key] = restraint
        self.changed.emit(restraint.key)
        return True

    def remove(self, key: str) -> bool:
        if self._kept.pop(key, None) is None:
            return False
        self.changed.emit(key)
        return True

    def clear(self) -> None:
        if self._kept:
            self._kept.clear()
            self.changed.emit("")

    # -- saving ---------------------------------------------------------------------------------
    def load(self, saved: Any) -> None:
        """The restraints *saved* lists, damaged entries left out."""
        if not isinstance(saved, list):
            return
        for entry in saved:
            try:
                restraint = Restraint.from_json(entry)
            except ValueError as err:
                log.warning("left out a damaged restraint: %s", err)
                continue
            self._kept.setdefault(restraint.key, restraint)

    def to_json(self, here: Collection[str]) -> list[dict]:
        """The restraints of the proteins *here*, as the document saves them."""
        return [r.to_json() for r in self._kept.values() if r.protein in here]


def _fields(restraint: Restraint) -> tuple:
    return (restraint.key, restraint.protein, restraint.kind, restraint.uids, restraint.k,
            restraint.target, restraint.tolerance)  # fmt: skip


@dataclass(frozen=True)
class Mark:
    """A restraint as the view draws it: its atoms' positions now, and what to write."""

    kind: str
    points: np.ndarray  # (k, 3)
    text: str = ""  # a distance's target


def drawn(restraints: MdRestraints, session: Drawn) -> list[Mark]:
    """Each restraint's atoms that are drawn now, where they are drawn (a playing run's frame
    included): a hold or freeze by those of its atoms that are, a distance only when both of
    its atoms are."""
    out = []
    scene = session.scene.displays
    for restraint in restraints:
        shown = session.shown(restraint.protein)
        if shown is None or shown not in scene:
            continue
        index = shown.structure.indices(np.array(restraint.uids))
        points = shown.xyz[index[index >= 0]]
        if restraint.kind == DISTANCE:
            if len(points) == 2:
                out.append(Mark(DISTANCE, points, f"→ {restraint.target:.1f} Å"))
        elif len(points):
            out.append(Mark(restraint.kind, points))
    return out
