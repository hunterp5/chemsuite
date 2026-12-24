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
"""The pockets a document keeps on its proteins (Structure ▸ Find Pockets…).

A search's result is stored, never worked out again on load, as the family regions are
(:mod:`.regions`): the engine's clustering is measured and may change between versions
(`docs/pockets/p0-review.md`), and a document must open with the pockets it was saved with.
One :class:`PocketRecord` is one protein's last search — the options it was given, when it ran,
and its pockets best first, which is the order :func:`~..pockets.find.find_pockets` ranked them
in.

A pocket names its lining atoms **by uid**, as the engine does, so an edit elsewhere in the
protein leaves it on the same atoms; a record one of whose lining atoms is gone is stale
(:func:`stale`), shown with a warning and never focused. Its alpha spheres are kept too, because
the pocket's extent is taken from them (:func:`box_points`): its wall is the surface cut near
them, and a docking run's search box is built around them. Their coordinates are saved to three
decimals, as a surface's are, and superposing the protein moves them (:meth:`FoundPockets.move`).

They are saved under ``pockets`` of the protein workspace's state, a list of records. A record
keeps naming its protein while the protein is gone, so undoing a protein's removal brings its
pockets back; those of proteins that are gone are left out only when the document is saved
(:meth:`FoundPockets.to_json`).
"""

from __future__ import annotations

import logging
from collections.abc import Collection, Iterator
from dataclasses import dataclass, replace
from typing import Any

import numpy as np

from ..pockets.model import Options, Pocket, frozen
from ..structure.model import Structure
from .events import Event

log = logging.getLogger(__name__)

#: decimals a sphere's center and radius are saved to, as a surface's points are
PLACES = 3


@dataclass(frozen=True, eq=False)
class KeptPocket:
    """One pocket kept with the document: what the engine found, under the name it goes by."""

    name: str
    pocket: Pocket

    @property
    def measures(self) -> dict[str, float]:
        return self.pocket.measures

    def moved(self, transform: np.ndarray) -> KeptPocket:
        """The pocket with its alpha spheres moved by *transform* (4×4, Å): the protein was
        superposed, and the spheres are coordinates where its lining is uids."""
        moved = self.pocket.sphere_xyz @ transform[:3, :3].T + transform[:3, 3]
        return replace(self, pocket=replace(self.pocket, sphere_xyz=frozen(moved)))

    def to_json(self) -> dict[str, Any]:
        found = self.pocket
        return {
            "name": self.name,
            "xyz": [float(v) for v in np.round(found.sphere_xyz, PLACES).reshape(-1)],
            "radius": [float(v) for v in np.round(found.sphere_radius, PLACES)],
            "apolar": [int(i) for i in np.flatnonzero(found.apolar)],
            "atoms": [int(u) for u in found.atom_uids],
            "measures": {str(k): float(v) for k, v in found.measures.items()},
            "score": float(found.score),
        }

    @classmethod
    def from_json(cls, saved: Any) -> KeptPocket:
        """The pocket *saved* holds; :exc:`ValueError` for anything that is not one."""
        if not isinstance(saved, dict):
            raise ValueError("a pocket must be an object")
        name = saved.get("name")
        if not isinstance(name, str) or not name:
            raise ValueError("a pocket must have its name")
        xyz, radius = _numbers(saved.get("xyz")), _numbers(saved.get("radius"))
        if xyz is None or radius is None or len(xyz) != 3 * len(radius):
            raise ValueError("a pocket's alpha spheres are a center and a radius each")
        apolar = _whole(saved.get("apolar", []))
        if apolar is None or any(i >= len(radius) for i in apolar):
            raise ValueError("a pocket's apolar spheres are its own, by number")
        atoms = _whole(saved.get("atoms"))
        if atoms is None:
            raise ValueError("a pocket names its lining atoms by uid")
        measures = saved.get("measures")
        if not isinstance(measures, dict) or not all(_number(v) for v in measures.values()):
            raise ValueError("a pocket's measures are numbers by name")
        score = saved.get("score")
        if not _number(score):
            raise ValueError("a pocket's score is a number")
        marked = np.zeros(len(radius), bool)
        marked[apolar] = True
        return cls(
            name,
            Pocket(
                sphere_xyz=frozen(np.array(xyz, float).reshape(-1, 3)),
                sphere_radius=frozen(np.array(radius, float)),
                apolar=frozen(marked),
                atom_uids=frozen(np.array(atoms, np.int64)),
                measures={str(k): float(v) for k, v in measures.items()},
                score=float(score),
            ),
        )


@dataclass(frozen=True, eq=False)
class PocketRecord:
    """One protein's last search: its options, when it ran, and its pockets best first."""

    protein: str
    options: Options
    found: tuple[KeptPocket, ...]
    searched: str = ""  # ISO 8601, local time

    def __len__(self) -> int:
        return len(self.found)

    def to_json(self) -> dict[str, Any]:
        return {
            "protein": self.protein,
            "options": self.options.state(),
            "searched": self.searched,
            "pockets": [kept.to_json() for kept in self.found],
        }

    @classmethod
    def from_json(cls, saved: Any) -> PocketRecord:
        """The record *saved* holds; :exc:`ValueError` for anything that is not one."""
        if not isinstance(saved, dict):
            raise ValueError("a pocket search must be an object")
        protein = saved.get("protein")
        if not isinstance(protein, str) or not protein:
            raise ValueError("a pocket search must name its protein")
        searched = saved.get("searched", "")
        if not isinstance(searched, str):
            raise ValueError("when a search ran is text")
        pockets = saved.get("pockets")
        if not isinstance(pockets, list):
            raise ValueError("a pocket search lists its pockets")
        return cls(
            protein,
            options_from(saved.get("options")),
            tuple(KeptPocket.from_json(entry) for entry in pockets),
            searched,
        )


def options_from(saved: Any) -> Options:
    """The options *saved* holds, those it does not name left at their measured defaults;
    :exc:`ValueError` for values the engine refuses."""
    if not isinstance(saved, dict):
        return Options()
    default, given = Options(), {}
    for name, value in saved.items():
        if name not in Options.__dataclass_fields__:
            continue  # an option a newer chemsuite has and this one does not
        was = getattr(default, name)
        if isinstance(was, bool):
            if not isinstance(value, bool):
                raise ValueError(f"a pocket search's {name} is yes or no")
            given[name] = value
        elif isinstance(was, int):
            if type(value) is not int:
                raise ValueError(f"a pocket search's {name} is a whole number")
            given[name] = value
        else:
            if not _number(value):
                raise ValueError(f"a pocket search's {name} is a number")
            given[name] = float(value)
    return Options(**given)


class FoundPockets:
    """A document's pockets: one record per protein searched, its newest search."""

    def __init__(self) -> None:
        self._kept: dict[str, PocketRecord] = {}
        #: emitted with a protein id when its pockets change ("" for many)
        self.changed = Event()

    def __iter__(self) -> Iterator[PocketRecord]:
        return iter(tuple(self._kept.values()))

    def __len__(self) -> int:
        return len(self._kept)

    def __bool__(self) -> bool:
        return bool(self._kept)

    def __contains__(self, protein: object) -> bool:
        return protein in self._kept

    def of(self, protein: str) -> PocketRecord | None:
        """*protein*'s last search, or None where it has not been searched."""
        return self._kept.get(protein)

    # -- changing -------------------------------------------------------------------------------
    def put(self, record: PocketRecord) -> None:
        """*record* in place of its protein's last search."""
        self._kept[record.protein] = record
        self.changed.emit(record.protein)

    def remove(self, protein: str) -> bool:
        """Forget what was found in *protein*; False when nothing was."""
        if self._kept.pop(protein, None) is None:
            return False
        self.changed.emit(protein)
        return True

    def clear(self) -> None:
        if self._kept:
            self._kept.clear()
            self.changed.emit("")

    def follow(self, source: str, copy: str) -> None:
        """Give the protein *copy*, a copy of *source*, the pockets *source* has."""
        found = self._kept.get(source)
        self._kept.pop(copy, None)
        if found is not None:
            self._kept[copy] = PocketRecord(copy, found.options, found.found, found.searched)

    def move(self, protein: str, transform: np.ndarray) -> None:
        """Move the alpha spheres of *protein*'s pockets by *transform* (4×4, Å), so the
        surface and the search box a pocket gives stay on the pocket."""
        found = self._kept.get(protein)
        if found is None or not found.found:
            return
        moved = tuple(kept.moved(transform) for kept in found.found)
        self._kept[protein] = replace(found, found=moved)
        self.changed.emit(protein)

    # -- saving ---------------------------------------------------------------------------------
    def load(self, saved: Any) -> None:
        """The records *saved* lists, damaged entries left out."""
        if not isinstance(saved, list):
            return
        for entry in saved:
            try:
                record = PocketRecord.from_json(entry)
            except ValueError as err:
                log.warning("left out a damaged pocket search: %s", err)
                continue
            self._kept.setdefault(record.protein, record)

    def to_json(self, here: Collection[str]) -> list[dict]:
        """The searches of the proteins *here*, as the document saves them."""
        return [record.to_json() for record in self._kept.values() if record.protein in here]


# -- from a search ----------------------------------------------------------------------------
def record_of(protein: str, found, searched: str = "") -> PocketRecord:
    """What a search *found* (a :class:`~..pockets.model.Pockets`) as the document keeps it,
    its pockets named in the order they were ranked."""
    kept = tuple(KeptPocket(f"Pocket {n}", pocket) for n, pocket in enumerate(found, start=1))
    return PocketRecord(protein, found.options, kept, searched)


def lining_atoms(structure: Structure, kept: KeptPocket) -> np.ndarray:
    """The atoms of *structure* that line *kept*, a mask over its atoms."""
    index = structure.indices(kept.pocket.atom_uids)
    mask = np.zeros(structure.n_atoms, bool)
    mask[index[index >= 0]] = True
    return mask


def box_points(kept: KeptPocket) -> np.ndarray:
    """What a pocket's extent is taken from: its alpha sphere centers (m, 3), the points a
    surface is cut near and a docking box is built around."""
    return np.asarray(kept.pocket.sphere_xyz, dtype=float).reshape(-1, 3)


def stale(record: PocketRecord, structure: Structure) -> bool:
    """Whether *structure* has lost an atom that lined one of *record*'s pockets: the protein
    was edited under the search, and what it found is no longer what is there."""
    return any((structure.indices(kept.pocket.atom_uids) < 0).any() for kept in record.found)


def _number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)


def _numbers(values: Any) -> list[float] | None:
    """*values* as floats, or None when they are not a list of numbers."""
    if not isinstance(values, list) or not all(_number(v) for v in values):
        return None
    return [float(v) for v in values]


def _whole(values: Any) -> list[int] | None:
    """*values* as whole numbers, none of them below zero; None for anything else."""
    if not isinstance(values, list) or not all(type(v) is int and v >= 0 for v in values):
        return None
    return list(values)
