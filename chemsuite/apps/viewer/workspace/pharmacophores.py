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
"""The pharmacophores a document keeps, each in one protein's frame.

A hypothesis (:mod:`chemsuite.apps.viewer.pharmacophore.model`) is worked out in a pocket, so it
belongs to the protein whose coordinates it was built in: :class:`Kept` is one hypothesis, its
protein, the id it is known by (``h1``, ``h2``, … as the alignments use ``a1``) and what is drawn of
it — the whole hypothesis shown or hidden, and single features hidden within it. Hiding is kept with
the document, so the pocket looks on reopening as it was left, and it is not
:attr:`~chemsuite.apps.viewer.pharmacophore.model.Feature.disabled`, which takes a feature out of
*matching* as well.

They are saved under ``pharmacophores`` of the protein workspace's state, a list in the order
they were made. A hypothesis keeps naming its protein while the protein is gone, so undoing a
protein's removal brings its pharmacophores back; those of proteins that are gone are left out
only when the document is saved (:meth:`Pharmacophores.to_json`). An entry written by a newer
chemsuite is kept as it stands and saved back unchanged rather than half read.
"""

from __future__ import annotations

import logging
from collections.abc import Collection, Iterator, Mapping
from dataclasses import dataclass, field, replace
from typing import Any

import numpy as np

from chemsuite.apps.viewer.pharmacophore.model import VERSION, Feature, Hypothesis

from .events import Event

log = logging.getLogger(__name__)


@dataclass(frozen=True)
class Kept:
    """One hypothesis kept with the document, in *protein*'s frame."""

    id: str
    protein: str
    hypothesis: Hypothesis
    #: the whole hypothesis is drawn in the pocket
    visible: bool = True
    #: the features not drawn, by their index in the hypothesis
    hidden: frozenset[int] = field(default_factory=frozenset)

    @property
    def name(self) -> str:
        return self.hypothesis.name

    @property
    def drawn(self) -> tuple[Feature, ...]:
        """The features drawn in the pocket (none when the hypothesis is hidden)."""
        if not self.visible:
            return ()
        return tuple(f for k, f in enumerate(self.hypothesis.features) if k not in self.hidden)

    def shows(self, index: int) -> bool:
        """Whether the feature numbered *index* is drawn."""
        return index not in self.hidden

    def showing(self, index: int, on: bool) -> Kept:
        """The same entry with the feature numbered *index* drawn or hidden."""
        hidden = set(self.hidden)
        if on:
            hidden.discard(index)
        else:
            hidden.add(index)
        return replace(self, hidden=frozenset(hidden))

    def moved(self, transform: np.ndarray) -> Kept:
        """The same entry after a 4×4 rigid *transform* (its protein was moved)."""
        return replace(self, hypothesis=self.hypothesis.moved(transform))

    def to_json(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "id": self.id,
            "protein": self.protein,
            "pharmacophore": self.hypothesis.to_json(),
        }
        if not self.visible:
            out["visible"] = False
        if self.hidden:
            out["hidden"] = sorted(self.hidden)
        return out

    @classmethod
    def from_json(cls, saved: Any) -> Kept:
        """The entry *saved* holds; :exc:`ValueError` for anything that is not one."""
        if not isinstance(saved, dict):
            raise ValueError("a kept pharmacophore must be an object")
        protein = saved.get("protein")
        if not isinstance(protein, str) or not protein:
            raise ValueError("a kept pharmacophore must name its protein")
        hidden = saved.get("hidden")
        if hidden is not None and not isinstance(hidden, list):
            raise ValueError("a kept pharmacophore's hidden features must be a list")
        numbers = [k for k in (hidden or []) if isinstance(k, int) and not isinstance(k, bool)]
        id = saved.get("id")
        return cls(
            id=id if isinstance(id, str) else "",
            protein=protein,
            hypothesis=Hypothesis.from_json(saved.get("pharmacophore")),
            visible=saved.get("visible", True) is not False,
            hidden=frozenset(numbers),
        )


class Pharmacophores:
    """A document's pharmacophores, in the order they were made."""

    def __init__(self) -> None:
        self._kept: dict[str, Kept] = {}
        self._newer: list[Any] = []  # entries from a newer chemsuite, kept as they stand
        #: emitted (with no arguments) when one is added, changed, hidden or removed
        self.changed = Event()

    def __iter__(self) -> Iterator[Kept]:
        return iter(tuple(self._kept.values()))

    def __len__(self) -> int:
        return len(self._kept)

    def __bool__(self) -> bool:
        return bool(self._kept) or bool(self._newer)

    def get(self, id: str) -> Kept | None:
        return self._kept.get(id)

    def of(self, protein: str) -> tuple[Kept, ...]:
        """*protein*'s pharmacophores, oldest first."""
        return tuple(kept for kept in self._kept.values() if kept.protein == protein)

    def proteins(self) -> tuple[str, ...]:
        """The proteins that have at least one, in the order they first appear."""
        return tuple(dict.fromkeys(kept.protein for kept in self._kept.values()))

    # -- changing -------------------------------------------------------------------------------
    def add(self, protein: str, hypothesis: Hypothesis, *, visible: bool = True) -> Kept:
        """Keep *hypothesis* in *protein*'s frame under a free id; returns the entry."""
        return self.put(Kept(self._free(), protein, hypothesis, visible))

    def put(self, kept: Kept) -> Kept:
        """Keep *kept* beside those here, under its own id when that is free, else a new one
        (it is added, never put in place of one here: :meth:`set_hypothesis` does that)."""
        if not kept.id or kept.id in self._kept:
            kept = replace(kept, id=self._free())
        self._kept[kept.id] = kept
        self.changed.emit()
        return kept

    def rename(self, id: str, name: str) -> bool:
        found = self._kept.get(id)
        if found is None or found.name == name:
            return False
        self._kept[id] = replace(found, hypothesis=replace(found.hypothesis, name=name))
        self.changed.emit()
        return True

    def set_hypothesis(self, id: str, hypothesis: Hypothesis) -> bool:
        """Put *hypothesis* in place of the one kept under *id* (an edit in the panel)."""
        found = self._kept.get(id)
        if found is None or found.hypothesis == hypothesis:
            return False
        self._kept[id] = replace(found, hypothesis=hypothesis)
        self.changed.emit()
        return True

    def set_feature(self, id: str, index: int, feature: Feature) -> bool:
        """Put *feature* in place of the one at *index* (its type, tolerance, weight, label or
        direction edited in the panel). Every index stays where it was, so what is hidden and
        what is lit still name the same features."""
        found = self._kept.get(id)
        features = () if found is None else found.hypothesis.features
        if found is None or not 0 <= index < len(features) or features[index] == feature:
            return False
        edited = features[:index] + (feature,) + features[index + 1 :]
        self._kept[id] = replace(found, hypothesis=replace(found.hypothesis, features=edited))
        self.changed.emit()
        return True

    def add_feature(self, id: str, feature: Feature) -> Feature | None:
        """Add *feature* to the end, where it moves no other feature's index."""
        found = self._kept.get(id)
        if found is None:
            return None
        features = (*found.hypothesis.features, feature)
        self._kept[id] = replace(found, hypothesis=replace(found.hypothesis, features=features))
        self.changed.emit()
        return feature

    def remove_feature(self, id: str, index: int) -> bool:
        """Forget the feature at *index*, bringing what is hidden down with it: hidden features
        are kept by index, so every index above the one removed moves down one."""
        found = self._kept.get(id)
        features = () if found is None else found.hypothesis.features
        if found is None or not 0 <= index < len(features):
            return False
        hidden = frozenset(one if one < index else one - 1 for one in found.hidden if one != index)
        self._kept[id] = replace(
            found,
            hypothesis=replace(found.hypothesis, features=features[:index] + features[index + 1 :]),
            hidden=hidden,
        )
        self.changed.emit()
        return True

    def set_visible(self, id: str, on: bool) -> bool:
        found = self._kept.get(id)
        if found is None or found.visible == on:
            return False
        self._kept[id] = replace(found, visible=on)
        self.changed.emit()
        return True

    def set_feature_visible(self, id: str, index: int, on: bool) -> bool:
        found = self._kept.get(id)
        if found is None or found.shows(index) == on:
            return False
        self._kept[id] = found.showing(index, on)
        self.changed.emit()
        return True

    def remove(self, id: str) -> bool:
        if self._kept.pop(id, None) is None:
            return False
        self.changed.emit()
        return True

    def clear(self) -> None:
        if self._kept or self._newer:
            self._kept.clear()
            self._newer.clear()
            self.changed.emit()

    def put_of(self, protein: str, kept: Collection[Kept]) -> None:
        """Set *protein*'s pharmacophores as they are (an undoable edit that moved its protein,
        or its undo)."""
        for id in [id for id, one in self._kept.items() if one.protein == protein]:
            del self._kept[id]
        for one in kept:
            self._kept[one.id or self._free()] = one
        self.changed.emit()

    # -- saving and loading ---------------------------------------------------------------------
    def load(self, saved: Any, ids: Mapping[str, str] | None = None) -> int:
        """Add the pharmacophores *saved* holds (a list of their JSON), each one's protein
        renamed by *ids*; returns how many were added. A damaged entry is left out, one from a
        newer chemsuite kept as it stands."""
        added = 0
        for item in saved if isinstance(saved, list) else []:
            try:
                found = Kept.from_json(item)
            except ValueError as error:
                if _is_newer(item):
                    self._newer.append(item)
                else:
                    log.warning("ignored a damaged pharmacophore: %s", error)
                continue
            if ids:
                found = replace(found, protein=ids.get(found.protein, found.protein))
            self.put(found)
            added += 1
        return added

    def to_json(self, present: Collection[str]) -> list[Any]:
        """What the document saves: the entries whose protein is in *present*, and the ones
        from a newer chemsuite exactly as they were read."""
        out: list[Any] = [kept.to_json() for kept in self._kept.values() if kept.protein in present]
        return out + list(self._newer)

    def _free(self) -> str:
        number = len(self._kept) + 1
        while f"h{number}" in self._kept:
            number += 1
        return f"h{number}"


def _is_newer(saved: Any) -> bool:
    """Whether *saved* is an entry a newer chemsuite wrote (so it is kept, not dropped)."""
    if not isinstance(saved, dict):
        return False
    found = saved.get("pharmacophore")
    version = found.get("version") if isinstance(found, dict) else None
    return isinstance(version, int) and not isinstance(version, bool) and version > VERSION
