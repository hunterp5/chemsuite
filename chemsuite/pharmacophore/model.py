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
"""What a pharmacophore is: features, exclusion spheres, and a hypothesis of both.

The feature scheme is **Phase's six types** — A acceptor, D donor, H hydrophobe, N negative,
P positive, R aromatic ring (Dixon et al., *J. Comput. Aided Mol. Design* 2006, 20, 647) — which
map one for one onto MOE's Acc/Don/Hyd/Ani/Cat/Aro and LigandScout's HBA/HBD/H/NI/PI/AR, so the
exports of H4 stay faithful. Two more types are kept internally: **ML** metal coordination, which
MOE writes as ``ML`` and LigandScout as a metal feature, and **XB** a halogen-bond donor, which
LigandScout has and MOE does not (agreed with the user, 2026-12-01: a halogen bond is directional
and is not a hydrophobe, so it keeps its own type and is dropped on the way into ``.ph4``).

A feature is a sphere the matching atom or group must fall inside, optionally with a **direction**
— the unit vector a hydrogen bond, a halogen bond or a ring normal should follow — checked as an
angle after the alignment, never during it (G3PS: Permann, Seidel & Langer, *Molecules* 2021, 26,
7201). An exclusion sphere is where the receptor is: a pose with a heavy atom inside one is
rejected.

Tolerances and angles are **chemsuite's own defaults** (:data:`TOLERANCE`, :data:`ANGLE`): no
vendor publishes theirs, and Phase's survival-score weights could not be verified, so nothing is
copied. Every one of them is editable by hand.

:meth:`Hypothesis.to_json` is versioned (:data:`VERSION`) because a hypothesis is kept with the
document; :meth:`Hypothesis.from_json` raises :class:`ValueError` on anything it cannot read.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any

import numpy as np

#: the file format of :meth:`Hypothesis.to_json`
VERSION = 1

ACCEPTOR = "A"
DONOR = "D"
HYDROPHOBE = "H"
NEGATIVE = "N"
POSITIVE = "P"
RING = "R"
METAL = "ML"
HALOGEN = "XB"

#: every type, in the order a panel lists them
TYPES = (ACCEPTOR, DONOR, HYDROPHOBE, NEGATIVE, POSITIVE, RING, METAL, HALOGEN)

NAMES = {
    ACCEPTOR: "Acceptor",
    DONOR: "Donor",
    HYDROPHOBE: "Hydrophobe",
    NEGATIVE: "Negative",
    POSITIVE: "Positive",
    RING: "Aromatic Ring",
    METAL: "Metal",
    HALOGEN: "Halogen Bond",
}

#: drawn in the pocket; the interaction colors of ``macromolecule/chem/interactions.py`` where a
#: type comes from one, so a feature and the interaction that made it read as the same thing
COLORS = {
    ACCEPTOR: (0.95, 0.35, 0.35),
    DONOR: (0.20, 0.50, 1.00),
    HYDROPHOBE: (0.60, 0.60, 0.60),
    NEGATIVE: (0.90, 0.30, 0.80),
    POSITIVE: (0.30, 0.80, 0.55),
    RING: (0.20, 0.75, 0.35),
    METAL: (0.95, 0.85, 0.35),
    HALOGEN: (0.10, 0.75, 0.80),
}

#: the types that carry a direction
DIRECTED = (ACCEPTOR, DONOR, RING, HALOGEN)

#: default sphere radius, Å: tight on the polar types, wider where a group is being matched
TOLERANCE = {
    ACCEPTOR: 1.0,
    DONOR: 1.0,
    HYDROPHOBE: 1.4,
    NEGATIVE: 1.2,
    POSITIVE: 1.2,
    RING: 1.4,
    METAL: 1.0,
    HALOGEN: 1.2,
}

#: default half-angle allowed off a direction, degrees. A polar atom's is PLIP's own bisector
#: cut-off (``interactions.HBOND_BISECTOR_ANGLE``), which is the cone a hydrogen or a lone pair is
#: taken to sweep when the atom has two or more heavy neighbors to place it
ANGLE = {ACCEPTOR: 50.0, DONOR: 50.0, RING: 30.0, HALOGEN: 30.0}
#: and the cone it sweeps with only one: a hydroxyl's hydrogen turns about its single bond and a
#: carbonyl's lone pairs stand out either side of it, so anything up to square to that bond is
#: fair (``interactions.HBOND_NEIGHBOUR_ANGLE``)
WIDE_ANGLE = 90.0
#: a direction is switched off by **adding** this to its angle: a cone 180° or wider holds every
#: direction, so the matcher asks nothing of it, while the vector and the cone it had both stay,
#: and taking this away again asks for exactly what was asked before (dropping the direction
#: instead cannot be undone, and resetting the angle would lose a wide cone: a hydroxyl's
#: hydrogen sweeps :data:`WIDE_ANGLE`, not :data:`ANGLE`)
ANY_DIRECTION = 180.0


def _point(value: Any, what: str) -> tuple[float, float, float]:
    values = tuple(float(v) for v in value)
    if len(values) != 3:
        raise ValueError(f"{what} needs three numbers, not {len(values)}")
    return values


def _unit(value: Any, what: str) -> tuple[float, float, float]:
    vector = np.array(_point(value, what), float)
    length = float(np.linalg.norm(vector))
    if length < 1e-9:
        raise ValueError(f"{what} has no length")
    return _point(vector / length, what)


@dataclass(frozen=True)
class Feature:
    """One feature of a pharmacophore.

    *kind* is one of :data:`TYPES`; *center* and *tolerance* are the sphere in Å; *direction* is
    a unit vector, pointing the way the interaction goes (from the ligand's atom towards its
    partner) or along a ring's normal, and *angle* the half-angle allowed off it. A feature that
    is *optional* need not match; one that is *disabled* is ignored by the matcher and by every
    export, and is how a chemist tries a hypothesis without it. *label* names it in the panel and
    *origin* says where it came from.
    """

    kind: str
    center: tuple[float, float, float]
    tolerance: float = 1.0
    direction: tuple[float, float, float] | None = None
    angle: float = 45.0
    weight: float = 1.0
    optional: bool = False
    disabled: bool = False
    label: str = ""
    origin: str = ""

    def __post_init__(self) -> None:
        if self.kind not in NAMES:
            raise ValueError(f"unknown feature type {self.kind!r}")
        if self.tolerance <= 0.0:
            raise ValueError(f"a tolerance must be positive, not {self.tolerance}")

    @classmethod
    def make(cls, kind: str, center: Any, direction: Any | None = None, **rest: Any) -> Feature:
        """A feature with this type's default tolerance and angle, its *center* and *direction*
        taken from anything three numbers long (a direction is normalized)."""
        if kind in NAMES and kind not in DIRECTED:
            direction = None
        return cls(
            kind=kind,
            center=_point(center, "a center"),
            tolerance=rest.pop("tolerance", TOLERANCE.get(kind, 1.0)),
            direction=None if direction is None else _unit(direction, "a direction"),
            angle=rest.pop("angle", ANGLE.get(kind, 45.0)),
            **rest,
        )

    @property
    def point(self) -> np.ndarray:
        return np.array(self.center, float)

    @property
    def vector(self) -> np.ndarray | None:
        return None if self.direction is None else np.array(self.direction, float)

    @property
    def directed(self) -> bool:
        """Whether the direction is asked for: a feature at :data:`ANY_DIRECTION` keeps its
        vector but is matched and drawn as though it had none."""
        return self.direction is not None and self.angle < ANY_DIRECTION

    def moved(self, transform: np.ndarray) -> Feature:
        """The same feature after a 4×4 rigid *transform*."""
        center = transform[:3, :3] @ self.point + transform[:3, 3]
        direction = None if self.direction is None else transform[:3, :3] @ self.vector
        return replace(
            self,
            center=_point(center, "a center"),
            direction=None if direction is None else _unit(direction, "a direction"),
        )

    def to_json(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "kind": self.kind,
            "center": [round(v, 4) for v in self.center],
            "tolerance": round(self.tolerance, 4),
            "weight": round(self.weight, 4),
        }
        if self.direction is not None:
            out["direction"] = [round(v, 4) for v in self.direction]
            out["angle"] = round(self.angle, 2)
        for name, value in (("optional", self.optional), ("disabled", self.disabled)):
            if value:
                out[name] = True
        for name, text in (("label", self.label), ("origin", self.origin)):
            if text:
                out[name] = text
        return out

    @classmethod
    def from_json(cls, data: dict[str, Any]) -> Feature:
        """The feature *data* holds; :exc:`ValueError` for anything that is not one (a
        document's saved state is read with no other exception to expect)."""
        try:
            kind = str(data["kind"])
            direction = data.get("direction")
            return cls(
                kind=kind,
                center=_point(data["center"], "a center"),
                tolerance=float(data.get("tolerance", TOLERANCE.get(kind, 1.0))),
                direction=None if direction is None else _unit(direction, "a direction"),
                angle=float(data.get("angle", ANGLE.get(kind, 45.0))),
                weight=float(data.get("weight", 1.0)),
                optional=bool(data.get("optional", False)),
                disabled=bool(data.get("disabled", False)),
                label=str(data.get("label", "")),
                origin=str(data.get("origin", "")),
            )
        except (AttributeError, KeyError, TypeError, ValueError) as error:
            raise ValueError(f"a feature cannot be read: {error}") from error


@dataclass(frozen=True)
class Exclusion:
    """Where the receptor is: a sphere no heavy atom of a matching pose may enter."""

    center: tuple[float, float, float]
    radius: float = 1.2

    def __post_init__(self) -> None:
        if self.radius <= 0.0:
            raise ValueError(f"a radius must be positive, not {self.radius}")

    @classmethod
    def make(cls, center: Any, radius: float = 1.2) -> Exclusion:
        return cls(center=_point(center, "a center"), radius=float(radius))

    @property
    def point(self) -> np.ndarray:
        return np.array(self.center, float)

    def moved(self, transform: np.ndarray) -> Exclusion:
        center = transform[:3, :3] @ self.point + transform[:3, 3]
        return replace(self, center=_point(center, "a center"))

    def to_json(self) -> dict[str, Any]:
        return {"center": [round(v, 4) for v in self.center], "radius": round(self.radius, 4)}

    @classmethod
    def from_json(cls, data: dict[str, Any]) -> Exclusion:
        try:
            return cls(
                center=_point(data["center"], "a center"), radius=float(data.get("radius", 1.2))
            )
        except (AttributeError, KeyError, TypeError, ValueError) as error:
            raise ValueError(f"an exclusion sphere cannot be read: {error}") from error


#: how a hypothesis was made
FROM_RECEPTOR = "receptor"
FROM_LIGAND = "ligand"
FROM_SELECTION = "selection"
FROM_COMMON = "common"
FROM_FILE = "file"


@dataclass(frozen=True)
class Hypothesis:
    """A named set of features and exclusion spheres, with where it came from.

    *made* is one of :data:`FROM_RECEPTOR`, :data:`FROM_LIGAND`, :data:`FROM_SELECTION`,
    :data:`FROM_COMMON` or :data:`FROM_FILE`, and *source* says what from in words (``"5GNK
    80U"``, a file name). *required* is how many of the enabled, non-optional features a match
    must satisfy; ``None`` means all of them.
    """

    name: str = "Pharmacophore"
    features: tuple[Feature, ...] = ()
    exclusions: tuple[Exclusion, ...] = ()
    made: str = FROM_LIGAND
    source: str = ""
    required: int | None = None

    @property
    def enabled(self) -> tuple[Feature, ...]:
        return tuple(f for f in self.features if not f.disabled)

    @property
    def needed(self) -> int:
        """How many features a match must satisfy: *required*, or every enabled feature that is
        not optional."""
        must = sum(1 for f in self.enabled if not f.optional)
        if self.required is None:
            return must
        return max(0, min(len(self.enabled), self.required))

    def counts(self) -> dict[str, int]:
        out: dict[str, int] = {}
        for feature in self.enabled:
            out[feature.kind] = out.get(feature.kind, 0) + 1
        return out

    def points(self) -> np.ndarray:
        """The enabled features' centers, float64 (n, 3)."""
        if not self.enabled:
            return np.zeros((0, 3))
        return np.array([f.center for f in self.enabled], float)

    def moved(self, transform: np.ndarray) -> Hypothesis:
        return replace(
            self,
            features=tuple(f.moved(transform) for f in self.features),
            exclusions=tuple(e.moved(transform) for e in self.exclusions),
        )

    def to_json(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "version": VERSION,
            "name": self.name,
            "made": self.made,
            "features": [f.to_json() for f in self.features],
        }
        if self.exclusions:
            out["exclusions"] = [e.to_json() for e in self.exclusions]
        if self.source:
            out["source"] = self.source
        if self.required is not None:
            out["required"] = self.required
        return out

    @classmethod
    def from_json(cls, data: dict[str, Any]) -> Hypothesis:
        """The hypothesis *data* holds; :exc:`ValueError` for anything that is not one, a
        version from a newer chemsuite included."""
        if not isinstance(data, dict):
            raise ValueError("a pharmacophore must be an object")
        try:
            version = int(data.get("version", VERSION))
        except (TypeError, ValueError) as error:
            raise ValueError(f"a pharmacophore's version cannot be read: {error}") from error
        if version > VERSION:
            raise ValueError(f"a pharmacophore written by a newer chemsuite (version {version})")
        features = data.get("features", [])
        exclusions = data.get("exclusions", [])
        if not isinstance(features, list) or not isinstance(exclusions, list):
            raise ValueError("a pharmacophore's features and exclusions must be lists")
        required = data.get("required")
        try:
            wanted = None if required is None else int(required)
        except (TypeError, ValueError) as error:
            raise ValueError(f"a pharmacophore's required count cannot be read: {error}") from error
        return cls(
            name=str(data.get("name", "Pharmacophore")),
            features=tuple(Feature.from_json(f) for f in features),
            exclusions=tuple(Exclusion.from_json(e) for e in exclusions),
            made=str(data.get("made", FROM_LIGAND)),
            source=str(data.get("source", "")),
            required=wanted,
        )
