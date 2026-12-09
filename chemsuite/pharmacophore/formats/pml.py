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
"""LigandScout's ``.pml`` pharmacophore, read and written.

Clean-room from the facts in ``docs/pharmacophore/h4-formats.md``, which grades the evidence for
every one of them. We write the **native wrapper** a real LigandScout export has (the user's
call, 2026-12-08) — ``ElementContainer`` ▸ ``ContainerPharmacophores`` ▸ ``alignmentElement`` ▸
``pharmacophore`` — rather than the bare ``pharmacophore`` root the third-party Python writers
use, since LigandScout is the program the format is for. :func:`read_text` takes either.

A feature is one of three elements, by what it has to say:

- a **point** (``position``) where there is no direction to give;
- a **vector** (``origin`` and ``target``) for a directed acceptor, donor or halogen-bond donor.
  ``pointsToLigand`` says which end the feature itself is at: ``true`` for an acceptor, whose
  partner is the donor at the far end, ``false`` for a donor;
- a **plane** (``position`` and a unit ``normal``) for a directed aromatic ring.

An exclusion sphere is a ``volume`` with ``type="exclusion"``; we also read pmapper's
``name="exclusion"``, which is its own spelling of it.

Unlike ``.ph4`` this format carries a feature's *weight* and its *optional* flag. It has no
metal feature — no source has one — so :data:`~...model.METAL` features are left out with a
note, and it is a halogen bond that survives here (``XBD``) and a metal that survives there.

A **projected** feature (``Acc2``, ``Don2``, ``PiN`` in ``.ph4``) has no element of its own,
but a vector or a plane *is* a feature with its projected point: one is written as the directed
feature it was projected from, :data:`~...model.REACH` back along its direction, and reads back
as that directed feature.
"""

from __future__ import annotations

import xml.etree.ElementTree as ET
from collections.abc import Iterator
from dataclasses import replace

import numpy as np

from chemsuite.core.wording import plural

from ..model import (
    ACCEPTOR,
    ANGLE,
    ANY_DIRECTION,
    DONOR,
    HALOGEN,
    HYDROPHOBE,
    METAL,
    NEGATIVE,
    POSITIVE,
    RING,
    Exclusion,
    Feature,
    Hypothesis,
)

#: our types as LigandScout names them. ``XBA``, a halogen-bond acceptor, is read as an acceptor
#: (the closest we have) and never written
NAMES = {
    ACCEPTOR: "HBA",
    DONOR: "HBD",
    HYDROPHOBE: "H",
    NEGATIVE: "NI",
    POSITIVE: "PI",
    RING: "AR",
    HALOGEN: "XBD",
}
KINDS = {name: kind for kind, name in NAMES.items()}
KINDS["XBA"] = ACCEPTOR
#: the type no ``.pml`` can hold
DROPPED = (METAL,)
#: the types written as a ``vector`` when they are directed
VECTORS = (ACCEPTOR, DONOR, HALOGEN)
#: and the one written as a ``plane``
PLANES = (RING,)
#: the acceptor-like types, which sit at the vector's ``target``
TOWARDS_LIGAND = (ACCEPTOR,)

#: how long a written vector is, Å (our own number; a real file's is about 2.5)
VECTOR_LENGTH = 3.0
#: the far end of a vector is this much of the feature's tolerance, as a real export's is
FAR_TOLERANCE = 1.5
#: and a plane's normal this much
NORMAL_TOLERANCE = 0.5

EXCLUSION = "exclusion"
_ROOT = "ElementContainer"
_PHARMACOPHORE = "pharmacophore"
_HEADER = "<?xml version='1.0' encoding='UTF-8'?>"


def write_text(hypothesis: Hypothesis) -> tuple[str, tuple[str, ...]]:
    """*hypothesis* as a ``.pml``, and the notes on what the format could not say."""
    root = ET.Element(_ROOT, {"activeResult": "-1"})
    held = ET.SubElement(root, "ContainerPharmacophores")
    name = hypothesis.name or "Pharmacophore"
    alignment = ET.SubElement(
        held, "alignmentElement", {"name": name, "id": "alignmentElement0", "flagCode": "111000000"}
    )
    pharmacophore = ET.SubElement(
        alignment,
        _PHARMACOPHORE,
        {"name": name, "id": "pharmacophore0", "pharmacophoreType": "LIGAND_SCOUT"},
    )
    dropped: list[str] = []
    at = 0
    unplaced: list[str] = []
    for feature in hypothesis.enabled:
        if feature.kind in DROPPED:
            dropped.append(feature.label or feature.kind)
            continue
        if feature.projected:
            # LigandScout's vector is a feature and its projected point in one, so a projected
            # feature is written as the feature it was projected from, pointed at it
            if feature.direction is None:
                unplaced.append(feature.label or feature.short)
                continue
            feature = unprojected(feature)
        _write_feature(pharmacophore, feature, at)
        at += 1
    for exclusion in hypothesis.exclusions:
        _write_volume(pharmacophore, exclusion, at)
        at += 1
    ET.indent(root, space="  ")
    text = ET.tostring(root, encoding="unicode")
    return f"{_HEADER}\n{text}\n", tuple(_notes(dropped, unplaced))


def unprojected(feature: Feature) -> Feature:
    """A projected *feature* as the directed feature it was projected from: back
    :data:`~...model.REACH` along its direction, asking for that direction."""
    back = feature.projecting(False)
    if back.angle >= ANY_DIRECTION:
        back = replace(back, angle=ANGLE.get(back.kind, 45.0))
    return back


def _notes(dropped: list[str], unplaced: list[str]) -> list[str]:
    """What this format could not say, for the status line: one sentence each, with how many
    features it cost."""
    out = []
    if dropped:
        out.append(f"a .pml has no metal feature, so it left out {plural(len(dropped), 'feature')}")
    if unplaced:
        out.append(
            "a .pml has no projected point without the atom it comes from, so it left out "
            + plural(len(unplaced), "feature")
        )
    return out


def _common(feature: Feature, at: int) -> dict[str, str]:
    return {
        "name": NAMES[feature.kind],
        "featureId": str(at + 1),
        "optional": _flag(feature.optional),
        "disabled": _flag(False),  # a disabled feature is not written at all
        "weight": f"{feature.weight:.6f}",
        "id": f"feature{at}",
    }


def _write_feature(parent: ET.Element, feature: Feature, at: int) -> None:
    attributes = _common(feature, at)
    if feature.directed and feature.kind in VECTORS:
        towards = feature.kind in TOWARDS_LIGAND
        attributes["pointsToLigand"] = _flag(towards)
        attributes["hasSyntheticProjectedPoint"] = _flag(False)
        element = ET.SubElement(parent, "vector", attributes)
        far = feature.point + feature.vector * VECTOR_LENGTH
        near, first = ("target", "origin") if towards else ("origin", "target")
        _point(element, near, feature.point, feature.tolerance)
        _point(element, first, far, feature.tolerance * FAR_TOLERANCE)
        return
    if feature.directed and feature.kind in PLANES:
        element = ET.SubElement(parent, "plane", attributes)
        _point(element, "position", feature.point, feature.tolerance)
        _point(element, "normal", feature.vector, feature.tolerance * NORMAL_TOLERANCE)
        return
    element = ET.SubElement(parent, "point", attributes)
    _point(element, "position", feature.point, feature.tolerance)


def _write_volume(parent: ET.Element, exclusion: Exclusion, at: int) -> None:
    element = ET.SubElement(
        parent,
        "volume",
        {
            "type": EXCLUSION,
            "featureId": str(at + 1),
            "optional": _flag(False),
            "disabled": _flag(False),
            "weight": f"{1.0:.6f}",
            "id": f"feature{at}",
        },
    )
    _point(element, "position", exclusion.point, exclusion.radius)


def _point(parent: ET.Element, tag: str, point: np.ndarray, tolerance: float) -> None:
    ET.SubElement(
        parent,
        tag,
        {
            "x3": f"{float(point[0]):.6f}",
            "y3": f"{float(point[1]):.6f}",
            "z3": f"{float(point[2]):.6f}",
            "tolerance": f"{float(tolerance):.6f}",
        },
    )


def _flag(on: bool) -> str:
    return "true" if on else "false"


def read_text(text: str) -> Hypothesis:
    """The hypothesis a ``.pml`` holds, under either root; :exc:`ValueError` for anything that
    is not one."""
    try:
        root = ET.fromstring(text)
    except ET.ParseError as error:
        raise ValueError(f"a .pml cannot be read: {error}") from error
    found = root if root.tag == _PHARMACOPHORE else root.find(f".//{_PHARMACOPHORE}")
    if found is None:
        raise ValueError("not a LigandScout pharmacophore: no pharmacophore element")
    features: list[Feature] = []
    exclusions: list[Exclusion] = []
    for element in found:
        if element.tag == "volume":
            exclusions += _volume(element)
            continue
        features += _feature(element)
    return Hypothesis(
        name=found.get("name", ""),
        features=tuple(features),
        exclusions=tuple(exclusions),
    )


def _feature(element: ET.Element) -> Iterator[Feature]:
    """The feature *element* holds, or nothing at all: a name no vendor writes, a disabled
    feature, or an element this format uses for something else, is skipped as CDPKit's own
    reader skips it."""
    kind = KINDS.get(element.get("name", ""))
    if kind is None or element.tag not in ("point", "vector", "plane"):
        return
    rest: dict[str, object] = {
        "optional": _read_flag(element.get("optional")),
        "disabled": _read_flag(element.get("disabled")),
        "weight": _number(element.get("weight"), 1.0),
    }
    if element.tag == "vector":
        towards = _read_flag(element.get("pointsToLigand"))
        near, far = ("target", "origin") if towards else ("origin", "target")
        here, tolerance = _place(element, near)
        there, _ = _place(element, far)
        yield _made(kind, here, there - here, tolerance, rest)
        return
    here, tolerance = _place(element, "position")
    normal = element.find("normal") if element.tag == "plane" else None
    along = None if normal is None else _xyz(normal)
    yield _made(kind, here, along, tolerance, rest)


def _made(kind: str, center, along, tolerance: float, rest: dict) -> Feature:
    """One feature, with this format's defaults where the file left a field out: a tolerance of
    zero or none is the type's own, and a direction of no length is no direction."""
    if along is not None and float(np.linalg.norm(along)) < 1e-9:
        along = None
    if tolerance > 0.0:
        rest = {**rest, "tolerance": tolerance}
    return Feature.make(kind, center, along, **rest)


def _volume(element: ET.Element) -> Iterator[Exclusion]:
    """An exclusion sphere, by ``type`` as every reader but pmapper spells it, or by ``name`` as
    pmapper does."""
    if EXCLUSION not in (element.get("type", ""), element.get("name", "")):
        return
    center, radius = _place(element, "position")
    yield Exclusion.make(center, radius if radius > 0.0 else 1.2)


def _place(element: ET.Element, tag: str) -> tuple[np.ndarray, float]:
    found = element.find(tag)
    if found is None:
        raise ValueError(f"a .pml's {element.tag} has no {tag}")
    return _xyz(found), _number(found.get("tolerance"), 0.0)


def _xyz(element: ET.Element) -> np.ndarray:
    return np.array([_coordinate(element, axis) for axis in ("x3", "y3", "z3")], float)


def _coordinate(element: ET.Element, name: str) -> float:
    value = element.get(name)
    if value is None:
        raise ValueError(f"a .pml's {element.tag} has no {name}")
    return _number(value, None)


def _number(value: str | None, fallback: float | None) -> float:
    try:
        return float("" if value is None else value)
    except ValueError:
        if fallback is None:
            raise ValueError(f"a .pml has {value!r} where it needs a number") from None
        return fallback


def _read_flag(value: str | None) -> bool:
    """``true``/``false`` as CDPKit reads them: case is ignored and ``0`` is false."""
    return str(value).strip().lower() in ("true", "1", "yes")
