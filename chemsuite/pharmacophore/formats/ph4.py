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
"""MOE's ``.ph4`` pharmacophore query, read and written.

Clean-room from the facts in ``docs/pharmacophore/h4-formats.md``, which grades the evidence for
every one of them. A file is:

.. code-block:: text

    #moe:ph4que 2014.09
    #pharmacophore 7 tag t value *
    scheme t Unified matchsize i 0 use_Hs i 1 abspos i 0 title t 5GNK_80U useRval i 0 comment s $
    #feature 3 expr tt color ix x r y r z r r r ebits ix gbits ix m ix
    Acc df2f2 3.877 7.014 1.448 1 0 400 a64cff
    Acc2 df2f2 3.941 7.912 1.878 1 0 400 a64cff
    Hyd 66106 7.220 11.077 5.625 1.4 0 400 a64cff
    #volumesphere 2 x r y r z r r r
    1.2 3.4 5.6 1.2
    #endpharmacophore

Four facts shape what is written, all of them read from Phase's own converter:

1. **A record is a token, not a line.** MOE hard-wraps mid-record, so :func:`read_text`
   tokenizes a section across its line breaks; :func:`write_text` writes one record a line,
   which every reader read accepts.
2. **One record per type.** MOE writes ``|``-joined expressions, but Phase keeps only the first
   type of one, so a joined expression would quietly lose features.
3. **A direction is a second record right after its own.** ``Acc2``, ``Don2`` and ``PiN`` are a
   projected point on the record before them, and a feature whose direction is switched off
   (:attr:`~...model.Feature.directed`) writes none. A projection with no plain record of its
   type right before it is a **projected feature** of its own; chemsuite writes those first.
4. **An ``Aro`` with no ``PiN`` after it becomes a hydrophobe in Phase**, with a warning. A
   ring written without its normal is therefore not a ring any more, which is why a directed
   ring writes its projection and the user guide says what an undirected one costs.

What the format cannot hold: a cone's half-angle, a feature's weight, its *optional* flag, its
label and its origin. ``matchsize`` carries :attr:`~...model.Hypothesis.required` — the one
field of either format that could, which ``h4-formats.md`` marks as our inference, not a fact.
"""

from __future__ import annotations

import numpy as np

from chemsuite.core.wording import plural

from ..model import (
    ACCEPTOR,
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

#: the dialect written: the one real 2014.09 and 2022.02 files use
VERSION = "2014.09"
#: ``scheme t`` of that dialect
SCHEME = "Unified"
#: the ``#feature`` columns written, in this order: Phase reads ``expr``, ``x``, ``y``, ``z`` and
#: ``r`` by name, and the other readers read them at these offsets
COLUMNS = (
    ("expr", "tt"),
    ("color", "ix"),
    ("x", "r"),
    ("y", "r"),
    ("z", "r"),
    ("r", "r"),
    ("ebits", "ix"),
    ("gbits", "ix"),
    ("m", "ix"),
)
#: the ``#volumesphere`` columns. **Unverified against a real MOE file** (h4-formats.md §1): two
#: readers agree on a count and four numbers a sphere, and no file carrying one was found
VOLUME_COLUMNS = (("x", "r"), ("y", "r"), ("z", "r"), ("r", "r"))

#: our types as MOE spells them. There is no halogen-bond type: see :data:`DROPPED`
EXPR = {
    ACCEPTOR: "Acc",
    DONOR: "Don",
    HYDROPHOBE: "Hyd",
    NEGATIVE: "Ani",
    POSITIVE: "Cat",
    RING: "Aro",
    METAL: "ML",
}
#: the type MOE's own names mean to us, the aliases Phase knows included (``HydA`` and ``Any``
#: are hydrophobes to it, ``PiR`` a ring, ``CN2`` a cation, ``O2`` an anion)
KINDS = {
    "Acc": ACCEPTOR,
    "Don": DONOR,
    "Hyd": HYDROPHOBE,
    "HydA": HYDROPHOBE,
    "Any": HYDROPHOBE,
    "Ani": NEGATIVE,
    "O2": NEGATIVE,
    "Cat": POSITIVE,
    "CN2": POSITIVE,
    "Aro": RING,
    "PiR": RING,
    "ML": METAL,
    "ML2": METAL,
}
#: a projected point, and the type it belongs to
PROJECTED = {"Acc2": ACCEPTOR, "Don2": DONOR, "PiN": RING}
#: which of our types write one
PROJECTS = {kind: name for name, kind in PROJECTED.items()}
#: the type no ``.ph4`` can hold
DROPPED = (HALOGEN,)
#: how far along the direction a projected point is put, Å (our own number)
PROJECTION = 1.0

#: the colors real files carry, hex without zero padding; a type MOE has no color for takes
#: the hydrophobe's
COLORS = {
    ACCEPTOR: "df2f2",
    DONOR: "f20df2",
    HYDROPHOBE: "66106",
    NEGATIVE: "66106",
    POSITIVE: "66106",
    RING: "ff8000",
    METAL: "66106",
}
#: the three columns no source explains; a real 2014.09 file's values
EBITS, GBITS, M = "0", "400", "a64cff"
#: an empty string, as a scheme value
EMPTY = "$"
#: what a file that is not a ``.ph4`` at all is refused with
NOT_ONE = "not a MOE pharmacophore: the first line is not #moe:ph4que"


def write_text(hypothesis: Hypothesis) -> tuple[str, tuple[str, ...]]:
    """*hypothesis* as a ``.ph4``, and the notes on what the format could not say."""
    records: list[str] = []
    dropped: list[str] = []
    # a projected feature stands alone, so it is written before every plain one: Phase takes a
    # projection as the direction of a D, A or R record immediately before it, and none is
    ordered = sorted(hypothesis.enabled, key=lambda feature: not feature.projected)
    for feature in ordered:
        if feature.kind in DROPPED:
            dropped.append(feature.label or feature.short)
            continue
        if feature.projected:
            name = PROJECTS[feature.kind]
            records.append(_record(name, feature.kind, feature.point, feature.tolerance))
            continue
        records.append(_record(EXPR[feature.kind], feature.kind, feature.point, feature.tolerance))
        projected = PROJECTS.get(feature.kind)
        if projected is not None and feature.directed:
            point = feature.point + feature.vector * PROJECTION
            records.append(_record(projected, feature.kind, point, feature.tolerance))
    lines = [
        f"#moe:ph4que {VERSION}",
        "#pharmacophore 7 tag t value *",
        _scheme(hypothesis),
        f"#feature {len(records)} " + " ".join(f"{n} {t}" for n, t in COLUMNS),
        *records,
    ]
    if hypothesis.exclusions:
        header = " ".join(f"{n} {t}" for n, t in VOLUME_COLUMNS)
        lines.append(f"#volumesphere {len(hypothesis.exclusions)} {header}")
        lines += [_numbers((*e.center, e.radius)) for e in hypothesis.exclusions]
    lines.append("#endpharmacophore")
    return "\n".join(lines) + "\n", tuple(_notes(dropped))


def _notes(dropped: list[str]) -> list[str]:
    """What this format could not say, for the status line: one sentence, with how many
    features it cost."""
    if not dropped:
        return []
    return [f"a .ph4 has no halogen-bond feature, so it left out {plural(len(dropped), 'feature')}"]


def _record(expr: str, kind: str, point: np.ndarray, tolerance: float) -> str:
    color = COLORS.get(kind, COLORS[HYDROPHOBE])
    return f"{expr} {color} {_numbers((*point, tolerance))} {EBITS} {GBITS} {M}"


def _numbers(values) -> str:
    """Plain decimals, as real files carry them: no exponent form, and no trailing zeros to be
    read as significant figures."""
    return " ".join(_decimal(v) for v in values)


def _decimal(value) -> str:
    text = f"{float(value):.6f}".rstrip("0").rstrip(".")
    return "0" if text in ("", "-", "-0") else text


def _scheme(hypothesis: Hypothesis) -> str:
    """The scheme line: ``tag type value`` triples, with the name as ``title`` and
    :attr:`~...model.Hypothesis.required` as ``matchsize`` (0 meaning every feature)."""
    return " ".join(
        (
            f"scheme t {SCHEME}",
            f"matchsize i {hypothesis.required or 0}",
            "use_Hs i 1",
            "abspos i 0",
            f"title t {_word(hypothesis.name)}",
            "useRval i 0",
            f"comment s {EMPTY}",
        )
    )


def _word(text: str) -> str:
    """*text* as one scheme value: the triples are whitespace-separated, so a name with a space
    in it would be read as several values (no real file has one)."""
    joined = "_".join(text.split())
    return joined or EMPTY


def read_text(text: str) -> Hypothesis:
    """The hypothesis a ``.ph4`` holds; :exc:`ValueError` for anything that is not one.

    Records are read as a token stream, because MOE's own output wraps them across lines, and a
    projected point folds into the record before it as its direction.
    """
    sections = _sections(text)
    if not sections or sections[0][0][0] != "#moe:ph4que":
        raise ValueError(NOT_ONE)
    found = {name: (header, body) for name, (header, body) in _by_name(sections)}
    if "#feature" not in found:
        raise ValueError("a .ph4 needs a #feature block")
    scheme = _triples(found["#pharmacophore"][1] if "#pharmacophore" in found else [])
    features = _features(*found["#feature"])
    exclusions = _volumes(*found["#volumesphere"]) if "#volumesphere" in found else ()
    name = scheme.get("title", "")
    required = _count(scheme.get("matchsize", "0"))
    return Hypothesis(
        name="" if name == EMPTY else name,
        features=features,
        exclusions=exclusions,
        required=required,
    )


def _sections(text: str) -> list[tuple[list[str], list[str]]]:
    """The file as ``(header tokens, body tokens)`` per ``#`` line: a body is every token up to
    the next one, however its lines were wrapped."""
    sections: list[tuple[list[str], list[str]]] = []
    for line in text.splitlines():
        tokens = line.split()
        if not tokens:
            continue
        if tokens[0].startswith("#"):
            sections.append((tokens, []))
        elif sections:
            sections[-1][1].extend(tokens)
        else:  # text before any section: whatever this file is, it is not a .ph4
            raise ValueError(NOT_ONE)
    return sections


def _by_name(sections):
    for header, body in sections:
        yield header[0], (header, body)


def _triples(tokens: list[str]) -> dict[str, str]:
    """The scheme line's ``tag type value`` triples (its types say what each value is; we only
    need the values)."""
    out: dict[str, str] = {}
    for at in range(0, len(tokens) - 2, 3):
        out[tokens[at]] = tokens[at + 2]
    return out


def _count(value: str) -> int | None:
    """``matchsize``: how many features a match needs, 0 meaning all of them."""
    try:
        wanted = int(value)
    except ValueError:
        return None
    return wanted if wanted > 0 else None


def _columns(header: list[str], what: str) -> list[str]:
    """The column names of a ``#feature`` or ``#volumesphere`` header (``name type`` pairs after
    the count)."""
    pairs = header[2:]
    if len(pairs) < 2 or len(pairs) % 2:
        raise ValueError(f"a .ph4's {what} columns are name and type pairs")
    return pairs[::2]


def _rows(columns: list[str], body: list[str], what: str) -> list[dict[str, str]]:
    """The body as one dict a record, by column name."""
    if len(body) % len(columns):
        raise ValueError(
            f"a .ph4's {what} has {len(body)} values, which is not a whole number of "
            f"{len(columns)}-column records"
        )
    return [
        dict(zip(columns, body[at : at + len(columns)], strict=True))
        for at in range(0, len(body), len(columns))
    ]


def _features(header: list[str], body: list[str]) -> tuple[Feature, ...]:
    columns = _columns(header, "#feature")
    for wanted in ("expr", "x", "y", "z"):
        if wanted not in columns:
            raise ValueError(f"a .ph4's #feature block has no {wanted} column")
    found: list[Feature] = []
    for row in _rows(columns, body, "#feature"):
        for expr in row["expr"].split("|"):  # MOE writes joined sets; each is its own feature
            _feature(found, expr, row)
    return tuple(found)


def _feature(found: list[Feature], expr: str, row: dict[str, str]) -> None:
    """Read one record into *found*: a projected point gives the record before it its direction,
    anything else is a feature of its own. An unknown type is skipped, as every reader read
    skips one."""
    center = _point(row)
    parent = PROJECTED.get(expr)
    if parent is not None and found and found[-1].kind == parent and not found[-1].projected:
        previous = found[-1]
        if previous.direction is None:  # a ring's second, opposite normal adds nothing
            found[-1] = _directed(previous, center)
        return
    kind = parent if parent is not None else KINDS.get(expr)
    if kind is None:
        return
    tolerance = _number(row.get("r"), 0.0)
    extra: dict = {} if tolerance <= 0.0 else {"tolerance": tolerance}
    if parent is not None:  # a projection of nothing is a projected feature of its own
        extra["projected"] = True
    found.append(Feature.make(kind, center, **extra))


def _directed(feature: Feature, towards: np.ndarray) -> Feature:
    """*feature* pointed at *towards*, its projected point; unmoved when the point is its own
    center, which says nothing about a direction."""
    along = towards - feature.point
    if float(np.linalg.norm(along)) < 1e-9:
        return feature
    return Feature.make(feature.kind, feature.center, along, tolerance=feature.tolerance)


def _point(row: dict[str, str]) -> np.ndarray:
    return np.array([_number(row.get(axis), None) for axis in "xyz"], float)


def _number(value: str | None, fallback: float | None) -> float:
    try:
        return float("" if value is None else value)
    except ValueError:
        if fallback is None:
            raise ValueError(f"a .ph4 has {value!r} where it needs a number") from None
        return fallback


def _volumes(header: list[str], body: list[str]) -> tuple[Exclusion, ...]:
    columns = _columns(header, "#volumesphere")
    found = []
    for row in _rows(columns, body, "#volumesphere"):
        radius = _number(row.get("r"), 0.0)
        extra = {} if radius <= 0.0 else {"radius": radius}
        found.append(Exclusion.make(_point(row), **extra))
    return tuple(found)
