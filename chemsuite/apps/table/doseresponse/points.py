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
"""A compound's concentration–response points, and where they come from.

Long data has one row per point (a compound's ID, a concentration, a response); wide data one
row per compound and one response column per concentration (the concentration read from the
column's header, such as "% inh 10 µM"). Both become :class:`Points` per compound.

The result table keeps each compound's points as text, ``0.01: 5.2; 0.03: 12; 0.1: 48 ×``
(concentration: response, ``×`` marking a point left out), which :func:`encode` writes and
:func:`decode` reads back, tolerating spaces, ``x`` for ``×``, and commas inside numbers.
"""

from __future__ import annotations

import math
import re
from collections.abc import Sequence
from dataclasses import dataclass

import numpy as np

from chemsuite.apps.table.column_math.units import MOLAR, parse_unit

LEFT_OUT = "×"
_HEADER_RE = re.compile(r"([-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?)\s*([a-zA-Zµμ/]+)")


@dataclass(frozen=True)
class Points:
    """Concentrations (in the set's unit, all above 0), responses, and which are left out."""

    conc: np.ndarray
    resp: np.ndarray
    excluded: np.ndarray

    @classmethod
    def of(cls, conc: Sequence[float], resp: Sequence[float], excluded=None) -> Points:
        c = np.asarray(conc, dtype=np.float64)
        r = np.asarray(resp, dtype=np.float64)
        e = np.zeros(len(c), bool) if excluded is None else np.asarray(excluded, dtype=bool)
        return cls(c, r, e)

    def __len__(self) -> int:
        return len(self.conc)

    def used(self) -> tuple[np.ndarray, np.ndarray]:
        """log10 concentrations and responses of the points not left out."""
        keep = ~self.excluded
        return np.log10(self.conc[keep]), self.resp[keep]

    def toggled(self, index: int) -> Points:
        """The same points with point *index* left out, or brought back."""
        excluded = self.excluded.copy()
        excluded[index] = not excluded[index]
        return Points(self.conc, self.resp, excluded)


def _number(value: float) -> str:
    return format(float(value), ".6g")


def encode(points: Points) -> str:
    parts = []
    for c, r, out in zip(points.conc, points.resp, points.excluded, strict=True):
        parts.append(f"{_number(c)}: {_number(r)}" + (f" {LEFT_OUT}" if out else ""))
    return "; ".join(parts)


def decode(text: str) -> Points:
    """The points written by :func:`encode`; ValueError naming the first entry that is not a
    positive concentration and a response."""
    conc: list[float] = []
    resp: list[float] = []
    excluded: list[bool] = []
    for entry in str(text).split(";"):
        entry = entry.strip()
        if not entry:
            continue
        out = entry.endswith((LEFT_OUT, "x", "X"))
        body = entry.rstrip(LEFT_OUT + "xX ").replace(",", "")
        pieces = body.split(":")
        try:
            if len(pieces) != 2:
                raise ValueError
            c, r = float(pieces[0]), float(pieces[1])
        except ValueError:
            raise ValueError(f"Not a point (concentration: response): {entry!r}") from None
        if not (c > 0 and math.isfinite(c) and math.isfinite(r)):
            raise ValueError(f"Not a positive concentration and a response: {entry!r}")
        conc.append(c)
        resp.append(r)
        excluded.append(out)
    return Points.of(conc, resp, excluded)


@dataclass(frozen=True)
class Grouped:
    """Each compound's points, in the order compounds first appear, and how many input points
    were skipped (no ID, a concentration not above 0, or a value that is not a number)."""

    ids: list[str]
    points: list[Points]
    skipped: int


def group_long(ids: Sequence[str], conc: np.ndarray, resp: np.ndarray) -> Grouped:
    """Long data: one point per row, grouped by the row's compound ID."""
    conc = np.asarray(conc, dtype=np.float64)
    resp = np.asarray(resp, dtype=np.float64)
    order: dict[str, list[int]] = {}
    skipped = 0
    for i, name in enumerate(ids):
        name = str(name).strip()
        if not name or not (conc[i] > 0) or not math.isfinite(conc[i]):
            skipped += 1
            continue
        if not math.isfinite(resp[i]):
            skipped += 1
            continue
        order.setdefault(name, []).append(i)
    points = [Points.of(conc[rows], resp[rows]) for rows in order.values()]
    return Grouped(list(order), points, skipped)


def from_wide(
    ids: Sequence[str], responses: np.ndarray, concentrations: Sequence[float]
) -> Grouped:
    """Wide data: row *i* of *responses* (rows × columns) is compound ``ids[i]``, column *j*
    measured at ``concentrations[j]``. Rows sharing an ID are pooled, as replicates."""
    responses = np.asarray(responses, dtype=np.float64)
    n_rows, n_cols = responses.shape
    if len(concentrations) != n_cols:
        raise ValueError("one concentration per response column")
    repeated_ids = [ids[i] for i in range(n_rows) for _ in range(n_cols)]
    conc = np.tile(np.asarray(concentrations, dtype=np.float64), n_rows)
    return group_long(repeated_ids, conc, responses.reshape(-1))


def header_concentration(header: str, unit: str) -> float | None:
    """The concentration a wide column's *header* names ("% inh 10 µM", "IC 0.3uM"), in molar
    *unit*; None when it names none. The last number followed by a molar unit wins."""
    if unit not in MOLAR:
        raise ValueError(f"not a molar unit: {unit!r}")
    found = None
    for match in _HEADER_RE.finditer(header):
        named = parse_unit(match.group(2))
        if named in MOLAR:
            found = float(match.group(1)) * MOLAR[named] / MOLAR[unit]
    return found
