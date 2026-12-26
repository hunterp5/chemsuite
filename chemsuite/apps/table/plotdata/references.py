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
"""Reference lines and bands across a plot: the cutoffs and ranges the user marks on its axes."""

from __future__ import annotations

import math
from collections.abc import Mapping, Sequence
from dataclasses import dataclass

AXES = ("x", "y", "right")
#: a line's or band's color: mid-tones that read on light and dark backgrounds
COLORS = {
    "gray": ("Gray", (128, 128, 128)),
    "red": ("Red", (214, 69, 65)),
    "orange": ("Orange", (222, 135, 30)),
    "green": ("Green", (46, 155, 87)),
    "blue": ("Blue", (52, 125, 199)),
    "purple": ("Purple", (145, 95, 190)),
}
DEFAULT = "gray"
MOST = 50  # lines and bands kept from a saved plot
LONGEST_NOTE = 200


@dataclass(frozen=True)
class Reference:
    axis: str = "y"  # one of AXES
    low: float = 0.0  # a line's value, or where a band starts: as the axis labels it
    high: float | None = None  # where a band ends (None: a line)
    note: str = ""
    color: str = DEFAULT  # a key of COLORS

    @classmethod
    def from_state(cls, state: object) -> Reference | None:
        """The reference saved as :meth:`state`; None for anything else."""
        if not isinstance(state, Mapping) or state.get("axis") not in AXES:
            return None
        low, high = state.get("low"), state.get("high")
        if not _is_number(low) or not (high is None or _is_number(high)):
            return None
        if high is not None and high <= low:
            return None
        note, color = state.get("note"), state.get("color")
        return cls(
            state["axis"],
            float(low),
            None if high is None else float(high),
            note[:LONGEST_NOTE] if isinstance(note, str) else "",
            color if isinstance(color, str) and color in COLORS else DEFAULT,
        )

    def state(self) -> dict:
        return {
            "axis": self.axis,
            "low": self.low,
            "high": self.high,
            "note": self.note,
            "color": self.color,
        }

    def drawn(self, log: bool) -> tuple[float, float | None] | None:
        """Where the axis draws it, *log* or not; None when a log axis cannot show it. A band
        that starts at zero or below then runs from the bottom of the axis."""
        if not log:
            return self.low, self.high
        if self.high is None:
            return (math.log10(self.low), None) if self.low > 0 else None
        if self.high <= 0:
            return None
        return (math.log10(self.low) if self.low > 0 else -300.0), math.log10(self.high)


def references(state: object) -> tuple[Reference, ...]:
    """Those saved in *state*, without what is not understood."""
    if not isinstance(state, Sequence) or isinstance(state, str):
        return ()
    found = (Reference.from_state(item) for item in state[:MOST])
    return tuple(item for item in found if item is not None)


def _is_number(value: object) -> bool:
    return isinstance(value, int | float) and not isinstance(value, bool) and math.isfinite(value)
