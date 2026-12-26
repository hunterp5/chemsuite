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
"""How the user wants an axis: the values it runs between, its direction, and how its numbers are
written."""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import dataclass

Span = tuple[float, float]
AUTO = "auto"
#: how an axis writes its numbers
NUMBERS = {
    AUTO: "Auto",
    "0": "No Decimals",
    "1": "1 Decimal",
    "2": "2 Decimals",
    "3": "3 Decimals",
    "4": "4 Decimals",
    "thousands": "Thousands (1,000)",
    "scientific": "Scientific (1×10³)",
    "percent": "Percent",
}
PADDING = 0.05  # the room, of the data's span, at an end that follows the data
_SUPERSCRIPTS = str.maketrans("-0123456789", "⁻⁰¹²³⁴⁵⁶⁷⁸⁹")


@dataclass(frozen=True)
class AxisLook:
    low: float | None = None  # as typed: on a log axis the value, not its logarithm
    high: float | None = None
    reverse: bool = False
    numbers: str = AUTO  # a key of NUMBERS

    @classmethod
    def from_state(cls, state: object) -> AxisLook:
        """The look saved as :meth:`state`; what is not understood is left at its default."""
        if not isinstance(state, Mapping):
            return cls()
        low, high = _number(state.get("low")), _number(state.get("high"))
        numbers = state.get("numbers")
        known = isinstance(numbers, str) and numbers in NUMBERS
        return cls(low, high, state.get("reverse") is True, numbers if known else AUTO)

    def state(self) -> dict:
        return {
            "low": self.low,
            "high": self.high,
            "reverse": self.reverse,
            "numbers": self.numbers,
        }

    @property
    def typed(self) -> bool:
        return self.low is not None or self.high is not None

    def ends(self, log: bool) -> tuple[float | None, float | None]:
        """The typed ends where the axis draws them; a log axis cannot start at zero or below."""
        return _drawn(self.low, log), _drawn(self.high, log)

    def problem(self, log: bool) -> str:
        """What is wrong with the typed ends ("" when nothing is)."""
        if log and any(end is not None and end <= 0 for end in (self.low, self.high)):
            return "a log axis runs between values above zero"
        if self.low is not None and self.high is not None and self.low >= self.high:
            return "the range must start below its end"
        return ""

    def span(self, data: Span | None, log: bool) -> Span | None:
        """What the axis runs between, over *data* (its span as drawn); None when nothing
        was typed, or what was typed cannot be drawn."""
        low, high = self.ends(log)
        if low is not None and high is not None:
            return (low, high) if low < high else None
        if low is None and high is None:
            return None
        lo, hi = data if data is not None else (0.0, 1.0)
        room = (hi - lo) * PADDING if hi > lo else 0.5
        if low is not None:  # data all below the typed end: some axis is still drawn
            return low, hi + room if hi + room > low else low + 2 * room
        assert high is not None
        return lo - room if lo - room < high else high - 2 * room, high


PLAIN = AxisLook()


def _number(value: object) -> float | None:
    if isinstance(value, bool) or not isinstance(value, int | float) or not math.isfinite(value):
        return None
    return float(value)


def _drawn(end: float | None, log: bool) -> float | None:
    if end is None or not log:
        return end
    return math.log10(end) if end > 0 else None


def write_number(value: float, numbers: str) -> str:
    """*value* as an axis writes it (*numbers*: a key of :data:`NUMBERS` besides Auto)."""
    if numbers == "scientific":
        mantissa, _e, power = f"{value:.3e}".partition("e")
        mantissa = mantissa.rstrip("0").rstrip(".")
        return "0" if value == 0 else f"{mantissa}×10{str(int(power)).translate(_SUPERSCRIPTS)}"
    if numbers == "percent":
        text = f"{value * 100:.6g}%"
    elif numbers == "thousands":
        text = f"{value:,.6f}".rstrip("0").rstrip(".")
    else:
        text = f"{value:.{int(numbers)}f}"
    return text[1:] if text.startswith("-") and not text.strip("-0.%") else text  # not "-0"
