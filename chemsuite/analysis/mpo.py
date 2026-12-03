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
"""Multi-parameter optimisation (MPO): desirability scores combined into one score.

Each property maps to a desirability between 0 (unwanted) and 1 (ideal); the overall score is
their weighted geometric mean (Derringer-Suich: one unacceptable property sinks the compound)
or weighted arithmetic mean (properties trade off against each other).
"""

from __future__ import annotations

import json
import math
from collections.abc import Sequence
from dataclasses import asdict, dataclass, replace

import numpy as np

SHAPES = {
    "maximize": "Higher is better",
    "minimize": "Lower is better",
    "target": "Within a range, best at a target",
    "gaussian": "Near a center (bell curve)",
    "sigmoid": "Higher is better (S-curve)",
    "reversesigmoid": "Lower is better (S-curve)",
    "doublesigmoid": "Within a range, soft edges",
}
COMBINE = {"geometric": "Geometric mean", "arithmetic": "Arithmetic mean"}

#: the shapes a ``steepness`` applies to, and ``hard`` does not
SIGMOIDS = ("sigmoid", "reversesigmoid", "doublesigmoid")
#: how far a sigmoid's steepness may be pushed: a gentle slope, or all but a step
STEEPNESS = (0.1, 10.0)
#: ``ln(99)``: at steepness 1 a sigmoid passes through (*low*, 0.01) and (*high*, 0.99), so
#: ``low`` and ``high`` mean what they mean for ``maximize`` and ``minimize``
_EDGE = math.log(99.0)


def _logistic(x: np.ndarray, center: float, k: float) -> np.ndarray:
    """``1 / (1 + exp(-k (x - center)))``; a negative *k* falls instead of rising."""
    return 1.0 / (1.0 + np.exp(-k * (x - center)))


@dataclass(frozen=True)
class Desirability:
    """How one column scores.

    * ``maximize``: 0 at or below *low*, rising linearly to 1 at *high*.
    * ``minimize``: 1 at or below *low*, falling linearly to 0 at *high*.
    * ``target``: 0 outside [*low*, *high*], 1 at *target* (the midpoint by default).
    * ``gaussian``: exp(-z²/2) with z = (x − *target*) / *width*.
    * ``sigmoid``: a logistic rising through (*low*, 0.01) and (*high*, 0.99) — the smooth
      sibling of ``maximize``, so the two limits mean the same thing in both.
    * ``reversesigmoid``: the same falling, matching ``minimize``.
    * ``doublesigmoid``: a band, half desirable at *low* and at *high* and best between them.

    *steepness* bends the three sigmoids around their center: above 1 pulls the curve toward a
    step, below 1 spreads it out. The band's peak therefore **approaches** 1 rather than reaching
    it, and at a low steepness falls well short — the two slopes overlap. That is left as it is
    rather than scaled up to 1, which would call the middle of a soft band ideal.

    *hard* makes maximize/minimize/target a step: 1 inside the acceptable side, else 0. It does
    not apply to the sigmoids, whose steepness already runs from a slope to all but a step.
    """

    column: str
    shape: str = "maximize"
    low: float = 0.0
    high: float = 1.0
    target: float | None = None
    width: float = 1.0
    weight: float = 1.0
    hard: bool = False
    steepness: float = 1.0

    def __post_init__(self) -> None:
        if self.shape not in SHAPES:
            raise ValueError(f"unknown desirability shape: {self.shape!r}")
        if self.weight < 0 or not math.isfinite(self.weight):
            raise ValueError("weights must be zero or more")
        if self.steepness <= 0 or not math.isfinite(self.steepness):
            raise ValueError("steepness must be above zero")

    def describe(self) -> str:
        if self.shape == "gaussian":
            return f"best at {self.target or 0:g}, width {self.width:g}"
        lo, hi = sorted((self.low, self.high))
        if self.shape == "doublesigmoid":
            return f"half desirable at {lo:g} and {hi:g}, best between"
        if self.shape in SIGMOIDS:
            better = "rising" if self.shape == "sigmoid" else "falling"
            return f"an S-curve {better} between {lo:g} and {hi:g}"
        if self.shape == "target":
            t = self.mid()
            return (
                f"0 outside {lo:g}–{hi:g}, 1 at {t:g}"
                if not self.hard
                else f"1 within {lo:g}–{hi:g}"
            )
        if self.hard:
            return f"1 at ≥ {hi:g}" if self.shape == "maximize" else f"1 at ≤ {lo:g}"
        better = "rising" if self.shape == "maximize" else "falling"
        return f"{better} from {lo:g} to {hi:g}"

    def mid(self) -> float:
        lo, hi = sorted((self.low, self.high))
        t = 0.5 * (lo + hi) if self.target is None else self.target
        return min(max(t, lo), hi)

    def _sigmoid(self, x: np.ndarray, lo: float, hi: float) -> np.ndarray:
        """The three sigmoid shapes, bent by :attr:`steepness` around the center of [lo, hi]."""
        half = 0.5 * (hi - lo)
        if half <= 0:  # no span to spread a slope over: a step at the one value
            if self.shape == "sigmoid":
                return (x >= hi) * 1.0
            return (x <= lo) * 1.0 if self.shape == "reversesigmoid" else (x == lo) * 1.0
        k = _EDGE * self.steepness / half
        if self.shape != "doublesigmoid":
            center = 0.5 * (lo + hi)
            return _logistic(x, center, k if self.shape == "sigmoid" else -k)
        # A rising slope half-way up at *lo* against a falling one half-way down at *hi*, each
        # reaching 0.99 a quarter of the band further in.
        edge = 2.0 * k
        return _logistic(x, lo, edge) * _logistic(x, hi, -edge)

    def score(self, values: np.ndarray) -> np.ndarray:
        """Desirability per value in [0, 1]; NaN where the value is missing."""
        x = np.asarray(values, dtype=np.float64)
        lo, hi = sorted((self.low, self.high))
        with np.errstate(invalid="ignore", divide="ignore", over="ignore"):
            if self.shape in SIGMOIDS:
                d = self._sigmoid(x, lo, hi)
            elif self.shape == "gaussian":
                width = abs(self.width)
                center = self.target or 0.0
                d = np.exp(-0.5 * ((x - center) / width) ** 2) if width > 0 else (x == center) * 1.0
            elif self.shape == "maximize":
                d = (x >= hi) * 1.0 if self.hard or hi == lo else (x - lo) / (hi - lo)
            elif self.shape == "minimize":
                d = (x <= lo) * 1.0 if self.hard or hi == lo else (hi - x) / (hi - lo)
            elif self.hard:
                d = ((x >= lo) & (x <= hi)) * 1.0
            else:
                t = self.mid()
                rising = (x - lo) / (t - lo) if t > lo else (x >= t) * 1.0
                falling = (hi - x) / (hi - t) if hi > t else (x <= t) * 1.0
                d = np.where(x <= t, rising, falling)
                d = np.where((x < lo) | (x > hi), 0.0, d)
            d = np.clip(d, 0.0, 1.0)
        return np.where(np.isfinite(x), d, np.nan)


@dataclass(frozen=True)
class Handle:
    """One value of a curve that can be dragged, at the point of the curve it controls.

    Every handle sits **on** the curve, so dragging one can never leave it somewhere the line is
    not. *vertical* marks the odd one out: a sigmoid's steepness, which bends the curve around a
    handle that stays where it is, so the drag reads as a pinch rather than a move.
    """

    key: str  # "low" | "high" | "edge" | "target" | "width" | "steepness"
    x: float
    y: float
    vertical: bool = False


def handles(d: Desirability) -> tuple[Handle, ...]:
    """The points of *d* a chemist can drag, left to right.

    A limit the shape ignores is left out rather than drawn dead: a hard ``maximize`` is a step at
    *high* and its *low* changes nothing, so it has one handle.
    """
    lo, hi = sorted((d.low, d.high))
    if d.shape == "gaussian":
        center = d.target or 0.0
        return (
            Handle("target", center, 1.0),
            Handle("width", center + abs(d.width), math.exp(-0.5)),
        )

    def at(x: float) -> float:
        return float(d.score(np.array([x], dtype=np.float64))[0])

    if d.shape in SIGMOIDS:
        center = 0.5 * (lo + hi)
        return (
            Handle("low", lo, at(lo)),
            Handle("steepness", center, at(center), vertical=True),
            Handle("high", hi, at(hi)),
        )
    if d.shape == "target":
        ends = (Handle("low", lo, at(lo)), Handle("high", hi, at(hi)))
        return ends if d.hard else (ends[0], Handle("target", d.mid(), 1.0), ends[1])
    if d.hard:  # the step's own edge, and nothing else
        return (Handle("edge", hi if d.shape == "maximize" else lo, 1.0),)
    return (Handle("low", lo, at(lo)), Handle("high", hi, at(hi)))


def dragged(d: Desirability, key: str, x: float) -> Desirability:
    """*d* with the handle *key* moved to *x*, keeping every limit valid."""
    if not math.isfinite(x):
        return d
    x = float(x)
    lo, hi = sorted((d.low, d.high))
    if key == "low":
        return replace(d, low=min(x, hi), high=hi)
    if key == "high":
        return replace(d, low=lo, high=max(x, lo))
    if key == "edge":  # a hard step's one edge; the unused limit follows at the span it had
        return (
            replace(d, low=x - (hi - lo), high=x)
            if d.shape == "maximize"
            else replace(d, low=x, high=x + (hi - lo))
        )
    if key == "target":
        return replace(d, target=x if d.shape == "gaussian" else min(max(x, lo), hi))
    if key == "width":
        return replace(d, width=abs(x - (d.target or 0.0)))
    return d


def steepened(d: Desirability, factor: float) -> Desirability:
    """*d* with its steepness multiplied by *factor*, held inside :data:`STEEPNESS`."""
    if d.shape not in SIGMOIDS or factor <= 0 or not math.isfinite(factor):
        return d
    gentlest, sharpest = STEEPNESS
    return replace(d, steepness=min(max(d.steepness * factor, gentlest), sharpest))


def span(d: Desirability) -> tuple[float, float]:
    """An x range to draw *d* over when there is no data of its own to set one."""
    if d.shape == "gaussian":
        center, width = d.target or 0.0, abs(d.width) or 1.0
        return center - 3.0 * width, center + 3.0 * width
    lo, hi = sorted((d.low, d.high))
    pad = 0.3 * (hi - lo) if hi > lo else 1.0
    return lo - pad, hi + pad


def combine(
    scores: Sequence[np.ndarray],
    weights: Sequence[float],
    method: str = "geometric",
    *,
    skip_missing: bool = False,
) -> np.ndarray:
    """Weighted mean of desirabilities per row.

    A row missing any property is NaN, unless *skip_missing*: then it is scored on the
    properties it has (NaN only when it has none).
    """
    if method not in COMBINE:
        raise ValueError(f"unknown combine method: {method!r}")
    if not scores:
        raise ValueError("no properties to combine")
    d = np.column_stack([np.asarray(s, dtype=np.float64) for s in scores])
    w = np.asarray(weights, dtype=np.float64)[None, :] * np.ones_like(d)
    missing = ~np.isfinite(d)
    w = np.where(missing, 0.0, w)
    total = w.sum(axis=1)
    with np.errstate(invalid="ignore", divide="ignore"):
        if method == "arithmetic":
            out = np.where(missing, 0.0, d * w).sum(axis=1) / total
        else:
            logs = np.log(np.where(missing, 1.0, d))  # log(0) = -inf gives 0, as it should
            out = np.exp(np.where(w > 0, logs * w, 0.0).sum(axis=1) / total)
    out = np.where(total > 0, out, np.nan)
    if not skip_missing:
        out = np.where(missing.any(axis=1), np.nan, out)
    return np.clip(out, 0.0, 1.0)


@dataclass(frozen=True)
class MpoProfile:
    """A complete scoring scheme, saved to and loaded from JSON."""

    properties: tuple[Desirability, ...]
    method: str = "geometric"
    skip_missing: bool = False

    def score(self, columns: dict[str, np.ndarray]) -> tuple[np.ndarray, list[np.ndarray]]:
        """``(overall score, desirability per property)``; *columns* maps name → values."""
        parts = [p.score(columns[p.column]) for p in self.properties]
        overall = combine(
            parts, [p.weight for p in self.properties], self.method, skip_missing=self.skip_missing
        )
        return overall, parts

    def to_json(self) -> str:
        return json.dumps(
            {
                "format": "chemsuite-mpo",
                "version": 1,
                "method": self.method,
                "skip_missing": self.skip_missing,
                "properties": [asdict(p) for p in self.properties],
            },
            indent=2,
        )

    @classmethod
    def from_json(cls, text: str) -> MpoProfile:
        try:
            data = json.loads(text)
            if data.get("format") != "chemsuite-mpo":
                raise ValueError("not a chemsuite MPO profile")
            fields = Desirability.__dataclass_fields__
            properties = tuple(
                Desirability(**{k: v for k, v in item.items() if k in fields})
                for item in data["properties"]
            )
            return cls(properties, data.get("method", "geometric"), bool(data.get("skip_missing")))
        except (json.JSONDecodeError, KeyError, TypeError, AttributeError) as err:
            raise ValueError(f"not a valid MPO profile: {err}") from err
