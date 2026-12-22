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
"""Fitting a set of compounds: each one's 4PL, and what it means (``docs/DOSE_PLAN.md``)."""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from concurrent.futures import Executor
from dataclasses import dataclass, field

from chemsuite.core.jobs import CancelToken, check

from .model import Fit, fit_4pl
from .points import Points
from .quality import Thresholds, Verdict, assess

#: compounds per task when a set is fitted on a process pool
CHUNK = 250


@dataclass(frozen=True)
class Settings:
    """How a set is fitted: parameters held for every compound (a compound's own ``fixed``
    overrides them), whether responses are %, the flag thresholds, and the CI method."""

    fixed: Mapping[str, float] = field(default_factory=dict)
    percent: bool = True
    thresholds: Thresholds = field(default_factory=Thresholds)
    profile: bool = False


@dataclass(frozen=True)
class Curve:
    """One compound's fit and its verdict."""

    fit: Fit
    verdict: Verdict

    @property
    def drawn(self) -> bool:
        """Whether the curve is worth drawing (an inactive compound's is not)."""
        return self.fit.ok and "inactive" not in self.verdict.flags


def fit_curve(
    points: Points, settings: Settings, fixed: Mapping[str, float] | None = None
) -> Curve:
    """Fit one compound's points (those not left out) with the set's *settings* and its own
    *fixed* parameters."""
    x, y = points.used()
    held = {**settings.fixed, **(fixed or {})}
    fit = fit_4pl(x, y, held, profile=settings.profile)
    return Curve(fit, assess(fit, x, y, settings.thresholds, percent=settings.percent))


def _chunk(points: Sequence[Points], fixed: Sequence[Mapping[str, float]], settings: Settings):
    return [fit_curve(p, settings, f) for p, f in zip(points, fixed, strict=True)]


def fit_set(
    points: Sequence[Points],
    settings: Settings,
    *,
    fixed: Sequence[Mapping[str, float]] | None = None,
    cancel: CancelToken | None = None,
    progress: Callable[[int, int], None] | None = None,
    executor: Executor | None = None,
) -> list[Curve]:
    """Every compound's curve, in order; on *executor* (a process pool) in chunks of
    :data:`CHUNK`. A whole-set result: cancelling raises ``Cancelled`` with nothing kept."""
    fixed = list(fixed) if fixed is not None else [{} for _ in points]
    total = len(points)
    curves: list[Curve] = []
    if executor is None or total <= CHUNK:
        for i, (p, f) in enumerate(zip(points, fixed, strict=True)):
            check(cancel)
            curves.append(fit_curve(p, settings, f))
            if progress is not None and (i % 50 == 49 or i == total - 1):
                progress(i + 1, total)
        return curves
    starts = range(0, total, CHUNK)
    futures = [
        executor.submit(_chunk, points[s : s + CHUNK], fixed[s : s + CHUNK], settings)
        for s in starts
    ]
    try:
        for future in futures:
            check(cancel)
            curves.extend(future.result())
            if progress is not None:
                progress(len(curves), total)
    finally:
        for future in futures:
            future.cancel()
    return curves
