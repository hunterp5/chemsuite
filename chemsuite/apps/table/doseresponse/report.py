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
"""A fitted set as a compound table: the columns, each compound's row, and the settings saved
with it (``docs/DOSE_PLAN.md``, phase E2).

A row holds everything needed to refit it: its points (``Points (µM)``, see
:mod:`.points`) and its fixed parameters (``Fixed``, written ``top=100; bottom=0``), so a
review edit is an ordinary cell edit and the document stands on its own.
"""

from __future__ import annotations

import math
from collections.abc import Mapping
from dataclasses import asdict, dataclass
from typing import Any

from chemsuite.apps.table.column_math.units import MOLAR

from .batch import Curve, Settings
from .model import FIXABLE
from .quality import Thresholds


@dataclass(frozen=True)
class Naming:
    """What the potency is called (IC50 or EC50) and the concentration unit (molar)."""

    potency: str = "IC50"
    unit: str = "µM"

    def __post_init__(self) -> None:
        if self.unit not in MOLAR:
            raise ValueError(f"not a molar unit: {self.unit!r}")

    @property
    def value(self) -> str:
        return f"{self.potency} ({self.unit})"

    @property
    def qualifier(self) -> str:
        return f"{self.potency} qualifier"

    @property
    def p_value(self) -> str:
        return f"p{self.potency}"

    @property
    def ci_low(self) -> str:
        return f"95% CI low ({self.unit})"

    @property
    def ci_high(self) -> str:
        return f"95% CI high ({self.unit})"

    @property
    def points(self) -> str:
        return points_column(self.unit)

    def p_of(self, log_value: float) -> float:
        """p-value (−log10 molar) of a log10 concentration in this unit."""
        return -(log_value + math.log10(MOLAR[self.unit]))


#: the fitted parameters' columns, then the fit's size and quality
PARAMETER_COLUMNS = ("Hill", "Top", "Bottom", "R²", "n")
FLAGS = "Flags"
CLASS = "Curve class"
FIXED = "Fixed"
#: decimals of each number column (None: the general format, for concentrations)
DECIMALS = {"Hill": 2, "Top": 1, "Bottom": 1, "R²": 3, "n": 0}
P_DECIMALS = 2


def points_column(unit: str) -> str:
    return f"Points ({unit})"


def encode_fixed(fixed: Mapping[str, float]) -> str:
    return "; ".join(
        f"{name}={format(float(fixed[name]), 'g')}" for name in FIXABLE if name in fixed
    )


def decode_fixed(text: str) -> dict[str, float]:
    """The parameters ``top=100; bottom=0`` holds; ValueError naming an entry that is not one."""
    fixed: dict[str, float] = {}
    for entry in str(text).split(";"):
        entry = entry.strip()
        if not entry:
            continue
        name, _, value = entry.partition("=")
        name = name.strip().lower()
        try:
            number = float(value)
        except ValueError:
            number = math.nan
        if name not in FIXABLE or not math.isfinite(number):
            raise ValueError(f"Not a fixed parameter (top, bottom or hill = a number): {entry!r}")
        fixed[name] = number
    return fixed


def row(curve: Curve, naming: Naming) -> dict[str, Any]:
    """The result cells of one compound (numbers NaN when blank), the points and fixed
    parameters aside."""
    fit, verdict = curve.fit, curve.verdict
    shown = fit.ok and "inactive" not in verdict.flags
    reported = verdict.log_ic50
    low, high = fit.ci if shown and not verdict.qualifier else (math.nan, math.nan)

    def power(log_value: float) -> float:
        return 10.0**log_value if math.isfinite(log_value) else math.nan

    def shown_or_nan(value: float) -> float:
        return float(value) if shown else math.nan

    return {
        naming.value: power(reported),
        naming.qualifier: verdict.qualifier,
        naming.p_value: naming.p_of(reported) if math.isfinite(reported) else math.nan,
        naming.ci_low: power(low),
        naming.ci_high: power(high),
        "Hill": shown_or_nan(fit.hill),
        "Top": shown_or_nan(fit.top),
        "Bottom": shown_or_nan(fit.bottom),
        "R²": shown_or_nan(fit.r2),
        "n": float(fit.n) if fit.ok else math.nan,
        FLAGS: "; ".join(verdict.flags),
        CLASS: verdict.curve_class,
    }


def settings_json(settings: Settings, naming: Naming) -> dict[str, Any]:
    """What the result document keeps of how its curves were fitted."""
    return {
        "version": 1,
        "potency": naming.potency,
        "unit": naming.unit,
        "percent": settings.percent,
        "profile": settings.profile,
        "thresholds": {  # lists, as JSON keeps them
            key: list(value) if isinstance(value, tuple) else value
            for key, value in asdict(settings.thresholds).items()
        },
    }


def settings_from_json(data: Any) -> tuple[Settings, Naming]:
    """The settings and naming :func:`settings_json` wrote; the defaults for anything missing
    or unreadable."""
    if not isinstance(data, dict):
        return Settings(), Naming()
    defaults = asdict(Thresholds())
    saved = data.get("thresholds") if isinstance(data.get("thresholds"), dict) else {}
    values: dict[str, Any] = {}
    for key, default in defaults.items():
        value = saved.get(key, default)
        if isinstance(default, tuple):
            ok = isinstance(value, list | tuple) and len(value) == 2
            values[key] = tuple(float(v) for v in value) if ok else default
        else:
            values[key] = float(value) if isinstance(value, int | float) else default
    unit = data.get("unit")
    potency = data.get("potency")
    naming = Naming(
        potency if isinstance(potency, str) and potency else "IC50",
        unit if unit in MOLAR else "µM",
    )
    settings = Settings(
        percent=bool(data.get("percent", True)),
        thresholds=Thresholds(**values),
        profile=bool(data.get("profile", False)),
    )
    return settings, naming
