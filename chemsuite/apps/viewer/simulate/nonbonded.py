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

"""How a run's explicit-solvent system treats the forces between atoms, and what it holds rigid.

The worker builds a dynamics system with these (``worker._build(dynamics=True)``); a
minimization never does (no cutoff, nothing constrained, so new hydrogens and crystal waters can
settle). The defaults are what every run used before they could be chosen: PME with a 10 Å
cutoff, OpenMM's Ewald tolerance, bonds to hydrogen constrained and water rigid.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from .spec import SpecError

#: Å: the real-space cutoff of PME. Amber's default is 8 Å, OpenMM's examples use 10; under 7
#: the dispersion lost is not small, and PME needs it under half the box's shortest width
CUTOFF = 10.0
CUTOFF_RANGE = (7.0, 16.0)
#: PME's relative error in the forces (OpenMM's default)
EWALD_TOLERANCE = 5e-4
EWALD_RANGE = (1e-6, 1e-2)
#: what is held at its length: nothing, bonds to hydrogen, every bond, or bonds to hydrogen and
#: the angles about them (OpenMM's names, lower case)
NONE, HBONDS, ALLBONDS, HANGLES = "none", "hbonds", "allbonds", "hangles"
CONSTRAINTS = (NONE, HBONDS, ALLBONDS, HANGLES)
CONSTRAINT_TITLES = {
    NONE: "None",
    HBONDS: "Bonds to H",
    ALLBONDS: "All Bonds",
    HANGLES: "Bonds and Angles to H",
}


@dataclass(frozen=True)
class NonbondedSpec:
    """The cutoff (Å), PME's tolerance, the constraints and whether water is rigid."""

    cutoff: float = CUTOFF
    ewald_tolerance: float = EWALD_TOLERANCE
    constraints: str = HBONDS
    rigid_water: bool = True

    def __post_init__(self) -> None:
        low, high = CUTOFF_RANGE
        if not low <= self.cutoff <= high:
            raise SpecError(f"The cutoff is between {low:g} and {high:g} Å")
        low, high = EWALD_RANGE
        if not low <= self.ewald_tolerance <= high:
            raise SpecError(f"The Ewald tolerance is between {low:g} and {high:g}")
        if self.constraints not in CONSTRAINTS:
            raise SpecError(f"No constraints '{self.constraints}'")

    @property
    def constrains_hydrogens(self) -> bool:
        """Whether every bond to hydrogen is held, which a step over 2 fs needs."""
        return self.constraints != NONE

    def to_json(self) -> dict[str, Any]:
        return {
            "cutoff": self.cutoff,
            "ewald_tolerance": self.ewald_tolerance,
            "constraints": self.constraints,
            "rigid_water": self.rigid_water,
        }

    @classmethod
    def from_json(cls, saved: Any) -> NonbondedSpec:
        """The settings *saved* holds; anything absent or not understood takes its default, so a
        run saved before they could be chosen reads as what it ran with. Raises
        :class:`~.spec.SpecError` for a value out of range."""
        d = cls()
        if not isinstance(saved, dict):
            return d
        cutoff, tolerance = saved.get("cutoff"), saved.get("ewald_tolerance")
        constraints, rigid = saved.get("constraints"), saved.get("rigid_water")
        return cls(
            float(cutoff) if _number(cutoff) else d.cutoff,
            float(tolerance) if _number(tolerance) else d.ewald_tolerance,
            constraints if constraints in CONSTRAINTS else d.constraints,
            rigid if isinstance(rigid, bool) else d.rigid_water,
        )


def _number(value: Any) -> bool:
    return isinstance(value, (int, float)) and not isinstance(value, bool)
