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

"""The chemist's own restraints on a run (MD_PLAN, D3): atoms held where they start, atoms
frozen, and two atoms held at a distance.

They are named by atom uid, so they outlive edits elsewhere in the protein, and are mapped onto
the solvated system's atoms (:func:`for_run`) when a run starts: solvation keeps the complex's
atoms first and in order, so each uid still names one of them. Unlike the equilibration
restraint they are never let go: they hold through the dynamics' minimization, heating,
equilibration and production (:mod:`.worker_md`).

"Frozen" is a very firm hold (:data:`FREEZE_K`) rather than a massless atom: OpenMM cannot
combine zero masses with the barostat, or with constraints to atoms that move, and a hold this
firm moves an atom a few hundredths of an ångström at 300 K.
"""

from __future__ import annotations

from collections.abc import Iterable, Sequence
from dataclasses import dataclass
from typing import Any

from .spec import KCAL_PER_A2, SpecError

HOLD, FREEZE, DISTANCE = "hold", "freeze", "distance"
KINDS = (HOLD, FREEZE, DISTANCE)
TITLES = {HOLD: "Hold", FREEZE: "Freeze", DISTANCE: "Distance"}
#: kcal/mol/Å²: a new hold's and a new distance's constant
HOLD_K = DISTANCE_K = 10.0
#: kcal/mol/Å² on a frozen atom, and the most any restraint takes. A stiffer spring rings at a
#: 4 fs step: a carbon on 100 kcal/mol/Å² swings with a period of about 100 fs, a hydrogen made
#: 3 amu heavy with about 50 fs, and a step should be a tenth of the fastest period or less.
FREEZE_K = MOST_K = 100.0
#: what the worker's request calls each kind of force
POSITION, BOND = "position", "distance"
NM = 10.0  # Å in a nm


@dataclass(frozen=True)
class RestraintSpec:
    """One restraint, by atom uid: *k* in kcal/mol/Å², *target* and *tolerance* in Å (a distance
    is held flat within *tolerance* of *target*, harmonic beyond it). *label* names it in
    problems and in the run's record."""

    kind: str
    uids: tuple[int, ...]
    k: float
    target: float = 0.0
    tolerance: float = 0.0
    label: str = ""

    def __post_init__(self) -> None:
        if self.kind not in KINDS:
            raise SpecError(f"A restraint is {', '.join(KINDS)}, not '{self.kind}'")
        if not self.uids:
            raise SpecError(f"{self.title} holds no atom")
        if self.kind == DISTANCE and (len(self.uids) != 2 or self.uids[0] == self.uids[1]):
            raise SpecError(f"{self.title} is between two atoms")
        if not 0 < self.k <= MOST_K:
            raise SpecError(f"{self.title}: a force constant is above 0 and at most "
                            f"{MOST_K:g} kcal/mol/Å²")  # fmt: skip
        if self.kind == DISTANCE and (self.target <= 0 or self.tolerance < 0):
            raise SpecError(f"{self.title}: a distance is above 0 and its tolerance not "
                            "negative")  # fmt: skip

    @property
    def title(self) -> str:
        return f"{TITLES.get(self.kind, 'Restraint')} {self.label}".strip()

    @property
    def constant(self) -> float:
        """kcal/mol/Å² it holds with (a frozen atom's is always :data:`FREEZE_K`)."""
        return FREEZE_K if self.kind == FREEZE else self.k

    def to_json(self) -> dict[str, Any]:
        out: dict[str, Any] = {"kind": self.kind, "uids": list(self.uids), "k": self.constant}
        if self.kind == DISTANCE:
            out.update(target=self.target, tolerance=self.tolerance)
        if self.label:
            out["label"] = self.label
        return out

    @classmethod
    def from_json(cls, saved: Any) -> RestraintSpec:
        """:exc:`~.spec.SpecError` for anything that is not one."""
        if not isinstance(saved, dict):
            raise SpecError("A restraint is an object")
        uids = saved.get("uids")
        if not isinstance(uids, list) or not all(type(u) is int for u in uids):
            raise SpecError("A restraint names its atoms by uid")
        numbers = []
        for name in ("k", "target", "tolerance"):
            value = saved.get(name, 0.0)
            if not isinstance(value, (int, float)) or isinstance(value, bool):
                raise SpecError(f"A restraint's {name} is a number")
            numbers.append(float(value))
        label = saved.get("label", "")
        return cls(str(saved.get("kind")), tuple(uids), *numbers,
                   label=label if isinstance(label, str) else "")  # fmt: skip


@dataclass(frozen=True)
class RunRestraint:
    """A restraint on the system's atoms (indices), in OpenMM's units: *k* kJ/mol/nm², *r0* and
    *tolerance* nm."""

    kind: str  # POSITION or BOND
    atoms: tuple[int, ...]
    k: float
    r0: float = 0.0
    tolerance: float = 0.0

    def to_json(self) -> dict[str, Any]:
        out: dict[str, Any] = {"kind": self.kind, "atoms": list(self.atoms), "k": self.k}
        if self.kind == BOND:
            out.update(r0=self.r0, tolerance=self.tolerance)
        return out

    @classmethod
    def from_json(cls, saved: Any) -> RunRestraint:
        """:exc:`~.spec.SpecError` for anything that is not one (a run's ``request.json``)."""
        if not isinstance(saved, dict) or saved.get("kind") not in (POSITION, BOND):
            raise SpecError("A run's restraint is a position or a distance")
        atoms = saved.get("atoms")
        if not isinstance(atoms, list) or not atoms or not all(type(a) is int for a in atoms):
            raise SpecError("A run's restraint names its atoms by index")
        numbers = []
        for name in ("k", "r0", "tolerance"):
            value = saved.get(name, 0.0)
            if not isinstance(value, (int, float)) or isinstance(value, bool):
                raise SpecError(f"A run's restraint's {name} is a number")
            numbers.append(float(value))
        return cls(str(saved["kind"]), tuple(atoms), *numbers)


def for_run(restraints: Iterable[RestraintSpec], uids: Sequence[int]) -> list[RunRestraint]:
    """*restraints* on the atoms of a system whose atoms have *uids* (the solvated system's
    ``uid``). Raises :exc:`~.spec.SpecError`, naming the restraint, when an atom is not in it."""
    where: dict[int, int] = {}
    for i, uid in enumerate(uids):
        if uid >= 0:
            where.setdefault(int(uid), i)
    out = []
    for restraint in restraints:
        missing = [u for u in restraint.uids if u not in where]
        if missing:
            raise SpecError(f"{restraint.title}: {len(missing)} of its atoms are not in the run")
        atoms = tuple(where[u] for u in restraint.uids)
        k = restraint.constant * KCAL_PER_A2
        if restraint.kind == DISTANCE:
            out.append(RunRestraint(BOND, atoms, k, restraint.target / NM,
                                    restraint.tolerance / NM))  # fmt: skip
        else:
            out.append(RunRestraint(POSITION, atoms, k))
    return out


def records(restraints: Iterable[RestraintSpec]) -> list[dict[str, Any]]:
    """*restraints* as a run's record keeps them."""
    return [r.to_json() for r in restraints]


def from_records(saved: Any) -> list[RestraintSpec]:
    """The restraints a run's record kept (damaged ones left out)."""
    out = []
    for entry in saved if isinstance(saved, list) else ():
        try:
            out.append(RestraintSpec.from_json(entry))
        except SpecError:
            continue
    return out
