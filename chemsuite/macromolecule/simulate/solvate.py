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

"""Putting a prepared complex in a box of water, with counter-ions.

A minimization runs in implicit solvent (GBn2) or vacuum, which is enough to settle hydrogens
and rebuilt side chains. Dynamics needs the real thing: a periodic box of explicit water, ions
to neutralize the net charge, and salt at a physiological strength.

:class:`SolvationSpec` says what box to ask for. It places nothing itself — OpenMM's
``app.Modeller.addSolvent`` does that in the worker, because the waters have to be the force
field's own water model, with its geometry and its virtual sites. What comes back is an ordinary
:class:`~.spec.SystemSpec` with more residues: every added water is a ``WATER`` kind and every
ion an ``ION`` kind, which the worker's ``build`` already gives templates by name. So a solvated
system is built, minimized and run by exactly the code a bare one is.

The added atoms have no uid, since no deposited atom is behind them
(:data:`~.trajectory.ADDED`), and the water model comes from
:class:`~.spec.ForceFieldSpec`, not from here: there is one answer to "which water", and it
belongs with the force field that was fitted against it.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any

from .spec import SpecError

#: box shapes ``addSolvent`` will build; a rhombic dodecahedron holds the least water for a
#: given padding, so it is the default for a globular protein
CUBE, DODECAHEDRON, OCTAHEDRON = "cube", "dodecahedron", "octahedron"
SHAPES = (CUBE, DODECAHEDRON, OCTAHEDRON)
SHAPE_TITLES = {CUBE: "Cube", DODECAHEDRON: "Rhombic Dodecahedron",
                OCTAHEDRON: "Truncated Octahedron"}  # fmt: skip

#: the ions offered, as OpenMM names them. Monovalent only: ``Modeller.addSolvent`` takes no
#: other kind ("only monovalent ions are currently supported"), and a divalent counter-ion would
#: need a bonded model of its own in any case (ROADMAP §7a 5, D6). No I⁻: none of Amber's water
#: files has a template for it, so a box with iodide could never be built.
POSITIVE = ("Na+", "K+", "Li+", "Rb+", "Cs+")
NEGATIVE = ("Cl-", "Br-", "F-")

#: Å of water between the complex and the edge of the box: 10 Å is the usual minimum, and keeps
#: a protein from seeing its own image across the boundary
PADDING = 10.0
#: molar: physiological saline
IONIC_STRENGTH = 0.15


@dataclass(frozen=True)
class SolvationSpec:
    """The box to put the complex in.

    *padding* is the shell of water around it in ångströms, used unless *box* names the edge
    lengths outright. *ionic_strength* is molar, and *neutralize* adds whatever counter-ions the
    net charge needs on top of that salt.
    """

    padding: float = PADDING
    box: tuple[float, float, float] | None = None  # Å, when the box is given rather than padded
    shape: str = DODECAHEDRON
    positive: str = "Na+"
    negative: str = "Cl-"
    ionic_strength: float = IONIC_STRENGTH
    neutralize: bool = True

    def __post_init__(self) -> None:
        if self.shape not in SHAPES:
            raise SpecError(f"No box shape '{self.shape}'")
        if self.positive not in POSITIVE:
            raise SpecError(f"No positive ion '{self.positive}'")
        if self.negative not in NEGATIVE:
            raise SpecError(f"No negative ion '{self.negative}'")
        if self.ionic_strength < 0:
            raise SpecError("Ionic strength is not negative")
        if self.box is None:
            if self.padding <= 0:
                raise SpecError("Padding is positive")
        elif len(self.box) != 3 or min(self.box) <= 0:
            raise SpecError("A box is three positive edge lengths")

    def to_json(self) -> dict[str, Any]:
        return {
            "padding": self.padding,
            "box": list(self.box) if self.box is not None else None,
            "shape": self.shape,
            "positive": self.positive,
            "negative": self.negative,
            "ionic_strength": self.ionic_strength,
            "neutralize": self.neutralize,
        }

    @classmethod
    def from_json(cls, saved: Any) -> SolvationSpec:
        """The solvation *saved* holds. Raises :class:`~.spec.SpecError` when it is not one;
        anything absent takes its default, so a document written by an older chemsuite opens."""
        if not isinstance(saved, dict):
            raise SpecError("Solvation is a JSON object")
        d = cls()
        box = saved.get("box")
        if box is not None:
            if not isinstance(box, list) or len(box) != 3 or not all(_is(v, float) for v in box):
                raise SpecError("A box is three positive edge lengths")
            box = (float(box[0]), float(box[1]), float(box[2]))
        padding = saved.get("padding", d.padding)
        strength = saved.get("ionic_strength", d.ionic_strength)
        neutralize = saved.get("neutralize", d.neutralize)
        return cls(
            float(padding) if _is(padding, float) else d.padding,
            box,
            _text(saved.get("shape"), SHAPES, d.shape),
            _text(saved.get("positive"), POSITIVE, d.positive),
            _text(saved.get("negative"), NEGATIVE, d.negative),
            float(strength) if _is(strength, float) else d.ionic_strength,
            bool(neutralize) if isinstance(neutralize, bool) else d.neutralize,
        )


def _text(value: Any, allowed: tuple[str, ...], fallback: str) -> str:
    return value if isinstance(value, str) and value in allowed else fallback


def _is(value: Any, kind: type) -> bool:
    """Whether *value* is a JSON number (``float``: an int counts) or an int, never a bool."""
    if isinstance(value, bool):
        return False
    return isinstance(value, (int, float)) if kind is float else isinstance(value, kind)


@dataclass(frozen=True)
class Solvated:
    """What solvation added, as the worker reports it: the counts for the report, and the box it
    built (Å, the edge lengths of the periodic cell)."""

    waters: int = 0
    positive: int = 0
    negative: int = 0
    box: tuple[float, float, float] = (0.0, 0.0, 0.0)

    @property
    def ions(self) -> int:
        return self.positive + self.negative

    def words(self, spec: SolvationSpec | None = None) -> str:
        """For the report: "4,812 waters, 14 Na+, 8 Cl-, box 62 × 62 × 62 Å". *spec* names the
        ions; without it they are called positive and negative."""
        parts = [f"{self.waters:,} waters"]
        for count, named, plain in (
            (self.positive, spec.positive if spec else "", "positive"),
            (self.negative, spec.negative if spec else "", "negative"),
        ):
            if count:
                parts.append(f"{count} {named or plain}")
        edges = " × ".join(f"{e:.0f}" for e in self.box)
        return f"{', '.join(parts)}, box {edges} Å"

    def to_json(self) -> dict[str, Any]:
        return {"waters": self.waters, "positive": self.positive, "negative": self.negative,
                "box": list(self.box)}  # fmt: skip

    @classmethod
    def from_json(cls, saved: Any) -> Solvated:
        if not isinstance(saved, dict):
            return cls()
        box = saved.get("box", [])
        edges = (
            (float(box[0]), float(box[1]), float(box[2]))
            if isinstance(box, list) and len(box) == 3 and all(_is(v, float) for v in box)
            else (0.0, 0.0, 0.0)
        )
        counts = [saved.get(k, 0) for k in ("waters", "positive", "negative")]
        waters, positive, negative = (int(n) if _is(n, int) and n >= 0 else 0 for n in counts)
        return cls(waters, positive, negative, edges)
