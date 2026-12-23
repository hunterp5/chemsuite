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

"""How a drawing looks: the sizes a journal asks for, and the colors and bond styles a user
gives atoms and bonds. None of it is chemistry, so molfiles and SMILES do not carry it;
ChemDraw files, images and the sketcher's own clipboard do."""

from __future__ import annotations

import json
import math
from collections.abc import Iterable
from dataclasses import asdict, dataclass, replace

from chemsuite.chem.sketch.edits import Change
from chemsuite.chem.sketch.model import Look, Order, Sketch, Stereo

POINTS_PER_CM = 72 / 2.54


@dataclass(frozen=True)
class Style:
    """Printed sizes in points, named as ChemDraw names them; ``spacing`` is the distance
    between the lines of a double bond in percent of the bond length."""

    bond: float = 14.4
    line: float = 0.6
    bold: float = 2.0
    margin: float = 1.6
    hash: float = 2.5
    spacing: float = 18.0
    label: float = 10.0

    @property
    def wedge(self) -> float:
        """The wide end of a wedge: 1.5 times the bold width (ChemDraw 21 user guide, p. 33)."""
        return 1.5 * self.bold

    def sizes(self) -> dict[str, float]:
        return asdict(self)

    def problem(self) -> str:
        """Why the sizes cannot be drawn ("" when they can)."""
        for name, (low, high) in LIMITS.items():
            value = self.sizes()[name]
            if not (math.isfinite(value) and low <= value <= high):
                return f"The {TITLES[name].lower()} must be from {low:g} to {high:g}."
        if self.bold <= self.line:
            return "The bold width must be greater than the line width."
        return ""


TITLES = {
    "bond": "Bond Length", "line": "Line Width", "bold": "Bold Width", "margin": "Margin Width",
    "hash": "Hash Spacing", "spacing": "Bond Spacing", "label": "Atom Label Size",
}  # fmt: skip
LIMITS = {
    "bond": (4, 200), "line": (0.1, 20), "bold": (0.2, 40), "margin": (0, 20), "hash": (0.3, 40),
    "spacing": (3, 40), "label": (2, 100),
}  # fmt: skip

ACS = Style()
#: The style sheets of the ChemDraw 21 user guide (pp. 50–54); RSC's are given in centimeters.
STYLES = {
    "ACS 1996": ACS,
    "RSC": Style(
        *(round(cm * POINTS_PER_CM, 3) for cm in (0.43, 0.016, 0.056, 0.044, 0.062)), 20, 9
    ),
    "Science of Synthesis": Style(17, 0.8, 2, 2.25, 2.5, 18, 10),
    "Slide": Style(30, 1.6, 4, 2, 2.7, 15, 12),
}

#: Named colors for the menus: distinct in print, readable on white.
COLORS = {
    "Red": "#d00000", "Orange": "#d95f00", "Green": "#008000", "Blue": "#0040d0",
    "Purple": "#8000a0", "Gray": "#808080",
}  # fmt: skip
LOOKS = {
    Look.PLAIN: "Plain", Look.BOLD: "Bold", Look.DASHED: "Dashed", Look.HASHED: "Hashed",
}  # fmt: skip


def is_color(text: object) -> bool:
    """Whether *text* is a color as drawings hold it: ``#rrggbb``, lower case."""
    return (
        isinstance(text, str)
        and len(text) == 7
        and text[0] == "#"
        and all(c in "0123456789abcdef" for c in text[1:])
    )


# -- edits --------------------------------------------------------------------------------------


def set_color(change: Change, atoms: Iterable[int], bonds: Iterable[int], color: str) -> None:
    """Give atoms and bonds a color ("" for the usual ones)."""
    for aid in sorted(atoms):
        change.set_atom(aid, replace(change.sketch.atoms[aid], color=color))
    for bid in sorted(bonds):
        change.set_bond(bid, replace(change.sketch.bonds[bid], color=color))


def takes(order: Order, look: Look) -> bool:
    """Whether a bond of this order can be drawn so: any single bond, and a bold double."""
    return order is Order.SINGLE or look is Look.PLAIN or (order, look) == (Order.DOUBLE, Look.BOLD)


def set_look(change: Change, bonds: Iterable[int], look: Look) -> None:
    """Draw bonds bold, dashed, hashed or plain. Bonds that cannot be drawn so are left alone, and
    so are wedges and wavy bonds: they are stereochemistry."""
    for bid in sorted(bonds):
        bond = change.sketch.bonds[bid]
        if takes(bond.order, look) and bond.stereo is Stereo.NONE:
            change.set_bond(bid, replace(bond, look=look))


# -- what files and the clipboard keep -------------------------------------------------------------


def lost(sketch: Sketch) -> list[str]:
    """What a molfile or SMILES of the drawing leaves out."""
    out = []
    if any(a.color for a in sketch.atoms.values()) or any(b.color for b in sketch.bonds.values()):
        out.append("colors")
    if any(b.look is not Look.PLAIN for b in sketch.bonds.values()):
        out.append("bold, dashed and hashed bonds")
    return out


def pack(sketch: Sketch) -> bytes:
    """Colors and bond styles by position in the drawing's molfile, for the clipboard."""
    order = {aid: i for i, aid in enumerate(sorted(sketch.atoms))}
    atoms = [[order[aid], a.color] for aid, a in sketch.atoms.items() if a.color]
    bonds = [
        [order[b.begin], order[b.end], b.color, b.look.value]
        for b in sketch.bonds.values()
        if b.color or b.look is not Look.PLAIN
    ]
    return json.dumps({"atoms": atoms, "bonds": bonds}).encode()


def unpack(sketch: Sketch, data: bytes) -> None:
    """Put back what :func:`pack` wrote on a drawing read from the same molfile. Anything that
    does not fit it is passed over."""
    ids = sorted(sketch.atoms)
    try:
        found = json.loads(data)
        for i, color in found["atoms"]:
            if is_color(color):
                sketch.atoms[ids[i]] = replace(sketch.atoms[ids[i]], color=color)
        for i, j, color, look in found["bonds"]:
            bid = sketch.bond_between(ids[i], ids[j])
            if bid is not None:
                color = color if is_color(color) else ""
                sketch.bonds[bid] = replace(sketch.bonds[bid], color=color, look=Look(look))
    except (ValueError, TypeError, KeyError, IndexError):
        return
