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

"""Check Structure: what can be drawn but is probably not meant.

Each finding names its atoms and, where a repair cannot change what the chemist meant, holds it.
Whether a stereocenter is R or S is the chemist's to say, so such findings have none.

**Geometry** is judged against what Clean makes of the same molecule. A cage or a crowded
macrocycle cannot be drawn on paper without long bonds, narrow angles or bonds that cross atoms,
and those are not mistakes: they are reported only where Clean does better. Atoms that overlap
are always reported, since they hide what is drawn.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass
from statistics import median

from rdkit import Chem

from chemsuite.chem.sketch import edits, layout, open_stereo, reaction, salts
from chemsuite.chem.sketch.convert import SketchError, atom_order, to_mol
from chemsuite.chem.sketch.edits import Change, History
from chemsuite.chem.sketch.model import Order, Sketch
from chemsuite.chem.sketch.valence import Report

ODD_LENGTH = 0.25  # of the drawing's usual bond length
NARROW = 30.0  # degrees between two bonds of an atom
ON_BOND = 0.12  # bond lengths between an atom and a bond that is not its own
STRAIGHT = 3.0  # degrees off a straight line at which a carbon's corner cannot be seen


@dataclass(frozen=True)
class Finding:
    text: str
    atoms: tuple[int, ...]
    #: the repair ("" when done, or why not), and what its button says
    fix: Callable[[Change], str] | None = None
    verb: str = ""


def find(sketch: Sketch, report: Report, wedges: dict[int, str]) -> list[Finding]:
    """Everything found, most serious first. *report* and *wedges* are the valences and wedge
    problems (``valence.check``, ``stereo.wedge_problems``) of the drawing as it is now."""
    if sketch.is_empty() and not sketch.arrows and not sketch.pluses:
        return []
    names = {aid: f"{sketch.atoms[aid].label}{i}" for i, aid in enumerate(atom_order(sketch))}
    parts = reaction.fragments(sketch)
    out = [Finding(f"{names[aid]}: {why}", (aid,)) for aid, why in sorted(report.problems.items())]
    for bid, why in sorted(wedges.items()):
        bond = sketch.bonds[bid]
        out.append(Finding(f"{names[bond.begin]}: {why}", (bond.begin, bond.end)))
    if report.valid:
        out += _undefined(sketch, wedges, names)
    out += _geometry(sketch, parts, names)
    out += _stray(sketch, parts, names)
    if report.valid:
        out += _charges(sketch, parts, names)
    out += _reaction(sketch)
    return out


def _s(n: int) -> str:
    return "" if n == 1 else "s"


# -- stereo ---------------------------------------------------------------------------------------


def _undefined(sketch: Sketch, wedges: dict[int, str], names: dict[int, str]) -> list[Finding]:
    told = {sketch.bonds[bid].begin for bid in wedges}  # its wedge is already a finding
    atoms, bonds = open_stereo.undefined(sketch)
    out = [
        Finding(f"{names[a]}: This stereocenter has no configuration.", (a,))
        for a in sorted(atoms - told)
    ]
    for bid in sorted(bonds):
        ends = sketch.bonds[bid].begin, sketch.bonds[bid].end
        text = f"{names[ends[0]]}={names[ends[1]]}: This double bond is neither E nor Z."
        out.append(Finding(text, ends))
    return out


# -- geometry -------------------------------------------------------------------------------------


def _angle(sketch: Sketch, a: int, b: int, c: int) -> float:
    """Degrees at *b* between its bonds to *a* and *c*."""
    (ax, ay), (bx, by), (cx, cy) = (sketch.atoms[i].pos for i in (a, b, c))
    one, two = math.atan2(ay - by, ax - bx), math.atan2(cy - by, cx - bx)
    return abs(math.degrees(math.remainder(one - two, math.tau)))


def _overlaps(sketch: Sketch, hidden: set[int]) -> list[tuple[int, int]]:
    """Pairs of atoms on top of each other that no bond joins."""
    at = [(aid, atom.x, atom.y) for aid, atom in sketch.atoms.items() if aid not in hidden]
    joined = {frozenset((b.begin, b.end)) for b in sketch.bonds.values()}
    return [
        (a, b)
        for i, (a, ax, ay) in enumerate(at)
        for b, bx, by in at[i + 1 :]
        if abs(ax - bx) < layout.OVERLAP
        and math.hypot(ax - bx, ay - by) < layout.OVERLAP
        and frozenset((a, b)) not in joined
    ]


def _on_bonds(sketch: Sketch, hidden: set[int]) -> list[tuple[int, int]]:
    """(atom, bond) where a bond runs through an atom that is not one of its ends."""
    out = []
    for bid, bond in sketch.bonds.items():
        if bond.begin in hidden or bond.end in hidden:
            continue
        (x0, y0), (x1, y1) = sketch.atoms[bond.begin].pos, sketch.atoms[bond.end].pos
        dx, dy = x1 - x0, y1 - y0
        length = math.hypot(dx, dy)
        if length < layout.OVERLAP:
            continue
        for aid, atom in sketch.atoms.items():
            if aid in hidden or aid in (bond.begin, bond.end):
                continue
            along = ((atom.x - x0) * dx + (atom.y - y0) * dy) / length
            off = abs((atom.x - x0) * dy - (atom.y - y0) * dx) / length
            if off < ON_BOND and layout.OVERLAP < along < length - layout.OVERLAP:
                out.append((aid, bid))
    return out


def _odd_lengths(sketch: Sketch, hidden: set[int]) -> list[int]:
    lengths = {
        bid: math.dist(sketch.atoms[b.begin].pos, sketch.atoms[b.end].pos)
        for bid, b in sketch.bonds.items()
        if not {b.begin, b.end} & hidden and b.order is not Order.DATIVE
    }
    usual = median(lengths.values()) if lengths else 1.0
    return [bid for bid, d in lengths.items() if abs(d - usual) > ODD_LENGTH * usual]


def _odd_corners(sketch: Sketch, hidden: set[int]) -> tuple[list[int], list[int]]:
    """Atoms with two bonds nearly on top of each other, and carbons between two single bonds
    drawn in one line, which look like one long bond."""
    around: dict[int, list[tuple[int, Order]]] = {}
    for bond in sketch.bonds.values():
        if bond.begin not in hidden and bond.end not in hidden:
            around.setdefault(bond.begin, []).append((bond.end, bond.order))
            around.setdefault(bond.end, []).append((bond.begin, bond.order))
    narrow, unseen = [], []
    for aid, ends in around.items():
        angles = [_angle(sketch, a, aid, b) for i, (a, _) in enumerate(ends) for b, _ in ends[:i]]
        if any(angle < NARROW for angle in angles):
            narrow.append(aid)
        atom = sketch.atoms[aid]
        plain = atom.symbol == "C" and not (atom.charge or atom.isotope or atom.radical)
        single = [order for _, order in ends] == [Order.SINGLE] * 2
        if plain and single and angles[0] > 180 - STRAIGHT:
            unseen.append(aid)
    return narrow, unseen


def _marks(sketch: Sketch) -> dict[str, set[tuple[int, ...]]]:
    """Kind of finding -> the atoms of each place it is at."""
    hidden = sketch.hidden_atoms()
    ends = {bid: (b.begin, b.end) for bid, b in sketch.bonds.items()}
    narrow, unseen = _odd_corners(sketch, hidden)
    return {
        "overlap": set(_overlaps(sketch, hidden)),
        "on bond": {(aid, *ends[bid]) for aid, bid in _on_bonds(sketch, hidden)},
        "length": {ends[bid] for bid in _odd_lengths(sketch, hidden)},
        "narrow": {(aid,) for aid in narrow},
        "unseen": {(aid,) for aid in unseen},
    }


def _cleaned(sketch: Sketch, part: list[int]) -> Sketch | None:
    """A copy with one molecule cleaned; None when Clean refuses it."""
    history = History(sketch.copy())
    return None if layout.clean(history.change("Clean"), part) else history.sketch


def _geometry(sketch: Sketch, parts: list[list[int]], names: dict[int, str]) -> list[Finding]:
    marks = _marks(sketch)
    owner = {aid: i for i, part in enumerate(parts) for aid in part}
    out: list[Finding] = []
    for i, part in enumerate(parts):
        mine = {
            kind: sorted(at for at in places if all(owner[a] == i for a in at))
            for kind, places in marks.items()
        }
        if not any(mine.values()):
            continue
        better = _cleaned(sketch, part)
        after = _marks(better) if better is not None else {kind: set() for kind in marks}

        def tidy(change: Change, part=part) -> str:
            return layout.clean(change, part)

        for kind, places in mine.items():
            left = sum(all(owner[a] == i for a in at) for at in after[kind])
            if not places or (kind != "overlap" and left >= len(places)):
                continue
            helps = better is not None and left < len(places)
            atoms = tuple(sorted({a for at in places for a in at}))
            text = _geometry_text(kind, places, names)
            out.append(Finding(text, atoms, tidy if helps else None, "Clean" if helps else ""))
    for a, b in sorted(marks["overlap"]):
        if owner[a] != owner[b]:
            out.append(Finding(f"{names[a]} and {names[b]} of two molecules overlap.", (a, b)))
    for a, b, c in sorted(marks["on bond"]):
        if owner[a] != owner[b]:
            text = f"{names[a]} lies on the bond {names[b]}–{names[c]} of another molecule."
            out.append(Finding(text, (a, b, c)))
    return out


def _geometry_text(kind: str, places: list[tuple[int, ...]], names: dict[int, str]) -> str:
    n = len(places)
    first = [names[a] for a in places[0]]
    if kind == "overlap":
        if n == 1:
            return f"{first[0]} and {first[1]} overlap."
        return f"{n} pairs of atoms overlap."
    if kind == "on bond":
        if n == 1:
            return f"{first[0]} lies on the bond {first[1]}–{first[2]}."
        return f"{n} atoms lie on bonds that are not theirs."
    if kind == "length":
        if n == 1:
            return f"The bond {first[0]}–{first[1]} is unusually long or short."
        return f"{n} bonds are unusually long or short."
    if kind == "narrow":
        where = first[0] if n == 1 else f"{n} atoms"
        return f"{where}: Two bonds are almost on top of each other."
    if n == 1:
        return f"{first[0]}: This carbon cannot be seen: its two bonds are in one line."
    return f"{n} carbons cannot be seen: their two bonds are in one line."


# -- molecules ------------------------------------------------------------------------------------


def _stray(sketch: Sketch, parts: list[list[int]], names: dict[int, str]) -> list[Finding]:
    out = []
    for part in parts:
        atom = sketch.atoms[part[0]]
        marked = atom.charge or atom.isotope or atom.radical or atom.attach
        if len(part) == 1 and atom.symbol == "C" and not marked:

            def erase(change: Change, part=part) -> str:
                edits.erase(change, atoms=set(part))
                return ""

            text = f"{names[part[0]]}: A carbon on its own (methane)."
            out.append(Finding(text, tuple(part), erase, "Erase"))
    if sketch.arrows or sketch.pluses:
        return out  # a reaction may name a compound twice
    seen: dict[str, list[list[int]]] = {}
    for part in parts:
        if len(part) > 1:
            try:
                smiles = Chem.MolToSmiles(to_mol(edits.subset(sketch, part)))
            except SketchError:
                continue
            seen.setdefault(smiles, []).append(part)
    counterions = {Chem.CanonSmiles(entry.smiles) for entry in salts.TABLE}
    for smiles, same in seen.items():
        if len(same) > 1 and smiles not in counterions:  # two of an acid is a salt, not a slip
            text = f"The same molecule is drawn {len(same)} times."
            out.append(Finding(text, tuple(a for part in same for a in part)))
    return out


def _charges(sketch: Sketch, parts: list[list[int]], names: dict[int, str]) -> list[Finding]:
    out = []
    for aid, atom in sorted(sketch.atoms.items()):
        if atom.radical:
            electrons = f"{atom.radical} unpaired electron{_s(atom.radical)}"
            out.append(Finding(f"{names[aid]}: A radical, with {electrons}.", (aid,)))
    charge = sum(atom.charge for atom in sketch.atoms.values())
    if charge and not (sketch.arrows or sketch.pluses):  # an ion alone in a reaction is usual
        charged = tuple(sorted(aid for aid, atom in sketch.atoms.items() if atom.charge))
        sign = "+" if charge > 0 else "−"
        out.append(Finding(f"The charges do not balance: {sign}{abs(charge)} in all.", charged))
    return out


# -- reactions ------------------------------------------------------------------------------------


def _reaction(sketch: Sketch) -> list[Finding]:
    mapped = reaction.mapped_atoms(sketch)

    def unmap(atoms: tuple[int, ...]) -> Callable[[Change], str]:
        def fix(change: Change) -> str:
            edits.set_mapping(change, atoms, 0)
            return ""

        return fix

    if not sketch.arrows and not sketch.pluses:
        atoms = tuple(sorted(a for numbered in mapped.values() for a in numbered))
        if not atoms:
            return []
        text = f"Reaction map number{_s(len(atoms))} on a drawing that is not a reaction."
        return [Finding(text, atoms, unmap(atoms), "Clear")]
    try:
        found = reaction.components(sketch)
    except reaction.ReactionError as err:
        return [Finding(str(err), ())]
    out = []
    sides = [{a for part in side for a in part} for side in (found.reactants, found.products)]
    for side, name in zip(sides, ("reactants", "products"), strict=True):
        if not side:
            out.append(Finding(f"The reaction has no {name}.", ()))
    lone = tuple(
        sorted(a for atoms in mapped.values() for a in atoms
               if not all(side & set(atoms) for side in sides))
    )  # fmt: skip
    if lone:
        text = f"Map number{_s(len(lone))} on one side of the reaction only."
        out.append(Finding(text, lone, unmap(lone), "Clear"))
    return out
