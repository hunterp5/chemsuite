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

"""What a key does to the atom or bond it is pressed over (the hotspot), as in ChemDraw.

The keys and what they add are those of the ChemDraw 21 user guide, "Atom Hotkeys" and "Bond
Hotkeys" (PerkinElmer, pp. viii and 58–63). It tells three kinds of carbon apart: a chain end,
which becomes part of what is added; a CH2 in a chain, which takes a ring or a double bond
itself; and any other, which gets a bond first. Where the guide does not say, it is our choice:

- the hotspot moves to the far end of what was added (across a ring from where it is attached),
  so keys can be typed one after another;
- an atom other than carbon always gets a bond first;
- a label such as OMe replaces an atom with one single bond; on any other it goes on a new bond.

Each action takes the change being made and an atom (or bond) id, and returns the next hotspot
atom. The shortcut sheet is made from the same tables, so it says what the keys do.
"""

from __future__ import annotations

import math
from collections.abc import Callable
from dataclasses import dataclass, replace

from chemsuite.chem.sketch import abbrev, edits, geometry, templates
from chemsuite.chem.sketch.edits import Change
from chemsuite.chem.sketch.model import MAX_RGROUP, Look, Order, Sketch, Stereo, next_rgroup
from chemsuite.chem.sketch.templates import Template

Point = tuple[float, float]


@dataclass(frozen=True)
class Key:
    """``keys`` do the same thing. ``grows``: it draws a bond from the atom, which a contracted
    label cannot give."""

    keys: str
    title: str
    action: Callable[[Change, int], int]
    grows: bool = True


# -- which kind of atom -------------------------------------------------------------------------


def _orders(sketch: Sketch, atom: int) -> list[Order]:
    return [bond.order for _bid, bond in sketch.bonds_of(atom)]


def is_end(sketch: Sketch, atom: int) -> bool:
    """A lone carbon, or one at the end of a chain by a single bond."""
    return sketch.atoms[atom].symbol == "C" and _orders(sketch, atom) in ([], [Order.SINGLE])


def is_middle(sketch: Sketch, atom: int) -> bool:
    """A CH2 between two single bonds."""
    return sketch.atoms[atom].symbol == "C" and _orders(sketch, atom) == [Order.SINGLE] * 2


def _straight(sketch: Sketch, atom: int) -> float:
    """The direction leading on from an atom's one bond, or into its largest gap."""
    neighbours = sketch.neighbours(atom)
    if len(neighbours) == 1:
        return geometry.angle_of(sketch.atoms[neighbours[0]].pos, sketch.atoms[atom].pos)
    return geometry.new_bond_angle(sketch, atom)


#: A new atom this close to another (in bond lengths) would be taken for it.
ROOM = 0.35


# -- growing ------------------------------------------------------------------------------------


def _nearest(sketch: Sketch, point: Point, but: int) -> float:
    return min((math.dist(point, a.pos) for i, a in sketch.atoms.items() if i != but), default=9.0)


def _free(sketch: Sketch, atom: int, angle: float) -> float:
    """*angle*, or if an atom is already there, the direction with most room. A key must never
    bond to an atom that only happens to be in the way; closing a ring is what ``0`` is for."""
    here = sketch.atoms[atom].pos
    if _nearest(sketch, geometry.along(here, angle), atom) >= ROOM:
        return angle
    taken = [geometry.angle_of(here, sketch.atoms[n].pos) for n in sketch.neighbours(atom)]

    def room(turn: float) -> float:
        way = angle + turn
        if any(math.cos(way - t) > math.cos(math.radians(44)) for t in taken):
            return 0.0
        return min(_nearest(sketch, geometry.along(here, way), atom), 1.0) - abs(turn) / 100

    return angle + max((math.radians(15 * k) for k in range(-11, 13)), key=room)


def _toward(
    change: Change,
    atom: int,
    angle: float,
    order: Order = Order.SINGLE,
    stereo: Stereo = Stereo.NONE,
) -> int:
    """A bond from *atom* to a new atom; returns that atom."""
    angle = _free(change.sketch, atom, angle)
    point = geometry.along(change.sketch.atoms[atom].pos, angle)
    return change.sketch.bonds[edits.bond_to_point(change, atom, point, order, stereo)].end


def _grow(
    change: Change, atom: int, order: Order = Order.SINGLE, stereo: Stereo = Stereo.NONE
) -> int:
    """:func:`_toward` where a new bond is usually drawn: zig-zag, or into the largest gap."""
    angle = geometry.new_bond_angle(change.sketch, atom, order)
    return _toward(change, atom, angle, order, stereo)


def _base(change: Change, atom: int) -> int:
    """The carbon a group is built on: a chain end itself, else a new one bonded to it."""
    return atom if is_end(change.sketch, atom) else _grow(change, atom)


def chain(change: Change, atom: int) -> int:
    return _grow(change, atom)


def chain_round(change: Change, atom: int) -> int:
    """A bond that keeps turning the same way, so that five of them on a bond close a ring. In a
    chain, a longer bond."""
    sketch = change.sketch
    neighbours = sketch.neighbours(atom)
    if len(neighbours) > 1:
        return _reach(change, atom, geometry.new_bond_angle(sketch, atom), 1.5)
    if not neighbours:
        return _grow(change, atom)
    (before,) = neighbours
    forward = _straight(sketch, atom)
    turn = -math.pi / 3
    for other in sketch.neighbours(before):
        if other != atom:
            a, b = sketch.atoms[before].pos, sketch.atoms[atom].pos
            if geometry.side_of(a, b, sketch.atoms[other].pos) > 1e-6:
                turn = math.pi / 3
    return _reach(change, atom, forward + turn, 1.0)


def _reach(change: Change, atom: int, angle: float, length: float) -> int:
    """A bond that joins an atom already at its end."""
    point = geometry.along(change.sketch.atoms[atom].pos, angle, length)
    bond = edits.bond_to_point(change, atom, point, snap_to=2 * geometry.MERGE_DISTANCE)
    return change.sketch.bonds[bond].end


def carbonyl(change: Change, atom: int) -> int:
    """C=O: on a CH2 itself; elsewhere an acetyl, whose methyl is next (then N: an amide)."""
    if is_middle(change.sketch, atom):
        oxygen = _grow(change, atom, Order.DOUBLE)
        edits.set_element(change, oxygen, "O")
        return atom
    carbon = _base(change, atom)
    methyl = _grow(change, carbon)
    edits.set_element(change, _grow(change, carbon, Order.DOUBLE), "O")
    return methyl


def sulfonyl(change: Change, atom: int) -> int:
    """SO2 in the same way as :func:`carbonyl`, its oxygens to either side."""
    middle = is_middle(change.sketch, atom)
    sulfur = atom if middle else _base(change, atom)
    edits.set_element(change, sulfur, "S")
    onward = atom if middle else _toward(change, sulfur, _straight(change.sketch, sulfur))
    sides = _across(change.sketch, sulfur)
    for angle in sides:
        edits.set_element(change, _toward(change, sulfur, angle, Order.DOUBLE), "O")
    return onward


def _across(sketch: Sketch, atom: int) -> tuple[float, float]:
    """Two directions for a pair of substituents: square to a straight line of two bonds, or
    30 degrees either side of the middle of the gap outside a bent one."""
    here = sketch.atoms[atom].pos
    angles = [geometry.angle_of(here, sketch.atoms[n].pos) for n in sketch.neighbours(atom)]
    outward = geometry.new_bond_angle(sketch, atom)
    if len(angles) == 2 and abs(math.cos(angles[0] - angles[1]) + 1) < 0.05:
        return angles[0] + math.pi / 2, angles[0] - math.pi / 2
    return outward + math.pi / 6, outward - math.pi / 6


def dimethyl(change: Change, atom: int) -> int:
    """Two methyls: an isopropyl on a chain end, a gem-dimethyl on a CH2."""
    if is_middle(change.sketch, atom):
        for angle in _across(change.sketch, atom):
            _toward(change, atom, angle)
        return atom
    carbon = _base(change, atom)
    _grow(change, carbon)
    _grow(change, carbon)
    return carbon


def tert_butyl(change: Change, atom: int) -> int:
    """Three methyls at right angles."""
    carbon = _base(change, atom)
    ahead = _straight(change.sketch, carbon)
    for angle in (ahead, ahead + math.pi / 2, ahead - math.pi / 2):
        _toward(change, carbon, angle)
    return carbon


def methylidene(change: Change, atom: int) -> int:
    """=CH2 on a chain end or a CH2; elsewhere a vinyl."""
    carbon = atom if is_middle(change.sketch, atom) else _base(change, atom)
    return _grow(change, carbon, Order.DOUBLE)


def alkyne(change: Change, atom: int) -> int:
    return _grow(change, _base(change, atom), Order.TRIPLE)


def _wedge(stereo: Stereo) -> Callable[[Change, int], int]:
    def action(change: Change, atom: int) -> int:
        flat = any(o not in (Order.SINGLE, Order.DATIVE) for o in _orders(change.sketch, atom))
        return _grow(change, _base(change, atom) if flat else atom, stereo=stereo)

    return action


def _ring(template: Template) -> Callable[[Change, int], int]:
    def action(change: Change, atom: int) -> int:
        sketch = change.sketch
        shares = is_end(sketch, atom) or (is_middle(sketch, atom) and not template.aromatic)
        angle = _straight(sketch, atom) if shares else geometry.new_bond_angle(sketch, atom)
        size = len(template.atoms)
        for turn in (0, 30, -30, 60, -60, 90, -90):  # a way in which it lies on nothing else
            way = angle + math.radians(turn)
            trial = Change(sketch.copy(), "Trial")
            before = len(trial.sketch.atoms)
            templates.on_atom(trial, template, atom, way, extra_bond=not shares)
            if len(trial.sketch.atoms) == before + size - shares:
                angle = way
                break
        ids = templates.on_atom(change, template, atom, angle, extra_bond=not shares)
        return ids[(template.attach_atom + len(ids) // 2) % len(ids)]

    return action


# -- labels -------------------------------------------------------------------------------------


def _element(symbol: str) -> Callable[[Change, int], int]:
    def action(change: Change, atom: int) -> int:
        edits.set_element(change, atom, symbol)
        return atom

    return action


def _rgroup(change: Change, atom: int) -> int:
    edits.set_element(change, atom, f"R{min(next_rgroup(change.sketch, skip=atom), MAX_RGROUP)}")
    return atom


def _label(name: str) -> Callable[[Change, int], int]:
    entry = abbrev.find(name)
    assert entry is not None, name

    def action(change: Change, atom: int) -> int:
        orders = _orders(change.sketch, atom)
        multiple = {Order.DOUBLE, Order.TRIPLE}
        at = atom if len(orders) < 2 and not multiple & {*orders} else _grow(change, atom)
        abbrev.place(change, at, entry)
        return at

    return action


def _charge(delta: int) -> Callable[[Change, int], int]:
    def action(change: Change, atom: int) -> int:
        edits.add_charge(change, atom, delta)
        return atom

    return action


def _attach(change: Change, atom: int) -> int:
    edits.set_attach(change, [atom], 0 if change.sketch.atoms[atom].attach else 1)
    return atom


#: Elements first: the ones also picked as tools when nothing is under the pointer.
ELEMENTS = (
    Key("c", "Carbon", _element("C"), grows=False),
    Key("nw", "Nitrogen", _element("N"), grows=False),
    Key("oq", "Oxygen", _element("O"), grows=False),
    Key("s", "Sulfur", _element("S"), grows=False),
    Key("p", "Phosphorus", _element("P"), grows=False),
    Key("f", "Fluorine", _element("F"), grows=False),
    Key("lC", "Chlorine", _element("Cl"), grows=False),
    Key("b", "Bromine", _element("Br"), grows=False),
    Key("i", "Iodine", _element("I"), grows=False),
    Key("h", "Hydrogen", _element("H"), grows=False),
    Key("d", "Deuterium", _element("D"), grows=False),
    Key("B", "Boron", _element("B"), grows=False),
    Key("S", "Silicon", _element("Si"), grows=False),
    Key("L", "Lithium", _element("Li"), grows=False),
    Key("x", "Any halogen (X)", _element("X"), grows=False),
    Key("r", "R-group, the next number", _rgroup, grows=False),
)
LABELS = tuple(
    Key(key, name, _label(name), grows=False)
    for key, name in (
        ("m", "Me"), ("e", "Et"), ("P", "Ph"), ("A", "Ac"), ("F", "CF3"), ("O", "OMe"),
        ("E", "CO2Me"), ("N", "NO2"), ("Z", "N3"), ("M", "MgBr"), ("Y", "Boc"), ("H", "Cbz"),
        ("Q", "Fmoc"),
    )
)  # fmt: skip
GROUPS = (
    Key("1", "Single bond, zig-zag", chain),
    Key("0", "Single bond, turning into a ring; longer in a chain", chain_round),
    Key("4", "Wedged bond", _wedge(Stereo.WEDGE)),
    Key("5", "Hashed bond", _wedge(Stereo.HASH)),
    Key("2", "Carbonyl; acetyl on a chain end", carbonyl),
    Key("k", "Sulfonyl", sulfonyl),
    Key("8", "=CH2", methylidene),
    Key("z", "Alkyne", alkyne),
    Key("9", "Two methyls", dimethyl),
    Key("K", "tert-Butyl, drawn out", tert_butyl),
    Key("3a", "Phenyl", _ring(templates.BENZENE)),
    Key("6", "Cyclohexane", _ring(templates.ring(6))),
    Key("7", "Cyclopentane", _ring(templates.ring(5))),
    Key("u", "Cyclobutane", _ring(templates.ring(4))),
    Key("v", "Cyclopropane", _ring(templates.ring(3))),
)
MARKS = (
    Key("+", "Charge +1", _charge(+1), grows=False),
    Key("-−", "Charge −1", _charge(-1), grows=False),
    Key(".", "Attachment point, on or off", _attach, grows=False),
)


# -- bonds --------------------------------------------------------------------------------------


def _order(order: Order) -> Callable[[Change, int], int]:
    def action(change: Change, bid: int) -> int:
        edits.set_bond_order(change, bid, order)
        return bid

    return action


def _stereo(stereo: Stereo) -> Callable[[Change, int], int]:
    def action(change: Change, bid: int) -> int:
        """Narrow end at the more branched atom; pressed again, the other way round."""
        bond = change.sketch.bonds[bid]
        degree = change.sketch.degree
        if bond.stereo is Stereo.NONE and degree(bond.end) > degree(bond.begin):
            change.set_bond(bid, bond.flipped())
        edits.click_bond(change, bid, Order.SINGLE, stereo)
        return bid

    return action


def _look(look: Look, order: Order = Order.SINGLE) -> Callable[[Change, int], int]:
    def action(change: Change, bid: int) -> int:
        bond = change.sketch.bonds[bid]
        change.set_bond(bid, replace(bond, order=order, stereo=Stereo.NONE, look=look))
        return bid

    return action


def _fuse(template: Template) -> Callable[[Change, int], int]:
    def action(change: Change, bid: int) -> int:
        templates.on_bond(change, template, bid)
        return bid

    return action


def _five_ring(*doubles: int) -> Template:
    """A five-membered ring attached by its bond 1, with double bonds at *doubles*."""
    flat = templates.ring(5, name="Cyclopentadiene")
    bonds = tuple(
        (a, b, Order.DOUBLE if i in doubles else Order.SINGLE)
        for i, (a, b, _order) in enumerate(flat.bonds)
    )
    return replace(flat, bonds=bonds, attach_bond=1)


def cyclopentadiene(change: Change, bid: int) -> int:
    """Fused through one of its double bonds, unless the bond's atoms have no room for one (in
    benzene, where the ring makes an indene)."""
    sketch = change.sketch
    bond = sketch.bonds[bid]

    def room(atom: int) -> bool:
        return all(o is Order.SINGLE for o in _orders(sketch, atom)) and sketch.degree(atom) < 3

    double = bond.order is Order.DOUBLE or (room(bond.begin) and room(bond.end))
    templates.on_bond(change, _five_ring(1, 3) if double else _five_ring(3), bid)
    return bid


def _chair(mirrored: bool) -> Template:
    """A cyclohexane chair: three pairs of parallel unit bonds."""
    x = y = 0.0
    atoms = []
    for degrees in (60, -15, 20, 240, 165, 200):
        atoms.append((-x if mirrored else x, y, "C"))
        x, y = geometry.along((x, y), math.radians(degrees))
    bonds = tuple((i, (i + 1) % 6, Order.SINGLE) for i in range(6))
    return Template("Chair", tuple(atoms), bonds, attach_bond=1)


BONDS = (
    Key("1", "Single", _order(Order.SINGLE)),
    Key("2", "Double", _order(Order.DOUBLE)),
    Key("3", "Triple", _order(Order.TRIPLE)),
    Key("w", "Wedged; again to turn it round", _stereo(Stereo.WEDGE)),
    Key("h", "Hashed; again to turn it round", _stereo(Stereo.HASH)),
    Key("y", "Wavy", _stereo(Stereo.EITHER)),
    Key("b", "Bold", _look(Look.BOLD)),
    Key("B", "Bold double", _look(Look.BOLD, Order.DOUBLE)),
    Key("d", "Dashed", _look(Look.DASHED)),
    Key("H", "Hashed, not a wedge", _look(Look.HASHED)),
    Key("a", "Fuse benzene", _fuse(templates.BENZENE)),
    Key("z", "Fuse cyclopentadiene", cyclopentadiene),
    Key("v", "Fuse cyclopropane", _fuse(templates.ring(3))),
    Key("4", "Fuse a 4-membered ring", _fuse(templates.ring(4))),
    Key("5", "Fuse a 5-membered ring", _fuse(templates.ring(5))),
    Key("6", "Fuse a 6-membered ring", _fuse(templates.ring(6))),
    Key("7", "Fuse a 7-membered ring", _fuse(templates.ring(7))),
    Key("8", "Fuse an 8-membered ring", _fuse(templates.ring(8))),
    Key("9", "Fuse a chair", _fuse(_chair(False))),
    Key("0", "Fuse a chair, the other way round", _fuse(_chair(True))),
)

ATOM_KEYS = {
    k: key for table in (ELEMENTS, LABELS, GROUPS, MARKS) for key in table for k in key.keys
}
BOND_KEYS = {k: key for key in BONDS for k in key.keys}

#: ChemDraw's keys for what a drawing here cannot hold. They do nothing but say so, rather than
#: change the tool as a key with no meaning over an atom or bond does.
NOT_HERE_ATOM = {"j": "a cyclopentadienyl ligand", "J": "an arene ligand", "`": "an atom number"}
NOT_HERE_BOND = {
    "D": "a dashed double bond",
    "l": "the side of a double bond", "c": "the side of a double bond",
    "r": "the side of a double bond", "f": "which bond is in front",
}  # fmt: skip


# -- moving the hotspot -------------------------------------------------------------------------


def _ahead(dx: float, dy: float, ux: float, uy: float, spread: float) -> bool:
    """Whether (dx, dy) lies within *spread* degrees of the direction (ux, uy)."""
    length = math.hypot(dx, dy)
    return length > 1e-6 and dx * ux + dy * uy > math.cos(math.radians(spread)) * length


def step(sketch: Sketch, kind: str, id_: int, ux: float, uy: float) -> tuple[str, int] | None:
    """One arrow key: from an atom to the bond that leads that way, from a bond to that end."""
    if kind == "bond":
        bond = sketch.bonds[id_]
        a, b = sketch.atoms[bond.begin].pos, sketch.atoms[bond.end].pos
        along = (b[0] - a[0]) * ux + (b[1] - a[1]) * uy
        if abs(along) < 0.2 * math.dist(a, b):
            return None
        return "atom", bond.end if along > 0 else bond.begin
    here = sketch.atoms[id_].pos
    hidden = sketch.hidden_atoms()
    best, found = 0.2, None
    for bid, bond in sketch.bonds_of(id_):
        other = bond.end if bond.begin == id_ else bond.begin
        there = sketch.atoms[other].pos
        length = math.dist(here, there) or 1.0
        cosine = ((there[0] - here[0]) * ux + (there[1] - here[1]) * uy) / length
        if other not in hidden and cosine > best:
            best, found = cosine, ("bond", bid)
    return found


def neighbour(sketch: Sketch, kind: str, id_: int, ux: float, uy: float) -> tuple[str, int] | None:
    """Shift with an arrow key: from atom to atom, or from bond to bond."""
    first = step(sketch, kind, id_, ux, uy)
    if first is None:
        return None
    return step(sketch, *first, ux, uy)


def next_fragment(sketch: Sketch, atom: int, ux: float, uy: float) -> int | None:
    """The nearest atom of another molecule in that direction."""
    here = sketch.atoms[atom].pos
    own = sketch.fragment(atom) | sketch.hidden_atoms()
    ahead = [
        (math.dist(here, a.pos), aid)
        for aid, a in sketch.atoms.items()
        if aid not in own and _ahead(a.x - here[0], a.y - here[1], ux, uy, 60)
    ]
    return min(ahead)[1] if ahead else None


def starting_atom(sketch: Sketch, among: set[int] | None = None) -> int | None:
    """Where the hotspot appears: the rightmost atom that is not carbon, else the rightmost."""
    atoms = (set(sketch.atoms) if not among else set(among)) - sketch.hidden_atoms()
    if not atoms:
        return None
    hetero = {a for a in atoms if sketch.atoms[a].symbol != "C"}
    return max(hetero or atoms, key=lambda a: (sketch.atoms[a].x, a))
