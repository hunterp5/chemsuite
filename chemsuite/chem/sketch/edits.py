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

"""Every change to a sketch, as an undoable edit.

An edit is a list of steps; each step replaces one atom or bond value (``None`` meaning absent)
and remembers what was there, so undo replays the steps backwards with old and new swapped.

Build an edit with ``Change``, which applies each step as it is recorded so later steps see
the result, then hand it to ``History.commit``. The functions below the classes are the edits
the tools make, each following the Ketcher rule it cites.
"""

from __future__ import annotations

import math
from collections.abc import Callable, Iterable
from dataclasses import dataclass, field, replace

from chemsuite.chem.sketch import attachments, geometry
from chemsuite.chem.sketch.annotations import Annotation
from chemsuite.chem.sketch.model import (
    ELEMENT_FIELDS,
    Arrow,
    Atom,
    Bond,
    Group,
    Look,
    Order,
    Plus,
    SGroup,
    Sketch,
    Stereo,
    query_fields,
)

Point = tuple[float, float]
Item = Atom | Bond | Group | SGroup | Arrow | Plus | Annotation


@dataclass(frozen=True)
class Step:
    kind: str  # "atom", "bond", "group", "sgroup", "arrow", "plus" or "annotation"
    id: int
    old: Item | None
    new: Item | None

    def apply(self, sketch: Sketch, forward: bool = True) -> None:
        value = self.new if forward else self.old
        store = _store(sketch, self.kind)
        if value is None:
            store.pop(self.id, None)
        else:
            store[self.id] = value


@dataclass
class Edit:
    name: str
    steps: list[Step] = field(default_factory=list)
    whole: bool = False  # it swapped the drawing for another (open, clear)

    def undo(self, sketch: Sketch) -> None:
        for step in reversed(self.steps):
            step.apply(sketch, forward=False)

    def redo(self, sketch: Sketch) -> None:
        for step in self.steps:
            step.apply(sketch)


def _store(sketch: Sketch, kind: str) -> dict:
    return {
        "atom": sketch.atoms,
        "bond": sketch.bonds,
        "group": sketch.groups,
        "sgroup": sketch.sgroups,
        "arrow": sketch.arrows,
        "plus": sketch.pluses,
        "annotation": sketch.annotations,
    }[kind]


class Change:
    """Records an edit while applying it to the sketch."""

    def __init__(self, sketch: Sketch, name: str):
        self.sketch = sketch
        self.edit = Edit(name)

    def _step(self, kind: str, id_: int, new: Item | None) -> None:
        store = _store(self.sketch, kind)
        old = store.get(id_)
        if old == new:
            return
        step = Step(kind, id_, old, new)
        step.apply(self.sketch)
        self.edit.steps.append(step)

    def add_atom(self, atom: Atom) -> int:
        aid = self.sketch.new_id()
        self._step("atom", aid, atom)
        return aid

    def set_atom(self, aid: int, atom: Atom) -> None:
        self._step("atom", aid, atom)

    def add_arrow(self, arrow: Arrow) -> int:
        rid = self.sketch.new_id()
        self._step("arrow", rid, arrow)
        return rid

    def set_arrow(self, rid: int, arrow: Arrow | None) -> None:
        self._step("arrow", rid, arrow)

    def add_plus(self, plus: Plus) -> int:
        pid = self.sketch.new_id()
        self._step("plus", pid, plus)
        return pid

    def set_plus(self, pid: int, plus: Plus | None) -> None:
        self._step("plus", pid, plus)

    def add_annotation(self, note: Annotation) -> int:
        nid = self.sketch.new_id()
        self._step("annotation", nid, note)
        return nid

    def set_annotation(self, nid: int, note: Annotation | None) -> None:
        self._step("annotation", nid, note)

    def add_group(self, group: Group) -> int:
        gid = self.sketch.new_id()
        self._step("group", gid, group)
        return gid

    def set_group(self, gid: int, group: Group | None) -> None:
        self._step("group", gid, group)

    def add_sgroup(self, group: SGroup) -> int:
        gid = self.sketch.new_id()
        self._step("sgroup", gid, group)
        return gid

    def set_sgroup(self, gid: int, group: SGroup | None) -> None:
        self._step("sgroup", gid, group)

    def _leave_sgroups(self, aid: int, instead: int | None = None) -> None:
        """Take *aid* out of its S-groups (*instead* takes its place). A group left empty goes,
        and so does a multiple group, whose repeats must stay equal."""
        for gid, group in list(self.sketch.sgroups.items()):
            if aid not in group.atoms:
                continue
            put = {instead} if instead is not None else set()
            atoms = (group.atoms - {aid}) | put
            if not atoms or (group.kind == "MUL" and instead is None):
                self._step("sgroup", gid, None)
                continue
            repeat = (group.repeat - {aid}) | put if aid in group.repeat else group.repeat
            self._step("sgroup", gid, replace(group, atoms=atoms, repeat=repeat))

    def settle(self) -> None:
        """Keep what goes with the atoms true to what was drawn, before the change is kept or
        shown."""
        self._settle_sgroups()
        attachments.settle(self)

    def _settle_sgroups(self) -> None:
        """Keep S-groups true to what was drawn. New atoms attached only to a bracketed unit
        belong to it (its end bonds stay the ones its brackets cross). A multiple group whose
        atoms or bonds changed is no longer so many equal repeats, and goes."""
        if not self.sketch.sgroups:
            return
        steps = list(self.edit.steps)
        new = {s.id for s in steps if s.kind == "atom" and s.old is None} & set(self.sketch.atoms)
        changed = {s.id for s in steps if s.kind == "atom" and _other_atom(s.old, s.new)}
        for s in steps:
            if s.kind == "bond" and (s.old is None or s.new is None or s.old.order != s.new.order):
                bond = s.new or s.old
                changed |= {bond.begin, bond.end} if isinstance(bond, Bond) else set()
        for piece, beside in _pieces(self.sketch, new):
            for gid, group in list(self.sketch.sgroups.items()):
                if group.kind == "DAT" or not beside or not beside <= group.atoms:
                    continue
                self._step("sgroup", gid, replace(group, atoms=group.atoms | piece))
        for gid, group in list(self.sketch.sgroups.items()):
            before = next((s.old for s in steps if s.kind == "sgroup" and s.id == gid), group)
            inside = isinstance(before, SGroup) and len(changed & before.atoms) > 0
            if group.kind == "MUL" and inside:
                self._step("sgroup", gid, None)

    def remove_atom(self, aid: int) -> None:
        found = self.sketch.group_of(aid)
        if found is not None:  # an abbreviation that loses an atom is no longer that group
            self._step("group", found[0], None)
        self._leave_sgroups(aid)
        for bid, _ in list(self.sketch.bonds_of(aid)):
            self.remove_bond(bid)
        self._step("atom", aid, None)

    def add_bond(
        self, a: int, b: int, order: Order = Order.SINGLE, stereo: Stereo = Stereo.NONE
    ) -> int:
        """A bond from ``a`` to ``b``; an existing bond between them is changed instead."""
        existing = self.sketch.bond_between(a, b)
        if existing is not None:
            color = self.sketch.bonds[existing].color
            self._step("bond", existing, Bond(a, b, order, stereo, color=color))
            return existing
        bid = self.sketch.new_id()
        self._step("bond", bid, Bond(a, b, order, stereo))
        return bid

    def set_bond(self, bid: int, bond: Bond) -> None:
        self._step("bond", bid, bond)

    def remove_bond(self, bid: int) -> None:
        for gid, group in list(self.sketch.sgroups.items()):
            if bid in group.bonds:
                self._step("sgroup", gid, replace(group, bonds=group.bonds - {bid}))
        self._step("bond", bid, None)

    def move_atom(self, aid: int, x: float, y: float) -> None:
        self.set_atom(aid, self.sketch.atoms[aid].moved(x, y))

    def merge_atom(self, source: int, target: int) -> None:
        """Move ``source``'s bonds onto ``target`` and delete ``source`` (Ketcher ``atomMerge``).

        A bond that would join ``target`` to itself, or duplicate one it already has, is
        dropped; the target's own element and charge are kept.
        """
        for bid, bond in list(self.sketch.bonds_of(source)):
            other = bond.other(source)
            self.remove_bond(bid)
            if other == target or self.sketch.bond_between(other, target) is not None:
                continue
            ends = (target, other) if bond.begin == source else (other, target)
            self._step("bond", self.sketch.new_id(), replace(bond, begin=ends[0], end=ends[1]))
        self._leave_sgroups(source, instead=target)
        attachments.rename(self, source, target)
        found = self.sketch.group_of(source)
        if found is not None:
            self._step("group", found[0], None)
        self._step("atom", source, None)


def _other_atom(old: Item | None, new: Item | None) -> bool:
    """Whether an edit made an atom something else, rather than moving or labeling it."""
    if not isinstance(old, Atom) or not isinstance(new, Atom):
        return False
    return replace(new, x=old.x, y=old.y, mapping=old.mapping, enhanced=old.enhanced) != old


def _pieces(sketch: Sketch, atoms: set[int]) -> list[tuple[set[int], set[int]]]:
    """*atoms* split into connected pieces, each with the other atoms it is bonded to."""
    out, left = [], set(atoms)
    while left:
        piece, beside, todo = set(), set(), [left.pop()]
        while todo:
            aid = todo.pop()
            piece.add(aid)
            for n in sketch.neighbors(aid):
                if n in left:
                    left.discard(n)
                    todo.append(n)
                elif n not in atoms:
                    beside.add(n)
        out.append((piece, beside))
    return out


class History:
    """The sketch with its undo and redo stacks."""

    def __init__(self, sketch: Sketch | None = None):
        self.sketch = sketch if sketch is not None else Sketch()
        self._undo: list[Edit] = []
        self._redo: list[Edit] = []
        self.listeners: list[Callable[[], None]] = []

    def change(self, name: str) -> Change:
        return Change(self.sketch, name)

    def commit(self, change: Change) -> Edit | None:
        """Keep a finished change for undo. Changes that changed nothing are dropped."""
        if not change.edit.steps:
            return None
        change.settle()
        self._undo.append(change.edit)
        self._redo.clear()
        self._notify()
        return change.edit

    def discard(self, change: Change) -> None:
        """Roll back a change that was being previewed (for example, a canceled drag)."""
        change.edit.undo(self.sketch)

    def undo(self) -> bool:
        if not self._undo:
            return False
        edit = self._undo.pop()
        edit.undo(self.sketch)
        self._redo.append(edit)
        self._notify()
        return True

    def redo(self) -> bool:
        if not self._redo:
            return False
        edit = self._redo.pop()
        edit.redo(self.sketch)
        self._undo.append(edit)
        self._notify()
        return True

    @property
    def can_undo(self) -> bool:
        return bool(self._undo)

    @property
    def can_redo(self) -> bool:
        return bool(self._redo)

    @property
    def last_edit(self) -> Edit | None:
        """The edit Undo would undo next."""
        return self._undo[-1] if self._undo else None

    @property
    def replaced(self) -> bool:
        """Whether the drawing this began with was swapped for another (and not undone)."""
        return any(edit.whole for edit in self._undo)

    @property
    def undo_name(self) -> str:
        return self._undo[-1].name if self._undo else ""

    @property
    def redo_name(self) -> str:
        return self._redo[-1].name if self._redo else ""

    def replace(self, sketch: Sketch, name: str = "Replace drawing") -> None:
        """Swap in a whole new drawing (paste over, open), as one undoable edit."""
        change = self.change(name)
        for aid in list(self.sketch.atoms):
            change.remove_atom(aid)
        erase(change, objects=self.sketch.objects)
        insert(change, sketch)
        change.edit.whole = True
        self.commit(change)

    def _notify(self) -> None:
        for listener in list(self.listeners):
            listener()


# -- the edits the tools make ----------------------------------------------------------------


def bond_from_atom(
    change: Change, atom: int, order: Order = Order.SINGLE, stereo: Stereo = Stereo.NONE
) -> int:
    """A new bond from ``atom`` in the direction Ketcher's ``atomForNewBond`` picks.

    If the far end lands on an existing atom (within 0.1 bond lengths), the bond joins it.
    """
    end, existing = geometry.new_bond_target(change.sketch, atom, order)
    if existing is None:
        existing = change.add_atom(Atom(*end))
    return change.add_bond(atom, existing, order, stereo)


def bond_to_point(
    change: Change,
    atom: int,
    point: Point,
    order: Order = Order.SINGLE,
    stereo: Stereo = Stereo.NONE,
    snap_to: float = 0.0,
) -> int:
    """A bond from ``atom`` to the atom at ``point`` (within ``snap_to``), or to a new atom."""
    target = change.sketch.atom_at(*point, within=snap_to, exclude={atom}) if snap_to else None
    if target is None:
        target = change.add_atom(Atom(*point))
    return change.add_bond(atom, target, order, stereo)


def bond_on_canvas(
    change: Change, point: Point, order: Order = Order.SINGLE, stereo: Stereo = Stereo.NONE
) -> int:
    """A lone bond clicked onto empty canvas (Ketcher ``tool/bond.ts``)."""
    begin = change.add_atom(Atom(*point))
    end = change.add_atom(Atom(*geometry.along(point, geometry.first_bond_angle(order))))
    return change.add_bond(begin, end, order, stereo)


PLAIN_CYCLE = (Order.SINGLE, Order.DOUBLE, Order.TRIPLE)


def click_bond(change: Change, bid: int, order: Order, stereo: Stereo = Stereo.NONE) -> None:
    """Clicking a bond with a bond tool (Ketcher ``bondChangingAction``).

    - The plain single-bond tool on a plain bond steps single → double → triple → single.
    - A wedge or dative tool on a bond that is already that flips its direction.
    - Otherwise the bond becomes the tool's type.
    """
    bond = change.sketch.bonds[bid]
    directed = stereo is not Stereo.NONE or order is Order.DATIVE
    if directed and bond.order is order and bond.stereo is stereo:
        change.set_bond(bid, bond.flipped())
        return
    if order is Order.SINGLE and stereo is Stereo.NONE and bond.is_plain:
        order = PLAIN_CYCLE[(PLAIN_CYCLE.index(bond.order) + 1) % len(PLAIN_CYCLE)]
    change.set_bond(bid, replace(bond, order=order, stereo=stereo, look=Look.PLAIN))


def set_bond_order(change: Change, bid: int, order: Order) -> None:
    """A hover key over a bond: that order, without a wedge."""
    bond = change.sketch.bonds[bid]
    change.set_bond(bid, replace(bond, order=order, stereo=Stereo.NONE, look=Look.PLAIN))


#: Labels that are an element with an isotope.
ISOTOPE_LABELS = {"D": ("H", 2), "T": ("H", 3)}


def label_fields(label: str) -> dict:
    """Atom fields for a tool label: an element, D/T, an R-group (R1) or a query (A, [C,N])."""
    query = query_fields(label)
    if query is not None:
        return query
    symbol, isotope = ISOTOPE_LABELS.get(label, (label, 0))
    return {"symbol": symbol, "isotope": isotope, **ELEMENT_FIELDS}


def set_element(change: Change, aid: int, label: str) -> None:
    """Set an atom's element or query. Charge and radical stay; a different element clears
    the isotope."""
    atom = change.sketch.atoms[aid]
    fields = label_fields(label)
    if fields["symbol"] == atom.symbol and label not in ISOTOPE_LABELS and not atom.is_query:
        return
    new = replace(atom, **fields)
    if new != atom:
        change.set_atom(aid, new)


def atom_on_canvas(change: Change, point: Point, label: str = "C") -> int:
    return change.add_atom(Atom(*point, **label_fields(label)))


def add_charge(change: Change, aid: int, delta: int) -> None:
    atom = change.sketch.atoms[aid]
    change.set_atom(aid, replace(atom, charge=atom.charge + delta))


def chain(change: Change, start: int | Point, angle: float, bonds: int) -> list[int]:
    """A zig-zag carbon chain from an atom or a point (Ketcher ``fromChain``).

    Returns the chain's atoms, starting atom first.
    """
    first = start if isinstance(start, int) else change.add_atom(Atom(*start))
    origin = change.sketch.atoms[first].pos
    atoms = [first]
    for point in geometry.chain_points(origin, angle, bonds):
        nxt = change.add_atom(Atom(*point))
        change.add_bond(atoms[-1], nxt)
        atoms.append(nxt)
    return atoms


def erase(
    change: Change,
    atoms: Iterable[int] = (),
    bonds: Iterable[int] = (),
    objects: Iterable[int] = (),
) -> None:
    """Delete atoms (with their bonds), bonds, and *objects*: arrows, plus signs, annotations.

    Deleting a bond also deletes an end atom left with no bonds (Ketcher ``fromBondDeletion``);
    deleting an atom leaves its neighbors in place.
    """
    for oid in list(objects):
        if oid in change.sketch.arrows:
            change.set_arrow(oid, None)
        elif oid in change.sketch.pluses:
            change.set_plus(oid, None)
        elif oid in change.sketch.annotations:
            change.set_annotation(oid, None)
    for aid in list(atoms):
        if aid in change.sketch.atoms:
            change.remove_atom(aid)
    for bid in list(bonds):
        bond = change.sketch.bonds.get(bid)
        if bond is None:
            continue
        change.remove_bond(bid)
        for end in (bond.begin, bond.end):
            if end in change.sketch.atoms and change.sketch.degree(end) == 0:
                change.remove_atom(end)


def insert(change: Change, other: Sketch) -> list[int]:
    """Add everything in ``other`` (a paste). Returns the new atom ids."""
    mapping = {aid: change.add_atom(atom) for aid, atom in other.atoms.items()}
    bonds: dict[int, int] = {}
    for old, bond in other.bonds.items():
        bid = change.add_bond(mapping[bond.begin], mapping[bond.end], bond.order, bond.stereo)
        bonds[old] = bid
        change.set_bond(bid, replace(bond, begin=mapping[bond.begin], end=mapping[bond.end]))
    for arrow in other.arrows.values():
        change.add_arrow(arrow)
    for plus in other.pluses.values():
        change.add_plus(plus)
    attachments.copy_into(change, other.annotations, mapping)
    for group in other.groups.values():
        change.add_group(
            replace(
                group,
                atoms=frozenset(mapping[a] for a in group.atoms),
                attach=mapping[group.attach],
            )
        )
    placed = {
        gid: change.add_sgroup(group.renumbered(mapping, bonds))
        for gid, group in other.sgroups.items()
    }
    for new in placed.values():
        group = change.sketch.sgroups[new]
        change.set_sgroup(new, replace(group, parent=placed.get(group.parent, 0)))
    return list(mapping.values())


def subset(sketch: Sketch, atoms: Iterable[int], objects: Iterable[int] = ()) -> Sketch:
    """The atoms given, the bonds between them, and the arrows, plus signs and annotations
    among *objects*, as a new sketch (a copy)."""
    keep = set(atoms)
    chosen = set(objects)
    out = Sketch(next_id=sketch.next_id)
    out.atoms = {aid: a for aid, a in sketch.atoms.items() if aid in keep}
    out.bonds = {bid: b for bid, b in sketch.bonds.items() if b.begin in keep and b.end in keep}
    out.groups = {gid: g for gid, g in sketch.groups.items() if g.atoms <= keep}
    out.sgroups = {gid: g for gid, g in sketch.sgroups.items() if g.atoms <= keep}
    out.arrows = {rid: a for rid, a in sketch.arrows.items() if rid in chosen}
    out.pluses = {pid: p for pid, p in sketch.pluses.items() if pid in chosen}
    out.annotations = {nid: n for nid, n in sketch.annotations.items() if nid in chosen}
    attachments.loosen(out)
    return out


def set_mapping(change: Change, atoms: Iterable[int], number: int) -> None:
    """Give *atoms* the reaction map number *number* (0 clears it)."""
    for aid in atoms:
        atom = change.sketch.atoms.get(aid)
        if atom is not None:
            change.set_atom(aid, replace(atom, mapping=max(0, number)))


def next_mapping(sketch: Sketch) -> int:
    """The lowest map number not yet used."""
    used = {a.mapping for a in sketch.atoms.values()}
    n = 1
    while n in used:
        n += 1
    return n


def map_pair(change: Change, a: int, b: int) -> int:
    """Map atom *a* to atom *b*: both get *a*'s number (or *b*'s, or the next free one). Any
    other atom holding that number loses it, so each number pairs one atom with one atom."""
    atoms = change.sketch.atoms
    number = atoms[a].mapping or atoms[b].mapping or next_mapping(change.sketch)
    for aid, atom in list(atoms.items()):
        if atom.mapping == number and aid not in (a, b):
            change.set_atom(aid, replace(atom, mapping=0))
    set_mapping(change, (a, b), number)
    return number


def move(
    change: Change, atoms: Iterable[int], dx: float, dy: float, merge: bool = True
) -> dict[int, int]:
    """Move atoms; with ``merge``, a moved atom that lands on a still one joins it.

    Returns the merges made, moved atom -> atom it joined (Ketcher ``atomMerge``).
    """
    moving = set(atoms)
    for aid in moving:
        atom = change.sketch.atoms[aid]
        change.move_atom(aid, atom.x + dx, atom.y + dy)
    merged: dict[int, int] = {}
    if merge:
        for aid in sorted(moving):
            atom = change.sketch.atoms[aid]
            target = change.sketch.atom_at(
                atom.x, atom.y, within=geometry.MERGE_DISTANCE * 2, exclude=moving
            )
            if target is not None:
                change.merge_atom(aid, target)
                merged[aid] = target
    return merged


def move_objects(change: Change, objects: Iterable[int], dx: float, dy: float) -> None:
    """Move arrows, plus signs and annotations, after any atoms that move with them."""
    for oid in objects:
        if oid in change.sketch.arrows:
            change.set_arrow(oid, change.sketch.arrows[oid].moved(dx, dy))
        elif oid in change.sketch.pluses:
            change.set_plus(oid, change.sketch.pluses[oid].moved(dx, dy))
        elif oid in change.sketch.annotations:
            note = change.sketch.annotations[oid]
            change.set_annotation(oid, attachments.dragged(change.sketch, note, dx, dy))


def _map_objects(change: Change, objects: Iterable[int], place: Callable[[Point], Point]) -> None:
    for oid in objects:
        if oid in change.sketch.arrows:
            arrow = change.sketch.arrows[oid]
            (x0, y0), (x1, y1) = place(arrow.tail), place(arrow.head)
            change.set_arrow(oid, replace(arrow, x0=x0, y0=y0, x1=x1, y1=y1))
        elif oid in change.sketch.pluses:
            change.set_plus(oid, Plus(*place(change.sketch.pluses[oid].pos)))
        elif oid in change.sketch.annotations:
            change.set_annotation(oid, change.sketch.annotations[oid].mapped(place))


def rotate(
    change: Change, atoms: Iterable[int], center: Point, angle: float, objects: Iterable[int] = ()
) -> None:
    atoms, objects = set(atoms), {*objects}
    objects |= attachments.carried(change.sketch, atoms)
    c, s = math.cos(angle), math.sin(angle)

    def turn(p: Point) -> Point:
        x, y = p[0] - center[0], p[1] - center[1]
        return center[0] + x * c - y * s, center[1] + x * s + y * c

    for aid in atoms:
        atom = change.sketch.atoms[aid]
        change.move_atom(aid, *turn(atom.pos))
    _map_objects(change, objects, turn)


def flip(
    change: Change, atoms: Iterable[int], horizontal: bool, objects: Iterable[int] = ()
) -> None:
    """Mirror atoms and *objects* about the center of the atoms' box (Ketcher Alt+H, Alt+V), or
    of the objects' when there are no atoms."""
    ids, others = list(atoms), {*objects}
    if not ids and not others:
        return
    x0, y0, x1, y1 = subset(change.sketch, ids, () if ids else others).bounds()

    def mirror(p: Point) -> Point:
        return (x0 + x1 - p[0], p[1]) if horizontal else (p[0], y0 + y1 - p[1])

    others |= attachments.carried(change.sketch, ids)
    for aid in ids:
        change.move_atom(aid, *mirror(change.sketch.atoms[aid].pos))
    _map_objects(change, others, mirror)


def show_hydrogens(change: Change, atoms: Iterable[int], counts: dict[int, int]) -> int:
    """Draw each atom's implicit hydrogens (*counts*, from ``valence.check``) as H atoms, in
    the free directions new bonds would take. Returns how many were added."""
    added = 0
    for aid in sorted(atoms):
        atom = change.sketch.atoms.get(aid)
        if atom is None or atom.is_query:
            continue
        for _ in range(counts.get(aid, 0)):
            end, _existing = geometry.new_bond_target(change.sketch, aid, Order.SINGLE)
            h = change.add_atom(Atom(*end, symbol="H"))
            change.add_bond(aid, h, Order.SINGLE)
            added += 1
    return added


def drawn_hydrogens(sketch: Sketch, aid: int) -> tuple[list[int], list[int]]:
    """Plain H atoms drawn on *aid*: ``(removable, kept)``. A hydrogen on a wedge (it defines
    a stereocenter), with an isotope, charge or other bonds is kept."""
    removable, kept = [], []
    for _bid, bond in sketch.bonds_of(aid):
        other = bond.other(aid)
        h = sketch.atoms[other]
        if h.symbol != "H" or h.is_query:
            continue
        plain = (
            not h.isotope
            and not h.charge
            and not h.radical
            and sketch.degree(other) == 1
            and bond.order is Order.SINGLE
        )
        if not plain:
            continue
        (kept if bond.stereo is not Stereo.NONE else removable).append(other)
    return removable, kept


def hide_hydrogens(change: Change, atoms: Iterable[int]) -> tuple[int, int]:
    """Remove the plain drawn hydrogens on *atoms*; they become implicit again.

    Returns ``(removed, kept)``: hydrogens on wedges stay, as they define stereocenters.
    """
    removed: list[int] = []
    kept = 0
    for aid in sorted(atoms):
        if aid not in change.sketch.atoms:
            continue
        gone, stay = drawn_hydrogens(change.sketch, aid)
        removed.extend(gone)
        kept += len(stay)
    erase(change, atoms=removed)
    return len(removed), kept


def set_enhanced(change: Change, atoms: Iterable[int], value: str) -> int:
    """Put *atoms* in enhanced stereo group *value* ("abs", "and1", "or2" …, or "" for none).

    Returns how many atoms changed.
    """
    changed = 0
    for aid in sorted(atoms):
        atom = change.sketch.atoms.get(aid)
        if atom is not None and atom.enhanced != value:
            change.set_atom(aid, replace(atom, enhanced=value))
            changed += 1
    return changed


def set_bond_query(change: Change, bid: int, order: Order | None = None, topology=None) -> None:
    """Make a bond a query: a CTfile query order (any, single or double …) and/or a ring or
    chain restriction. Wedges go, since a query bond has no fixed order."""
    bond = change.sketch.bonds[bid]
    new = replace(bond, order=order or bond.order, stereo=Stereo.NONE, look=Look.PLAIN)
    if topology is not None:
        new = replace(new, topology=topology)
    change.set_bond(bid, new)


def set_attach(change: Change, atoms: Iterable[int], value: int) -> None:
    """Attachment points of R-group members (CTfile ``M  APO``: 0, 1, 2 or 3 for both)."""
    for aid in sorted(atoms):
        atom = change.sketch.atoms.get(aid)
        if atom is not None:
            change.set_atom(aid, replace(atom, attach=value))


# -- lining up ----------------------------------------------------------------------------------

Box = tuple[float, float, float, float]


def pieces(
    sketch: Sketch, atoms: Iterable[int], objects: Iterable[int] = ()
) -> list[tuple[set[int], set[int], Box]]:
    """What Align and Distribute move: each molecule with an atom among *atoms*, whole, and each
    object beside them, as (atoms, objects, box)."""
    out: list[tuple[set[int], set[int], Box]] = []
    left = set(atoms)
    while left:
        part = sketch.fragment(min(left))
        left -= part
        out.append((part, set(), subset(sketch, part).bounds()))
    out += [(set(), {oid}, subset(sketch, (), [oid]).bounds()) for oid in sorted(objects)]
    return out


#: Align: title -> (axis, which part of a box is lined up: 0 low, 0.5 middle, 1 high)
ALIGN = {
    "Left Edges": (0, 0.0), "Centers, Side to Side": (0, 0.5), "Right Edges": (0, 1.0),
    "Top Edges": (1, 1.0), "Middles, Up and Down": (1, 0.5), "Bottom Edges": (1, 0.0),
}  # fmt: skip


def align(
    change: Change, atoms: Iterable[int], objects: Iterable[int], axis: int, part: float
) -> None:
    """Line molecules and objects up: the edges with the outermost of them, middles
    with the middle of them all."""
    found = pieces(change.sketch, atoms, objects)
    if len(found) < 2:
        return
    low = min(box[axis] for *_, box in found)
    high = max(box[axis + 2] for *_, box in found)
    target = low + (high - low) * part
    for held, others, box in found:
        _shift(change, held, others, axis, target - box[axis] - (box[axis + 2] - box[axis]) * part)


def distribute(change: Change, atoms: Iterable[int], objects: Iterable[int], axis: int) -> None:
    """Make the gaps between them equal; the outermost two stay where they are."""
    found = sorted(pieces(change.sketch, atoms, objects), key=lambda f: f[2][axis] + f[2][axis + 2])
    if len(found) < 3:
        return
    sizes = [box[axis + 2] - box[axis] for *_, box in found]
    first, last = found[0][2], found[-1][2]
    gap = (last[axis + 2] - first[axis] - sum(sizes)) / (len(found) - 1)
    at = first[axis]
    for (held, others, box), size in zip(found, sizes, strict=True):
        _shift(change, held, others, axis, at - box[axis])
        at += size + gap


def _shift(change: Change, atoms: set[int], objects: set[int], axis: int, by: float) -> None:
    if abs(by) > 1e-9:
        dx, dy = (by, 0.0) if axis == 0 else (0.0, by)
        move(change, atoms, dx, dy, merge=False)
        move_objects(change, objects, dx, dy)
