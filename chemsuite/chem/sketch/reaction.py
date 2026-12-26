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

"""A drawing with a reaction arrow, as a reaction: components, RDKit, RXN and reaction SMILES.

**Which fragment is what** (docs/REACTIONS_PLAN.md §2) follows Ketcher's ``getComponents``
(``ketcher-core/src/domain/entities/struct.ts`` at 2b031cc2):

1. Fragments are grouped between the plus signs and the arrow. So fragments with no plus
   between them form one component, such as a salt.
2. A component is a reactant when its center is on the arrow's starting side, otherwise a
   product.

Ketcher measures along x and assumes a left-to-right arrow. Here positions are measured along
the arrow, from tail to head, which is the same thing for that arrow and also handles arrows
drawn the other way or vertically. A **retrosynthetic** arrow points from the target to its
precursors, so its head side holds the reactants.

**Extension: agents.** Ketcher saves anything drawn over the arrow as a product. Here a
fragment whose center lies along the arrow's span and off its line (above or below it) is an
**agent**, written between the ``>`` of reaction SMILES and as RXN agents.

RDKit is the oracle for files: components are read by ``convert.to_mol`` from the drawing,
added to an ``rdChemReactions.ChemicalReaction``, and written by RDKit's RXN and SMILES writers.
"""

from __future__ import annotations

import math
from collections.abc import Iterable
from dataclasses import dataclass, field, replace

from rdkit import Chem, rdBase
from rdkit.Chem import rdChemReactions

from chemsuite.chem.sketch import attachments, convert, edits
from chemsuite.chem.sketch.annotations import CENTER, Text
from chemsuite.chem.sketch.edits import Change
from chemsuite.chem.sketch.model import Arrow, ArrowKind, Atom, Group, Plus, Sketch
from chemsuite.chem.sketch.reaction_layout import Box, Point, arrange
from chemsuite.core.reactions import kekule_reaction as _kekule
from chemsuite.core.reactions import looks_like_reaction, needs_v3000
from chemsuite.core.reactions import read_reaction as reaction_from_text

#: How far off the arrow's line (in bond lengths) a fragment's center must be to be an agent.
AGENT_OFFSET = 0.5
NEAR_ARROW = 1.2  # text put this near the arrow becomes its conditions
CONDITIONS_GAP = 0.25
#: How far from the arrow text still belongs to it.
CONDITIONS_WITHIN = 6.0
#: How far from a component text still moves with it, such as its number written under it.
CAPTION_WITHIN = 2.5


class ReactionError(ValueError):
    """The drawing is not one reaction (no arrow, several arrows, or an empty side)."""


@dataclass
class Components:
    """Atom ids of each component, in drawing order along the arrow."""

    reactants: list[list[int]] = field(default_factory=list)
    agents: list[list[int]] = field(default_factory=list)
    products: list[list[int]] = field(default_factory=list)


# -- sorting the drawing into components --------------------------------------------------------
def fragments(sketch: Sketch) -> list[list[int]]:
    """The atoms of each molecule drawn."""
    seen: set[int] = set()
    out = []
    for aid in sorted(sketch.atoms):
        if aid not in seen:
            part = sketch.fragment(aid)
            seen |= part
            out.append(sorted(part))
    return out


def _center(sketch: Sketch, atoms: list[int]) -> tuple[float, float]:
    xs = [sketch.atoms[a].x for a in atoms]
    ys = [sketch.atoms[a].y for a in atoms]
    return ((min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2)


def the_arrow(sketch: Sketch) -> Arrow:
    if not sketch.arrows:
        raise ReactionError("The drawing has no reaction arrow.")
    if len(sketch.arrows) > 1:
        raise ReactionError("The drawing has more than one arrow; a reaction has one.")
    return next(iter(sketch.arrows.values()))


def components(sketch: Sketch) -> Components:
    """Reactant, agent and product components of a drawing with one arrow (see the module
    notes). Raises ReactionError without exactly one arrow."""
    arrow = the_arrow(sketch)
    cx, cy = arrow.center
    length = math.hypot(arrow.x1 - arrow.x0, arrow.y1 - arrow.y0)
    if length < 1e-6:
        raise ReactionError("The reaction arrow has no length.")
    ux, uy = (arrow.x1 - arrow.x0) / length, (arrow.y1 - arrow.y0) / length
    if arrow.kind is ArrowKind.RETROSYNTHETIC:  # target => precursors: read it backwards
        ux, uy = -ux, -uy

    def along(p: tuple[float, float]) -> float:
        return (p[0] - cx) * ux + (p[1] - cy) * uy

    def across(p: tuple[float, float]) -> float:
        return (p[1] - cy) * ux - (p[0] - cx) * uy

    out = Components()
    placed: list[tuple[float, list[int]]] = []
    for part in fragments(sketch):
        center = _center(sketch, part)
        if abs(along(center)) <= length / 2 and abs(across(center)) > AGENT_OFFSET:
            out.agents.append(part)
        else:
            placed.append((along(center), part))
    barriers = sorted([along(p.pos) for p in sketch.pluses.values()] + [0.0])
    grouped: dict[int, list[int]] = {}
    for t, part in placed:
        slot = sum(1 for b in barriers if t > b)  # Ketcher: while (c.x > barriers[j]) ++j
        grouped.setdefault(slot, []).extend(part)
    for slot in sorted(grouped):
        part = sorted(grouped[slot])
        side = out.reactants if along(_center(sketch, part)) < 0 else out.products
        side.append(part)
    out.agents.sort(key=lambda part: along(_center(sketch, part)))
    return out


def conditions(sketch: Sketch) -> tuple[list[int], list[int]]:
    """The text written along the arrow, over it and under it (as seen from its tail, left and
    right of it), nearest first. Raises ReactionError without exactly one arrow."""
    arrow = the_arrow(sketch)
    (x0, y0), (x1, y1), length = arrow.tail, arrow.head, math.dist(arrow.tail, arrow.head)
    if length < 1e-6:
        raise ReactionError("The reaction arrow has no length.")
    sides: tuple[list[tuple[float, int]], list[tuple[float, int]]] = ([], [])
    for nid, note in sketch.annotations.items():
        if not isinstance(note, Text):
            continue
        a, b, c, d = note.box()
        x, y = (a + c) / 2 - x0, (b + d) / 2 - y0
        along = (x * (x1 - x0) + y * (y1 - y0)) / length
        across = (y * (x1 - x0) - x * (y1 - y0)) / length
        if 0 <= along <= length and abs(across) <= CONDITIONS_WITHIN:
            sides[across < 0].append((abs(across), nid))
    over, under = ([nid for _far, nid in sorted(side)] for side in sides)
    return over, under


def seat(sketch: Sketch, note: Text, at: Point) -> Text:
    """*note* as conditions, when *at* is just over or under a level reaction arrow: centered on
    it, clear of the arrow and of what is there already. Anywhere else it stays as it is."""
    for arrow in sketch.arrows.values():
        left, right = sorted((arrow.x0, arrow.x1))
        off = at[1] - arrow.y0
        if abs(arrow.y1 - arrow.y0) > 0.1 or not left <= at[0] <= right or abs(off) > NEAR_ARROW:
            continue
        up = 1 if off >= 0 else -1
        middle = replace(note, x=arrow.center[0], y=arrow.y0, align=CENTER)
        x0, y0, x1, y1 = middle.box()
        taken = [_extent(sketch, part) for part in fragments(sketch)]
        taken += [n.box() for n in sketch.annotations.values() if isinstance(n, Text)]
        lift = CONDITIONS_GAP
        for a, b, c, d in sorted(taken, key=lambda box: abs(box[1] + box[3] - 2 * arrow.y0)):
            near, far = sorted((up * (b - arrow.y0), up * (d - arrow.y0)))
            if a < x1 and c > x0 and far > 0 and near < lift + (y1 - y0):
                lift = max(lift, far + CONDITIONS_GAP)
        return replace(middle, y=arrow.y0 + up * (lift + (y1 - y0) / 2))
    return note


# -- to RDKit, RXN and reaction SMILES --------------------------------------------------------
def _part(sketch: Sketch, atoms: list[int]) -> Sketch:
    return edits.subset(sketch, atoms)


def to_reaction(sketch: Sketch) -> rdChemReactions.ChemicalReaction:
    """The drawing as an RDKit reaction, each component read as the table reads a molecule
    (drawn coordinates and atom maps kept). Raises ReactionError or SketchError."""
    found = components(sketch)
    if not found.reactants and not found.products:
        raise ReactionError("The reaction has no reactants or products.")
    rxn = rdChemReactions.ChemicalReaction()
    for parts, add in (
        (found.reactants, rxn.AddReactantTemplate),
        (found.agents, rxn.AddAgentTemplate),
        (found.products, rxn.AddProductTemplate),
    ):
        for atoms in parts:
            add(convert.to_mol(_part(sketch, atoms)))
    return rxn


def to_smiles(sketch: Sketch) -> str:
    """Reaction SMILES (``reactants>agents>products``)."""
    return rdChemReactions.ReactionToSmiles(to_reaction(sketch))


def to_rxn_block(sketch: Sketch) -> str:
    """An RXN file (V2000; V3000 when a component needs it), agents in their own block.

    Bonds are Kekulé, as in ``convert.to_molblock``: aromatic bond type 4 drops the hydrogen
    of an aromatic [nH], and such a file cannot be read back.
    """
    rxn = _kekule(to_reaction(sketch))
    big = needs_v3000(rxn) or any(
        m.GetNumAtoms() > convert.MAX_V2000_ATOMS
        for m in (*rxn.GetReactants(), *rxn.GetAgents(), *rxn.GetProducts())
    )
    with rdBase.BlockLogs():
        return rdChemReactions.ReactionToRxnBlock(rxn, separateAgents=True, forceV3000=big)


# -- reading ----------------------------------------------------------------------------------
def _template_sketch(mol: Chem.Mol) -> Sketch:
    mol = Chem.Mol(mol)
    with rdBase.BlockLogs():
        try:
            Chem.SanitizeMol(mol)
        except (ValueError, RuntimeError):
            mol.UpdatePropertyCache(strict=False)
            Chem.FastFindRings(mol)
        else:
            # Reaction templates are read without stereo perception. Read the template again
            # as any molecule is read, so E/Z and centers are perceived the same way (RDKit's
            # legacy AssignStereochemistry drops some bridged-ring centers, e.g. quinuclidine).
            again = Chem.MolFromSmiles(Chem.MolToSmiles(mol))
            if again is not None and again.GetNumAtoms() == mol.GetNumAtoms():
                return convert.from_mol(again)
        # not a molecule RDKit can sanitize: perceive what stereo it can from the template
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
    return convert.from_mol(mol)


#: How far a heteroatom label (such as NH2 or OH) reaches past its atom, in bond lengths.
LABEL_REACH = 0.45
LETTER = 0.35  # about the width of one letter of an abbreviation


def _extent(sketch: Sketch, atoms: Iterable[int] | None = None) -> Box:
    """Bounds of *atoms* (all when None) widened by the labels of heteroatoms and abbreviations,
    so a plus sign or the arrow is not drawn against an NH2 at a component's edge."""
    reach = dict.fromkeys(sketch.atoms if atoms is None else atoms, 0.0)
    for aid in reach:
        if sketch.atoms[aid].symbol != "C":
            reach[aid] = LABEL_REACH
    for group in sketch.groups.values():
        if not group.expanded and group.attach in reach:
            reach[group.attach] = max(LABEL_REACH, LETTER * len(group.label))
    at = sketch.atoms
    return (
        min(at[a].x - r for a, r in reach.items()),
        min(at[a].y for a in reach),
        max(at[a].x + r for a, r in reach.items()),
        max(at[a].y for a in reach),
    )


def _agent_extent(sketch: Sketch, atoms: Iterable[int] | None = None) -> Box:
    """As :func:`_extent`, evened out so that the middle of the box is that of the atoms: an
    agent is centered on the arrow, and Clean finds a stack of them in the order it left it."""
    atoms = list(sketch.atoms if atoms is None else atoms)
    x0, y0, x1, y1 = _extent(sketch, atoms)
    middle = _center(sketch, atoms)[0]
    half = max(middle - x0, x1 - middle)
    return middle - half, y0, middle + half, y1


def _add(target: Sketch, part: Sketch, dx: float, dy: float) -> None:
    """Copy *part* into *target*, moved by (dx, dy), with new ids."""
    ids: dict[int, int] = {}
    for aid, atom in part.atoms.items():
        ids[aid] = target.new_id()
        target.atoms[ids[aid]] = atom.moved(atom.x + dx, atom.y + dy)
    bonds: dict[int, int] = {}
    for old, bond in part.bonds.items():
        bonds[old] = target.new_id()
        target.bonds[bonds[old]] = replace(bond, begin=ids[bond.begin], end=ids[bond.end])
    for group in part.groups.values():
        target.groups[target.new_id()] = Group(
            group.label, frozenset(ids[a] for a in group.atoms), ids[group.attach],
            group.expanded,
        )  # fmt: skip
    for sgroup in part.sgroups.values():
        target.sgroups[target.new_id()] = sgroup.renumbered(ids, bonds)


def from_reaction(rxn: rdChemReactions.ChemicalReaction) -> Sketch:
    """A drawing of *rxn*: reactants, plus signs, the arrow (agents above it), products, left to
    right on one line, each component in its own coordinates or a fresh 2D layout."""
    sides = [
        [_template_sketch(m) for m in parts]
        for parts in (rxn.GetReactants(), rxn.GetProducts(), rxn.GetAgents())
    ]
    left, right, above = sides
    line = arrange(
        [_extent(p) for p in left], [_extent(p) for p in right], [_agent_extent(p) for p in above]
    )
    out = Sketch()
    for parts, moves in zip(sides, (line.left, line.right, line.above), strict=True):
        for part, (dx, dy) in zip(parts, moves, strict=True):
            _add(out, part, dx, dy)
    for x, y in line.pluses:
        out.pluses[out.new_id()] = Plus(x, y)
    out.arrows[out.new_id()] = Arrow(-line.half, 0.0, line.half, 0.0)
    return out


def _captions(sketch: Sketch, sides: Iterable[list[list[int]]], notes: set[int]):
    """The text and shapes beside each component, under the component's first atom: they move
    with it."""
    boxes = [(part[0], _extent(sketch, part)) for parts in sides for part in parts]
    out: dict[int, list[int]] = {}
    attached = attachments.carried(sketch, sketch.atoms)
    for nid in sorted(notes - attached):
        a, b, c, d = sketch.annotations[nid].box()
        gaps = [
            (math.hypot(max(x0 - c, a - x1, 0.0), max(y0 - d, b - y1, 0.0)), first)
            for first, (x0, y0, x1, y1) in boxes
        ]
        if sum(gap == 0 for gap, _first in gaps) > 1:
            continue  # a frame round several
        if gaps and min(gaps)[0] <= CAPTION_WITHIN:
            out.setdefault(min(gaps)[1], []).append(nid)
    return out


# -- Clean ------------------------------------------------------------------------------------
STRAY_PLUS = "The reaction was not lined up: a plus sign has nothing on one side of it."


def line_up(change: Change) -> str:
    """Put a drawing with one arrow on one line, read from left to right, with its arrow's
    middle where it was. Parts are only moved. Agents stay on their side of the arrow, and a
    retrosynthetic target stays on the left. Returns "" or why nothing was moved."""
    sketch = change.sketch
    try:
        found = components(sketch)
    except ReactionError as err:
        return str(err)
    ((rid, arrow),) = sketch.arrows.items()
    cx, cy = arrow.center
    length = math.dist(arrow.tail, arrow.head)
    ux, uy = (arrow.x1 - arrow.x0) / length, (arrow.y1 - arrow.y0) / length

    def along(p: tuple[float, float]) -> float:
        return (p[0] - cx) * ux + (p[1] - cy) * uy

    def across(p: tuple[float, float]) -> float:
        return (p[1] - cy) * ux - (p[0] - cx) * uy

    left, right = found.reactants, found.products
    if arrow.kind is ArrowKind.RETROSYNTHETIC:  # read from its head
        left, right = right[::-1], left[::-1]
    pluses = sorted(sketch.pluses, key=lambda pid: along(sketch.pluses[pid].pos))
    before = sum(along(sketch.pluses[pid].pos) < 0 for pid in pluses)
    if (before, len(pluses) - before) != (max(len(left) - 1, 0), max(len(right) - 1, 0)):
        return STRAY_PLUS

    def place(part: list[int]) -> tuple[float, float]:  # beside each other, or stacked
        center = _center(sketch, part)
        return round(along(center), 2), abs(across(center))

    agents = sorted(found.agents, key=place)
    above = [part for part in agents if across(_center(sketch, part)) > 0]
    below = [part for part in agents if part not in above]
    sides = (left, right, above, below)
    over, under = conditions(sketch)
    notes = sketch.annotations
    captions = _captions(sketch, sides, {*notes} - {*over, *under})
    line = arrange(
        [_extent(sketch, part) for part in left],
        [_extent(sketch, part) for part in right],
        [_agent_extent(sketch, part) for part in above] + [notes[n].box() for n in over],
        [_agent_extent(sketch, part) for part in below] + [notes[n].box() for n in under],
    )
    for parts, moves in zip(sides, (line.left, line.right, line.above, line.below), strict=True):
        for part, (dx, dy) in zip(parts, moves, strict=False):  # the agents' end before the text
            for aid in part:
                atom = sketch.atoms[aid]
                change.move_atom(aid, atom.x + cx + dx, atom.y + cy + dy)
            for nid in captions.get(part[0], ()):
                change.set_annotation(nid, notes[nid].moved(cx + dx, cy + dy))
    written = [*zip(over, line.above[len(above) :], strict=True),
               *zip(under, line.below[len(below) :], strict=True)]  # fmt: skip
    for nid, (dx, dy) in written:
        change.set_annotation(nid, notes[nid].moved(cx + dx, cy + dy))
    for pid, (x, y) in zip(pluses, line.pluses, strict=True):
        change.set_plus(pid, Plus(cx + x, cy + y))
    change.set_arrow(rid, replace(arrow, x0=cx - line.half, y0=cy, x1=cx + line.half, y1=cy))
    return ""


def from_text(text: str) -> Sketch | None:
    """A drawing of a reaction given as RXN text or reaction SMILES/SMARTS; None if not one."""
    rxn = reaction_from_text(text)
    return None if rxn is None else from_reaction(rxn)


def mapped_atoms(sketch: Sketch) -> dict[int, list[int]]:
    """Map number -> the atoms carrying it."""
    out: dict[int, list[int]] = {}
    for aid, atom in sketch.atoms.items():
        if atom.mapping:
            out.setdefault(atom.mapping, []).append(aid)
    return out


__all__ = [
    "Atom",
    "Components",
    "ReactionError",
    "components",
    "fragments",
    "from_reaction",
    "from_text",
    "line_up",
    "looks_like_reaction",
    "mapped_atoms",
    "reaction_from_text",
    "the_arrow",
    "to_reaction",
    "to_rxn_block",
    "to_smiles",
]
