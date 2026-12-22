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

"""Polymer brackets and attached data: the CTfile S-groups that are not abbreviations.

They are carried whole, so a structure that has them comes back from the sketcher as it went
in (types and fields: BIOVIA CTfile Formats 2020, "Sgroup"). Brackets are worked out from the
drawing each time, so they follow the atoms when these move.
"""

from __future__ import annotations

import math
from dataclasses import replace

from rdkit import Chem
from rdkit.Geometry import Point3D

from chemsuite.chem.sketch.model import SGroup, Sketch

Point = tuple[float, float]
Stroke = tuple[Point, Point]

DATA = "DAT"
#: Properties kept as they are. RDKit's names; all hold text.
PROPS = (
    "SUBTYPE", "MULT", "CONNECT", "LABEL", "BRKTYP", "FIELDNAME", "FIELDTYPE", "FIELDINFO",
    "FIELDDISP", "QUERYTYPE", "QUERYOP",
)  # fmt: skip
#: What a bracket is marked with when it has no label of its own (CTfile, "Sgroup types").
MARKS = {
    "SRU": "n", "MON": "mon", "MER": "mer", "COP": "co", "CRO": "xl", "MOD": "mod",
    "GRA": "grf", "COM": "c", "MIX": "mix", "FOR": "f", "ANY": "any",
}  # fmt: skip
SUBTYPES = {"ALT": "alt", "RAN": "ran", "BLO": "blk"}

BRACKET_HALF = 0.42  # half the height of a bracket across a bond, in bond lengths
BRACKET_LIP = 0.13
BOX_MARGIN = 0.5  # from the outermost atoms to brackets that cross no bonds
DATA_SHOWN = 40  # characters


def crossing(sketch: Sketch, group: SGroup) -> list[int]:
    """The bonds with one end in *group*, which its brackets cross."""
    return sorted(
        bid for bid, b in sketch.bonds.items() if (b.begin in group.atoms) != (b.end in group.atoms)
    )


def read(mol: Chem.Mol, sketch: Sketch, atoms: list[int], bonds: list[int]) -> None:
    """Give *sketch* the S-groups of *mol*; *atoms* and *bonds* are its ids by RDKit index."""
    placed: dict[int, int] = {}  # RDKit's S-group "index" -> sketch id
    parents: dict[int, int] = {}
    for group in Chem.GetMolSubstanceGroups(mol):
        kind = group.GetProp("TYPE")
        members = frozenset(atoms[i] for i in group.GetAtoms())
        if kind == "SUP" or not members:
            continue
        gid = sketch.new_id()
        if group.HasProp("index"):
            placed[group.GetUnsignedProp("index")] = gid
        if group.HasProp("PARENT"):
            parents[gid] = group.GetUnsignedProp("PARENT")
        data = ""
        if kind == DATA and group.HasProp("DATAFIELDS"):
            data = next(iter(group.GetStringVectProp("DATAFIELDS")), "")
        sketch.sgroups[gid] = SGroup(
            kind,
            members,
            frozenset(bonds[i] for i in group.GetBonds()) if kind == DATA else frozenset(),
            frozenset(atoms[i] for i in group.GetParentAtoms()),
            tuple((name, group.GetProp(name)) for name in PROPS if group.HasProp(name)),
            data,
        )
    for gid, index in parents.items():
        if index in placed:
            sketch.sgroups[gid] = replace(sketch.sgroups[gid], parent=placed[index])


def write(sketch: Sketch, mol: Chem.Mol, order: list[int], scale: float) -> None:
    """Add the S-groups to *mol*, whose atoms are in *order* and bonds in id order."""
    atom_index = {aid: i for i, aid in enumerate(order)}
    bond_index = {bid: i for i, bid in enumerate(sorted(sketch.bonds))}
    first = len(Chem.GetMolSubstanceGroups(mol)) + 1  # after the abbreviations
    number = {gid: first + k for k, gid in enumerate(sorted(sketch.sgroups))}
    for gid in sorted(sketch.sgroups):
        group = sketch.sgroups[gid]
        if group.kind == DATA:
            made = Chem.CreateMolDataSubstanceGroup(mol, group.prop("FIELDNAME"), group.data)
            crossed = sorted(group.bonds)
        else:
            made = Chem.CreateMolSubstanceGroup(mol, group.kind)
            crossed = crossing(sketch, group)
        for name, value in group.props:
            made.SetProp(name, value)
        made.SetAtoms(sorted(atom_index[a] for a in group.atoms))
        made.SetBonds([bond_index[b] for b in crossed])
        if group.repeat:
            made.SetParentAtoms(sorted(atom_index[a] for a in group.repeat))
        made.SetUnsignedProp("index", number[gid])
        if group.parent in number:
            made.SetUnsignedProp("PARENT", number[group.parent])
        if group.kind != DATA:
            for a, b, _lip in brackets(sketch, group):
                made.AddBracket([Point3D(x * scale, y * scale, 0.0) for x, y in (a, b, (0, 0))])


def brackets(sketch: Sketch, group: SGroup) -> list[tuple[Point, Point, Point]]:
    """Each bracket as its two ends (the lower one last) and the direction its lips point.

    Two crossed bonds have a bracket each, across the middle of the bond. Otherwise a pair
    stands at the left and right of the atoms.
    """
    out = []
    crossed = crossing(sketch, group)
    if len(crossed) == 2:
        for bid in crossed:
            bond = sketch.bonds[bid]
            inner, outer = bond.begin, bond.end
            if inner not in group.atoms:
                inner, outer = outer, inner
            a, b = sketch.atoms[inner].pos, sketch.atoms[outer].pos
            length = math.dist(a, b) or 1.0
            ux, uy = (a[0] - b[0]) / length, (a[1] - b[1]) / length  # into the group
            x, y = (a[0] + b[0]) / 2, (a[1] + b[1]) / 2
            ends = [
                (x - uy * BRACKET_HALF, y + ux * BRACKET_HALF),
                (x + uy * BRACKET_HALF, y - ux * BRACKET_HALF),
            ]
            ends.sort(key=lambda p: -p[1])
            out.append((ends[0], ends[1], (ux, uy)))
        return out
    points = [sketch.atoms[a].pos for a in group.atoms]
    left, right = min(p[0] for p in points) - BOX_MARGIN, max(p[0] for p in points) + BOX_MARGIN
    low, high = min(p[1] for p in points) - BOX_MARGIN, max(p[1] for p in points) + BOX_MARGIN
    return [((left, high), (left, low), (1.0, 0.0)), ((right, high), (right, low), (-1.0, 0.0))]


def mark(group: SGroup) -> str:
    """The text at a bracket's foot: n, the repeat count, co …"""
    if group.kind == "MUL":
        return group.prop("MULT")
    text = group.prop("LABEL") or SUBTYPES.get(group.prop("SUBTYPE")) or MARKS.get(group.kind, "")
    connect = group.prop("CONNECT").strip().upper()
    return f"{text} {connect.lower()}" if connect in ("HH", "EU") else text


def title(group: SGroup) -> str:
    """The group in a menu: Data “purity” or Brackets “n”."""
    if group.kind == DATA:
        return f"Data “{group.prop('FIELDNAME').strip() or group.data}”"
    text = mark(group)
    return f"Brackets “{text}”" if text else "Brackets"


def drawn(sketch: Sketch, group: SGroup) -> tuple[list[Stroke], list[tuple[Point, str]]]:
    """What to draw for *group*: strokes, and small text with its position."""
    if group.atoms & sketch.hidden_atoms() == group.atoms:
        return [], []
    if group.kind == DATA:
        points = [sketch.atoms[a].pos for a in group.atoms]
        at = (sum(p[0] for p in points) / len(points), max(p[1] for p in points) + 0.55)
        name = group.prop("FIELDNAME").strip()
        text = f"{name}: {group.data}" if name and group.data else name or group.data
        return [], [(at, text if len(text) <= DATA_SHOWN else text[:DATA_SHOWN] + "…")]
    strokes: list[Stroke] = []
    found = brackets(sketch, group)
    for a, b, (lx, ly) in found:
        strokes.append((a, b))
        for x, y in (a, b):
            strokes.append(((x, y), (x + lx * BRACKET_LIP, y + ly * BRACKET_LIP)))
    text = mark(group)
    if not text:
        return strokes, []
    _top, foot, lip = max(found, key=lambda f: f[1][0])  # the bracket furthest right
    # below the foot: beside it, the label of the atom outside would cover the text
    return strokes, [((foot[0] - lip[0] * 0.15, foot[1] - 0.3), text)]
