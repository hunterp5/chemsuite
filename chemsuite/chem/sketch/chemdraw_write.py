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

"""Drawings written for ChemDraw (see ``chemdraw.py``), and the names both directions share."""

from __future__ import annotations

import math
from dataclasses import dataclass
from xml.etree import ElementTree as ET

from rdkit import Chem

from chemsuite.chem.sketch import cdx, render, valence
from chemsuite.chem.sketch.annotations import BOLD, CENTER, ITALIC, SUB, SUPER, Text
from chemsuite.chem.sketch.model import (
    ATOM_LIST,
    Arrow,
    ArrowKind,
    Atom,
    Group,
    Look,
    Order,
    Plus,
    Sketch,
    Stereo,
    parse_enhanced,
)

ChemDrawError = cdx.CdxError

#: ACS Document 1996, ChemDraw's usual style: sizes in points, font 3 is Arial.
BOND = 14.4
STYLE = {
    "BondSpacing": "18", "BondLength": "14.4", "BoldWidth": "2", "LineWidth": "0.6",
    "MarginWidth": "1.6", "HashSpacing": "2.5", "ChainAngle": "120", "LabelFont": "3",
    "LabelSize": "10", "LabelFace": "96", "CaptionFont": "3", "CaptionSize": "10",
    "CaptionFace": "0",
}  # fmt: skip
MARGIN = 54.0  # points from the page's corner to the drawing
ASCENT = 0.93  # from the top of a line of text to its baseline, in text sizes
#: ChemDraw's text faces for those of a run
FACE_BITS = {BOLD: 1, ITALIC: 2, SUB: 32, SUPER: 64}
_FORMULA = "96"  # a ChemDraw text face: digits in an atom label go below the line
_DOCTYPE = (
    '<?xml version="1.0" encoding="UTF-8" ?>\n<!DOCTYPE CDXML SYSTEM '
    '"http://www.cambridgesoft.com/xml/cdxml.dtd" >\n'
)

_ORDERS = {
    "1": Order.SINGLE, "2": Order.DOUBLE, "3": Order.TRIPLE, "1.5": Order.AROMATIC,
    "1 2": Order.SINGLE_OR_DOUBLE, "1 1.5": Order.SINGLE_OR_AROMATIC,
    "1.5 2": Order.DOUBLE_OR_AROMATIC, "2 1.5": Order.DOUBLE_OR_AROMATIC, "any": Order.ANY,
    "dative": Order.DATIVE,
}  # fmt: skip
_ORDER_NAMES = {o: name for name, o in _ORDERS.items() if name != "2 1.5"}
_WEDGE_NAMES = {
    Stereo.WEDGE: "WedgeBegin", Stereo.HASH: "WedgedHashBegin", Stereo.EITHER: "Wavy",
}  # fmt: skip
LOOK_NAMES = {Look.BOLD: "Bold", Look.DASHED: "Dash", Look.HASHED: "Hash"}
_USAGES = {
    "SRU": "SRU", "MON": "Monomer", "MER": "Mer", "COP": "Copolymer", "CRO": "Crosslink",
    "GRA": "Graft", "MOD": "Modification", "COM": "Component", "MIX": "MixtureUnordered",
    "FOR": "MixtureOrdered", "MUL": "MultipleGroup", "GEN": "Generic", "ANY": "Anypolymer",
}  # fmt: skip
_COPOLYMERS = {"ALT": "CopolymerAlternating", "RAN": "CopolymerRandom", "BLO": "CopolymerBlock"}
_PATTERNS = {"HT": "HeadToTail", "HH": "HeadToHead", "EU": "EitherUnknown"}


def _numbers(text: str | None) -> list[float]:
    try:
        values = [float(v) for v in (text or "").split()]
    except ValueError as err:
        raise ChemDrawError("This ChemDraw file has a position that is not a number.") from err
    if not all(math.isfinite(v) for v in values):
        raise ChemDrawError("This ChemDraw file has a position that is not a number.")
    return values


# -- writing ----------------------------------------------------------------------------------


@dataclass
class Written:
    """A drawing as a CDXML tree, and what that form cannot hold."""

    root: ET.Element
    lost: list[str]

    def cdxml(self) -> str:
        return _DOCTYPE + ET.tostring(self.root, encoding="unicode") + "\n"

    def cdx(self) -> bytes:
        return cdx.encode(self.root)


def write(sketch: Sketch) -> Written:
    """*sketch* for ChemDraw, in the ACS Document 1996 style."""
    return _Writer(sketch).write()


def _number(value: float) -> str:
    text = f"{value:.2f}".rstrip("0").rstrip(".")
    return "0" if text in ("-0", "") else text


class _Writer:
    def __init__(self, sketch: Sketch):
        self.sketch = sketch
        x0, _y0, _x1, y1 = sketch.bounds()
        self.dx, self.dy = MARGIN - x0 * BOND, MARGIN + y1 * BOND
        self.next = max([sketch.next_id, 1]) + 1  # drawing ids are kept; new objects follow
        self.report = valence.check(sketch)
        self.fragment_of: dict[int, str] = {}
        self.table = Chem.GetPeriodicTable()
        painted = (*sketch.atoms.values(), *sketch.bonds.values(), *sketch.annotations.values())
        used = [item.color for item in painted]
        colors = ["#ffffff", "#000000", *(c for c in dict.fromkeys(used) if c)]
        #: "#rrggbb" -> its number: the table starts at 2, after the usual color and the paper
        self.colors = {color: str(i + 2) for i, color in reversed(list(enumerate(colors)))}

    def new(self) -> str:
        self.next += 1
        return str(self.next)

    def at(self, x: float, y: float) -> str:
        return f"{_number(x * BOND + self.dx)} {_number(self.dy - y * BOND)}"

    def write(self) -> Written:
        root = ET.Element("CDXML", STYLE)
        table = ET.SubElement(root, "colortable")
        for color in sorted(self.colors, key=lambda c: int(self.colors[c])):
            parts = {
                c: f"{int(color[k : k + 2], 16) / 255:.4g}"
                for c, k in zip("rgb", (1, 3, 5), strict=True)
            }
            ET.SubElement(table, "color", parts)
        fonts = ET.SubElement(root, "fonttable")
        ET.SubElement(fonts, "font", id="3", charset="iso-8859-1", name="Arial")
        page = ET.SubElement(root, "page", id=self.new())
        groups = {a: g for g in self.sketch.groups.values() if not g.expanded for a in g.atoms}
        done: set[int] = set()
        for aid in sorted(self.sketch.atoms):
            if aid in done:
                continue
            members = self.sketch.fragment(aid)
            done |= members
            element = ET.SubElement(page, "fragment", id=self.new())
            self._fragment(element, members, groups)
            self.fragment_of.update(dict.fromkeys(members, element.get("id", "")))
        pluses = [self._plus(page, p) for p in self.sketch.pluses.values()]
        arrows = [self._arrow(page, a) for a in self.sketch.arrows.values()]
        for nid, note in self.sketch.annotations.items():
            self._caption(page, nid, note)
        lost = self._brackets(page)
        if len(arrows) == 1:
            self._scheme(page, arrows, pluses)
        return Written(root, lost)

    def _fragment(self, element: ET.Element, members: set[int], groups: dict[int, Group]) -> None:
        for aid in sorted(members):
            group = groups.get(aid)
            if group is None:
                self._node(element, aid)
            elif group.attach == aid:
                self._label(element, group)
        for bid, bond in sorted(self.sketch.bonds.items()):
            if bond.begin not in members:
                continue
            group = groups.get(bond.begin)
            if group is None or groups.get(bond.end) is not group:  # else inside one label
                self._bond(element, bid, str(bond.begin), str(bond.end))

    def _node(self, parent: ET.Element, aid: int, node_id: str = "") -> ET.Element:
        atom = self.sketch.atoms[aid]
        node = ET.SubElement(parent, "n", id=node_id or str(aid), p=self.at(*atom.pos))
        if atom.color:
            node.set("color", self.colors[atom.color])
        text = ""
        if atom.symbol == ATOM_LIST:
            numbers = [str(self.table.GetAtomicNumber(e)) for e in atom.atom_list]
            node.set("NodeType", "ElementList")
            node.set("ElementList", ("NOT " if atom.list_not else "") + " ".join(numbers))
            text = ("NOT " if atom.list_not else "") + "[" + ",".join(atom.atom_list) + "]"
        elif atom.is_query:
            node.set("NodeType", "GenericNickname")
            node.set("GenericNickname", atom.label)
            text = atom.label
        else:
            if atom.symbol != "C":
                node.set("Element", str(self.table.GetAtomicNumber(atom.symbol)))
            if atom.isotope:
                node.set("Isotope", str(atom.isotope))
            if atom.radical:
                node.set("Radical", {1: "Doublet"}.get(atom.radical, "Triplet"))
            if render.shows_label(self.sketch, aid):
                hydrogens = self.report.hydrogens.get(aid, 0)
                node.set("NumHydrogens", str(hydrogens))
                runs, _center = render.label_runs(self.sketch, aid, hydrogens)
                # charge, isotope and radical are properties: ChemDraw writes them itself
                text = "".join(run for run, kind in runs if kind != "sup")
        if atom.charge:
            node.set("Charge", str(atom.charge))
        enhanced = parse_enhanced(atom.enhanced)
        if enhanced is not None:
            kind, number = enhanced
            node.set("EnhancedStereoType", {"abs": "Absolute", "and": "And", "or": "Or"}[kind])
            if number:
                node.set("EnhancedStereoGroupNum", str(number))
        if text:
            right = text.startswith("H") and text != atom.symbol
            self._words(node, atom, text, right=right)
        for number in (1, 2):
            if atom.attach & number:
                self._point(parent, node, atom, number)
        return node

    def _words(self, parent: ET.Element, atom: Atom, text: str, *, right: bool = False) -> None:
        """An atom's label. ChemDraw places it by its baseline, at the near edge of the letter
        that sits on the atom (about 3.6 by 3.9 points off for Arial 10)."""
        x, y = (float(v) for v in self.at(*atom.pos).split())
        at = f"{_number(x + 3.6 if right else x - 3.6)} {_number(y + 3.9)}"
        side = "Right" if right else "Left"
        label = ET.SubElement(parent, "t", id=self.new(), p=at, LabelJustification=side)
        color = self.colors.get(atom.color, "0")
        ET.SubElement(label, "s", font="3", size="10", color=color, face=_FORMULA).text = text

    def _point(self, fragment: ET.Element, node: ET.Element, atom: Atom, number: int) -> None:
        """Attachment point *number* beside *atom*."""
        point = self.new()
        x, y = (float(v) for v in self.at(*atom.pos).split())
        ET.SubElement(fragment, "n", id=point, p=f"{_number(x - BOND)} {_number(y)}",
                      NodeType="ExternalConnectionPoint",
                      ExternalConnectionNum=str(number))  # fmt: skip
        ET.SubElement(fragment, "b", id=self.new(), B=node.get("id", ""), E=point)

    def _label(self, parent: ET.Element, group: Group) -> None:
        """A contracted abbreviation: one node, labeled, with its structure inside."""
        anchor = self.sketch.atoms[group.attach]
        node = ET.SubElement(parent, "n", id=str(group.attach), p=self.at(*anchor.pos),
                             NodeType="Fragment")  # fmt: skip
        if anchor.color:
            node.set("color", self.colors[anchor.color])
        inner = ET.SubElement(node, "fragment", id=self.new())
        inside = {group.attach: self.new()}  # the node outside has the anchor's id
        for aid in sorted(group.atoms):
            self._node(inner, aid, inside.setdefault(aid, str(aid)))
        for bid, bond in sorted(self.sketch.bonds.items()):
            if bond.begin in group.atoms and bond.end in group.atoms:
                self._bond(inner, bid, inside[bond.begin], inside[bond.end])
        outside = [n for n in self.sketch.neighbors(group.attach) if n not in group.atoms]
        if outside:
            point = self.new()
            ET.SubElement(inner, "n", id=point, p=self.at(*self.sketch.atoms[outside[0]].pos),
                          NodeType="ExternalConnectionPoint")  # fmt: skip
            ET.SubElement(inner, "b", id=self.new(), B=point, E=inside[group.attach])
        runs, center = render.group_runs(self.sketch, group)
        text = "".join(run for run, _kind in runs)
        self._words(node, anchor, text, right=center > 0)

    def _bond(self, parent: ET.Element, bid: int, begin: str, end: str) -> None:
        bond = self.sketch.bonds[bid]
        element = ET.SubElement(parent, "b", id=str(bid), B=begin, E=end)
        if bond.order is not Order.SINGLE:
            element.set("Order", _ORDER_NAMES[bond.order])
        either = bond.order is Order.DOUBLE and bond.stereo is Stereo.EITHER
        if either or (bond.order is Order.SINGLE and bond.stereo is not Stereo.NONE):
            element.set("Display", _WEDGE_NAMES[bond.stereo])
        elif bond.look is not Look.PLAIN:
            element.set("Display", LOOK_NAMES[bond.look])
        if bond.color:
            element.set("color", self.colors[bond.color])
        if bond.topology:
            element.set("Topology", {1: "Ring", 2: "Chain"}[bond.topology])

    def _plus(self, page: ET.Element, plus: Plus) -> str:
        x, y = (float(v) for v in self.at(*plus.pos).split())
        box = " ".join(map(_number, (x - 3.5, y - 3.5, x + 3.5, y + 3.5)))
        return ET.SubElement(page, "graphic", id=self.new(), BoundingBox=box,
                             GraphicType="Symbol", SymbolType="Plus").get("id", "")  # fmt: skip

    def _caption(self, page: ET.Element, nid: int, note: Text) -> None:
        """Text, placed by the baseline of its first line (CDX reference, 2D Position)."""
        x0, y0, x1, y1 = note.box()
        (left, top), (right, foot) = _numbers(self.at(x0, y1)), _numbers(self.at(x1, y0))
        centered = note.align == CENTER
        at = ((left + right) / 2 if centered else left, top + ASCENT * note.size)
        caption = ET.SubElement(
            page, "t", id=str(nid), p=" ".join(map(_number, at)),
            BoundingBox=" ".join(map(_number, (left, top, right, foot))),
            CaptionJustification="Center" if centered else "Left",
        )  # fmt: skip
        for text, faces in note.runs:
            face = sum(bit for letter, bit in FACE_BITS.items() if letter in faces)
            ET.SubElement(caption, "s", font="3", size=_number(note.size), face=str(face),
                          color=self.colors.get(note.color, "0")).text = text  # fmt: skip

    def _arrow(self, page: ET.Element, arrow: Arrow) -> str:
        heads = {
            ArrowKind.PLAIN: {"ArrowheadHead": "Full", "ArrowheadType": "Solid"},
            ArrowKind.FAILED: {"ArrowheadHead": "Full", "ArrowheadType": "Solid",
                               "NoGo": "Cross"},
            ArrowKind.EQUILIBRIUM: {"ArrowheadHead": "HalfLeft", "ArrowheadTail": "HalfLeft",
                                    "ArrowheadType": "Solid", "ArrowShaftSpacing": "300"},
            ArrowKind.RETROSYNTHETIC: {"ArrowheadHead": "Full", "ArrowheadType": "Angle",
                                       "ArrowShaftSpacing": "500"},
        }[arrow.kind]  # fmt: skip
        head, tail = self.at(*arrow.head), self.at(*arrow.tail)
        (hx, hy), (tx, ty) = _numbers(head), _numbers(tail)
        box = " ".join(map(_number, (min(hx, tx), min(hy, ty) - 3, max(hx, tx), max(hy, ty) + 3)))
        return ET.SubElement(
            page, "arrow", id=self.new(), BoundingBox=box, FillType="None", HeadSize="1000",
            ArrowheadCenterSize="875", ArrowheadWidth="250", Head3D=f"{head} 0",
            Tail3D=f"{tail} 0", **heads,
        ).get("id", "")  # fmt: skip

    def _brackets(self, page: ET.Element) -> list[str]:
        from chemsuite.chem.sketch import sgroups

        lost: dict[str, None] = {}
        for group in self.sketch.sgroups.values():
            if group.kind == sgroups.DATA:
                lost["attached data"] = None
                continue
            usage = _COPOLYMERS.get(group.prop("SUBTYPE")) or _USAGES.get(group.kind)
            if usage is None or group.kind == "MUL":  # ChemDraw keeps one repeat and a count
                lost["repeat counts on brackets"] = None
                continue
            held = " ".join(str(a) for a in sorted(group.atoms))
            element = ET.SubElement(page, "bracketedgroup", id=self.new(),
                                    BracketedObjectIDs=held, BracketUsage=usage)  # fmt: skip
            if group.kind == "SRU":
                element.set("SRULabel", group.prop("LABEL") or "n")
            connect = _PATTERNS.get(group.prop("CONNECT").strip().upper())
            if connect:
                element.set("PolymerRepeatPattern", connect)
            crossed = sgroups.crossing(self.sketch, group)
            for k, (top, foot, _lip) in enumerate(sgroups.brackets(self.sketch, group)):
                (x0, y0), (x1, y1) = _numbers(self.at(*top)), _numbers(self.at(*foot))
                left = k == 0
                box = (x0, y0, x1, y1) if left else (x1, y1, x0, y0)
                graphic = ET.SubElement(page, "graphic", id=self.new(),
                                        BoundingBox=" ".join(map(_number, box)),
                                        GraphicType="Bracket", BracketType="Square",
                                        BracketUsage=usage)  # fmt: skip
                holder = ET.SubElement(element, "bracketattachment", id=self.new(),
                                       GraphicID=graphic.get("id", ""))  # fmt: skip
                if len(crossed) == 2:
                    bond = self.sketch.bonds[crossed[k]]
                    inner = bond.begin if bond.begin in group.atoms else bond.end
                    ET.SubElement(holder, "crossingbond", id=self.new(), BondID=str(crossed[k]),
                                  InnerAtomID=str(inner))  # fmt: skip
        return list(lost)

    def _scheme(self, page: ET.Element, arrows: list[str], pluses: list[str]) -> None:
        """The reaction step: which fragments are reactants, products and agents."""
        from chemsuite.chem.sketch import reaction

        try:
            parts = reaction.components(self.sketch)
        except reaction.ReactionError:
            return

        def ids(components) -> str:
            return " ".join(dict.fromkeys(self.fragment_of[a] for c in components for a in c))

        written, under = reaction.conditions(self.sketch)
        over = [ids(parts.agents), *map(str, written)]
        scheme = ET.SubElement(page, "scheme", id=self.new())
        step = ET.SubElement(scheme, "step", id=self.new())
        for name, value in (("Reactants", ids(parts.reactants)), ("Products", ids(parts.products)),
                            ("Plusses", " ".join(pluses)), ("Arrows", " ".join(arrows)),
                            ("ObjectsAboveArrow", " ".join(filter(None, over))),
                            ("ObjectsBelowArrow", " ".join(map(str, under)))):  # fmt: skip
            if value:
                step.set(f"ReactionStep{name}", value)
        before = {a for c in parts.reactants for a in c}
        after = {a for c in parts.products for a in c}
        pairs = []
        for held in reaction.mapped_atoms(self.sketch).values():
            left, right = [a for a in held if a in before], [a for a in held if a in after]
            if len(left) == len(right) == 1:
                pairs += [str(left[0]), str(right[0])]
        if pairs:
            step.set("ReactionStepAtomMap", " ".join(pairs))
