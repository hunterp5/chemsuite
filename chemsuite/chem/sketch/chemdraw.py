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

"""Drawings to and from ChemDraw: CDXML and CDX files, and what ChemDraw puts on the clipboard.

ChemDraw's nodes, bonds, arrows and plus signs are read straight into the drawing model, and
written from it, because RDKit's own writer has no arrows, plus signs or labels and leaves out
atom lists and either-of bonds without saying so. RDKit's reader is the check in the tests: it
must read the same molecule from what is written here. Objects and attributes follow Revvity's
CDXML document type (CDXML.dtd); ``cdx.py`` turns the binary form into the same tree.

Whatever a drawing cannot hold is named in :attr:`Read.lost`, never dropped silently.
"""

from __future__ import annotations

import math
from collections.abc import Iterator
from dataclasses import dataclass, field, replace
from statistics import median
from xml.etree import ElementTree as ET

from rdkit import Chem

from chemsuite.chem.sketch import abbrev, cdx, layout, render, valence
from chemsuite.chem.sketch.convert import SketchError, atom_order, to_rdkit
from chemsuite.chem.sketch.edits import Change, subset
from chemsuite.chem.sketch.model import (
    ATOM_LIST,
    Arrow,
    ArrowKind,
    Atom,
    Bond,
    Group,
    Order,
    Plus,
    SGroup,
    Sketch,
    Stereo,
    parse_enhanced,
    query_fields,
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
#: Display -> (stereo, whether the narrow end is the bond's end atom)
_WEDGES = {
    "WedgeBegin": (Stereo.WEDGE, False), "WedgeEnd": (Stereo.WEDGE, True),
    "HollowWedgeBegin": (Stereo.WEDGE, False), "HollowWedgeEnd": (Stereo.WEDGE, True),
    "WedgedHashBegin": (Stereo.HASH, False), "WedgedHashEnd": (Stereo.HASH, True),
    "Wavy": (Stereo.EITHER, False),
}  # fmt: skip
_WEDGE_NAMES = {
    Stereo.WEDGE: "WedgeBegin", Stereo.HASH: "WedgedHashBegin", Stereo.EITHER: "Wavy",
}  # fmt: skip
_DIRECTIONS = {Chem.BondDir.BEGINWEDGE: Stereo.WEDGE, Chem.BondDir.BEGINDASH: Stereo.HASH}
_ENHANCED = {"Absolute": "abs", "And": "and", "Or": "or"}
_USAGES = {
    "SRU": "SRU", "MON": "Monomer", "MER": "Mer", "COP": "Copolymer", "CRO": "Crosslink",
    "GRA": "Graft", "MOD": "Modification", "COM": "Component", "MIX": "MixtureUnordered",
    "FOR": "MixtureOrdered", "MUL": "MultipleGroup", "GEN": "Generic", "ANY": "Anypolymer",
}  # fmt: skip
_COPOLYMERS = {"ALT": "CopolymerAlternating", "RAN": "CopolymerRandom", "BLO": "CopolymerBlock"}
_PATTERNS = {"HT": "HeadToTail", "HH": "HeadToHead", "EU": "EitherUnknown"}

#: What is reported for page objects the drawing has no place for.
_OTHER_OBJECTS = {
    "curve": "curves and curved arrows", "embeddedobject": "pictures", "table": "tables",
    "tlcplate": "TLC plates", "stoichiometrygrid": "stoichiometry grids",
    "bioshape": "biology drawings", "plasmidmap": "plasmid maps", "sequence": "sequences",
    "altgroup": "R-group definitions",
}  # fmt: skip
_QUERY_LIMITS = (
    "FreeSites", "SubstituentsUpTo", "SubstituentsExactly", "RingBondCount", "UnsaturatedBonds",
    "ImplicitHydrogens", "RxnStereo",
)  # fmt: skip


@dataclass
class Read:
    """A drawing read from ChemDraw, and what it had that the drawing cannot hold."""

    sketch: Sketch
    lost: list[str] = field(default_factory=list)


def is_chemdraw(data: bytes) -> bool:
    """CDX, or text that is CDXML."""
    return cdx.is_cdx(data) or b"<CDXML" in data[:4096]


def read(data: bytes) -> Read:
    """The drawing in a CDX or CDXML file. Raises ChemDrawError when it cannot be read."""
    return _Reader(tree_of(data)).read()


def tree_of(data: bytes) -> ET.Element:
    if cdx.is_cdx(data):
        return cdx.decode(data)  # which limits the depth itself
    if b"<!ENTITY" in data:  # ChemDraw never defines any; they can be made to fill the memory
        raise ChemDrawError("This CDXML file defines entities, which are not read.")
    try:
        root = ET.fromstring(data)
    except ET.ParseError as err:
        raise ChemDrawError(f"This is not a valid CDXML file ({err}).") from err
    if root.tag != "CDXML":
        raise ChemDrawError("This is not a CDXML file.")
    level, depth = list(root), 0
    while level:
        level, depth = [child for element in level for child in element], depth + 1
        if depth > cdx.MAX_DEPTH:
            raise ChemDrawError("This CDXML file is nested too deeply.")
    return root


# -- reading ----------------------------------------------------------------------------------


def _numbers(text: str | None) -> list[float]:
    try:
        values = [float(v) for v in (text or "").split()]
    except ValueError as err:
        raise ChemDrawError("This ChemDraw file has a position that is not a number.") from err
    if not all(math.isfinite(v) for v in values):
        raise ChemDrawError("This ChemDraw file has a position that is not a number.")
    return values


def _integer(element: ET.Element, name: str, default: int = 0) -> int:
    try:
        return int(float(element.get(name) or default))
    except (ValueError, OverflowError) as err:
        raise ChemDrawError(f"This ChemDraw file has a bad {name}.") from err


def _text(element: ET.Element | None) -> str:
    return "" if element is None else "".join(s.text or "" for s in element.findall("s"))


def _outside(element: ET.Element, tag: str, skip: tuple[str, ...]) -> Iterator[ET.Element]:
    """Every *tag* below *element*, without going into *skip* objects."""
    for child in element:
        if child.tag == tag:
            yield child
        if child.tag not in skip:
            yield from _outside(child, tag, skip)


class _Reader:
    def __init__(self, root: ET.Element):
        self.root = root
        self.sketch = Sketch()
        self.lost: dict[str, None] = {}  # an ordered set
        self.ids: dict[str, int] = {}  # ChemDraw id -> atom id
        self.bond_ids: dict[str, int] = {}
        self.ends: dict[str, list[str]] = {}  # node id -> the ids of its bonds
        self.points: list[str] = []  # external connection points outside any label
        self.counts: dict[int, int] = {}  # hydrogens ChemDraw wrote on a label
        self.unplaced = False
        self.unread: dict[str, None] = {}  # labels that stand for nothing we know
        self.short: list[tuple[int, abbrev.Abbreviation]] = []  # atoms to become a label
        self.opened: set[int] = set()  # atoms of labels that could not stay a label
        self.orders: dict[int, list[str]] = {}  # stereocenter -> its bonds' ids, in order
        self.entry: abbrev.Abbreviation | None = None  # what the last label read stands for

    def read(self) -> Read:
        fragments = list(_outside(self.root, "fragment", ("fragment", "n")))
        for fragment in fragments:
            self._fragment(fragment)
        self._connection_points()
        self._objects()
        self._brackets()
        self._maps()
        self._scale()
        try:
            self._abbreviate()
            crowded = set(self.sketch.atoms) if self.unplaced else self._crowded()
            if crowded:
                layout.clean(Change(self.sketch, "Lay out"), crowded)
            self._undrawn_stereo()
            self._check_hydrogens()
        except SketchError as err:
            raise ChemDrawError(str(err)) from err
        if self.unread:
            names = [f"“{name}”" for name in self.unread]
            more = f" and {len(names) - 4} more" if len(names) > 4 else ""
            word = "labels" if len(names) > 1 else "label"
            self.lose(f"the {word} {', '.join(names[:4])}{more} (drawn as any atom)")
        return Read(self.sketch, list(self.lost))

    def lose(self, phrase: str) -> None:
        self.lost[phrase] = None

    # atoms

    def _fragment(self, fragment: ET.Element) -> list[ET.Element]:
        """Read a fragment's atoms and bonds; returns its external connection points."""
        points = []
        bonds = fragment.findall("b")
        for bond in bonds:
            for end in (bond.get("B", ""), bond.get("E", "")):
                self.ends.setdefault(end, []).append(bond.get("id", ""))
        labels = []
        for node in fragment.findall("n"):
            kind = node.get("NodeType", "Element")
            if kind == "ExternalConnectionPoint":
                points.append(node)
            elif kind in ("Fragment", "Nickname") and node.find("fragment") is not None:
                labels.append(node)
            else:
                self._atom(node, kind)
        for node in labels:
            self._label(node)
        self.points += [p.get("id", "") for p in points]
        for bond in bonds:
            self._bond(bond)
        return points

    def _place(self, node: ET.Element) -> tuple[float, float]:
        at = _numbers(node.get("p"))
        if len(at) < 2:
            self.unplaced = True
            return 0.0, 0.0
        return at[0], -at[1]

    def _atom(self, node: ET.Element, kind: str) -> None:
        x, y = self._place(node)
        fields = self._symbol(node, kind)
        if any(node.get(name) not in (None, "Unspecified", "no") for name in _QUERY_LIMITS):
            self.lose("query conditions on atoms")
        if kind == "LinkNode" or node.get("LinkCountHigh"):
            self.lose("link nodes")
        enhanced = _ENHANCED.get(node.get("EnhancedStereoType", ""), "")
        if enhanced in ("and", "or"):
            enhanced += str(max(1, _integer(node, "EnhancedStereoGroupNum", 1)))
        radical = {"Doublet": 1, "Singlet": 2, "Triplet": 2}.get(node.get("Radical", ""), 0)
        charge = _integer(node, "Charge") or fields.pop("charge", 0)
        fields.pop("charge", None)
        atom = Atom(x, y, charge=charge, radical=radical, enhanced=enhanced,
                    **fields)  # fmt: skip
        aid = self.sketch.new_id()
        self.sketch.atoms[aid] = atom
        self.ids[node.get("id", "")] = aid
        if fields.get("symbol") == "*" and self.entry is not None:
            self.short.append((aid, self.entry))
        if node.get("Geometry") == "Tetrahedral" and node.get("BondOrdering"):
            self.orders[aid] = (node.get("BondOrdering") or "").split()
        elif "yes" in (node.get("HDot"), node.get("HDash")):
            self.lose("stereo shown by a hydrogen dot or dash")
        if node.get("NumHydrogens") and not atom.is_query:
            self.counts[aid] = _integer(node, "NumHydrogens")

    def _symbol(self, node: ET.Element, kind: str) -> dict:
        """The Atom fields for what the node stands for."""
        self.entry = None
        table = Chem.GetPeriodicTable()

        def element(number: int) -> str:
            if not 1 <= number <= 118:
                raise ChemDrawError(f"This ChemDraw file has an unknown element ({number}).")
            return table.GetElementSymbol(number)

        if kind in ("Element", "LinkNode"):
            return {"symbol": element(_integer(node, "Element", 6)),
                    "isotope": _integer(node, "Isotope")}  # fmt: skip
        label = (node.get("GenericNickname") or _text(node.find("t"))).strip()
        lines = label.split("\n")
        label = " ".join(lines)
        if kind == "ElementList" and node.get("ElementList"):
            words = (node.get("ElementList") or "").split()
            names = tuple(element(int(w)) if w.isdigit() else w for w in words if w != "NOT")
            return {"symbol": ATOM_LIST, "atom_list": names, "list_not": "NOT" in words}
        if kind in ("MultiAttachment", "VariableAttachment"):
            self.lose("bonds to several atoms at once (haptic or variable position)")
            return {"symbol": "*"}
        fields = query_fields(label)
        if fields is not None:
            return fields
        for words in ("".join(lines), "".join(reversed(lines))):  # HN is also written H over N
            parsed = abbrev.parse_label(words) if words else None
            if parsed is not None and parsed[0] == "atom":
                return {"symbol": parsed[1], "isotope": parsed[2], "charge": parsed[3]}
            if parsed is not None and parsed[0] == "abbrev" and self._names(words, parsed[1]):
                self.entry = parsed[1]
                return {"symbol": "*"}
        if label:
            self.unread[label] = None
        else:
            self.lose("atoms without a type (drawn as any atom)")
        return {"symbol": "*"}

    def _label(self, node: ET.Element) -> None:
        """A label with a structure inside (CO2Me, Boc): its atoms, as an abbreviation."""
        inner = node.find("fragment")
        before = set(self.sketch.atoms)
        outside = self.ends.get(node.get("id", ""), [])
        points = self._fragment(inner)
        atoms = set(self.sketch.atoms) - before
        own = {p.get("id", "") for p in points}
        self.points = [p for p in self.points if p not in own]
        anchors: dict[str, int] = {}
        for bond in inner.findall("b"):
            ends = (bond.get("B", ""), bond.get("E", ""))
            for point, atom in (ends, ends[::-1]):
                if point in own and atom in self.ids:
                    anchors[point] = self.ids[atom]
        order = (inner.get("ConnectionOrder") or "").split() or [p.get("id", "") for p in points]
        joined = [anchors[p] for p in order if p in anchors]
        placed = (node.get("BondOrdering") or "").split() or outside
        if not atoms:
            self._atom(node, "Unspecified")
            return
        first = joined[0] if joined else min(atoms)
        self.ids[node.get("id", "")] = first
        for bond, atom in zip(placed, joined, strict=False):
            self.ids[f"{node.get('id', '')}/{bond}"] = atom
        label = _text(node.find("t")).strip().replace("\n", "")
        if label and len(set(joined)) <= 1 and len(outside) <= 1 and len(atoms) > 1:
            x, y = self._place(node)
            anchor = self.sketch.atoms[first]
            for aid in atoms:  # inner coordinates may lie elsewhere: bring the anchor home
                atom = self.sketch.atoms[aid]
                self.sketch.atoms[aid] = atom.moved(atom.x + x - anchor.x, atom.y + y - anchor.y)
            for gid in [g for g, inside in self.sketch.groups.items() if inside.atoms <= atoms]:
                del self.sketch.groups[gid]  # a label inside this label
            self.sketch.groups[self.sketch.new_id()] = Group(
                self._own_name(label), frozenset(atoms), first
            )
        else:
            self.opened |= atoms

    @staticmethod
    def _names(label: str, entry: abbrev.Abbreviation) -> bool:
        """Whether a label ChemDraw did not know is surely *entry*. Typed in the sketcher, Z is
        Cbz; in a patent's drawing it is a variable, so short labels must match exactly."""
        written = (entry.label, entry.left_label, *entry.aliases)
        return len(label) > 2 or (len(label) == 2 and label in written)

    @staticmethod
    def _own_name(label: str) -> str:
        """Our spelling of a label ChemDraw wrote from the right (MeO2C for CO2Me)."""
        for entry in abbrev.TABLE:
            if label in (entry.label, entry.left_label, *entry.aliases):
                return entry.label
        return label

    # bonds

    def _end(self, bond: ET.Element, which: str) -> int | None:
        node = bond.get(which, "")
        return self.ids.get(f"{node}/{bond.get('id', '')}", self.ids.get(node))

    def _bond(self, bond: ET.Element) -> None:
        begin, end = self._end(bond, "B"), self._end(bond, "E")
        if begin is None or end is None or begin == end:
            return  # to a connection point: _connection_points reads it
        name = " ".join((bond.get("Order") or "1").split())
        order = _ORDERS.get(name)
        if order is None:
            self.lose("hydrogen or other special bonds (drawn as any bond)")
            order = Order.ANY
        display = bond.get("Display", "Solid")
        stereo, turned = _WEDGES.get(display, (Stereo.NONE, False))
        if display not in _WEDGES and display != "Solid" and order.value < Order.AROMATIC.value:
            self.lose("bold, dashed and dotted bonds (drawn plain)")
        if order is Order.DOUBLE:
            stereo = Stereo.EITHER if stereo is Stereo.EITHER else Stereo.NONE
        elif order is not Order.SINGLE:
            stereo = Stereo.NONE
        if turned and stereo is not Stereo.NONE:
            begin, end = end, begin
        topology = {"Ring": 1, "Chain": 2}.get(bond.get("Topology", ""), 0)
        bid = self.sketch.new_id()
        self.sketch.bonds[bid] = Bond(begin, end, order, stereo, topology)
        self.bond_ids[bond.get("id", "")] = bid

    def _connection_points(self) -> None:
        """Free attachment points, by their number, or in the order they come without one."""
        loose = set(self.points)
        numbers = {
            n.get("id", ""): _integer(n, "ExternalConnectionNum") for n in self.root.iter("n")
        }
        count = 0
        for bond in self.root.iter("b"):
            ends = (bond.get("B", ""), bond.get("E", ""))
            for point, atom in (ends, ends[::-1]):
                if point in loose and atom in self.ids:
                    count += 1
                    n = numbers.get(point, 0) or count
                    aid = self.ids[atom]
                    here = self.sketch.atoms[aid]
                    if n not in (1, 2):
                        self.lose("attachment points after the second")
                    else:
                        self.sketch.atoms[aid] = replace(here, attach=here.attach | n)

    # everything else on the page

    def _objects(self) -> None:
        inside = ("fragment", "n", "objecttag", "table")
        for tag, phrase in _OTHER_OBJECTS.items():
            if any(True for _ in _outside(self.root, tag, inside)):
                self.lose(phrase)
        for arrow in _outside(self.root, "arrow", inside):
            self._arrow(arrow)
        for graphic in _outside(self.root, "graphic", inside):
            if not graphic.get("SupersededBy"):
                self._graphic(graphic)
        for caption in _outside(self.root, "t", inside):
            words = _text(caption).strip()
            at = _numbers(caption.get("p"))
            if words == "+" and len(at) >= 2:
                self.sketch.pluses[self.sketch.new_id()] = Plus(at[0] + 2.9, 3.6 - at[1])
            elif words:
                self.lose("text")

    def _arrow(self, arrow: ET.Element) -> None:
        head, tail = _numbers(arrow.get("Head3D")), _numbers(arrow.get("Tail3D"))
        if len(head) < 2 or len(tail) < 2:
            return
        if _numbers(arrow.get("AngularSize"))[:1] not in ([], [0.0]):
            self.lose("curves and curved arrows")
            return
        at_head, at_tail = arrow.get("ArrowheadHead"), arrow.get("ArrowheadTail")
        none = (None, "None", "Unspecified")
        if arrow.get("NoGo") in ("Cross", "Hash"):
            kind = ArrowKind.FAILED
        elif at_head in none and at_tail in none:
            self.lose("lines and shapes")
            return
        elif at_tail not in none and at_head not in none:
            kind = ArrowKind.EQUILIBRIUM
            if "Half" not in f"{at_head}{at_tail}":
                self.lose("the style of some arrows")
        elif arrow.get("ArrowheadType") == "Angle":
            kind = ArrowKind.RETROSYNTHETIC
        else:
            kind = ArrowKind.PLAIN
        if at_head in none:
            head, tail = tail, head
        self._add_arrow(tail, head, kind)

    def _add_arrow(self, tail: list[float], head: list[float], kind: ArrowKind) -> None:
        self.sketch.arrows[self.sketch.new_id()] = Arrow(tail[0], -tail[1], head[0], -head[1], kind)

    def _graphic(self, graphic: ET.Element) -> None:
        kind = graphic.get("GraphicType", "Undefined")
        box = _numbers(graphic.get("BoundingBox"))
        if len(box) < 4 or kind == "Bracket":
            return  # brackets are read with their group
        symbol = graphic.get("SymbolType")
        if kind == "Symbol" and symbol == "Plus":
            x, y = (box[0] + box[2]) / 2, (box[1] + box[3]) / 2
            self.sketch.pluses[self.sketch.new_id()] = Plus(x, -y)
        elif kind == "Line" and graphic.get("ArrowType", "NoHead") != "NoHead":
            styles = {"FullHead": ArrowKind.PLAIN, "Equilibrium": ArrowKind.EQUILIBRIUM,
                      "RetroSynthetic": ArrowKind.RETROSYNTHETIC,
                      "NoGo": ArrowKind.FAILED}  # fmt: skip
            name = graphic.get("ArrowType", "")
            if name not in styles:
                self.lose("the style of some arrows")
            # a line's box runs from its head to its tail
            self._add_arrow(box[2:4], box[:2], styles.get(name, ArrowKind.PLAIN))
        elif kind == "Symbol":
            self.lose("symbols such as lone pairs and charges drawn beside atoms")
        else:
            self.lose("lines and shapes")

    def _brackets(self) -> None:
        kinds = {usage: kind for kind, usage in _USAGES.items()}
        subtypes = {usage: name for name, usage in _COPOLYMERS.items()}
        connects = {name: short for short, name in _PATTERNS.items()}
        found = False
        for group in self.root.iter("bracketedgroup"):
            found = True
            usage = group.get("BracketUsage", "Unspecified")
            kind = "COP" if usage in subtypes else kinds.get(usage)
            held = (group.get("BracketedObjectIDs") or "").split()
            atoms = frozenset(self.ids[i] for i in held if i in self.ids)
            if kind is None or not atoms:
                self.lose("brackets")
                continue
            props = {"SUBTYPE": subtypes.get(usage), "LABEL": group.get("SRULabel"),
                     "CONNECT": connects.get(group.get("PolymerRepeatPattern", "")),
                     "MULT": group.get("RepeatCount") if kind == "MUL" else None}  # fmt: skip
            if kind == "SRU":
                props["LABEL"] = props["LABEL"] or "n"
            repeat: frozenset[int] = frozenset()
            if kind == "MUL":
                # ChemDraw draws one repeat and a count; a molfile's group has every repeat
                self.lose("repeat counts on brackets")
                continue
            self.sketch.sgroups[self.sketch.new_id()] = SGroup(
                kind, atoms, repeat=repeat, props=tuple((k, v) for k, v in props.items() if v)
            )
        if not found and any(g.get("GraphicType") == "Bracket" for g in self.root.iter("graphic")):
            self.lose("brackets")

    def _maps(self) -> None:
        n = 0
        for step in self.root.iter("step"):
            pairs = (step.get("ReactionStepAtomMap") or "").split()
            for a, b in zip(pairs[::2], pairs[1::2], strict=False):
                if a in self.ids and b in self.ids:
                    n += 1
                    for aid in (self.ids[a], self.ids[b]):
                        self.sketch.atoms[aid] = replace(self.sketch.atoms[aid], mapping=n)

    # finishing

    def _scale(self) -> None:
        """Points to bond lengths, by the drawing's own median bond."""
        sketch = self.sketch
        hidden = sketch.hidden_atoms()
        lengths = [
            math.dist(sketch.atoms[b.begin].pos, sketch.atoms[b.end].pos)
            for b in sketch.bonds.values()
            if not {b.begin, b.end} & hidden
        ]
        unit = median(lengths) if lengths else 0.0
        if unit < 1e-3:
            unit = next(iter(_numbers(self.root.get("BondLength"))), 0.0)
            unit = unit if unit > 1.0 else BOND
        for aid, a in sketch.atoms.items():
            sketch.atoms[aid] = a.moved(a.x / unit, a.y / unit)
        for rid, r in sketch.arrows.items():
            sketch.arrows[rid] = replace(r, x0=r.x0 / unit, y0=r.y0 / unit, x1=r.x1 / unit,
                                         y1=r.y1 / unit)  # fmt: skip
        for pid, p in sketch.pluses.items():
            sketch.pluses[pid] = Plus(p.x / unit, p.y / unit)

    def _abbreviate(self) -> None:
        """Atoms that only had a label (F3C, tBu) become the abbreviation it names."""
        change = Change(self.sketch, "Label")
        for aid, entry in self.short:
            old = self.sketch.atoms[aid]
            try:
                abbrev.place(change, aid, entry)
            except ValueError:  # more than one bond
                self.unread[entry.label] = None
                continue
            now = self.sketch.atoms[aid]
            self.sketch.atoms[aid] = replace(now, mapping=old.mapping, attach=old.attach)

    def _crowded(self) -> set[int]:
        """The molecules in which a label that had to be opened up lies over the rest."""
        crowded: set[int] = set()
        left = set(self.opened)
        while left:
            members = self.sketch.fragment(min(left))
            if self._faults(members) > self._faults(members - self.opened):
                crowded |= members
            left -= members
        return crowded

    def _faults(self, atoms: set[int]) -> float:
        place = {aid: i for i, aid in enumerate(sorted(atoms))}
        bonds = [(place[b.begin], place[b.end]) for b in self.sketch.bonds.values()
                 if b.begin in place and b.end in place]  # fmt: skip
        found = layout.score([self.sketch.atoms[aid].pos for aid in place], bonds)
        return found["overlaps"] + found["crossings"]

    def _undrawn_stereo(self) -> None:
        """Stereocenters ChemDraw knows but shows without a wedge (a hydrogen dot, a ring in
        perspective): wedged here, since a drawing has no other way to hold them."""
        sketch = self.sketch
        wedged = {b.begin for b in sketch.bonds.values() if b.stereo is not Stereo.NONE}
        left = {a for a in self.orders if a not in wedged}
        while left:
            members = sketch.fragment(min(left))
            centers, left = left & members, left - members
            try:
                self._wedge(members, centers)
            except (SketchError, RuntimeError, ValueError):
                self.lose("stereo that is not drawn with wedges")

    def _wedge(self, members: set[int], centers: set[int]) -> None:
        part = subset(self.sketch, set(members), set())
        mol = to_rdkit(part)
        atom_ids, bond_ids = atom_order(part), sorted(part.bonds)
        for aid in centers:
            atom = mol.GetAtomWithIdx(atom_ids.index(aid))
            tag = self._tag(atom, self.orders[aid], bond_ids)
            if tag is not None:
                atom.SetChiralTag(tag)
        Chem.AssignStereochemistry(mol, cleanIt=True, force=True)
        want = Chem.MolToSmiles(mol)
        for bond in mol.GetBonds():
            bond.SetBondDir(Chem.BondDir.NONE)
        Chem.WedgeMolBonds(mol, mol.GetConformer())
        for bond in mol.GetBonds():
            begin = atom_ids[bond.GetBeginAtomIdx()]
            stereo = _DIRECTIONS.get(bond.GetBondDir())
            if stereo is None or begin not in centers:
                continue
            old = part.bonds[bond_ids[bond.GetIdx()]]
            other = old.end if old.begin == begin else old.begin
            part.bonds[bond_ids[bond.GetIdx()]] = replace(
                old, begin=begin, end=other, stereo=stereo
            )
        if Chem.MolToSmiles(to_rdkit(part)) != want:
            self.lose("stereo that is not drawn with wedges")
            return
        self.sketch.bonds.update(part.bonds)

    def _tag(self, atom: Chem.Atom, order: list[str], bond_ids: list[int]):
        """The chirality ChemDraw's bond order gives: seen from the first bond, the others run
        clockwise (0 stands for the hydrogen)."""
        have = [bond_ids[b.GetIdx()] for b in atom.GetBonds()]
        want = [self.bond_ids.get(i, 0) for i in order]
        if len(want) != 4 or len(have) not in (3, 4) or set(want) - {0} != set(have):
            return None
        have += [0] * (4 - len(have))  # checked on ChemDraw's own files: the hydrogen is last
        places = [have.index(i) for i in want]
        odd = sum(places[i] > places[j] for i in range(4) for j in range(i + 1, 4)) % 2
        clockwise = (Chem.ChiralType.CHI_TETRAHEDRAL_CW, Chem.ChiralType.CHI_TETRAHEDRAL_CCW)
        return clockwise[odd]

    def _check_hydrogens(self) -> None:
        """A label's hydrogens come from our valence rules: say when ChemDraw had others."""
        report = valence.check(self.sketch)
        if not report.valid:
            return
        drawn = {a for b in self.sketch.bonds.values() if b.order.is_query
                 for a in (b.begin, b.end)}  # fmt: skip
        if any(report.hydrogens.get(a, 0) != n for a, n in self.counts.items() if a not in drawn):
            self.lose("unusual hydrogen counts on some atoms")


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

    def new(self) -> str:
        self.next += 1
        return str(self.next)

    def at(self, x: float, y: float) -> str:
        return f"{_number(x * BOND + self.dx)} {_number(self.dy - y * BOND)}"

    def write(self) -> Written:
        root = ET.Element("CDXML", STYLE)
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
                runs, _centre = render.label_runs(self.sketch, aid, hydrogens)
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
            self._words(node, atom.pos, text, right=text.startswith("H") and text != atom.symbol)
        for number in (1, 2):
            if atom.attach & number:
                self._point(parent, node, atom, number)
        return node

    def _words(self, parent: ET.Element, pos, text: str, *, right: bool = False) -> None:
        """An atom's label. ChemDraw places it by its baseline, at the near edge of the letter
        that sits on the atom (about 3.6 by 3.9 points off for Arial 10)."""
        x, y = (float(v) for v in self.at(*pos).split())
        at = f"{_number(x + 3.6 if right else x - 3.6)} {_number(y + 3.9)}"
        side = "Right" if right else "Left"
        label = ET.SubElement(parent, "t", id=self.new(), p=at, LabelJustification=side)
        ET.SubElement(label, "s", font="3", size="10", color="0", face=_FORMULA).text = text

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
        inner = ET.SubElement(node, "fragment", id=self.new())
        inside = {group.attach: self.new()}  # the node outside has the anchor's id
        for aid in sorted(group.atoms):
            self._node(inner, aid, inside.setdefault(aid, str(aid)))
        for bid, bond in sorted(self.sketch.bonds.items()):
            if bond.begin in group.atoms and bond.end in group.atoms:
                self._bond(inner, bid, inside[bond.begin], inside[bond.end])
        outside = [n for n in self.sketch.neighbours(group.attach) if n not in group.atoms]
        if outside:
            point = self.new()
            ET.SubElement(inner, "n", id=point, p=self.at(*self.sketch.atoms[outside[0]].pos),
                          NodeType="ExternalConnectionPoint")  # fmt: skip
            ET.SubElement(inner, "b", id=self.new(), B=point, E=inside[group.attach])
        runs, centre = render.group_runs(self.sketch, group)
        text = "".join(run for run, _kind in runs)
        self._words(node, anchor.pos, text, right=centre > 0)

    def _bond(self, parent: ET.Element, bid: int, begin: str, end: str) -> None:
        bond = self.sketch.bonds[bid]
        element = ET.SubElement(parent, "b", id=str(bid), B=begin, E=end)
        if bond.order is not Order.SINGLE:
            element.set("Order", _ORDER_NAMES[bond.order])
        either = bond.order is Order.DOUBLE and bond.stereo is Stereo.EITHER
        if either or (bond.order is Order.SINGLE and bond.stereo is not Stereo.NONE):
            element.set("Display", _WEDGE_NAMES[bond.stereo])
        if bond.topology:
            element.set("Topology", {1: "Ring", 2: "Chain"}[bond.topology])

    def _plus(self, page: ET.Element, plus: Plus) -> str:
        x, y = (float(v) for v in self.at(*plus.pos).split())
        box = " ".join(map(_number, (x - 3.5, y - 3.5, x + 3.5, y + 3.5)))
        return ET.SubElement(page, "graphic", id=self.new(), BoundingBox=box,
                             GraphicType="Symbol", SymbolType="Plus").get("id", "")  # fmt: skip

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

        scheme = ET.SubElement(page, "scheme", id=self.new())
        step = ET.SubElement(scheme, "step", id=self.new())
        for name, value in (("Reactants", ids(parts.reactants)), ("Products", ids(parts.products)),
                            ("Plusses", " ".join(pluses)), ("Arrows", " ".join(arrows)),
                            ("ObjectsAboveArrow", ids(parts.agents))):  # fmt: skip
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


__all__ = ["ChemDrawError", "Read", "Written", "is_chemdraw", "read", "tree_of", "write"]
