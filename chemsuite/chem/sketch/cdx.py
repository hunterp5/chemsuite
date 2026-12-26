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

"""ChemDraw's binary format (CDX) to and from the tree of its XML form (CDXML).

Both hold the same objects and properties, so everything else works on the tree alone
(``chemdraw.py``). The layout of the file and the numbers come from the published format
specification (CambridgeSoft, "CDX Format Specification") and ``CDXConstants.h`` as Revvity
publishes it under BSD-3; the code is chemsuite's own. Objects and properties that are not in
the tables below are skipped when reading: what the sketcher should report is listed.
"""

from __future__ import annotations

import struct
from xml.etree import ElementTree as ET

MAGIC = b"VjCD0100"
_HEADER = MAGIC + b"\x04\x03\x02\x01" + bytes(10)
_DOCUMENT = 0x8000
_OBJECT = 0x8000
MAX_DEPTH = 60

OBJECTS = {
    0x8000: "CDXML", 0x8001: "page", 0x8002: "group", 0x8003: "fragment", 0x8004: "n",
    0x8005: "b", 0x8006: "t", 0x8007: "graphic", 0x8008: "curve", 0x8009: "embeddedobject",
    0x800A: "altgroup", 0x800D: "scheme", 0x800E: "step", 0x8011: "objecttag",
    0x8013: "sequence", 0x8016: "table", 0x8017: "bracketedgroup",
    0x8018: "bracketattachment", 0x8019: "crossingbond", 0x801D: "tlcplate", 0x8021: "arrow",
    0x8022: "stoichiometrygrid", 0x8025: "bioshape", 0x8026: "plasmidmap",
}  # fmt: skip
_OBJECT_TAGS = {name: tag for tag, name in OBJECTS.items()}

NODE_TYPES = (
    "Unspecified", "Element", "ElementList", "ElementListNickname", "Nickname", "Fragment",
    "Formula", "GenericNickname", "AnonymousAlternativeGroup", "NamedAlternativeGroup",
    "MultiAttachment", "VariableAttachment", "ExternalConnectionPoint", "LinkNode", "Monomer",
)  # fmt: skip
DISPLAYS = (
    "Solid", "Dash", "Hash", "WedgedHashBegin", "WedgedHashEnd", "Bold", "WedgeBegin",
    "WedgeEnd", "Wavy", "HollowWedgeBegin", "HollowWedgeEnd", "WavyWedgeBegin", "WavyWedgeEnd",
    "Dot", "DashDot",
)  # fmt: skip
USAGES = {
    0: "Unspecified", 3: "SRU", 4: "Monomer", 5: "Mer", 6: "Copolymer",
    7: "CopolymerAlternating", 8: "CopolymerRandom", 9: "CopolymerBlock", 10: "Crosslink",
    11: "Graft", 12: "Modification", 13: "Component", 14: "MixtureUnordered",
    15: "MixtureOrdered", 16: "MultipleGroup", 17: "Generic", 18: "Anypolymer",
}  # fmt: skip
_ORDERS = {
    0x0001: "1", 0x0002: "2", 0x0004: "3", 0x0008: "4", 0x0010: "5", 0x0020: "6",
    0x0040: "0.5", 0x0080: "1.5", 0x0100: "2.5", 0x0200: "3.5", 0x0400: "4.5", 0x0800: "5.5",
    0x1000: "dative", 0x2000: "ionic", 0x4000: "hydrogen", 0x8000: "threecenter",
}  # fmt: skip


def _names(*names: str) -> dict[int, str]:
    return dict(enumerate(names))


#: Property number -> (CDXML attribute, how it is stored, byte length written, value names).
#: "int" is any signed length; "id" is unsigned.
_PROPERTIES: dict[int, tuple[str, str, int, dict[int, str]]] = {
    0x000A: ("Z", "int", 2, {}),
    0x0200: ("p", "point", 8, {}),
    0x0204: ("BoundingBox", "rect", 16, {}),
    0x0205: ("RotationAngle", "fixed", 4, {}),
    0x0207: ("Head3D", "point3", 12, {}),
    0x0208: ("Tail3D", "point3", 12, {}),
    0x0301: ("color", "id", 4, {}),
    0x0400: ("NodeType", "int", 2, _names(*NODE_TYPES)),
    0x0402: ("Element", "int", 2, {}),
    0x0403: ("ElementList", "elements", 0, {}),
    0x0420: ("Isotope", "int", 2, {}),
    0x0421: ("Charge", "int", 1, {}),
    0x0422: ("Radical", "int", 1, _names("None", "Singlet", "Doublet", "Triplet")),
    0x0423: ("FreeSites", "int", 1, {}),
    0x0424: ("ImplicitHydrogens", "flag", 0, {}),
    0x0425: ("RingBondCount", "int", 1,
             {-1: "Unspecified", 0: "NoRingBonds", 1: "AsDrawn", 2: "SimpleRing", 3: "Fusion",
              4: "SpiroOrHigher"}),
    0x0426: ("UnsaturatedBonds", "int", 1, _names("Unspecified", "MustBeAbsent", "MustBePresent")),
    0x0428: ("RxnStereo", "int", 1, _names("Unspecified", "Inversion", "Retention")),
    0x0429: ("AbnormalValence", "flag", 0, {}),
    0x042B: ("NumHydrogens", "int", 2, {}),
    0x042E: ("HDot", "flag", 0, {}),
    0x042F: ("HDash", "flag", 0, {}),
    0x0431: ("BondOrdering", "ids", 0, {}),
    0x0432: ("Attachments", "counted", 0, {}),
    0x0433: ("GenericNickname", "text", 0, {}),
    0x0435: ("SubstituentsUpTo", "int", 1, {}),
    0x0436: ("SubstituentsExactly", "int", 1, {}),
    0x043D: ("LinkCountLow", "int", 2, {}),
    0x043E: ("LinkCountHigh", "int", 2, {}),
    0x0446: ("EnhancedStereoType", "int", 1,
             _names("Unspecified", "None", "Absolute", "Or", "And")),
    0x0447: ("EnhancedStereoGroupNum", "int", 2, {}),
    0x044B: ("ExternalConnectionNum", "int", 1, {}),
    0x0505: ("ConnectionOrder", "ids", 0, {}),
    0x0600: ("Order", "order", 2, {}),
    0x0601: ("Display", "int", 2, _names(*DISPLAYS)),
    0x0602: ("Display2", "int", 2, _names(*DISPLAYS)),
    0x0604: ("B", "id", 4, {}),
    0x0605: ("E", "id", 4, {}),
    0x0606: ("Topology", "int", 1, _names("Unspecified", "Ring", "Chain", "RingOrChain")),
    0x0803: ("ChainAngle", "fixed", 4, {}),
    0x0804: ("BondSpacing", "tenths", 2, {}),
    0x0805: ("BondLength", "fixed", 4, {}),
    0x0806: ("BoldWidth", "fixed", 4, {}),
    0x0807: ("LineWidth", "fixed", 4, {}),
    0x0703: ("WordWrapWidth", "int", 2, {}),
    0x0808: ("MarginWidth", "fixed", 4, {}),
    0x0809: ("HashSpacing", "fixed", 4, {}),
    0x080C: ("CaptionJustification", "int", 1,
             {-1: "Right", 0: "Left", 1: "Center", 2: "Full", 3: "Above", 4: "Below", 5: "Auto",
              6: "Best"}),
    0x0823: ("LabelJustification", "int", 1,
             {-1: "Right", 0: "Left", 1: "Center", 2: "Full", 3: "Above", 4: "Below", 5: "Auto"}),
    0x0A01: ("LineType", "bits", 2, {0: "Solid", 1: "Dashed", 2: "Bold", 4: "Wavy"}),
    0x0A03: ("RectangleType", "bits", 2,
             {0: "Plain", 1: "RoundEdge", 2: "Shadow", 4: "Shaded", 8: "Filled", 16: "Dashed",
              32: "Bold"}),
    0x0A04: ("OvalType", "bits", 2,
             {1: "Circle", 2: "Shaded", 4: "Filled", 8: "Dashed", 16: "Bold", 32: "Shadowed"}),
    0x0A08: ("CurveType", "int", 2, {}),
    0x0A23: ("CurvePoints", "points", 0, {}),
    0x020D: ("Center3D", "point3", 12, {}),
    0x020E: ("MajorAxisEnd3D", "point3", 12, {}),
    0x020F: ("MinorAxisEnd3D", "point3", 12, {}),
    0x0A00: ("GraphicType", "int", 2,
             _names("Undefined", "Line", "Arc", "Rectangle", "Oval", "Orbital", "Bracket",
                    "Symbol")),
    0x0A02: ("ArrowType", "int", 2,
             {0: "NoHead", 1: "HalfHead", 2: "FullHead", 4: "Resonance", 8: "Equilibrium",
              16: "Hollow", 32: "RetroSynthetic", 64: "NoGo", 128: "Dipole"}),
    0x0A06: ("BracketType", "int", 2,
             _names("RoundPair", "SquarePair", "CurlyPair", "Square", "Curly", "Round")),
    0x0A07: ("SymbolType", "int", 2,
             _names("LonePair", "Electron", "RadicalCation", "RadicalAnion", "CirclePlus",
                    "CircleMinus", "Dagger", "DoubleDagger", "Plus", "Minus", "Racemic",
                    "Absolute", "Relative", "LonePairBar")),
    0x0A21: ("AngularSize", "tenths", 2, {}),
    0x0A24: ("BracketUsage", "int", 1, USAGES),
    0x0A25: ("PolymerRepeatPattern", "int", 1,
             _names("HeadToTail", "HeadToHead", "EitherUnknown")),
    0x0A27: ("BracketedObjectIDs", "ids", 0, {}),
    0x0A28: ("RepeatCount", "int", 2, {}),
    0x0A29: ("ComponentOrder", "int", 2, {}),
    0x0A2A: ("SRULabel", "text", 0, {}),
    0x0A2B: ("GraphicID", "id", 4, {}),
    0x0A2C: ("BondID", "id", 4, {}),
    0x0A2D: ("InnerAtomID", "id", 4, {}),
    0x0A2F: ("ArrowheadType", "int", 2, _names("Unspecified", "Solid", "Hollow", "Angle")),
    0x0A20: ("HeadSize", "int", 2, {}),
    0x0A30: ("ArrowheadCenterSize", "int", 2, {}),
    0x0A31: ("ArrowheadWidth", "int", 2, {}),
    0x0A33: ("ArrowShaftSpacing", "int", 2, {}),
    0x0A35: ("ArrowheadHead", "int", 2,
             _names("Unspecified", "None", "Full", "HalfLeft", "HalfRight")),
    0x0A36: ("ArrowheadTail", "int", 2,
             _names("Unspecified", "None", "Full", "HalfLeft", "HalfRight")),
    0x0A37: ("FillType", "int", 2, {0: "Unspecified", 1: "None", 2: "Solid", 4: "Shaded"}),
    0x0A3B: ("NoGo", "int", 1, _names("Unspecified", "None", "Cross", "Hash")),
    0x0C00: ("ReactionStepAtomMap", "ids", 0, {}),
    0x0C01: ("ReactionStepReactants", "ids", 0, {}),
    0x0C02: ("ReactionStepProducts", "ids", 0, {}),
    0x0C03: ("ReactionStepPlusses", "ids", 0, {}),
    0x0C04: ("ReactionStepArrows", "ids", 0, {}),
    0x0C05: ("ReactionStepObjectsAboveArrow", "ids", 0, {}),
    0x0C06: ("ReactionStepObjectsBelowArrow", "ids", 0, {}),
    0x0C07: ("ReactionStepAtomMapManual", "ids", 0, {}),
    0x0C08: ("ReactionStepAtomMapAuto", "ids", 0, {}),
}  # fmt: skip
_NUMBERS = {row[0]: tag for tag, row in _PROPERTIES.items()}
_SUPERSEDED = 0x0012
_REPRESENTS = 0x000E  # an object's id and the number of the property of it that this one shows
_FONT_TABLE = 0x0100
_COLOR_TABLE = 0x0300  # a count, then red, green and blue of each, 0 to 65535
_LABEL_STYLE, _CAPTION_STYLE = 0x080A, 0x080B
_TEXT, _UTF8 = 0x0700, 0x0709


class CdxError(ValueError):
    """The bytes are not a CDX file that can be read."""


def is_cdx(data: bytes) -> bool:
    return data.startswith(MAGIC)


# -- reading ----------------------------------------------------------------------------------


def decode(data: bytes) -> ET.Element:
    """The CDXML tree of a CDX file. Raises CdxError when it is cut short or malformed."""
    if not is_cdx(data):
        raise CdxError("This is not a ChemDraw file.")
    at = len(_HEADER)
    try:
        if struct.unpack_from("<H", data, at)[0] == _DOCUMENT:
            at += 6
        else:  # an older header: 28 bytes, and the document's properties follow directly
            at = 28
        root = ET.Element("CDXML")
        _read_object(data, at, root, 0)
    except (struct.error, IndexError) as err:
        raise CdxError("This ChemDraw file is cut short.") from err
    return root


def _read_object(data: bytes, at: int, element: ET.Element, depth: int) -> int:
    """Read properties and objects into *element* up to its end mark; the position after it."""
    if depth > MAX_DEPTH:
        raise CdxError("This ChemDraw file is nested too deeply.")
    while at < len(data):
        (tag,) = struct.unpack_from("<H", data, at)
        at += 2
        if tag == 0:
            return at
        if tag >= _OBJECT:
            (oid,) = struct.unpack_from("<I", data, at)
            child = ET.SubElement(element, OBJECTS.get(tag, f"unknown{tag:04X}"), id=str(oid))
            at = _read_object(data, at + 4, child, depth + 1)
            continue
        (size,) = struct.unpack_from("<H", data, at)
        at += 2
        if size == 0xFFFF:
            (size,) = struct.unpack_from("<I", data, at)
            at += 4
        if at + size > len(data):
            raise CdxError("This ChemDraw file is cut short.")
        _read_property(element, tag, data[at : at + size])
        at += size
    if depth:
        raise CdxError("This ChemDraw file is cut short.")
    return at


def _read_property(element: ET.Element, tag: int, raw: bytes) -> None:
    if tag in (_TEXT, _UTF8):
        if element.tag == "t":
            _read_text(element, raw, utf8=tag == _UTF8)
        return
    if tag == _SUPERSEDED and len(raw) == 4:
        element.set("SupersededBy", str(int.from_bytes(raw, "little")))
        return
    if tag == _REPRESENTS:
        for at in range(0, len(raw) - 5, 6):
            oid, shown = struct.unpack_from("<IH", raw, at)
            name = _PROPERTIES[shown][0] if shown in _PROPERTIES else str(shown)
            ET.SubElement(element, "represent", attribute=name, object=str(oid))
        return
    if tag == _COLOR_TABLE:
        table = ET.SubElement(element, "colortable")
        for at in range(2, len(raw) - 5, 6):
            rgb = struct.unpack_from("<3H", raw, at)
            parts = {c: f"{v / 65535:.4f}" for c, v in zip("rgb", rgb, strict=True)}
            ET.SubElement(table, "color", parts)
        return
    row = _PROPERTIES.get(tag)
    if row is None:
        return
    name, kind, _size, names = row
    value = _value(kind, raw, names)
    if value is not None:
        element.set(name, value)


def _coordinate(value: int) -> str:
    return f"{value / 65536:.4f}".rstrip("0").rstrip(".")


def _value(kind: str, raw: bytes, names: dict[int, str]) -> str | None:  # noqa: C901 - by type
    if kind == "flag":
        return "yes" if not raw or any(raw) else "no"
    if kind == "text":
        return _string(raw)[1]
    if not raw:
        return None
    if kind in ("int", "id", "order", "fixed", "tenths") and len(raw) > 8:
        return None  # damaged: no number is this long
    number = int.from_bytes(raw, "little", signed=True)
    if kind == "int":
        return names.get(number, str(number))
    if kind == "id":
        return str(int.from_bytes(raw, "little"))
    if kind == "order":
        bits = number & 0xFFFF
        if bits == 0xFFFF:
            return "any"
        return " ".join(name for bit, name in _ORDERS.items() if bits & bit)
    if kind == "fixed":
        return _coordinate(number)
    if kind == "tenths":
        return f"{number / 10:g}"
    if kind == "elements":
        (count,) = struct.unpack_from("<h", raw)
        listed = struct.unpack_from(f"<{abs(count)}h", raw, 2)
        return ("NOT " if count < 0 else "") + " ".join(map(str, listed))
    if kind == "counted":
        (count,) = struct.unpack_from("<H", raw)
        return " ".join(map(str, struct.unpack_from(f"<{count}I", raw, 2)))
    if kind == "ids":
        return " ".join(map(str, struct.unpack_from(f"<{len(raw) // 4}I", raw)))
    if kind == "bits":
        return " ".join(name for bit, name in names.items() if number & bit) or names.get(0, "")
    if kind == "points":  # a count, then y and x of each
        (count,) = struct.unpack_from("<H", raw)
        flat = struct.unpack_from(f"<{2 * count}i", raw, 2)
        return " ".join(map(_coordinate, (flat[i ^ 1] for i in range(2 * count))))
    values = struct.unpack_from(f"<{len(raw) // 4}i", raw)
    if kind == "point" and len(values) >= 2:  # stored y, x
        values = (values[1], values[0])
    elif kind == "rect" and len(values) >= 4:  # stored top, left, bottom, right
        values = (values[1], values[0], values[3], values[2])
    return " ".join(map(_coordinate, values))


def _string(raw: bytes, utf8: bool = False) -> tuple[list[tuple[int, ...]], str]:
    """A CDXString: its style runs (start, font, face, size, color) and its text."""
    if len(raw) < 2:
        return [], ""
    (count,) = struct.unpack_from("<H", raw)
    runs = [struct.unpack_from("<5H", raw, 2 + 10 * i) for i in range(count)]
    body = raw[2 + 10 * count :]
    text = body.decode("utf-8" if utf8 else "cp1252", "replace")
    return runs, text.replace("\r\n", "\n").replace("\r", "\n")


def _read_text(element: ET.Element, raw: bytes, *, utf8: bool) -> None:
    runs, text = _string(raw, utf8)
    for old in element.findall("s"):  # the UTF-8 copy replaces the plain one
        if not utf8:
            return
        element.remove(old)
    starts = [run[0] for run in runs] or [0]
    for i, start in enumerate(starts):
        end = starts[i + 1] if i + 1 < len(starts) else len(text)
        style = ET.SubElement(element, "s")
        if runs:
            _, font, face, size, color = runs[i]
            style.attrib = {"font": str(font), "face": str(face), "size": f"{size / 20:g}",
                            "color": str(color)}  # fmt: skip
        style.text = text[start:end]


# -- writing ----------------------------------------------------------------------------------


def encode(root: ET.Element) -> bytes:
    """A CDX file of a CDXML tree whose objects and attributes are all in the tables above."""
    out = bytearray(_HEADER)
    _write_object(out, root)
    out += b"\x00\x00"  # the end of the file
    return bytes(out)


def _property(out: bytearray, tag: int, raw: bytes) -> None:
    out += struct.pack("<H", tag)
    long = len(raw) >= 0xFFFF
    out += struct.pack("<HI", 0xFFFF, len(raw)) if long else struct.pack("<H", len(raw))
    out += raw


def _write_object(out: bytearray, element: ET.Element) -> None:
    out += struct.pack("<HI", _OBJECT_TAGS[element.tag], int(element.get("id", "0")))
    fonts = element.find("fonttable")
    if fonts is not None:
        rows = [(int(f.get("id", "0")), (f.get("name") or "").encode("cp1252")) for f in fonts]
        body = struct.pack("<HH", 1, len(rows))  # 1: numbered as on Windows
        body += b"".join(struct.pack("<HHH", i, 1252, len(name)) + name for i, name in rows)
        _property(out, _FONT_TABLE, body)
    colors = element.find("colortable")
    if colors is not None:
        body = struct.pack("<H", len(colors))
        for entry in colors:
            rgb = (round(float(entry.get(c, "0")) * 65535) for c in "rgb")
            body += struct.pack("<3H", *rgb)
        _property(out, _COLOR_TABLE, body)
    for tag, prefix in ((_LABEL_STYLE, "Label"), (_CAPTION_STYLE, "Caption")):
        if element.get(f"{prefix}Font"):
            font, face = (int(element.get(prefix + k, "0")) for k in ("Font", "Face"))
            size = round(float(element.get(f"{prefix}Size", "10")) * 20)
            _property(out, tag, struct.pack("<4H", font, face, size, 0))
    for name, value in element.attrib.items():
        if name == "SupersededBy":
            _property(out, _SUPERSEDED, struct.pack("<I", int(value)))
        elif name in _NUMBERS:
            tag = _NUMBERS[name]
            _name, kind, size, names = _PROPERTIES[tag]
            _property(out, tag, _raw(kind, size, value, names))
    shown = element.findall("represent")
    if shown:
        _property(out, _REPRESENTS, b"".join(
            struct.pack("<IH", int(r.get("object", "0")), _NUMBERS[r.get("attribute", "")])
            for r in shown))  # fmt: skip
    if element.tag == "t":
        _write_text(out, element)
    for child in element:
        if child.tag in _OBJECT_TAGS:
            _write_object(out, child)
    out += b"\x00\x00"


def _raw(kind: str, size: int, value: str, names: dict[int, str]) -> bytes:
    if kind == "flag":
        return b"" if value == "yes" else b"\x00"
    if kind == "text":
        return struct.pack("<H", 0) + value.encode("cp1252", "replace")
    if kind == "int":
        number = next((n for n, name in names.items() if name == value), None)
        return (int(value) if number is None else number).to_bytes(size, "little", signed=True)
    if kind == "id":
        return struct.pack("<I", int(value))
    if kind == "order":
        if value == "any":
            return b"\xff\xff"
        bits = {name: bit for bit, name in _ORDERS.items()}
        return struct.pack("<H", sum(bits[name] for name in value.split()))
    if kind == "fixed":
        return struct.pack("<i", round(float(value) * 65536))
    if kind == "tenths":
        return struct.pack("<h", round(float(value) * 10))
    if kind == "elements":
        words = value.split()
        sign = -1 if words[0] == "NOT" else 1
        listed = [int(w) for w in words if w != "NOT"]
        return struct.pack(f"<{len(listed) + 1}h", sign * len(listed), *listed)
    if kind in ("ids", "counted"):
        ids = [int(v) for v in value.split()]
        head = struct.pack("<H", len(ids)) if kind == "counted" else b""
        return head + struct.pack(f"<{len(ids)}I", *ids)
    if kind == "bits":
        bits = {name: bit for bit, name in names.items()}
        return struct.pack("<h", sum(bits.get(word, 0) for word in value.split()))
    values = [round(float(v) * 65536) for v in value.split()]
    if kind == "points":
        swapped = [values[i ^ 1] for i in range(len(values))]
        return struct.pack(f"<H{len(values)}i", len(values) // 2, *swapped)
    if kind == "point":
        values = [values[1], values[0]]
    elif kind == "rect":
        values = [values[1], values[0], values[3], values[2]]
    return struct.pack(f"<{len(values)}i", *values)


def _write_text(out: bytearray, element: ET.Element) -> None:
    runs, text = [], ""
    for style in element.findall("s"):
        runs.append(struct.pack("<5H", len(text), int(style.get("font", "3")),
                                int(style.get("face", "0")),
                                round(float(style.get("size", "10")) * 20),
                                int(style.get("color", "0"))))  # fmt: skip
        text += style.text or ""
    _property(out, _TEXT, struct.pack("<H", len(runs)) + b"".join(runs)
              + text.replace("\n", "\r").encode("cp1252", "replace"))  # fmt: skip
