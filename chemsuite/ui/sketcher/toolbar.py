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

"""The sketcher's tool bar: one checkable button per tool, icons drawn to follow the theme.

Every icon shares one style: a 20-unit grid with the drawing kept inside 3..17, a 1.6-unit
round-capped stroke in the button text color, and one font (the system UI font, semi-bold,
12 px) for every element label, so C and Cl sit at the same size and weight. Buttons are all
the same square size with the same rounded hover and checked backgrounds.
"""

from __future__ import annotations

import math
from collections.abc import Callable

from PySide6.QtCore import QEvent, QPointF, QRectF, QSize, Qt, Signal
from PySide6.QtGui import (
    QColor,
    QFont,
    QFontDatabase,
    QIcon,
    QPainter,
    QPainterPath,
    QPen,
    QPixmap,
    QPolygonF,
)
from PySide6.QtWidgets import (
    QButtonGroup,
    QHBoxLayout,
    QMenu,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from chemsuite.chem.sketch.model import Order, Stereo
from chemsuite.chem.sketch.shapes import BRACKETS, TITLES, Kind, Shape
from chemsuite.chem.sketch.templates import RING_BAR
from chemsuite.ui.sketcher import annotation_tools, tools
from chemsuite.ui.sketcher.drawing import outline_path

GRID = 20.0
STROKE = 1.6
BUTTON = 30  # px, every tool button
LABEL_PX = 12
BUTTON_STYLE = (
    "QToolButton { border: 1px solid transparent; border-radius: 6px; padding: 0; }"
    " QToolButton:hover { background: palette(midlight); }"
    " QToolButton:checked { background: palette(highlight); border-color: palette(highlight); }"
    " QToolButton::menu-indicator { image: none; }"
)


def _line(p: QPainter, n: int, gap: float = 4.0) -> None:
    for i in range(n):
        off = (i - (n - 1) / 2) * gap
        p.drawLine(QPointF(4, 15 + off), QPointF(16, 5 + off))


def _dative(p: QPainter) -> None:
    p.drawLine(QPointF(4, 15), QPointF(12, 8.33))
    p.setBrush(p.pen().color())
    p.drawPolygon(QPolygonF([QPointF(16.5, 4.6), QPointF(13.6, 10.2), QPointF(10.4, 6.4)]))


def _wedge(p: QPainter) -> None:
    p.setBrush(p.pen().color())
    p.drawPolygon(QPolygonF([QPointF(4, 16), QPointF(15, 3), QPointF(17.5, 6)]))


def _hash(p: QPainter) -> None:
    for i in range(1, 6):
        t = i / 5
        cx, cy = 4 + 12 * t, 16 - 11.5 * t
        h = 2.0 * t
        p.drawLine(QPointF(cx - h, cy - h), QPointF(cx + h, cy + h))


def _wavy(p: QPainter) -> None:
    path = QPainterPath(QPointF(3, 15))
    for i in range(4):
        x = 3 + i * 3.5
        path.quadTo(
            QPointF(x + 1.75, 15 - i * 3 - 3 + (2.5 if i % 2 else -2.5)),
            QPointF(x + 3.5, 15 - (i + 1) * 3),
        )
    p.drawPath(path)


def _chain(p: QPainter) -> None:
    path = QPainterPath(QPointF(2, 13))
    for x, y in ((7, 7), (12, 13), (17, 7)):
        path.lineTo(QPointF(x, y))
    p.drawPath(path)


def _select(p: QPainter) -> None:
    p.setBrush(p.pen().color())
    p.drawPolygon(
        QPolygonF([QPointF(5, 3), QPointF(5, 16), QPointF(8.5, 12.5), QPointF(11, 17.5),
                   QPointF(13, 16.5), QPointF(10.5, 11.5), QPointF(15, 11)])
    )  # fmt: skip


def _lasso(p: QPainter) -> None:
    path = QPainterPath(QPointF(6, 15.5))
    path.cubicTo(QPointF(1, 12), QPointF(2, 3.5), QPointF(10, 3.5))
    path.cubicTo(QPointF(18, 3.5), QPointF(19, 11), QPointF(11, 12))
    path.cubicTo(QPointF(8, 12.3), QPointF(6.5, 13.5), QPointF(6, 15.5))
    path.lineTo(QPointF(7.5, 18))
    p.drawPath(path)


def _erase(p: QPainter) -> None:
    p.drawRoundedRect(QRectF(4, 6, 12, 8), 2, 2)
    p.drawLine(QPointF(9, 6), QPointF(9, 14))


def _arrow(p: QPainter) -> None:
    p.drawLine(QPointF(2.5, 10), QPointF(17, 10))
    p.drawLine(QPointF(17, 10), QPointF(13, 7))
    p.drawLine(QPointF(17, 10), QPointF(13, 13))


def _rxn_plus(p: QPainter) -> None:
    p.drawLine(QPointF(10, 4.5), QPointF(10, 15.5))
    p.drawLine(QPointF(4.5, 10), QPointF(15.5, 10))


def _map(p: QPainter) -> None:
    p.drawEllipse(QPointF(5, 13), 2.2, 2.2)
    p.drawEllipse(QPointF(15, 7), 2.2, 2.2)
    pen = QPen(p.pen())
    pen.setStyle(Qt.PenStyle.DashLine)
    pen.setDashPattern([1.5, 1.5])
    p.setPen(pen)
    p.drawLine(QPointF(7, 12), QPointF(13, 8))


def _text_tool(p: QPainter) -> None:
    for a, b in (((4.5, 4), (15.5, 4)), ((4.5, 4), (4.5, 6)), ((15.5, 4), (15.5, 6)),
                 ((10, 4), (10, 16)), ((8, 16), (12, 16))):  # fmt: skip
        p.drawLine(QPointF(*a), QPointF(*b))


def _curved(half: bool) -> Callable[[QPainter], None]:
    def draw(p: QPainter) -> None:
        path = QPainterPath(QPointF(3.5, 15))
        path.cubicTo(QPointF(4, 4), QPointF(15, 3), QPointF(16, 12))
        p.drawPath(path)
        p.setBrush(p.pen().color())
        corners = [QPointF(16.2, 16), QPointF(18.2, 10.5), QPointF(16, 11.6)]
        p.drawPolygon(QPolygonF(corners if half else [*corners, QPointF(13.6, 11)]))

    return draw


def _lone_pair(p: QPainter) -> None:
    p.drawLine(QPointF(3, 17), QPointF(7.5, 12.5))
    p.setBrush(p.pen().color())
    for spot in (QPointF(10, 6.5), QPointF(14, 10.5)):
        p.drawEllipse(spot, 1.1, 1.1)


def _shape(kind: Kind, dashed: bool = False) -> Callable[[QPainter], None]:
    """The shape itself, as the tool draws it."""
    ends = ((0.35, 0.35), (1.65, 1.65)) if kind is Kind.LINE else ((0.3, 0.45), (1.7, 1.55))
    if kind in BRACKETS:
        ends = ((0.4, 0.3), (1.6, 1.7))
    outlines = Shape.between(*ends, kind, dashed).outlines()

    def draw(p: QPainter) -> None:
        if dashed:
            pen = QPen(p.pen())
            pen.setCapStyle(Qt.PenCapStyle.FlatCap)
            pen.setDashPattern([1.6, 1.4])
            p.setPen(pen)
        for line in outlines:
            p.drawPath(outline_path(lambda q: QPointF(10 * q[0], 20 - 10 * q[1]), line))

    return draw


def label_font() -> QFont:
    font = QFont(QFontDatabase.systemFont(QFontDatabase.SystemFont.GeneralFont))
    font.setPixelSize(LABEL_PX)
    font.setWeight(QFont.Weight.DemiBold)
    font.setHintingPreference(QFont.HintingPreference.PreferNoHinting)
    return font


def _text(text: str) -> Callable[[QPainter], None]:
    def draw(p: QPainter) -> None:
        p.setFont(label_font())
        p.drawText(QRectF(0, 0, GRID, GRID), Qt.AlignmentFlag.AlignCenter, text)

    return draw


def _library(p: QPainter) -> None:
    """A small hexagon beside a stack of three more: the template library."""
    r = 4.2
    for cx, cy in ((7.0, 10.0),):
        points = [
            QPointF(cx + r * math.cos(math.pi / 6 + k * math.pi / 3),
                    cy + r * math.sin(math.pi / 6 + k * math.pi / 3))
            for k in range(6)
        ]  # fmt: skip
        for a, b in zip(points, points[1:] + points[:1], strict=True):
            p.drawLine(a, b)
    for y in (5.5, 10.0, 14.5):
        p.drawLine(QPointF(13.5, y), QPointF(17.0, y))


def _charge(sign: int) -> Callable[[QPainter], None]:
    """A circled plus or minus, drawn as strokes like the other tools."""

    def draw(p: QPainter) -> None:
        p.drawEllipse(QPointF(10, 10), 6.5, 6.5)
        p.drawLine(QPointF(7, 10), QPointF(13, 10))
        if sign > 0:
            p.drawLine(QPointF(10, 7), QPointF(10, 13))

    return draw


def icon(draw: Callable[[QPainter], None], color: QColor) -> QIcon:
    return QIcon(_pixmap(draw, color))


def _pixmap(draw: Callable[[QPainter], None], color: QColor) -> QPixmap:
    pixmap = QPixmap(int(GRID * 2), int(GRID * 2))
    pixmap.setDevicePixelRatio(2)
    pixmap.fill(Qt.GlobalColor.transparent)
    p = QPainter(pixmap)
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    pen = QPen(color, STROKE)
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
    p.setPen(pen)
    draw(p)
    p.end()
    return pixmap


#: (key, tooltip, icon, tool factory). Shortcuts in the tooltips are the hover keys.
TOOLS: list[tuple[str, str, Callable[[QPainter], None], Callable[[], tools.Tool]]] = [
    ("select", "Select and move; drag the handle to rotate (Esc)", _select, tools.SelectTool),
    ("lasso", "Lasso select: draw round atoms to select them", _lasso,
     lambda: tools.SelectTool(lasso=True)),
    ("erase", "Erase (Delete)", _erase, tools.EraseTool),
    ("single", "Single bond (1); click a bond to cycle", lambda p: _line(p, 1),
     lambda: tools.BondTool(Order.SINGLE)),
    ("double", "Double bond (2)", lambda p: _line(p, 2), lambda: tools.BondTool(Order.DOUBLE)),
    ("triple", "Triple bond (3)", lambda p: _line(p, 3, 3.5), lambda: tools.BondTool(Order.TRIPLE)),
    ("dative", "Dative bond: drag from the donor to the metal; click a bond to turn it round",
     _dative, lambda: tools.BondTool(Order.DATIVE)),
    ("wedge", "Wedge: towards the viewer (w over a bond, 4 over an atom)", _wedge,
     lambda: tools.BondTool(Order.SINGLE, Stereo.WEDGE)),
    ("hash", "Hash: away from the viewer (h over a bond, 5 over an atom)", _hash,
     lambda: tools.BondTool(Order.SINGLE, Stereo.HASH)),
    ("wavy", "Wavy: unknown configuration (y over a bond)", _wavy,
     lambda: tools.BondTool(Order.SINGLE, Stereo.EITHER)),
    ("chain", "Chain: drag to draw a zig-zag chain (Shift+X)", _chain, tools.ChainTool),
    ("plus", "Charge + (+)", _charge(+1), lambda: tools.ChargeTool(+1)),
    ("minus", "Charge − (-)", _charge(-1), lambda: tools.ChargeTool(-1)),
    ("arrow", "Reaction arrow: drag from tail to head; right-click it for other arrows",
     _arrow, tools.ArrowTool),
    ("rxn-plus", "Reaction plus sign", _rxn_plus, tools.PlusTool),
    ("map", "Map atoms: drag from an atom to the same atom on the other side", _map,
     tools.MapTool),
    ("text", "Text: click to write; over or under a reaction arrow, its conditions", _text_tool,
     annotation_tools.TextTool),
    ("curved-arrow", "Curved arrow, two electrons: drag from a lone pair, bond or atom to where "
     "they go", _curved(False), annotation_tools.CurvedArrowTool),
    ("fishhook", "Fishhook arrow, one electron: drag from a bond or atom to where it goes",
     _curved(True), lambda: annotation_tools.CurvedArrowTool(half=True)),
    ("lone-pair", "Lone pair: click an atom", _lone_pair, annotation_tools.LonePairTool),
]  # fmt: skip


def _ring(size: int, aromatic: bool) -> Callable[[QPainter], None]:
    def draw(p: QPainter) -> None:
        r = 7.0 if size > 4 else 7.5
        pts = [
            QPointF(10 + r * math.cos(math.pi / 2 + 2 * math.pi * i / size),
                    10 - r * math.sin(math.pi / 2 + 2 * math.pi * i / size))
            for i in range(size)
        ]  # fmt: skip
        p.drawPolygon(QPolygonF(pts))
        if aromatic:
            p.drawEllipse(QPointF(10, 10), r * 0.55, r * 0.55)

    return draw


ATOMS = ("C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "H")
ATOM_KEYS = {"C": "c", "N": "n", "O": "o", "S": "s", "P": "p", "F": "f", "Cl": "l", "Br": "b",
             "I": "i", "H": "h"}  # fmt: skip


#: Buttons that open a menu: key -> (tooltip, the kinds in it)
SHAPE_MENUS = {
    "bracket": ("Brackets: drag from corner to corner, or click a molecule", BRACKETS),
    "shape": ("Lines and shapes: drag from corner to corner, or click a molecule for a frame",
              (Kind.LINE, Kind.RECTANGLE, Kind.ROUNDED, Kind.ELLIPSE)),
}  # fmt: skip


#: R-group and wildcard buttons under the elements (label, tooltip)
QUERY_TOOLS = (
    ("R", "R-group: each new one takes the next number (R1, R2, …)"),
    ("A", "Any atom except hydrogen (A); more queries in the atom's right-click menu"),
)


def tool_key(tool: tools.Tool) -> str:
    """The toolbar key of a tool instance (used to check the matching button)."""
    if isinstance(tool, tools.AtomTool):
        return f"atom:{tool.label}"
    if isinstance(tool, tools.BondTool):
        if tool.stereo is Stereo.WEDGE:
            return "wedge"
        if tool.stereo is Stereo.HASH:
            return "hash"
        if tool.stereo is Stereo.EITHER:
            return "wavy"
        return {
            Order.SINGLE: "single",
            Order.DOUBLE: "double",
            Order.TRIPLE: "triple",
            Order.DATIVE: "dative",
        }.get(tool.order, "")
    if isinstance(tool, tools.TemplateTool):
        return f"template:{tool.template.name}"
    if isinstance(tool, tools.ChargeTool):
        return "plus" if tool.delta > 0 else "minus"
    if isinstance(tool, annotation_tools.CurvedArrowTool | annotation_tools.ShapeTool):
        return tool.name
    if isinstance(tool, tools.SelectTool):
        return "lasso" if tool.lasso else "select"
    return {
        tools.EraseTool: "erase",
        tools.ChainTool: "chain",
        tools.ArrowTool: "arrow",
        tools.PlusTool: "rxn-plus",
        tools.MapTool: "map",
        annotation_tools.TextTool: "text",
        annotation_tools.LonePairTool: "lone-pair",
    }.get(type(tool), "")


class SketchToolBar(QWidget):
    """The tool buttons, in three strips as in Ketcher: drawing tools (``top``), rings
    (``bottom``) and elements (``side``, a column). One exclusive group spans them all;
    ``picked`` carries a new tool instance."""

    picked = Signal(object)
    library_requested = Signal()  # the ring bar's last button: the template library
    elements_requested = Signal()  # the button under the elements: the periodic table

    def __init__(self, parent: QWidget | None = None):
        super().__init__(parent)
        self.group = QButtonGroup(self)
        self.group.setExclusive(True)
        self.buttons: dict[str, QToolButton] = {}
        self._factories: dict[str, Callable[[], tools.Tool]] = {}
        self._draws: dict[str, Callable[[QPainter], None]] = {}
        self.top, self.bottom, self.side = QWidget(), QWidget(), QWidget()
        strips = (QHBoxLayout(self.top), QHBoxLayout(self.bottom), QVBoxLayout(self.side))
        for strip in strips:
            strip.setContentsMargins(0, 0, 0, 0)
            strip.setSpacing(3)
        top, bottom, side = strips
        for key, tip, draw, factory in TOOLS:
            self._add(top, key, tip, draw, factory)
            if key in ("erase", "dative", "wavy", "chain", "minus", "map"):
                top.addSpacing(10)
        for key, (tip, kinds) in SHAPE_MENUS.items():
            self._add(top, key, tip, _shape(kinds[-1]), None)
            self._shape_menu(self.buttons[key], kinds)
        top.addStretch(1)
        for template in RING_BAR:
            self._add(
                bottom,
                f"template:{template.name}",
                f"{template.name} (t cycles the rings)",
                _ring(len(template.atoms), template.aromatic),
                lambda t=template: tools.TemplateTool(t),
            )
        bottom.addSpacing(10)
        self._add(
            bottom,
            "library",
            "Template Library: rings and ring systems (Shift+T)",
            _library,
            None,
            self.library_requested,
        )
        bottom.addStretch(1)
        for symbol in ATOMS:
            self._add(
                side,
                f"atom:{symbol}",
                f"{symbol} ({ATOM_KEYS[symbol]} over an atom)",
                _text(symbol),
                lambda s=symbol: tools.AtomTool(s),
            )
        self._add(
            side,
            "elements",
            "Periodic Table: any other element",
            _text("…"),
            None,
            self.elements_requested,
        )
        side.addSpacing(10)
        for symbol, tip in QUERY_TOOLS:
            self._add(
                side, f"atom:{symbol}", tip, _text(symbol), lambda s=symbol: tools.AtomTool(s)
            )
        side.addStretch(1)
        self.buttons["select"].setChecked(True)

    def _add(self, layout, key, tip, draw, factory, opens=None) -> None:
        button = QToolButton()
        button.setCheckable(True)
        button.setAutoRaise(True)
        button.setFixedSize(BUTTON, BUTTON)
        button.setStyleSheet(BUTTON_STYLE)
        button.setToolTip(tip)
        button.setIconSize(QSize(int(GRID), int(GRID)))
        button.setObjectName(f"sketch-tool-{key}")
        if opens is not None:  # a window rather than picking a tool directly
            button.clicked.connect(lambda _c=False: opens.emit())
        else:
            button.clicked.connect(lambda _c=False, k=key: self.picked.emit(self._factories[k]()))
        self.group.addButton(button)
        layout.addWidget(button)
        self.buttons[key] = button
        self._factories[key] = factory
        self._draws[key] = draw
        self._paint_icons_for(button, key)

    def _shape_menu(self, button: QToolButton, kinds: tuple[Kind, ...]) -> None:
        menu = QMenu(button)
        for dashed in (False, True):
            for kind in kinds:
                if dashed and kind in BRACKETS:
                    continue
                title = f"Dashed {TITLES[kind]}" if dashed else TITLES[kind]
                act = menu.addAction(title)
                act.setIcon(icon(_shape(kind, dashed), self.palette().text().color()))
                act.triggered.connect(
                    lambda _c=False, k=kind, d=dashed: self.picked.emit(
                        annotation_tools.ShapeTool(k, d)
                    )
                )
        button.setMenu(menu)
        button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)

    def _paint_icons_for(self, button: QToolButton, key: str) -> None:
        palette = self.palette()
        normal = _pixmap(self._draws[key], palette.buttonText().color())
        on = _pixmap(self._draws[key], palette.highlightedText().color())
        both = QIcon()
        for mode in (QIcon.Mode.Normal, QIcon.Mode.Active):
            both.addPixmap(normal, mode, QIcon.State.Off)
            both.addPixmap(on, mode, QIcon.State.On)
        button.setIcon(both)

    def show_tool(self, tool: tools.Tool) -> None:
        button = self.buttons.get(tool_key(tool))
        if button is None and isinstance(tool, tools.TemplateTool):
            button = self.buttons["library"]  # a library template, or one of the user's own
        if button is None and isinstance(tool, tools.AtomTool):  # an element without a button
            button = self.buttons["elements"]
        if isinstance(tool, annotation_tools.ShapeTool):  # its button shows the one in use
            self._draws[tool.name] = _shape(tool.kind, tool.dashed)
            self._paint_icons_for(self.buttons[tool.name], tool.name)
        if button is not None:
            button.setChecked(True)

    def changeEvent(self, event) -> None:
        if event.type() == QEvent.Type.PaletteChange:
            for key, button in self.buttons.items():
                self._paint_icons_for(button, key)
        super().changeEvent(event)
