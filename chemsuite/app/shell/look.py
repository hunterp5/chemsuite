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
"""How chemsuite draws its controls: one flat look on every OS.

:class:`LookStyle` sits on Fusion and draws the parts Fusion shades (buttons, fields, menus'
arrows, check boxes, headers, scroll bars) flat, all from the palette, so Light, Dark, Groovy
and custom themes share it. The System theme does not use it: that keeps the platform's own
controls (:class:`PolishStyle` alone).

Measurements are :data:`CONTROL_HEIGHT` and :data:`RADIUS`; the colors a palette has no role
for (borders, a pale selection, warnings) are worked out from it by the functions below, so
nothing else in the app picks its own.
"""

from __future__ import annotations

from PySide6.QtCore import QPointF, QRect, QRectF, Qt
from PySide6.QtGui import QColor, QPainter, QPalette, QPen, QPolygonF
from PySide6.QtWidgets import (
    QAbstractScrollArea,
    QAbstractSpinBox,
    QComboBox,
    QFrame,
    QHeaderView,
    QLineEdit,
    QProxyStyle,
    QPushButton,
    QStyle,
    QStyleOptionHeader,
    QStyleOptionViewItem,
    QTableView,
)

Role = QPalette.ColorRole
_Primitive = QStyle.PrimitiveElement
_Control = QStyle.ControlElement
_Complex = QStyle.ComplexControl
_Sub = QStyle.SubControl
_Contents = QStyle.ContentsType
_Metric = QStyle.PixelMetric
_State = QStyle.StateFlag

#: every button, menu, number box and text box is this high (more only with a large font)
CONTROL_HEIGHT = 26
#: the corners of buttons and fields
RADIUS = 3
#: between a table cell's edge and its text, in the cells and their header alike
CELL_PADDING = 8
SCROLL_BAR = 12
INDICATOR = 14
#: the accent mark at the left of a selected row
SELECTION_EDGE = 3


# -- colors worked out from a palette -------------------------------------------------------------
def blend(a: QColor, b: QColor, part: float) -> QColor:
    """*part* of the way from *a* to *b*."""
    return QColor(
        round(a.red() + (b.red() - a.red()) * part),
        round(a.green() + (b.green() - a.green()) * part),
        round(a.blue() + (b.blue() - a.blue()) * part),
    )


def is_dark(palette: QPalette) -> bool:
    return palette.color(Role.Base).lightness() < 128


def border(palette: QPalette, enabled: bool = True) -> QColor:
    """The edge of a button or field."""
    part = 0.28 if enabled else 0.14
    return blend(palette.color(Role.Window), palette.color(Role.WindowText), part)


def selection_tint(palette: QPalette) -> QColor:
    """Behind selected cells: pale enough that a structure's atom colors stay readable."""
    part = 0.42 if is_dark(palette) else 0.18
    return blend(palette.color(Role.Base), palette.color(Role.Highlight), part)


def header_fill(palette: QPalette) -> QColor:
    return blend(palette.color(Role.Window), palette.color(Role.WindowText), 0.05)


def mark_primary(button: QPushButton) -> None:
    """Draw *button* as its dialog's main action."""
    button.setStyleSheet(
        "QPushButton { background: palette(highlight); color: palette(highlighted-text);"
        f" border: 1px solid palette(highlight); border-radius: {RADIUS}px;"
        " padding: 0 14px; font-weight: 600; }"
        " QPushButton:disabled { background: palette(window); color: palette(dark);"
        " border-color: palette(mid); }"
    )
    button.setFixedHeight(control_height())
    button.setMinimumWidth(80)  # as the plain buttons beside it


def warning_color(palette: QPalette) -> QColor:
    """Text saying what must be fixed: 4.5:1 or better on the Light and Dark windows."""
    return QColor(227, 168, 87) if is_dark(palette) else QColor(138, 79, 0)


def error_color(palette: QPalette) -> QColor:
    """What is wrong and marked where it is: an invalid field's edge, an atom's bad valence."""
    return QColor(255, 107, 107) if is_dark(palette) else QColor(211, 47, 47)


def success_color(palette: QPalette) -> QColor:
    """What is found or done, where it is told from what is not."""
    return QColor(102, 187, 106) if is_dark(palette) else QColor(46, 125, 50)


def invalid_edge(palette: QPalette) -> str:
    """The style of a field whose text cannot be used."""
    return f"border: 1px solid {error_color(palette).name()}; border-radius: {RADIUS}px"


def control_height() -> int:
    """The height of a field in the style now in use (the System theme's are its own)."""
    return QComboBox().sizeHint().height()


# -- drawing --------------------------------------------------------------------------------------
def _box(p: QPainter, rect: QRect, fill: QColor, edge: QColor, radius: float = RADIUS) -> None:
    p.save()
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    p.setPen(QPen(edge, 1))
    p.setBrush(fill)
    p.drawRoundedRect(QRectF(rect).adjusted(0.5, 0.5, -0.5, -0.5), radius, radius)
    p.restore()


def _lines(p: QPainter, color: QColor, width: float, points: list[tuple[float, float]]) -> None:
    p.save()
    p.setRenderHint(QPainter.RenderHint.Antialiasing)
    pen = QPen(color, width)
    pen.setCapStyle(Qt.PenCapStyle.RoundCap)
    pen.setJoinStyle(Qt.PenJoinStyle.RoundJoin)
    p.setPen(pen)
    p.drawPolyline(QPolygonF([QPointF(x, y) for x, y in points]))
    p.restore()


def _down(p: QPainter, x: float, y: float, w: float, color: QColor) -> None:
    _lines(p, color, 1.4, [(x - w, y - w / 2), (x, y + w / 2), (x + w, y - w / 2)])


def _up(p: QPainter, x: float, y: float, w: float, color: QColor) -> None:
    _lines(p, color, 1.4, [(x - w, y + w / 2), (x, y - w / 2), (x + w, y + w / 2)])


def _right(p: QPainter, x: float, y: float, w: float, color: QColor) -> None:
    _lines(p, color, 1.4, [(x - w / 2, y - w), (x + w / 2, y), (x - w / 2, y + w)])


#: what a header section is drawn as (Qt draws a section and its label separately)
_HEADER_PARTS = (_Control.CE_Header, _Control.CE_HeaderSection, _Control.CE_HeaderLabel)


def _lit(option, widget) -> bool:
    """Whether a header marks this section as touched by the selection."""
    if widget is None:
        return False
    sections = widget.property("highlighted_sections")
    return bool(sections) and option.section in sections


class PolishStyle(QProxyStyle):
    """App-wide details on top of the platform's own style.

    Horizontal headers whose text Qt would center by default are left-aligned, as in native
    macOS tables; a header that asks for an alignment of its own keeps it.

    A header listing sections in its ``highlighted_sections`` property draws them highlighted,
    as Qt's own section highlighting would (which the table turns off: it is slow on large
    tables).
    """

    def drawControl(self, element, option, painter, widget=None) -> None:
        if element not in _HEADER_PARTS or not isinstance(option, QStyleOptionHeader):
            super().drawControl(element, option, painter, widget)
            return
        lit = _lit(option, widget)
        if lit:
            option = QStyleOptionHeader(option)
            option.state |= _State.State_On
        if (
            element == _Control.CE_HeaderLabel
            and option.orientation == Qt.Orientation.Horizontal
            and option.textAlignment & Qt.AlignmentFlag.AlignHCenter
        ):
            option = QStyleOptionHeader(option)
            option.textAlignment = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
        if not (lit and element == _Control.CE_HeaderLabel):
            super().drawControl(element, option, painter, widget)
            return
        painter.save()
        font = painter.font()
        font.setBold(True)  # as QHeaderView marks a highlighted section
        painter.setFont(font)
        try:
            super().drawControl(element, option, painter, widget)
        finally:
            painter.restore()


class LookStyle(PolishStyle):
    """chemsuite's own controls, flat and of one height (see the module notes)."""

    def __init__(self) -> None:
        super().__init__("Fusion")

    # -- sizes ------------------------------------------------------------------------------
    def pixelMetric(self, metric, option=None, widget=None) -> int:
        if metric not in _METRICS:  # most calls, several for every cell painted
            return super().pixelMetric(metric, option, widget)
        if metric == _Metric.PM_ScrollBarExtent:
            return SCROLL_BAR
        if metric == _Metric.PM_FocusFrameHMargin and isinstance(widget, QTableView):
            return CELL_PADDING - 1  # Qt adds one
        if metric == _Metric.PM_HeaderMargin and isinstance(widget, QHeaderView):
            return CELL_PADDING if widget.orientation() == Qt.Orientation.Horizontal else 4
        if metric in _INDICATOR_SIZES:
            return INDICATOR
        return super().pixelMetric(metric, option, widget)

    def sizeFromContents(self, kind, option, size, widget=None):
        result = super().sizeFromContents(kind, option, size, widget)
        if kind == _Contents.CT_ComboBox:
            result.setWidth(result.width() + 2)  # the text's margin, wider than Fusion's
        if kind in _CONTROLS:
            # Fusion's own heights differ by a pixel or two between kinds: only a large font
            # needs more than the one height
            tall = option.fontMetrics.height() + 8 if option is not None else 0
            result.setHeight(max(CONTROL_HEIGHT, tall))
        elif (
            kind == _Contents.CT_HeaderSection
            and isinstance(widget, QHeaderView)
            and widget.orientation() == Qt.Orientation.Horizontal
        ):
            # one row with the title bars of the panes beside it
            result.setHeight(max(CONTROL_HEIGHT, option.fontMetrics.height() + 8))
        return result

    # -- plain parts ------------------------------------------------------------------------
    def drawPrimitive(self, element, option, painter, widget=None) -> None:
        draw = _PRIMITIVES.get(element)
        if draw is None or not draw(option, painter, widget):
            super().drawPrimitive(element, option, painter, widget)

    def drawControl(self, element, option, painter, widget=None) -> None:
        if element == _Control.CE_ItemViewItem and option.state & _State.State_Selected:
            _selected_item(option, painter, widget, super().drawControl)
        elif element == _Control.CE_HeaderSection and isinstance(option, QStyleOptionHeader):
            _header_section(option, painter)
        elif element == _Control.CE_ShapedFrame and _is_rule(widget):
            _rule(option, painter, widget)
        else:
            super().drawControl(element, option, painter, widget)

    # -- fields with arrows, and scroll bars --------------------------------------------------
    def drawComplexControl(self, control, option, painter, widget=None) -> None:
        palette = option.palette
        enabled = bool(option.state & _State.State_Enabled)
        ink = blend(palette.color(Role.Window), palette.color(Role.WindowText), 0.7)
        if not enabled:
            ink = border(palette)
        rect = option.rect
        middle = rect.center().y() + 0.5
        if control == _Complex.CC_ComboBox:
            if not option.frame:
                painter.fillRect(rect, palette.color(Role.Base))
            else:
                typed = option.editable  # a field with a menu: one ground from edge to edge
                fill = _field_fill(option) if typed else _button_fill(option)
                _box(painter, rect, fill, _edge(option))
            _down(painter, rect.right() - 11, middle, 3.5, ink)
        elif control == _Complex.CC_SpinBox:
            if option.frame:
                _box(painter, rect, _field_fill(option), _edge(option))
            else:
                painter.fillRect(rect, _field_fill(option))
            if _has_arrows(option):
                _up(painter, rect.right() - 10, middle - 4.5, 3, ink)
                _down(painter, rect.right() - 10, middle + 4.5, 3, ink)
        elif control == _Complex.CC_ScrollBar:
            painter.fillRect(rect, palette.color(Role.Window))
            if option.maximum > option.minimum:
                thumb = self.subControlRect(control, option, _Sub.SC_ScrollBarSlider, widget)
                held = option.state & (_State.State_Sunken | _State.State_MouseOver)
                part = 0.45 if held else 0.28
                fill = blend(palette.color(Role.Window), palette.color(Role.WindowText), part)
                flat = option.orientation == Qt.Orientation.Horizontal
                thumb = thumb.adjusted(0, 3, 0, -3) if flat else thumb.adjusted(3, 0, -3, 0)
                _box(painter, thumb, fill, fill)
        else:
            super().drawComplexControl(control, option, painter, widget)

    def subControlRect(self, control, option, part, widget=None) -> QRect:
        rect = option.rect
        if control == _Complex.CC_ScrollBar:
            return _scroll_part(option, part)
        if control == _Complex.CC_SpinBox:
            half = rect.height() // 2
            if part == _Sub.SC_SpinBoxUp:
                return QRect(rect.right() - 19, rect.top(), 19, half)
            if part == _Sub.SC_SpinBoxDown:
                return QRect(rect.right() - 19, rect.top() + half, 19, rect.height() - half)
            if part == _Sub.SC_SpinBoxEditField:
                return rect.adjusted(5, 1, -21 if _has_arrows(option) else -5, -1)
        if control == _Complex.CC_ComboBox and part == _Sub.SC_ComboBoxEditField:
            return rect.adjusted(6, 1, -21, -1)
        return super().subControlRect(control, option, part, widget)

    def subElementRect(self, element, option, widget=None) -> QRect:
        if (
            element == QStyle.SubElement.SE_LineEditContents
            and isinstance(widget, QLineEdit)
            and widget.hasFrame()
        ):
            return option.rect.adjusted(5, 1, -5, -1)
        rect = super().subElementRect(element, option, widget)
        if element == QStyle.SubElement.SE_HeaderLabel:
            # the padding is for the sides only: above and below it would cut the letters
            rect.setTop(option.rect.top())
            rect.setBottom(option.rect.bottom())
        return rect


_CONTROLS = {
    _Contents.CT_ComboBox,
    _Contents.CT_LineEdit,
    _Contents.CT_SpinBox,
    _Contents.CT_PushButton,
}
_INDICATOR_SIZES = {
    _Metric.PM_IndicatorWidth,
    _Metric.PM_IndicatorHeight,
    _Metric.PM_ExclusiveIndicatorWidth,
    _Metric.PM_ExclusiveIndicatorHeight,
}

#: the sizes this style has a say in
_METRICS = _INDICATOR_SIZES | {
    _Metric.PM_ScrollBarExtent,
    _Metric.PM_FocusFrameHMargin,
    _Metric.PM_HeaderMargin,
}


def _field_fill(option) -> QColor:
    enabled = option.state & _State.State_Enabled
    return option.palette.color(Role.Base if enabled else Role.Window)


def _button_fill(option) -> QColor:
    palette, state = option.palette, option.state
    if not state & _State.State_Enabled:
        return palette.color(Role.Window)
    part = 0.0
    if state & (_State.State_Sunken | _State.State_On):
        part = 0.14
    elif state & _State.State_MouseOver:
        part = 0.05
    return blend(palette.color(Role.Button), palette.color(Role.ButtonText), part)


def _has_arrows(option) -> bool:
    return option.buttonSymbols != QAbstractSpinBox.ButtonSymbols.NoButtons


def _edge(option) -> QColor:
    enabled = bool(option.state & _State.State_Enabled)
    if enabled and option.state & _State.State_HasFocus:
        return option.palette.color(Role.Highlight)
    return border(option.palette, enabled)


def _scroll_part(option, part) -> QRect:
    """A scroll bar without arrow buttons: the thumb, and the track either side of it."""
    rect = option.rect
    flat = option.orientation == Qt.Orientation.Horizontal
    length = rect.width() if flat else rect.height()
    span = option.maximum - option.minimum
    thumb = length
    if span > 0:
        share = option.pageStep / (span + option.pageStep) if option.pageStep > 0 else 0.0
        thumb = min(length, max(28, int(length * share)))
    at = QStyle.sliderPositionFromValue(
        option.minimum, option.maximum, option.sliderPosition, length - thumb, option.upsideDown
    )
    if part == _Sub.SC_ScrollBarSlider:
        start, size = at, thumb
    elif part == _Sub.SC_ScrollBarSubPage:
        start, size = 0, at
    elif part == _Sub.SC_ScrollBarAddPage:
        start, size = at + thumb, length - at - thumb
    elif part == _Sub.SC_ScrollBarGroove:
        start, size = 0, length
    else:
        return QRect()
    if flat:
        return QRect(rect.x() + start, rect.y(), size, rect.height())
    return QRect(rect.x(), rect.y() + start, rect.width(), size)


# -- primitives: each says whether it drew (False: Fusion does) ----------------------------------
def _line_edit(option, painter: QPainter, widget) -> bool:
    if isinstance(widget, QLineEdit) and widget.hasFrame():
        _box(painter, option.rect, _field_fill(option), _edge(option))
    else:
        painter.fillRect(option.rect, _field_fill(option))
    return True


def _button(option, painter: QPainter, _widget) -> bool:
    _box(painter, option.rect, _button_fill(option), _edge(option))
    return True


def _check(option, painter: QPainter, _widget) -> bool:
    rect = QRect(0, 0, INDICATOR, INDICATOR)
    rect.moveCenter(option.rect.center())
    palette = option.palette
    enabled = bool(option.state & _State.State_Enabled)
    accent = palette.color(Role.Highlight) if enabled else border(palette)
    if not option.state & (_State.State_On | _State.State_NoChange):
        _box(painter, rect, _field_fill(option), border(palette, enabled), 2)
        return True
    _box(painter, rect, accent, accent, 2)
    x, y = rect.x(), rect.y()
    mark = [(3.4, 7.2), (6.0, 9.8), (10.6, 4.4)]
    if option.state & _State.State_NoChange:
        mark = [(4.0, 7.0), (10.0, 7.0)]
    ink = palette.color(Role.HighlightedText)
    _lines(painter, ink, 1.7, [(x + a, y + b) for a, b in mark])
    return True


def _radio(option, painter: QPainter, _widget) -> bool:
    rect = QRect(0, 0, INDICATOR, INDICATOR)
    rect.moveCenter(option.rect.center())
    palette = option.palette
    enabled = bool(option.state & _State.State_Enabled)
    accent = palette.color(Role.Highlight) if enabled else border(palette)
    if not option.state & _State.State_On:
        _box(painter, rect, _field_fill(option), border(palette, enabled), INDICATOR / 2)
        return True
    _box(painter, rect, accent, accent, INDICATOR / 2)
    ink = palette.color(Role.HighlightedText)
    _box(painter, rect.adjusted(4, 4, -4, -4), ink, ink, 3)
    return True


def _branch(option, painter: QPainter, _widget) -> bool:
    if option.state & _State.State_Children:
        center = option.rect.center()
        draw = _down if option.state & _State.State_Open else _right
        ink = blend(option.palette.color(Role.Base), option.palette.color(Role.Text), 0.7)
        draw(painter, center.x() + 0.5, center.y() + 0.5, 3.5, ink)
    return True


def _frame(option, painter: QPainter, widget) -> bool:
    if not isinstance(widget, QAbstractScrollArea):
        return False
    if widget.frameShape() != QFrame.Shape.NoFrame:
        painter.setPen(border(option.palette, False))
        painter.drawRect(option.rect.adjusted(0, 0, -1, -1))
    return True


_PRIMITIVES = {
    _Primitive.PE_PanelLineEdit: _line_edit,
    _Primitive.PE_PanelButtonCommand: _button,
    _Primitive.PE_IndicatorCheckBox: _check,
    _Primitive.PE_IndicatorItemViewItemCheck: _check,
    _Primitive.PE_IndicatorRadioButton: _radio,
    _Primitive.PE_IndicatorBranch: _branch,
    _Primitive.PE_Frame: _frame,
}


# -- controls -------------------------------------------------------------------------------------
def _is_rule(widget) -> bool:
    lines = (QFrame.Shape.HLine, QFrame.Shape.VLine)
    return isinstance(widget, QFrame) and widget.frameShape() in lines


def _rule(option, painter: QPainter, widget) -> None:
    rect, color = option.rect, option.palette.color(Role.Mid)
    if widget.frameShape() == QFrame.Shape.HLine:
        painter.fillRect(QRect(rect.x(), rect.center().y(), rect.width(), 1), color)
    else:
        painter.fillRect(QRect(rect.center().x(), rect.y(), 1, rect.height()), color)


def _header_section(option, painter: QPainter) -> None:
    rect, palette = option.rect, option.palette
    painter.fillRect(rect, header_fill(palette))
    line = palette.color(Role.Mid)
    if option.orientation == Qt.Orientation.Horizontal:
        painter.fillRect(QRect(rect.x(), rect.bottom(), rect.width(), 1), line)
        painter.fillRect(QRect(rect.right(), rect.y() + 6, 1, rect.height() - 12), line)
    else:
        painter.fillRect(QRect(rect.right(), rect.y(), 1, rect.height()), line)


#: the last palette asked about and its answer: a repaint asks the same for every cell
_selected: tuple[int, QPalette, QColor] | None = None


def _selected_palette(palette: QPalette) -> tuple[QPalette, QColor]:
    """*palette* with the pale selection in place of its accent, and that accent."""
    global _selected
    key = palette.cacheKey()
    if _selected is None or _selected[0] != key:
        accent = palette.color(Role.Highlight)
        pale = QPalette(palette)
        pale.setColor(Role.Highlight, selection_tint(palette))
        pale.setColor(Role.HighlightedText, palette.color(Role.Text))
        _selected = (key, pale, accent)
    return _selected[1], _selected[2]


def _selected_item(option, painter: QPainter, widget, draw) -> None:
    """A selected cell: the pale tint with the text's usual color, and an accent mark at the
    left of a table's first column."""
    palette, accent = _selected_palette(option.palette)
    option = QStyleOptionViewItem(option)
    option.palette = palette
    draw(_Control.CE_ItemViewItem, option, painter, widget)
    rect = option.rect
    if isinstance(widget, QTableView) and rect.x() + widget.horizontalHeader().offset() == 0:
        painter.fillRect(QRect(rect.x(), rect.y(), SELECTION_EDGE, rect.height()), accent)
