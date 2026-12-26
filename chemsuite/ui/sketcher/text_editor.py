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
"""Typing text on the drawing: a small editor over the canvas, with its faces on buttons above it.

It closes, and the text is kept, when anything else is clicked or with Ctrl+Enter (⌘Return);
Escape leaves the drawing as it was.
"""

from __future__ import annotations

from collections.abc import Iterable
from dataclasses import replace
from typing import TYPE_CHECKING

from PySide6.QtCore import QEvent, QPointF, QSize, Qt
from PySide6.QtGui import (
    QColor,
    QFont,
    QFontMetricsF,
    QKeySequence,
    QTextBlockFormat,
    QTextCharFormat,
    QTextCursor,
)
from PySide6.QtWidgets import QFrame, QHBoxLayout, QTextEdit, QToolButton, QVBoxLayout, QWidget

from chemsuite.chem.sketch import reaction
from chemsuite.chem.sketch.annotations import (
    BOLD,
    CENTER,
    ITALIC,
    LABEL,
    LEFT,
    SUB,
    SUPER,
    Run,
    Text,
    as_formula,
    joined,
)

if TYPE_CHECKING:
    from chemsuite.ui.sketcher.canvas import SketchCanvas

Point = tuple[float, float]
_ALIGNMENT = QTextCharFormat.VerticalAlignment
_KEYS = {
    BOLD: ("B", "Bold", "Ctrl+B"),
    ITALIC: ("I", "Italic", "Ctrl+I"),
    SUB: ("x₂", "Subscript", "Ctrl+="),
    SUPER: ("x²", "Superscript", "Ctrl++"),
}
_FORMULA_KEYS = "Ctrl+Shift+F"
_WIDEST = 420  # px, before the field scrolls


def _native(keys: str) -> str:
    return QKeySequence(keys).toString(QKeySequence.SequenceFormat.NativeText)


def _pressed(event) -> str:
    """The keys of an event, as :data:`_KEYS` writes them."""
    if event.modifiers() & Qt.KeyboardModifier.ControlModifier:
        typed = {Qt.Key.Key_Equal: "=", Qt.Key.Key_Plus: "+"}.get(event.key())
        if typed == "=" and event.modifiers() & Qt.KeyboardModifier.ShiftModifier:
            typed = "+"  # the same key on most keyboards
        if typed:
            return f"Ctrl+{typed}"
    return QKeySequence(event.keyCombination()).toString(QKeySequence.SequenceFormat.PortableText)


class _Field(QTextEdit):
    def __init__(self, editor: TextEditor):
        super().__init__(editor)
        self.editor = editor
        self.setAcceptRichText(False)
        self.setLineWrapMode(QTextEdit.LineWrapMode.NoWrap)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setVerticalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)

    def event(self, event) -> bool:
        if event.type() == QEvent.Type.ShortcutOverride and self._acts_on(event):
            event.accept()  # before the window takes Ctrl+Enter for Done, or Ctrl+I
            return True
        return super().event(event)

    def _acts_on(self, event) -> bool:
        keys = {k for *_rest, k in _KEYS.values()} | {_FORMULA_KEYS}
        enter = event.key() in (Qt.Key.Key_Return, Qt.Key.Key_Enter)
        control = bool(event.modifiers() & Qt.KeyboardModifier.ControlModifier)
        return event.key() == Qt.Key.Key_Escape or (enter and control) or _pressed(event) in keys

    def keyPressEvent(self, event) -> None:
        keys = _pressed(event)
        face = next((f for f, (*_rest, k) in _KEYS.items() if k == keys), "")
        if event.key() == Qt.Key.Key_Escape:
            self.editor.close_editor(keep=False)
        elif event.key() in (Qt.Key.Key_Return, Qt.Key.Key_Enter) and (
            event.modifiers() & Qt.KeyboardModifier.ControlModifier
        ):
            self.editor.close_editor()
        elif face:
            self.editor.toggle(face)
        elif keys == _FORMULA_KEYS:
            self.editor.make_formula()
        else:
            super().keyPressEvent(event)

    def focusOutEvent(self, event) -> None:
        super().focusOutEvent(event)
        if event.reason() not in (
            Qt.FocusReason.PopupFocusReason,  # its own right-click menu
            Qt.FocusReason.ActiveWindowFocusReason,
        ):
            self.editor.close_editor()


class TextEditor(QFrame):
    """The editor for the annotation *nid*, or for new text at *at*."""

    def __init__(self, canvas: SketchCanvas, nid: int | None, at: Point):
        super().__init__(canvas)
        self.canvas, self.nid, self.at = canvas, nid, at
        found = canvas.sketch.annotations.get(nid) if nid is not None else None
        self.old = found if isinstance(found, Text) else None
        self.note = self.old or self._new(at)
        self.setObjectName("sketch-text-editor")
        self.setAutoFillBackground(True)
        self.buttons: dict[str, QToolButton] = {}
        row = QHBoxLayout()
        row.setSpacing(2)
        for face, (sign, title, keys) in _KEYS.items():
            button = self._button(sign, f"{title} ({_native(keys)})")
            button.setCheckable(True)
            button.clicked.connect(lambda _c=False, f=face: self.toggle(f))
            self.buttons[face] = button
            row.addWidget(button)
        self.formula = self._button(
            "H₂O", f"Subscript the numbers in chemical formulas ({_native(_FORMULA_KEYS)})"
        )
        self.formula.clicked.connect(self.make_formula)
        row.addWidget(self.formula)
        row.addStretch(1)
        self.field = _Field(self)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(4, 4, 4, 4)
        layout.setSpacing(4)
        layout.addLayout(row)
        layout.addWidget(self.field)

        font = QFont(canvas.font())
        font.setPixelSize(max(11, round(canvas.label_px() * self.note.size / LABEL)))
        self.field.setFont(font)
        if self.note.color:
            self.field.setTextColor(QColor(self.note.color))
        self.set_runs(self.note.runs)
        self.field.moveCursor(QTextCursor.MoveOperation.End)
        if self.old is not None:
            self.field.selectAll()
        self.field.textChanged.connect(self._fit)
        self.field.cursorPositionChanged.connect(self._show_faces)
        self._fit()
        self._show_faces()

    def _new(self, at: Point) -> Text:
        return reaction.seat(self.canvas.sketch, Text(*at, ()), at)

    def _button(self, text: str, tip: str) -> QToolButton:
        button = QToolButton()
        button.setText(text)
        button.setToolTip(tip)
        button.setAutoRaise(True)
        button.setFocusPolicy(Qt.FocusPolicy.NoFocus)  # clicking it must not end the typing
        return button

    # -- runs and the field's text ---------------------------------------------------------------

    def runs(self) -> tuple[Run, ...]:
        out: list[Run] = []
        block = self.field.document().begin()
        while block.isValid():
            if out:
                out.append(("\n", out[-1][1]))  # in the face it ends, as it was written
            pieces = block.begin()
            out += [] if out else [("", "")]
            while not pieces.atEnd():
                piece = pieces.fragment()
                text = piece.text().replace("\u2028", "\n").replace("\u00a0", " ")
                out.append((text, _faces(piece.charFormat())))
                pieces += 1
            block = block.next()
        return joined(out)

    def set_runs(self, runs: Iterable[Run]) -> None:
        self.field.clear()
        cursor = self.field.textCursor()
        line = QTextBlockFormat()
        if self.note.align == CENTER:
            line.setAlignment(Qt.AlignmentFlag.AlignHCenter)
        cursor.setBlockFormat(line)
        for text, faces in runs:
            cursor.insertText(text, self._format(faces))
        cursor.setCharFormat(self._format(""))
        self.field.setTextCursor(cursor)

    def _format(self, faces: str) -> QTextCharFormat:
        out = QTextCharFormat()
        out.setFont(self.field.font())
        out.setFontWeight(QFont.Weight.Bold if BOLD in faces else QFont.Weight.Normal)
        out.setFontItalic(ITALIC in faces)
        side = {SUB: _ALIGNMENT.AlignSubScript, SUPER: _ALIGNMENT.AlignSuperScript}
        out.setVerticalAlignment(
            next((v for f, v in side.items() if f in faces), _ALIGNMENT.AlignNormal)
        )
        if self.note.color:
            out.setForeground(QColor(self.note.color))
        return out

    def toggle(self, face: str) -> None:
        """Turn a face on or off for what is selected, or for what is typed next."""
        now = set(_faces(self.field.currentCharFormat()))
        faces = now ^ {face}
        if face in (SUB, SUPER):  # one or the other
            faces -= {SUB, SUPER} - {face}
        self.field.mergeCurrentCharFormat(self._format("".join(faces)))
        self._show_faces()

    def make_formula(self) -> None:
        end = self.field.textCursor().position()
        self.set_runs(as_formula(self.runs()))
        cursor = self.field.textCursor()
        cursor.setPosition(end)
        self.field.setTextCursor(cursor)
        self.field.setCurrentCharFormat(self._format(""))

    def _show_faces(self) -> None:
        now = _faces(self.field.currentCharFormat())
        for face, button in self.buttons.items():
            button.setChecked(face in now)

    # -- place and end -----------------------------------------------------------------------------

    def _fit(self) -> None:
        """As large as the text, with the text where it is on the drawing."""
        document = self.field.document()
        document.setTextWidth(-1)
        size = document.size()
        line = QFontMetricsF(self.field.font()).height()
        wide = min(_WIDEST, max(60, int(document.idealWidth() + line)))
        if self.note.align == CENTER:
            document.setTextWidth(wide - 8)
        self.field.setFixedSize(QSize(wide, int(size.height()) + 6))
        self.adjustSize()
        spot = self.canvas.to_screen((self.note.x, self.note.y))
        inside = QPointF(self.field.geometry().topLeft())
        left = spot.x() - inside.x() - (wide / 2 if self.note.align == CENTER else 5)
        top = spot.y() - inside.y() - self.field.height() / 2
        room = self.canvas.rect().size() - self.size()
        self.move(
            max(0, min(int(left), max(0, room.width()))),
            max(0, min(int(top), max(0, room.height()))),
        )

    def close_editor(self, keep: bool = True) -> None:
        """Put what was typed on the drawing (*keep*), or leave the drawing as it was."""
        canvas = self.canvas
        if canvas.text_editor is not self:
            return
        canvas.text_editor = None
        if keep:
            self._keep(self.runs())
        self.hide()
        self.deleteLater()
        if self.field.hasFocus() or not keep:
            canvas.setFocus()
        canvas.update()

    def _keep(self, runs: tuple[Run, ...]) -> None:
        canvas, nid = self.canvas, self.nid
        if not "".join(text for text, _faces in runs).strip():
            if self.old is not None:
                canvas.edit("Erase", lambda ch: ch.set_annotation(nid, None))
            return
        if self.old is None:
            note = replace(self._new(self.at), runs=runs)
            note = reaction.seat(canvas.sketch, note, self.at)
            canvas.edit("Add Text", lambda ch: ch.add_annotation(note))
        elif runs != self.old.runs and nid in canvas.sketch.annotations:
            note = _grown(canvas, nid, self.old, replace(self.old, runs=runs))
            canvas.edit("Edit Text", lambda ch: ch.set_annotation(nid, note))


def _grown(canvas: SketchCanvas, nid: int, old: Text, new: Text) -> Text:
    """*new* with the edge that should not move where it was: a caption's top, and the side of
    conditions that faces the arrow."""
    more = (new.box()[3] - new.box()[1]) - (old.box()[3] - old.box()[1])
    try:
        over, under = reaction.conditions(canvas.sketch)
    except reaction.ReactionError:
        over, under = [], []
    if nid in over and new.align == CENTER:
        return new.moved(0.0, more / 2)
    return new.moved(0.0, -more / 2) if nid in under or new.align == LEFT else new


def _faces(made: QTextCharFormat) -> str:
    side = {_ALIGNMENT.AlignSubScript: SUB, _ALIGNMENT.AlignSuperScript: SUPER}
    return (
        (BOLD if made.fontWeight() >= QFont.Weight.DemiBold else "")
        + (ITALIC if made.fontItalic() else "")
        + side.get(made.verticalAlignment(), "")
    )


def open_editor(canvas: SketchCanvas, at: Point, nid: int | None = None) -> QWidget:
    """Type new text at *at*, or edit the text *nid*."""
    canvas.finish_text()
    canvas.cancel_preview()
    editor = TextEditor(canvas, nid, at)
    canvas.text_editor = editor
    editor.show()
    editor.field.setFocus()
    return editor
