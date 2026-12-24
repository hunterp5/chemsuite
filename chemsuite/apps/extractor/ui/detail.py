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

"""One structure: its picture as it was cut out, what the patent's file says when that differs,
and the drawing of it to check and correct."""

from __future__ import annotations

from PySide6.QtCore import QSize, Qt, Signal
from PySide6.QtGui import QPixmap
from PySide6.QtWidgets import QGridLayout, QHBoxLayout, QLabel, QPushButton, QVBoxLayout, QWidget

from chemsuite.apps.extractor.recognize.found import Structure
from chemsuite.apps.extractor.workspace.review import (
    Flag,
    Review,
    State,
    drawing_of,
    flags_of,
)
from chemsuite.chem import depict
from chemsuite.chem.sketch import convert
from chemsuite.chem.sketch.model import Sketch
from chemsuite.ui.shell.warning_label import WarningLabel
from chemsuite.ui.sketcher import SketchCanvas
from chemsuite.ui.sketcher.toolbar import SketchToolBar

from .data_pane import DataPane
from .structure_list import card

PICTURE = QSize(300, 190)


class ReviewCanvas(SketchCanvas):
    """The sketcher's canvas, whose undo and redo are the document's."""

    undo_asked = Signal()
    redo_asked = Signal()

    def undo(self) -> None:
        self.undo_asked.emit()

    def redo(self) -> None:
        self.redo_asked.emit()


class PictureLabel(QLabel):
    """A picture on a white card, as large as there is room for."""

    def __init__(self) -> None:
        super().__init__()
        self.setMinimumSize(120, 90)
        self.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self._data = b""

    def sizeHint(self) -> QSize:
        return PICTURE

    def show_png(self, data: bytes) -> None:
        self._data = data
        self._fit()

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        self._fit()

    def _fit(self) -> None:
        if not self._data:
            self.setPixmap(QPixmap())
            return
        sharp = self.devicePixelRatioF()
        drawn = card(self._data, self.size() * sharp)
        drawn.setDevicePixelRatio(sharp)
        self.setPixmap(drawn)


class DetailPane(QWidget):
    #: the drawing was changed by hand: (drawing, what was done)
    redrawn = Signal(object, str)
    accepted = Signal()
    rejected = Signal()
    cleared = Signal()

    def __init__(self) -> None:
        super().__init__()
        self._one: Structure | None = None
        self._given: Sketch | None = None  # the review's drawing that is on the canvas
        self._filed = ""
        self.picture = PictureLabel()
        self.picture.setToolTip("As it is in the document")
        self.filed_picture = PictureLabel()
        self.filed_picture.setToolTip("As the patent’s own ChemDraw file has it")
        self.data = DataPane()
        self.use_filed = QPushButton("Use Patent’s")
        self.use_filed.setToolTip("Take the structure in the patent’s own ChemDraw file instead")
        self.use_filed.clicked.connect(self._take_filed)
        self.accept_button = QPushButton("Accept")
        self.accept_button.setToolTip("Accept the structure as drawn below, and go on (A)")
        self.reject_button = QPushButton("Reject")
        self.reject_button.setToolTip("Leave this out, and go on (R)")
        for button, sign in ((self.accept_button, self.accepted),
                             (self.reject_button, self.rejected)):  # fmt: skip
            button.setCheckable(True)  # it shows the state; pressed again, it is unreviewed
            button.clicked.connect(lambda on, sign=sign: (sign if on else self.cleared).emit())
        self.problems = WarningLabel()
        self.canvas = ReviewCanvas()
        self.canvas.setMinimumSize(300, 220)
        self.tools = SketchToolBar(self)
        self.tools.hide()
        self.tools.picked.connect(self.canvas.set_tool)
        self.tools.library_requested.connect(self._open_library)
        self.canvas.library_requested.connect(self._open_library)
        self.canvas.shortcuts_requested.connect(self._open_shortcuts)
        self.canvas.tool_changed.connect(lambda _n: self.tools.show_tool(self.canvas.tool))
        self.canvas.message.connect(self.problems.setText)
        self.canvas.edited.connect(self._edited)
        pictures = QHBoxLayout()
        pictures.setSpacing(8)
        pictures.addWidget(self.picture, 1)
        pictures.addWidget(self.filed_picture, 1)
        pictures.addWidget(self.data, 1)
        buttons = QHBoxLayout()
        buttons.setSpacing(8)
        buttons.addWidget(self.accept_button)
        buttons.addWidget(self.reject_button)
        buttons.addWidget(self.problems, 1)
        buttons.addWidget(self.use_filed)
        grid = QGridLayout()
        grid.setSpacing(6)
        grid.addWidget(self.tools.top, 0, 0, 1, 2)
        grid.addWidget(self.tools.side, 1, 0)
        grid.addWidget(self.canvas, 1, 1)
        grid.addWidget(self.tools.bottom, 2, 1)
        grid.setColumnStretch(1, 1)
        grid.setRowStretch(1, 1)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(8, 8, 8, 8)
        layout.setSpacing(8)
        layout.addLayout(pictures, 2)
        layout.addLayout(buttons)
        layout.addLayout(grid, 3)

    def show_structure(self, one: Structure | None, review: Review) -> None:
        self.setEnabled(one is not None)
        if one is None:
            self._one = self._given = None
            self._filed = ""
            self.picture.show_png(b"")
            self.filed_picture.hide()
            self.use_filed.hide()
            self.problems.clear()
            self.canvas.begin(Sketch())
            return
        if one is not self._one:
            self.picture.show_png(one.picture)
        if one is not self._one or review.drawing is not self._given:
            self._one, self._given = one, review.drawing
            self.canvas.begin(drawing_of(one, review))
        self.accept_button.setChecked(review.state is State.ACCEPTED)
        self.reject_button.setChecked(review.state is State.REJECTED)
        flags = flags_of(one, review)
        self.problems.setText(", ".join(flag.value for flag in flags))
        self._show_filed(one.filed if Flag.DISAGREES in flags else "")

    def is_sound(self) -> bool:
        """Whether what is drawn is a molecule."""
        return (
            self.canvas.report.valid
            and bool(self.canvas.sketch.atoms)
            and not (self.canvas.sketch.is_reaction or self.canvas.sketch.pluses)
        )

    def _edited(self) -> None:
        self._given = self.canvas.sketch.copy()
        self.redrawn.emit(self._given, self.canvas.history.undo_name or "Edit Structure")

    def _show_filed(self, smiles: str) -> None:
        if smiles != self._filed:
            self._filed = smiles
            drawing = convert.from_text(smiles) if smiles else None
            if drawing is not None:
                mol = convert.to_mol(drawing)
                for atom in mol.GetAtoms():
                    if atom.HasProp("_MolFileRLabel"):  # it is in the label: not ¹R1
                        atom.SetIsotope(0)
                self.filed_picture.show_png(
                    depict.render_png(mol, PICTURE.width(), PICTURE.height(), scale=2.0)
                )
        self.filed_picture.setVisible(bool(smiles))
        self.use_filed.setVisible(bool(smiles))

    def _take_filed(self) -> None:
        drawing = convert.from_text(self._filed)
        if drawing is not None:
            self.canvas.set_sketch(drawing, "Use Patent’s Structure")

    def _open_library(self) -> None:
        from chemsuite.chem.sketch import library
        from chemsuite.ui.sketcher.library import TemplateLibrary
        from chemsuite.ui.sketcher.tools import TemplateTool

        window = TemplateLibrary(self)
        window.chosen.connect(
            lambda name: self.canvas.set_tool(TemplateTool(library.template(name)))
        )
        window.rejected.connect(lambda: self.tools.show_tool(self.canvas.tool))
        window.finished.connect(lambda _r: window.deleteLater())
        window.open()

    def _open_shortcuts(self) -> None:
        from chemsuite.ui.sketcher.shortcuts import ShortcutSheet

        sheet = ShortcutSheet(self)
        sheet.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        sheet.show()
