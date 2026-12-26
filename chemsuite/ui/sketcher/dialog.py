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

"""The sketcher window: tool strips around the canvas under a File and Edit menu bar; File ▸
Done (Ctrl+Enter) gives back a molfile, File ▸ Close (or closing the window) cancels.

Tools run along the top, rings along the bottom and elements down the left, as in Ketcher.
Undo, redo, cut, copy, paste and clear are on the keyboard and the canvas's right-click menu,
so the window holds only the drawing. Under it are its formula and masses, and a line that
appears only to explain a problem (an atom with a bad valence, a label that could not be read).

SMILES, InChI or a molfile pastes straight onto the canvas (Ctrl+V). The sketcher is the only
way to edit a structure in the app; there is no text editor.
"""

from __future__ import annotations

from PySide6.QtCore import Signal
from PySide6.QtWidgets import QDialog, QGridLayout, QVBoxLayout, QWidget
from rdkit import Chem

from chemsuite.chem.sketch import convert, drawing_data, losses, reaction, style
from chemsuite.chem.sketch.edits import History
from chemsuite.chem.sketch.model import Sketch
from chemsuite.ui.shell.warning_label import WarningLabel
from chemsuite.ui.sketcher import menus as sketch_menus
from chemsuite.ui.sketcher.canvas import SketchCanvas
from chemsuite.ui.sketcher.check_window import CheckWindow
from chemsuite.ui.sketcher.composition_line import CompositionLine
from chemsuite.ui.sketcher.shortcuts import ShortcutSheet
from chemsuite.ui.sketcher.toolbar import SketchToolBar


class SketcherDialog(QDialog):
    """Draw a structure. :attr:`molblock` holds the accepted drawing ("" when empty).

    With ``reactions=True`` a drawing with an arrow is accepted as a reaction: :attr:`rxn`
    holds it as an RXN file and :attr:`molblock` stays "". Otherwise OK on a reaction says
    that only a structure can go there.

    There are no buttons: a File menu saves the drawing or gives it back (*ok_text*, "Done"
    by default; it needs a drawing when *ok_text* is given), and an Edit menu holds the main
    window's Edit items. With ``keep_open=True`` (Chemistry ▸ Sketcher) giving the drawing back
    emits :attr:`submitted` and leaves the window open; otherwise it accepts the dialog.

    *source* is the molecule *text* was written from, when there is one: a molfile already
    lacks some of what the user should be told an edit will lose.

    *drawing* is what was kept beside the structure when it was last drawn; it opens in place of
    *text*. A caller that saves :attr:`drawing` with the structure says so (*keeps_drawing*).
    """

    #: the drawing was given back from File (``keep_open=True``); the window stays open
    submitted = Signal()

    def __init__(
        self,
        text: str = "",
        title: str = "Draw Structure",
        parent: QWidget | None = None,
        *,
        ok_text: str = "",
        reactions: bool = False,
        reaction_only: bool = False,
        keep_open: bool = False,
        source: Chem.Mol | None = None,
        drawing: Sketch | None = None,
        keeps_drawing: bool = False,
    ):
        super().__init__(parent)
        self.setWindowTitle(title)
        self.reactions = reactions or reaction_only
        #: a reaction cell: OK needs a reaction (or an empty drawing), not a lone structure
        self.reaction_only = reaction_only
        self.rxn = ""
        #: the caller saves :attr:`drawing` with the structure, so its colors are not lost
        self.keeps_drawing = keeps_drawing
        self.drawing = b""
        #: what the structure opened has that the drawing cannot hold
        self.lost = losses.of_mol(source) if source is not None else losses.of_text(text)
        start = drawing
        if drawing is not None:  # it is what the user drew: nothing is missing from it
            self.lost = []
        elif text.strip() and reaction.looks_like_reaction(text):
            start = reaction.from_text(text)
        start = start or (convert.from_text(text) if text.strip() else None)
        self.canvas = SketchCanvas(History(start) if start is not None else None)
        self.toolbar = SketchToolBar(self)  # holds the strips laid out below; not shown itself
        self.toolbar.hide()
        self.info = WarningLabel()
        self.info.hide()
        #: the File action gives back only a drawing (Add, Add to Table), never an empty one
        self.needs_drawing = bool(ok_text)

        layout = QVBoxLayout(self)
        self.menu_bar, self.save_action, self.done_action = sketch_menus.build(
            self,
            self.canvas,
            ok_text or "&Done",
            self.submit if keep_open else self.accept,
            self.reject,
            self.canvas.shortcuts_requested.emit,
            self.open_checks,
        )
        self._shortcuts: ShortcutSheet | None = None
        self._checks: CheckWindow | None = None
        layout.setMenuBar(self.menu_bar)
        layout.setContentsMargins(10, 10, 10, 10)
        layout.setSpacing(6)
        grid = QGridLayout()  # rings line up with the canvas edge, elements to its left
        grid.setSpacing(6)
        grid.addWidget(self.toolbar.top, 0, 0, 1, 2)
        grid.addWidget(self.toolbar.side, 1, 0)
        grid.addWidget(self.canvas, 1, 1)
        self.composition = CompositionLine(self.canvas)
        grid.addWidget(self.composition, 2, 1)
        grid.addWidget(self.toolbar.bottom, 3, 1)
        grid.setColumnStretch(1, 1)
        grid.setRowStretch(1, 1)
        layout.addLayout(grid, 1)
        layout.addWidget(self.info)
        self.resize(760, 600)

        self.toolbar.picked.connect(self.canvas.set_tool)
        self.toolbar.library_requested.connect(self.open_library)
        self.canvas.library_requested.connect(self.open_library)
        self.toolbar.elements_requested.connect(self.open_elements)
        self.canvas.shortcuts_requested.connect(self.open_shortcuts)
        self.canvas.tool_changed.connect(lambda _n: self.toolbar.show_tool(self.canvas.tool))
        self.canvas.changed.connect(self._update)
        self.canvas.message.connect(self._show_message)
        self.molblock = ""
        self._update()
        if text.strip() and start is None:  # SMARTS or a typo: start blank and say why
            self._show_message("This text is not a structure the sketcher can draw.")
        self.canvas.setFocus()

    def clear(self) -> None:
        if not self.canvas.sketch.is_empty():
            self.canvas.set_sketch(Sketch(), "Clear")

    def open_library(self):
        """The template library; the template picked becomes the drawing tool."""
        from chemsuite.ui.sketcher.library import TemplateLibrary
        from chemsuite.ui.sketcher.tools import TemplateTool

        window = TemplateLibrary(self)
        window.chosen.connect(lambda template: self.canvas.set_tool(TemplateTool(template)))
        window.rejected.connect(lambda: self.toolbar.show_tool(self.canvas.tool))
        window.finished.connect(lambda _r: window.deleteLater())
        window.open()
        return window

    def open_elements(self):
        """The periodic table; the element picked becomes the drawing tool."""
        from chemsuite.ui.sketcher.periodic import PeriodicTable
        from chemsuite.ui.sketcher.tools import AtomTool

        tool = self.canvas.tool
        window = PeriodicTable(self, tool.label if isinstance(tool, AtomTool) else "")
        window.chosen.connect(lambda symbol: self.canvas.set_tool(AtomTool(symbol)))
        window.rejected.connect(lambda: self.toolbar.show_tool(self.canvas.tool))
        window.finished.connect(lambda _r: window.deleteLater())
        window.open()
        return window

    def open_shortcuts(self) -> ShortcutSheet:
        """The shortcut sheet, which stays open beside the drawing."""
        if self._shortcuts is None:
            self._shortcuts = ShortcutSheet(self)
        self._shortcuts.show()
        self._shortcuts.raise_()
        return self._shortcuts

    def open_checks(self) -> CheckWindow:
        """Check Structure, which stays open beside the drawing."""
        if self._checks is None:
            self._checks = CheckWindow(self, self.canvas)
        self._checks.show()
        self._checks.raise_()
        return self._checks

    def _update(self) -> None:
        report = self.canvas.report
        drawn = not self.canvas.sketch.is_empty()
        self.done_action.setEnabled(report.valid and (drawn or not self.needs_drawing))
        self.save_action.setEnabled(report.valid and drawn)
        wedges = len(self.canvas.wedge_problems)
        warnings = []
        if report.valid and wedges:
            warnings.append(
                f"{wedges} wedge{'s' if wedges != 1 else ''} that may not mean what you intend "
                "(marked; hover for why)"
            )
        if report.valid and drawn and self.lost and not self.canvas.history.replaced:
            warnings.append(
                "The sketcher cannot hold everything in this structure. Any change you make here "
                f"also removes: {', '.join(self.lost)}."
            )
        unkept = [] if self.keeps_drawing else style.lost(self.canvas.sketch)
        if report.valid and unkept:
            kinds = " or ".join(unkept)
            warnings.append(
                f"A structure does not keep {kinds}: export an image or save a ChemDraw file."
            )
        if warnings:
            self._show_message("\n".join(warnings))
        elif self.canvas.sketch.is_empty() or report.valid:
            self.info.hide()
            self.info.clear()
        else:
            n = len(report.problems)
            self._show_message(
                f"{n} atom{'s' if n != 1 else ''} with a valence problem (marked; hover for why)"
            )

    def _show_message(self, text: str) -> None:
        self.info.setText(text)
        self.info.setVisible(bool(text))

    def accept(self) -> None:
        if self._take():
            super().accept()

    def submit(self) -> None:
        """Give the drawing back without closing (File ▸ Add to Table)."""
        if self._take():
            self.submitted.emit()

    def _take(self) -> bool:
        """Set :attr:`molblock` (or :attr:`rxn`) from the drawing; False, with a message,
        if it cannot be given back."""
        self.canvas.finish_text()
        self.canvas.cancel_preview()
        if not self.canvas.report.valid:
            return False
        sketch = self.canvas.sketch
        if sketch.is_reaction or sketch.pluses:
            if not self.reactions:
                self._show_message(
                    "This holds one structure, not a reaction: delete the arrow and plus signs."
                )
                return False
            try:
                self.rxn = reaction.to_rxn_block(sketch)
            except (reaction.ReactionError, convert.SketchError) as err:
                self._show_message(str(err))
                return False
            self.molblock = ""
            self.drawing = drawing_data.beside_reaction(sketch)
            return True
        if self.reaction_only and not sketch.is_empty():
            self._show_message(
                "This holds a reaction: draw an arrow from the reactants to the products."
            )
            return False
        if not sketch.atoms and not sketch.is_empty():
            self._show_message("This holds a structure: text alone cannot go here.")
            return False
        self.rxn = ""
        self.molblock = "" if sketch.is_empty() else convert.to_molblock(sketch)
        self.drawing = drawing_data.beside_structure(sketch)
        return True
