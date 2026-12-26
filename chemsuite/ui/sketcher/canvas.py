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

"""The drawing surface: paints a sketch and passes mouse and key input to the active tool.

It holds no chemistry. What to draw comes from ``chemsuite.chem.sketch.render``, hydrogens and
valence problems from ``chemsuite.chem.sketch.valence``, and every change is an edit from
``chemsuite.chem.sketch.edits`` so undo is exact. Painting, keys, menus and the clipboard are
functions of the canvas in ``painting``, ``keys``, ``context_menu`` and ``clipboard``.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from PySide6.QtCore import QEvent, QPointF, QRectF, Qt, Signal
from PySide6.QtGui import QKeyEvent, QMouseEvent
from PySide6.QtWidgets import QLineEdit, QToolTip, QWidget

from chemsuite.chem.sketch import attachments, edits, outline, render, stereo, valence
from chemsuite.chem.sketch.annotations import Text
from chemsuite.chem.sketch.edits import Change, History
from chemsuite.chem.sketch.model import Sketch
from chemsuite.ui.sketcher import (
    clipboard,
    context_menu,
    drawing,
    hotspot,
    keys,
    painting,
    text_editor,
)
from chemsuite.ui.sketcher.tools import OBJECT_KINDS

Point = tuple[float, float]

#: Pixels per bond length at zoom 1.
BOND_PX = 40.0
#: How close (in bond lengths) the pointer must be to pick an atom or a bond.
ATOM_PICK = 0.3
BOND_PICK = 0.22
NOTE_PICK = 0.16  # the lines of annotations
OBJECT_PICK = 0.3  # reaction arrows and plus signs
#: A press that moves less than this many pixels is a click.
CLICK_SLOP = 4.0


@dataclass(frozen=True)
class Hit:
    kind: str  # "atom", "bond", one of OBJECT_KINDS, or "" for empty canvas
    id: int = 0

    def __bool__(self) -> bool:
        return bool(self.kind)


NOTHING = Hit("")


#: CIP labeling is skipped on drawings larger than this (it can take seconds on huge ones)
STEREO_ATOM_LIMIT = 250


class _LabelEditor(QLineEdit):
    """The field a label is typed in; Escape closes it without changing the atom."""

    canceled = Signal()

    def keyPressEvent(self, event) -> None:
        if event.key() == Qt.Key.Key_Escape:
            self.canceled.emit()
        else:
            super().keyPressEvent(event)


class SketchCanvas(QWidget):
    """Draws a ``History``'s sketch and edits it through the current tool."""

    #: show R/S and E/Z labels (shared by every sketcher in the session)
    show_stereo = True

    #: The drawing changed (an edit, undo or redo).
    changed = Signal()
    #: An edit was made, undone or redone: not the steps of a drag, which ``changed`` tells too.
    edited = Signal()
    #: What is selected may have changed.
    selection_changed = Signal()
    #: The tool changed (its name), so a toolbar can follow keyboard tool picks.
    tool_changed = Signal(str)
    #: Shift+T: open the template library (the sketcher window owns it)
    library_requested = Signal()
    #: ?: open the shortcut sheet (the sketcher window owns it)
    shortcuts_requested = Signal()
    #: A short message for the user (why a label could not be used).
    message = Signal(str)

    def __init__(self, history: History | None = None, parent: QWidget | None = None):
        super().__init__(parent)
        from chemsuite.ui.sketcher.tools import SelectTool

        self.history = history if history is not None else History()
        self.history.listeners.append(self._history_changed)
        self.zoom = 1.0
        self.origin = QPointF(0.0, 0.0)  # screen position of model (0, 0)
        self.hover: Hit = NOTHING
        #: the keyboard put the hotspot (``hover``) where it is (``hotspot.py``)
        self.pinned = False
        self.pinned_at: QPointF | None = None  # where the pointer was then
        self.trail: list[int] = []  # atoms the keyboard's hotspot has been on, latest last
        self.mouse: QPointF | None = None
        self.selected_atoms: set[int] = set()
        self.selected_bonds: set[int] = set()
        #: selected arrows, plus signs and annotations
        self.selected_objects: set[int] = set()
        self._preview: Change | None = None
        self._label_editor = None
        self.text_editor: text_editor.TextEditor | None = None
        self.tool = SelectTool()
        self.report = valence.Report()
        self.scene = render.Scene()
        self.stereo = stereo.StereoLabels()
        #: R/S and E/Z labels the user hid one by one: ("atom" | "bond", id)
        self.hidden_stereo: set[tuple[str, int]] = set()
        #: wedges that do not say what they seem to: bond id -> why (stereo.wedge_problems)
        self.wedge_problems: dict[int, str] = {}
        self._fitted = False
        self.setMouseTracking(True)
        self.setFocusPolicy(Qt.FocusPolicy.StrongFocus)
        self.setMinimumSize(360, 260)
        self.setAttribute(Qt.WidgetAttribute.WA_OpaquePaintEvent)
        self.recompute()

    # -- model -------------------------------------------------------------------------------

    @property
    def sketch(self) -> Sketch:
        return self.history.sketch

    def set_tool(self, tool) -> None:
        self.cancel_preview()
        self.finish_text()
        self.tool = tool
        self.setCursor(tool.cursor)
        self.tool_changed.emit(tool.name)
        self.update()

    def notify(self, text: str) -> None:
        """A short message for the sketcher window (why an edit was not made)."""
        self.message.emit(text)

    def edit(self, name: str, apply) -> None:
        """Make one undoable edit: ``apply(change)`` records it."""
        change = self.history.change(name)
        apply(change)
        if self.history.commit(change) is None:
            self.recompute()

    def preview(self, name: str, apply) -> None:
        """Show an edit while a drag is in progress, replacing the previous preview."""
        if self._preview is not None:
            self.history.discard(self._preview)
        self._preview = self.history.change(name)
        apply(self._preview)
        self._preview.settle()
        self.recompute()

    @property
    def previewing(self) -> bool:
        """A drag is showing an edit that is not made yet."""
        return self._preview is not None

    def commit_preview(self) -> None:
        change, self._preview = self._preview, None
        if change is not None and self.history.commit(change) is None:
            self.recompute()

    def cancel_preview(self) -> None:
        change, self._preview = self._preview, None
        if change is not None:
            self.history.discard(change)
            self.recompute()

    def begin(self, sketch: Sketch) -> None:
        """Start on another drawing: the last one's undo steps go with it."""
        if self._label_editor is not None:
            self._cancel_label()
        if self.text_editor is not None:
            self.text_editor.close_editor(keep=False)
        self.cancel_preview()
        self.history = History(sketch)
        self.history.listeners.append(self._history_changed)
        self.hover = NOTHING
        self.clear_selection()
        self.recompute()
        self.fit()

    def set_sketch(self, sketch: Sketch, name: str = "Replace drawing") -> None:
        self.history.replace(sketch, name)
        self.clear_selection()
        self.fit()

    def _history_changed(self) -> None:
        self.selected_atoms &= set(self.sketch.atoms)
        self.selected_bonds &= set(self.sketch.bonds)
        self.selected_objects &= self.sketch.objects
        self.recompute()
        self.edited.emit()

    def recompute(self) -> None:
        self.report = valence.check(self.sketch)
        self.scene = render.build(self.sketch, self.report)
        big = len(self.sketch.atoms) > STEREO_ATOM_LIMIT
        show = SketchCanvas.show_stereo and not big and self.report.valid
        self.stereo = stereo.labels(self.sketch) if show else stereo.StereoLabels()
        checks = not big and self.report.valid
        self.wedge_problems = stereo.wedge_problems(self.sketch) if checks else {}
        there = {
            "atom": self.sketch.atoms,
            "bond": self.sketch.bonds,
            "annotation": self.sketch.annotations,
        }.get(self.hover.kind)
        if there is not None and self.hover.id not in there:
            self.hover = NOTHING
            if self.pinned:
                hotspot.fall_back(self)
        self.changed.emit()
        self.update()

    # -- coordinates -------------------------------------------------------------------------

    @property
    def scale(self) -> float:
        return BOND_PX * self.zoom

    def to_model(self, p: QPointF) -> Point:
        return ((p.x() - self.origin.x()) / self.scale, (self.origin.y() - p.y()) / self.scale)

    def to_screen(self, p: Point) -> QPointF:
        return QPointF(self.origin.x() + p[0] * self.scale, self.origin.y() - p[1] * self.scale)

    def hit_at(self, p: Point, exclude_atoms: frozenset[int] = frozenset()) -> Hit:
        """The atom or bond under a point. Atoms inside a contracted abbreviation cannot be
        hit; its label is hit through the group's attachment atom."""
        hidden = self.sketch.hidden_atoms()
        exclude = frozenset(exclude_atoms) | hidden
        atom = self.sketch.atom_at(*p, within=ATOM_PICK, exclude=exclude)
        if atom is not None:
            return Hit("atom", atom)
        bond = self.sketch.bond_at(*p, within=BOND_PICK)
        if bond is not None and not (
            {self.sketch.bonds[bond].begin, self.sketch.bonds[bond].end} & exclude
        ):
            return Hit("bond", bond)
        plus = self.sketch.plus_at(*p, within=OBJECT_PICK)
        if plus is not None:
            return Hit("plus", plus)
        arrow = self.sketch.arrow_at(*p, within=OBJECT_PICK)
        if arrow is not None:
            return Hit("arrow", arrow)
        for nid, note in reversed(self.sketch.annotations.items()):  # the last drawn is on top
            x0, y0, x1, y1 = self.annotation_box(nid)
            if not isinstance(note, Text):  # beside its lines, not anywhere in its box
                if outline.distance(note.outlines(), p) <= NOTE_PICK:
                    return Hit("annotation", nid)
            elif x0 <= p[0] <= x1 and y0 <= p[1] <= y1:
                return Hit("annotation", nid)
        return NOTHING

    def label_px(self) -> int:
        """The size atom labels are drawn at."""
        return max(6, round(0.42 * self.scale))

    def annotation_box(self, nid: int) -> render.Rect:
        """Where an annotation is on the canvas, whose letters are smaller beside the bonds than
        printed ones; in the drawing's lengths."""
        note = self.sketch.annotations[nid]
        if not isinstance(note, Text):
            return note.box()
        box = drawing.text_rect(drawing.Lettering(self.font()), note, self.label_px())
        x0, y0 = note.x + box.left() / self.scale, note.y - box.bottom() / self.scale
        return x0, y0, x0 + box.width() / self.scale, y0 + box.height() / self.scale

    def text_at(self, hit: Hit) -> int | None:
        """The text a hit is on, if it is on one."""
        found = self.sketch.annotations.get(hit.id) if hit.kind == "annotation" else None
        return hit.id if isinstance(found, Text) else None

    def finish_text(self) -> None:
        """Keep the text being typed, if any."""
        if self.text_editor is not None:
            self.text_editor.close_editor()

    def with_groups(self, atoms) -> set[int]:
        """``atoms`` plus every atom of a contracted abbreviation whose label is among them."""
        out = set(atoms)
        for group in self.sketch.groups.values():
            if not group.expanded and group.attach in out:
                out |= group.atoms
        return out

    def contracted_group(self, atom: int):
        """(id, group) when ``atom`` is the label of a contracted abbreviation."""
        found = self.sketch.group_of(atom)
        if found and not found[1].expanded and found[1].attach == atom:
            return found
        return None

    def fit(self) -> None:
        """Center the drawing; shrink it if it does not fit (never enlarge past zoom 1)."""
        w, h = max(self.width(), 1), max(self.height(), 1)
        if self.sketch.is_empty():
            self.zoom = 1.0
            self.origin = QPointF(w / 2, h / 2)
        else:
            x0, y0, x1, y1 = self.sketch.bounds()
            span_x, span_y = (x1 - x0) + 2, (y1 - y0) + 2
            self.zoom = min(1.0, w / (span_x * BOND_PX), h / (span_y * BOND_PX))
            cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
            self.origin = QPointF(w / 2 - cx * self.scale, h / 2 + cy * self.scale)
        self._fitted = True
        self.update()

    def zoom_by(self, factor: float, about: QPointF | None = None) -> None:
        about = about or QPointF(self.width() / 2, self.height() / 2)
        model = self.to_model(about)
        self.zoom = min(4.0, max(0.2, self.zoom * factor))
        self.origin = QPointF(about.x() - model[0] * self.scale, about.y() + model[1] * self.scale)
        self.update()

    # -- selection ---------------------------------------------------------------------------

    def clear_selection(self) -> None:
        self.selected_atoms.clear()
        self.selected_bonds.clear()
        self.selected_objects.clear()
        self.selection_changed.emit()
        self.update()

    def select_objects(self, objects, add: bool = True) -> None:
        """Select arrows, plus signs and annotations (added to the selection by default)."""
        hotspot.release(self)
        if not add:
            self.clear_selection()
        self.selected_objects |= set(objects)
        self.selection_changed.emit()
        self.update()

    def objects_in(self, inside) -> set[int]:
        """Arrows (both ends), plus signs and annotations (all corners) for which
        ``inside(point)`` holds."""
        found = {pid for pid, plus in self.sketch.pluses.items() if inside(plus.pos)}
        found |= {
            rid for rid, arrow in self.sketch.arrows.items()
            if inside(arrow.tail) and inside(arrow.head)
        }  # fmt: skip
        for nid in self.sketch.annotations:
            x0, y0, x1, y1 = self.annotation_box(nid)
            if all(inside(corner) for corner in ((x0, y0), (x1, y0), (x1, y1), (x0, y1))):
                found.add(nid)
        return found

    def select_atoms(self, atoms, add: bool = False) -> None:
        hotspot.release(self)
        if not add:
            self.selected_atoms.clear()
            self.selected_bonds.clear()
            self.selected_objects.clear()
        self.selected_atoms |= self.with_groups(atoms)
        self.selected_bonds |= {
            bid
            for bid, b in self.sketch.bonds.items()
            if b.begin in self.selected_atoms and b.end in self.selected_atoms
        }
        self.selection_changed.emit()
        self.update()

    def select_hit(self, hit: Hit, add: bool = False) -> None:
        if hit.kind == "atom":
            self.select_atoms([hit.id], add)
        elif hit.kind == "bond":
            bond = self.sketch.bonds[hit.id]
            self.select_atoms([bond.begin, bond.end], add)
            self.selected_bonds.add(hit.id)
        elif hit.kind in OBJECT_KINDS:
            self.select_objects([hit.id], add)

    def select_all(self) -> None:
        self.select_atoms(self.sketch.atoms)
        self.select_objects(self.sketch.objects)

    # -- clipboard ---------------------------------------------------------------------------

    def copy(self) -> bool:
        return clipboard.copy(self)

    def cut(self) -> None:
        clipboard.cut(self)

    def paste(self) -> bool:
        return clipboard.paste(self)

    def erase_selection(self, name: str = "Erase") -> None:
        atoms, bonds = set(self.selected_atoms), set(self.selected_bonds)
        objects = set(self.selected_objects)
        if atoms or bonds or objects:
            self.edit(name, lambda ch: edits.erase(ch, atoms=atoms, bonds=bonds, objects=objects))
            self.clear_selection()

    # -- painting ----------------------------------------------------------------------------

    def paintEvent(self, _event) -> None:
        if not self._fitted:
            self.fit()
        painting.paint(self)

    def stereo_label_positions(self) -> list[tuple[str, QPointF]]:
        """(text, screen position) of each R/S and E/Z label shown."""
        return [(text, self.to_screen(at)) for text, at in painting.stereo_labels(self)]

    # -- input -------------------------------------------------------------------------------

    def mousePressEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MouseButton.MiddleButton:
            self._pan_from = event.position()
            return
        if event.button() != Qt.MouseButton.LeftButton:
            return
        self.setFocus()
        self.pinned = False
        pos = self.to_model(event.position())
        self.tool.press(self, pos, self.hit_at(pos), event)

    def mouseMoveEvent(self, event: QMouseEvent) -> None:
        self.mouse = event.position()
        if event.buttons() & Qt.MouseButton.MiddleButton and hasattr(self, "_pan_from"):
            delta = event.position() - self._pan_from
            self._pan_from = event.position()
            self.origin += delta
            self.update()
            return
        pos = self.to_model(event.position())
        if event.buttons() & Qt.MouseButton.LeftButton:
            self.tool.drag(self, pos, event)
        elif not hotspot.held(self, event.position()):
            hit = self.hit_at(pos)
            if hit != self.hover:
                self.hover = hit
                self.update()

    def mouseReleaseEvent(self, event: QMouseEvent) -> None:
        if event.button() == Qt.MouseButton.LeftButton:
            pos = self.to_model(event.position())
            self.tool.release(self, pos, event)
            self.hover = self.hit_at(pos)
            self.update()

    def mouseDoubleClickEvent(self, event: QMouseEvent) -> None:
        pos = self.to_model(event.position())
        self.tool.double_click(self, pos, self.hit_at(pos))

    def leaveEvent(self, _event) -> None:
        self.mouse = None
        if self.hover and not self.pinned:
            self.hover = NOTHING
            self.update()

    def wheelEvent(self, event) -> None:
        delta = event.angleDelta()
        if event.modifiers() & (
            Qt.KeyboardModifier.ControlModifier | Qt.KeyboardModifier.MetaModifier
        ):
            self.zoom_by(math.pow(1.0015, delta.y()), event.position())
        else:
            pixel = event.pixelDelta()
            step = pixel if not pixel.isNull() else delta / 4
            self.origin += QPointF(step.x(), step.y())
            self.update()

    def resizeEvent(self, event) -> None:
        super().resizeEvent(event)
        if not self._fitted:
            self.fit()

    def event(self, event) -> bool:
        if event.type() == QEvent.Type.ToolTip:
            pos = self.to_model(event.position() if hasattr(event, "position") else event.pos())
            hit = self.hit_at(pos)
            if hit.kind == "atom":
                message = self.report.problems.get(hit.id, "")
            else:
                message = self.wedge_problems.get(hit.id, "") if hit.kind == "bond" else ""
            if message:
                QToolTip.showText(event.globalPos(), message, self)
            else:
                QToolTip.hideText()
                event.ignore()
            return True
        return super().event(event)

    def keyPressEvent(self, event: QKeyEvent) -> None:
        if keys.handle(self, event):
            event.accept()
            return
        super().keyPressEvent(event)

    def drop_group(self, change: Change, atom: int) -> None:
        """Typing an element on an abbreviation's label replaces the abbreviation."""
        found = self.contracted_group(atom)
        if found is not None:
            gid, group = found
            change.set_group(gid, None)
            edits.erase(change, atoms=group.atoms - {atom})

    # -- labels and abbreviations ------------------------------------------------------------

    def edit_label(self, atom: int, text: str | None = None) -> None:
        """Type an atom's label: an element (N, Cl, 13C, NH2, O-) or an abbreviation (CO2Me)."""
        from PySide6.QtWidgets import QCompleter

        from chemsuite.chem.sketch.abbrev import TABLE

        self.cancel_preview()
        if self._label_editor is not None:
            self._label_editor.deleteLater()
        found = self.contracted_group(atom)
        current = found[1].label if found else self.sketch.atoms[atom].label
        editor = _LabelEditor(current if text is None else text, self)
        editor.canceled.connect(self._cancel_label)
        editor.setObjectName("sketch-label-editor")
        names = sorted({e.label for e in TABLE} | {a for e in TABLE for a in e.aliases})
        completer = QCompleter(names, editor)
        completer.setCaseSensitivity(Qt.CaseSensitivity.CaseInsensitive)
        editor.setCompleter(completer)
        editor.setFixedWidth(110)
        at = self.to_screen(self.sketch.atoms[atom].pos)
        editor.move(int(at.x() - 20), int(at.y() - editor.sizeHint().height() / 2))
        editor.selectAll()
        editor.returnPressed.connect(lambda: self._apply_label(atom, editor.text()))
        editor.editingFinished.connect(self._close_label_editor)
        self._label_editor = editor
        editor.show()
        editor.setFocus()
        if text == "":  # to choose one: every abbreviation is listed at once
            completer.setCompletionMode(QCompleter.CompletionMode.PopupCompletion)
            completer.setCompletionPrefix("")
            completer.complete()

    def _apply_label(self, atom: int, text: str) -> None:
        self._close_label_editor()
        if atom not in self.sketch.atoms or not text.strip():
            self.setFocus()
            return
        from chemsuite.chem.sketch.abbrev import set_label

        problem = ""

        def apply(ch):
            nonlocal problem
            self.drop_group(ch, atom)
            problem = set_label(ch, atom, text)

        change = self.history.change(f"Label {text.strip()}")
        apply(change)
        if problem:
            self.history.discard(change)
            self.message.emit(problem)
        else:
            if self.history.commit(change) is None:
                self.recompute()
            hotspot.pin(self, "atom", atom)
        self.setFocus()

    def _cancel_label(self) -> None:
        self._close_label_editor()
        self.setFocus()

    def _close_label_editor(self) -> None:
        editor, self._label_editor = self._label_editor, None
        if editor is not None:
            editor.hide()
            editor.deleteLater()

    def context_menu(self, hit: Hit):
        """The right-click menu for what is under the pointer (an atom, a bond or nothing)."""
        return context_menu.build(self, hit)

    def popup_enhanced(self):
        return context_menu.popup_enhanced(self)

    def contextMenuEvent(self, event) -> None:
        hit = self.hit_at(self.to_model(QPointF(event.pos())))
        self.context_menu(hit).exec(event.globalPos())

    def add_salt(self, entry) -> None:
        """Drop a salt or solvent to the right of the drawing and select it."""
        from chemsuite.chem.sketch import salts

        added: list[int] = []
        self.edit(f"Add {entry.name}", lambda ch: added.extend(salts.place(ch, entry)))
        self.select_atoms(added)
        self.keep_in_view()

    def keep_in_view(self) -> None:
        """Refit when the drawing has grown past the window's edges."""
        if self.sketch.is_empty():
            return
        x0, y0, x1, y1 = self.sketch.bounds()
        a, b = self.to_screen((x0, y1)), self.to_screen((x1, y0))
        if not self.rect().adjusted(8, 8, -8, -8).contains(QRectF(a, b).toRect()):
            self.fit()

    def clean(self) -> None:
        """Clean Structure (ChemDraw's Mod+Shift+K): a fresh layout for the fragments of the
        selection, or for the whole drawing, keeping place, turn and stereo (``layout.py``).
        A whole reaction is put on one line too."""
        from chemsuite.chem.sketch import layout, reaction

        atoms = set(self.selected_atoms) or None
        unmoved: list[str] = []

        def apply(ch: Change) -> str:
            problem = layout.clean(ch, atoms)
            attachments.make_room(ch, self.report.hydrogens)
            if not problem and atoms is None and len(self.sketch.arrows) == 1:
                unmoved.append(reaction.line_up(ch))
            return problem

        self.set_stereo("Clean Selection" if atoms else "Clean Structure", apply)
        if any(unmoved):
            self.notify(unmoved[0])
        if unmoved:
            self.keep_in_view()

    # -- stereo and hydrogens ------------------------------------------------------------------
    def toggle_stereo_labels(self) -> None:
        SketchCanvas.show_stereo = not SketchCanvas.show_stereo
        self.hidden_stereo.clear()
        self.recompute()

    def targets(self, atom: int) -> list[int]:
        """The selected atoms when *atom* is one of them, else just *atom*."""
        return sorted(self.selected_atoms) if atom in self.selected_atoms else [atom]

    def show_hydrogens(self, atom: int | None) -> None:
        atoms = list(self.sketch.atoms) if atom is None else self.targets(atom)
        counts = dict(self.report.hydrogens)
        self.edit("Show Hydrogens", lambda ch: stereo.show_hydrogens(ch, atoms, counts))

    def hide_hydrogens(self, atom: int | None) -> None:
        atoms = list(self.sketch.atoms) if atom is None else self.targets(atom)
        kept: list[int] = []

        def apply(ch) -> None:
            kept.append(stereo.hide_hydrogens(ch, atoms)[1])

        self.edit("Hide Hydrogens", apply)
        if kept and kept[0]:
            self.notify(
                f"{kept[0]} hydrogen{'s' * (kept[0] != 1)} on wedges kept: they define "
                "stereocenters."
            )

    def set_stereo(self, name: str, apply) -> None:
        problem: list[str] = []
        change = self.history.change(name)
        problem.append(apply(change))
        if problem[0]:
            self.history.discard(change)
            self.recompute()
            self.notify(problem[0])
            return
        if self.history.commit(change) is None:
            self.recompute()

    def centers(self, atoms) -> list[int]:
        """The stereocenters among *atoms* (labeled or not yet defined)."""
        known = set(self.stereo.atoms) | set(self.stereo.undefined_atoms)
        return [a for a in atoms if a in known]

    def toggle_label(self, kind: str, id_: int) -> None:
        key = (kind, id_)
        if key in self.hidden_stereo:
            self.hidden_stereo.discard(key)
            if not SketchCanvas.show_stereo:
                SketchCanvas.show_stereo = True
                self.recompute()
        else:
            self.hidden_stereo.add(key)
        self.update()

    def undo(self) -> None:
        self.cancel_preview()
        self.history.undo()

    def redo(self) -> None:
        self.cancel_preview()
        self.history.redo()
