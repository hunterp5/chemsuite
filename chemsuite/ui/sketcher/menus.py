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
"""Every sketcher window's menu bar: File (Open…, Save…, Export Image…, the window's own action such
as Done or Add to Table, and Close), Edit, the main window's Edit items for the drawing, Structure
(Check, Clean and Save as Template), Object (bond styles, color, lining up) and Help, the
shortcut sheet.

The canvas already handles the Edit keys itself (Delete erases what the pointer is over), so
those shortcuts are shown in the menu but act only while the menu is open."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtGui import QAction, QKeySequence
from PySide6.QtWidgets import QFileDialog, QMenu, QMenuBar, QWidget

from chemsuite.chem.sketch import convert, files, reaction
from chemsuite.ui.shell import ask
from chemsuite.ui.sketcher import clipboard, object_menu
from chemsuite.ui.sketcher.canvas import SketchCanvas
from chemsuite.ui.sketcher.library import save_template


def invert_selection(canvas: SketchCanvas) -> None:
    """Select every atom, arrow and plus sign that was not selected, and nothing else."""
    sketch = canvas.sketch
    atoms = set(sketch.atoms) - canvas.selected_atoms
    objects = (set(sketch.arrows) | set(sketch.pluses)) - canvas.selected_objects
    canvas.select_atoms(atoms)
    canvas.select_objects(objects)


def undo(canvas: SketchCanvas) -> None:
    canvas.cancel_preview()
    canvas.history.undo()


def redo(canvas: SketchCanvas) -> None:
    canvas.cancel_preview()
    canvas.history.redo()


def ask_path(parent: QWidget, canvas: SketchCanvas) -> str:
    """Where to save the drawing ("" if canceled), with the suffix of the type chosen."""
    kinds = files.file_types(canvas.sketch)
    filters = ";;".join(f"{title} (*{suffix})" for suffix, title in kinds.items())
    name = "reaction" if files.is_reaction(canvas.sketch) else "structure"
    path, chosen = QFileDialog.getSaveFileName(
        parent, "Save Drawing", name + next(iter(kinds)), filters
    )
    if path and Path(path).suffix.lower() not in kinds:  # no suffix typed: the filter's
        path += next((s for s in kinds if f"(*{s})" in chosen), "")
    return path


def save_drawing(parent: QWidget, canvas: SketchCanvas, path: str = "") -> bool:
    """Write the drawing to *path* (asked for when not given); False if it was not saved."""
    path = path or ask_path(parent, canvas)
    if not path:
        return False
    try:
        data, lost = files.file_data(canvas.sketch, Path(path).suffix)
        Path(path).write_bytes(data)
    except (ValueError, OSError, convert.SketchError, reaction.ReactionError) as err:
        ask.tell(parent, "Save Drawing", "The drawing was not saved.", detail=str(err))
        return False
    if lost:
        canvas.notify(f"Saved without what this file cannot hold: {', '.join(lost)}.")
    return True


def open_drawing(parent: QWidget, canvas: SketchCanvas, path: str = "") -> bool:
    """Replace the drawing with the one in *path* (asked for when not given), as one undo
    step; False if none was opened."""
    if not path:
        patterns = " ".join(f"*{suffix}" for suffix in files.OPEN_SUFFIXES)
        path, _chosen = QFileDialog.getOpenFileName(
            parent, "Open Drawing", "", f"Structures and Reactions ({patterns});;All Files (*)"
        )
    if not path:
        return False
    try:
        found = files.read_file(path)
    except (ValueError, OSError) as err:
        ask.tell(parent, "Open Drawing", "The file was not opened.", detail=str(err))
        return False
    canvas.cancel_preview()
    canvas.set_sketch(found.sketch, "Open")
    if found.lost:
        canvas.notify(f"Opened without what the sketcher cannot hold: {', '.join(found.lost)}.")
    return True


def export_image(parent: QWidget, canvas: SketchCanvas):
    """The Export Image dialog, for the selection or the whole drawing."""
    from chemsuite.ui.sketcher.image_dialog import ImageDialog

    if canvas.sketch.is_empty():
        return None
    canvas.cancel_preview()
    dialog = ImageDialog(parent, canvas)
    dialog.finished.connect(lambda _r: dialog.deleteLater())
    dialog.open()
    return dialog


def build(
    parent: QWidget,
    canvas: SketchCanvas,
    done_text: str,
    done: Callable[[], None],
    close: Callable[[], object],
    shortcuts: Callable[[], object],
    check: Callable[[], object],
) -> tuple[QMenuBar, QAction, QAction]:
    """The menu bar, with the File actions that depend on the drawing: Save and *done*."""
    bar = QMenuBar(parent)
    bar.setNativeMenuBar(False)  # in the window on macOS too: it belongs to this window
    key = QKeySequence.StandardKey

    def action(menu: QMenu, title: str, slot, keys=None, *, shown_only=False) -> QAction:
        act = QAction(title, parent)
        act.triggered.connect(lambda _checked=False: slot())
        if keys is not None:
            act.setShortcut(QKeySequence(keys))
        if shown_only:  # the canvas handles these keys; the menu only shows them
            act.setShortcutContext(Qt.ShortcutContext.WidgetShortcut)
        elif keys is not None:
            parent.addAction(act)  # its keys work anywhere in the window
        menu.addAction(act)
        return act

    file_menu = bar.addMenu("&File")
    action(file_menu, "&Open…", lambda: open_drawing(parent, canvas), key.Open)
    save = action(file_menu, "&Save…", lambda: save_drawing(parent, canvas), key.Save)
    picture = action(file_menu, "Export &Image…", lambda: export_image(parent, canvas))
    file_menu.aboutToShow.connect(lambda: picture.setEnabled(not canvas.sketch.is_empty()))
    finished = action(file_menu, done_text, done, "Ctrl+Return")
    file_menu.addSeparator()
    action(file_menu, "&Close", close, key.Close)

    edit = bar.addMenu("&Edit")
    action(edit, "&Undo", lambda: undo(canvas), key.Undo, shown_only=True)
    action(edit, "&Redo", lambda: redo(canvas), key.Redo, shown_only=True)
    edit.addSeparator()
    action(edit, "Cu&t", canvas.cut, key.Cut, shown_only=True)
    action(edit, "&Copy", canvas.copy, key.Copy, shown_only=True)
    action(edit, "Copy as &Image", lambda: clipboard.copy_image(canvas))
    action(edit, "&Paste", canvas.paste, key.Paste, shown_only=True)
    edit.addSeparator()
    select_all = lambda: canvas.select_atoms(canvas.sketch.atoms)  # noqa: E731
    action(edit, "Select &All", select_all, key.SelectAll, shown_only=True)
    action(edit, "Invert Selection", lambda: invert_selection(canvas), "Ctrl+I")
    action(edit, "Clear Selection", canvas.clear_selection, "Ctrl+Shift+A", shown_only=True)
    action(edit, "&Delete Selection", canvas.erase_selection, key.Delete, shown_only=True)

    structure = bar.addMenu("&Structure")
    checking = action(structure, "Chec&k Structure…", check)
    clean = action(structure, "&Clean Structure", canvas.clean, "Ctrl+Shift+K", shown_only=True)

    structure.addSeparator()
    keep = action(structure, "Save as &Template…", lambda: save_template(parent, canvas))

    def offer() -> None:
        drawn = not canvas.sketch.is_empty()
        checking.setEnabled(drawn)
        keep.setEnabled(drawn and canvas.report.valid)
        clean.setEnabled(drawn and canvas.report.valid)
        clean.setText("&Clean Selection" if canvas.selected_atoms else "&Clean Structure")

    structure.aboutToShow.connect(offer)

    objects = bar.addMenu("&Object")
    objects.aboutToShow.connect(lambda: object_menu.fill(canvas, objects))
    object_menu.fill(canvas, objects)

    help_menu = bar.addMenu("&Help")
    action(help_menu, "&Shortcuts and Hotkeys", shortcuts, key.HelpContents)
    return bar, save, finished
