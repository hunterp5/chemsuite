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
"""The template library window (Shift+T, or the last button of the ring bar): pick a ring
system to draw with, by group or by name, and the user's own templates among them."""

from __future__ import annotations

from collections.abc import Callable
from functools import lru_cache
from pathlib import Path

from PySide6.QtCore import QModelIndex, QRect, QRectF, QSize, Qt, Signal
from PySide6.QtGui import QIcon, QPainter, QPen, QPixmap
from PySide6.QtWidgets import (
    QDialog,
    QDialogButtonBox,
    QFrame,
    QHBoxLayout,
    QLineEdit,
    QListView,
    QListWidget,
    QListWidgetItem,
    QMenu,
    QStyle,
    QStyledItemDelegate,
    QStyleOptionViewItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.chem.sketch import library, user_templates
from chemsuite.chem.sketch.edits import subset
from chemsuite.ui.shell import ask
from chemsuite.ui.shell.look import RADIUS, mark_primary, selection_tint
from chemsuite.ui.shell.page_list import PageList
from chemsuite.ui.shell.settings_hub import config_folder
from chemsuite.ui.sketcher.canvas import SketchCanvas

ALL = "All"
MINE = "My Templates"
TILE = QSize(104, 84)
TILE_CELL = QSize(TILE.width() + 20, TILE.height() + 44)  # with its name, on two lines
ZOOM = 1.35  # drawings a little larger than in table cells


def user_file() -> Path:
    """Where the user's own templates are kept, on this computer."""
    return config_folder() / "sketcher-templates.json"


def _taken(but: str = "") -> Callable[[str], str]:
    """Says why a name cannot be given to a template."""
    names = {*library.BY_NAME, *(e.name for e in user_templates.load(user_file()))} - {but}
    lower = {name.lower() for name in names}
    return lambda name: "There is a template with this name." if name.lower() in lower else ""


def save_template(parent: QWidget, canvas: SketchCanvas, atom: int | None = None) -> bool:
    """Ask for a name and keep the selection, or the molecule *atom* is in, or else the whole
    drawing, as a template that attaches by *atom*. False when it was not kept."""
    title = "Save as Template"
    chosen = canvas.selected_atoms
    if atom is not None and atom not in chosen:
        chosen = canvas.sketch.fragment(atom)
    whole = not chosen
    objects = [*canvas.sketch.arrows, *canvas.sketch.pluses] if whole else []
    part = subset(canvas.sketch, chosen or canvas.sketch.atoms, objects)
    try:
        user_templates.of_drawing(part, title, atom)  # before a name is asked for
    except user_templates.TemplateError as err:
        ask.tell(parent, title, "This drawing cannot be a template.", detail=str(err))
        return False
    name = ask.text(parent, title, "Name", action="Save", problem=_taken())
    if name is None:
        return False
    try:
        user_templates.add(user_file(), user_templates.entry_of(part, name, atom))
    except (user_templates.TemplateError, OSError) as err:
        ask.tell(parent, title, "The template was not saved.", detail=str(err))
        return False
    canvas.notify(f"Saved {name} in the Template Library, under {MINE}.")
    return True


@lru_cache(maxsize=256)
def _drawing(text: str, dark: bool, ratio: float) -> QPixmap:
    """*text*: SMILES, or a molfile, which is shown as it was drawn."""
    from rdkit import Chem

    from chemsuite.chem.depict import fitted_size, render_png

    # a little larger than the table's bond length, so small rings stay small but readable;
    # the list centers each drawing in its tile
    mol = Chem.MolFromMolBlock(text) if "\n" in text else Chem.MolFromSmiles(text)
    width, height = fitted_size(mol, round(TILE.width() / ZOOM), round(TILE.height() / ZOOM))
    width, height = round(width * ZOOM), round(height * ZOOM)
    drawing = QPixmap()
    drawing.loadFromData(render_png(mol, width, height, scale=ratio, dark=dark), "PNG")
    drawing.setDevicePixelRatio(ratio)
    return drawing


class _TileDelegate(QStyledItemDelegate):
    """A drawing over its name, the whole tile tinted when it is chosen."""

    def sizeHint(self, option: QStyleOptionViewItem, index: QModelIndex) -> QSize:
        return TILE_CELL

    def paint(self, painter: QPainter, option: QStyleOptionViewItem, index: QModelIndex) -> None:
        palette = option.palette
        tile = option.rect.adjusted(4, 4, -4, -4)
        if option.state & QStyle.StateFlag.State_Selected:
            painter.save()
            painter.setRenderHint(QPainter.RenderHint.Antialiasing)
            painter.setPen(QPen(palette.highlight().color(), 1))
            painter.setBrush(selection_tint(palette))
            painter.drawRoundedRect(QRectF(tile).adjusted(0.5, 0.5, -0.5, -0.5), RADIUS, RADIUS)
            painter.restore()
        drawing = QRect(tile.left(), tile.top() + 2, tile.width(), TILE.height())
        index.data(Qt.ItemDataRole.DecorationRole).paint(painter, drawing)
        painter.setPen(palette.text().color())
        painter.setFont(option.font)
        name = QRect(tile.left() + 2, drawing.bottom() + 2, tile.width() - 4, 0)
        name.setBottom(tile.bottom() - 1)
        flags = Qt.AlignmentFlag.AlignHCenter | Qt.AlignmentFlag.AlignTop
        painter.drawText(name, flags | Qt.TextFlag.TextWordWrap, index.data())


class TemplateLibrary(QDialog):
    """Groups on the left, drawings on the right; double-click (or OK) picks one."""

    chosen = Signal(object)  # the Template

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Template Library")
        self.search = QLineEdit()
        self.search.setPlaceholderText("Find a template")
        self.search.setClearButtonEnabled(True)
        self.groups = PageList()
        self.groups.addItems([ALL, *library.GROUPS, MINE])
        self.groups.setFixedWidth(180)
        self.groups.setCurrentRow(0)
        self.tiles = QListWidget()
        self.tiles.setViewMode(QListView.ViewMode.IconMode)
        self.tiles.setResizeMode(QListView.ResizeMode.Adjust)
        self.tiles.setMovement(QListView.Movement.Static)
        self.tiles.setIconSize(TILE)
        self.tiles.setGridSize(TILE_CELL)
        self.tiles.setItemDelegate(_TileDelegate(self.tiles))
        self.tiles.setUniformItemSizes(True)
        self.buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        self.use_button = self.buttons.button(QDialogButtonBox.StandardButton.Ok)
        self.use_button.setText("Use Template")
        mark_primary(self.use_button)
        self.buttons.setContentsMargins(20, 12, 20, 16)
        right = QVBoxLayout()
        right.setContentsMargins(20, 20, 20, 20)
        right.setSpacing(8)
        right.addWidget(self.search)
        right.addWidget(self.tiles, 1)
        body = QHBoxLayout()
        body.setSpacing(0)
        body.addWidget(self.groups)
        body.addWidget(_rule(QFrame.Shape.VLine))
        body.addLayout(right, 1)
        layout = QVBoxLayout(self)  # laid out as the Settings window is
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addLayout(body, 1)
        layout.addWidget(_rule(QFrame.Shape.HLine))
        layout.addWidget(self.buttons)
        self.resize(870, 580)

        self.search.textChanged.connect(lambda _t: self.fill())
        self.groups.currentRowChanged.connect(lambda _r: self.fill())
        self.tiles.itemDoubleClicked.connect(lambda _item: self.accept())
        self.tiles.currentItemChanged.connect(lambda *_: self._update_ok())
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        self.tiles.setContextMenuPolicy(Qt.ContextMenuPolicy.CustomContextMenu)
        self.tiles.customContextMenuRequested.connect(self._show_menu)
        self.read_mine()
        self.fill()

    def read_mine(self) -> None:
        self.mine = {entry.name: entry for entry in user_templates.load(user_file())}

    def fill(self) -> None:
        group = self.groups.currentItem().text() if self.groups.currentItem() else ALL
        words = self.search.text().strip().lower()
        shown = [(e.name, e.smiles, e.group) for e in library.search(words)]
        shown += [(n, e.molblock, MINE) for n, e in self.mine.items() if words in n.lower()]
        if group != ALL and not words:  # a search looks in every group
            shown = [tile for tile in shown if tile[2] == group]
        dark = self.palette().base().color().lightness() < 128
        ratio = self.devicePixelRatioF()
        self.tiles.clear()
        for name, text, where in shown:
            item = QListWidgetItem(QIcon(_drawing(text, dark, ratio)), name)
            item.setData(Qt.ItemDataRole.UserRole, name)
            item.setToolTip(f"{name} · {where}")
            self.tiles.addItem(item)
        if self.tiles.count():
            self.tiles.setCurrentRow(0)
        self._update_ok()

    def names(self) -> list[str]:
        return [
            self.tiles.item(i).data(Qt.ItemDataRole.UserRole) for i in range(self.tiles.count())
        ]

    def current(self) -> str | None:
        item = self.tiles.currentItem()
        return item.data(Qt.ItemDataRole.UserRole) if item is not None else None

    def _update_ok(self) -> None:
        self.use_button.setEnabled(self.current() is not None)

    def accept(self) -> None:
        name = self.current()
        if name is None:
            return
        mine = self.mine.get(name)
        picked = library.template(name) if mine is None else user_templates.template(mine)
        super().accept()
        self.chosen.emit(picked)

    # -- the user's own ----------------------------------------------------------------------

    def tile_menu(self, name: str) -> QMenu | None:
        """Rename and Delete, for one of the user's own."""
        if name not in self.mine:
            return None
        menu = QMenu(self)
        menu.addAction("Rename…", lambda: self.rename(name))
        menu.addAction("Delete…", lambda: self.delete(name))
        return menu

    def _show_menu(self, at) -> None:
        item = self.tiles.itemAt(at)
        menu = self.tile_menu(item.data(Qt.ItemDataRole.UserRole)) if item is not None else None
        if menu is not None:
            menu.exec(self.tiles.viewport().mapToGlobal(at))

    def rename(self, name: str) -> None:
        title = "Rename Template"
        new = ask.text(self, title, "Name", name, action="Rename", problem=_taken(but=name))
        if new is not None and new != name:
            self._change(title, lambda: user_templates.rename(user_file(), name, new))

    def delete(self, name: str) -> None:
        if ask.confirm(self, "Delete Template", f"Delete {name}?", "Delete", risky=True):
            self._change("Delete Template", lambda: user_templates.delete(user_file(), name))

    def _change(self, title: str, change: Callable[[], None]) -> None:
        try:
            change()
        except OSError as err:
            ask.tell(self, title, "Your templates were not changed.", detail=str(err))
        self.read_mine()
        self.fill()


def _rule(shape: QFrame.Shape) -> QFrame:
    line = QFrame()
    line.setFrameShape(shape)
    line.setFrameShadow(QFrame.Shadow.Plain)
    line.setEnabled(False)
    return line
