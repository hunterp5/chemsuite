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

"""The sketcher's shortcut sheet (Help ▸ Shortcuts and Hotkeys): every key by where it works.
The atom and bond keys come from the tables the keyboard itself uses, so the sheet cannot say
something else."""

from __future__ import annotations

from PySide6.QtCore import Qt
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import (
    QDialog,
    QHBoxLayout,
    QHeaderView,
    QLineEdit,
    QTreeWidget,
    QTreeWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.chem.sketch import hotkeys

Row = tuple[str, str]


def key_name(key: str) -> str:
    """A key as it is found on the keyboard: Shift+F, not F."""
    return f"Shift+{key}" if key.isalpha() and key.isupper() else key.upper()


def _rows(*tables: tuple[hotkeys.Key, ...]) -> list[Row]:
    return [
        (" or ".join(key_name(k) for k in key.keys if k != "−"), key.title)
        for table in tables
        for key in table
    ]


def _native(keys: str) -> str:
    return QKeySequence(keys).toString(QKeySequence.SequenceFormat.NativeText)


def sheet() -> dict[str, list[Row]]:
    """Section -> (keys, what they do)."""
    return {
        "Over an Atom: Elements": _rows(hotkeys.ELEMENTS),
        "Over an Atom: Abbreviations": _rows(hotkeys.LABELS),
        "Over an Atom: Bonds, Groups and Rings": _rows(hotkeys.GROUPS),
        "Over an Atom: Other": [
            *_rows(hotkeys.MARKS),
            ("=", "Choose an abbreviation"),
            ("Enter", "Type a label"),
            ("Delete", "Erase"),
        ],
        "Over a Bond": [*_rows(hotkeys.BONDS), ("Delete", "Erase")],
        "Moving Along the Molecule": [
            ("Arrow keys", "To the next bond or atom that way"),
            ("Shift+arrow keys", "From atom to atom, or bond to bond"),
            (_native("Alt+Shift+Up").replace("Up", "arrow keys").replace("↑", "arrow keys"),
             "To the nearest other molecule"),
            ("Enter", "Back to the last atom"),
        ],
        "With a Selection": [
            ("Arrow keys", "Move by 1 point"),
            ("Shift+arrow keys", "Move by 10 points"),
            (f"{_native('Alt+Up')}, {_native('Alt+Down')}", "Rotate by 15°"),
            (f"{_native('Alt+Left')}, {_native('Alt+Right')}", "Rotate by 1°"),
            (f"{_native('Alt+H')}, {_native('Alt+V')}", "Flip"),
            ("Delete", "Erase"),
        ],
        "While Writing Text": [
            (_native("Ctrl+Return"), "Finish"),
            ("Esc", "Leave it as it was"),
            (f"{_native('Ctrl+B')}, {_native('Ctrl+I')}", "Bold, italic"),
            (f"{_native('Ctrl+=')}, {_native('Ctrl++')}", "Subscript, superscript"),
            (_native("Ctrl+Shift+F"), "Subscript the numbers in formulas"),
        ],
        "Tools, Over Nothing": [
            ("Space or Esc", "Select"),
            ("X, 1, 2, 3", "Single, single, double and triple bond"),
            ("Shift+X", "Chain"),
            ("J", "Benzene"),
            ("T", "Next ring"),
            ("Shift+T", "Template library"),
            ("C, N, O, S, P, F, H, I, L, B, D", "Element (L: Cl, B: Br, D: deuterium)"),
            ("Shift+S, Shift+B", "Silicon, boron"),
            ("+, -", "Charge"),
            ("Delete", "Eraser"),
        ],
        "Commands": [
            (_native("Ctrl+Shift+K"), "Clean Structure"),
            (_native("Ctrl+Shift+M"), "Copy as a molfile"),
            (_native("Alt+E"), "Enhanced stereo"),
            (_native("Ctrl+Shift+A"), "Clear Selection"),
            ("?", "This sheet, over nothing"),
        ],
    }  # fmt: skip


class ShortcutSheet(QDialog):
    """Stays open beside the drawing; the field at the top finds a key or what it does."""

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self.setWindowTitle("Shortcuts and Hotkeys")
        self.setModal(False)
        self.search = QLineEdit()
        self.search.setPlaceholderText("Find a key")
        self.search.setClearButtonEnabled(True)
        self.tree = QTreeWidget()
        self.tree.setColumnCount(2)
        self.tree.setHeaderLabels(["Key", "Does"])
        self.tree.setRootIsDecorated(False)
        self.tree.setFocusPolicy(Qt.FocusPolicy.NoFocus)
        self.tree.header().setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        for section, rows in sheet().items():
            top = QTreeWidgetItem([section])
            font = top.font(0)
            font.setBold(True)
            top.setFont(0, font)
            self.tree.addTopLevelItem(top)
            top.setFirstColumnSpanned(True)
            for keys, does in rows:
                top.addChild(QTreeWidgetItem([keys, does]))
        self.tree.expandAll()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(12, 12, 12, 12)
        layout.setSpacing(8)
        line = QHBoxLayout()
        line.addWidget(self.search)
        layout.addLayout(line)
        layout.addWidget(self.tree, 1)
        self.resize(460, 620)
        self.search.textChanged.connect(self.show_matches)

    def show_matches(self, text: str) -> None:
        words = text.strip().lower()
        for i in range(self.tree.topLevelItemCount()):
            top = self.tree.topLevelItem(i)
            shown = 0
            for j in range(top.childCount()):
                row = top.child(j)
                match = words in row.text(0).lower() or words in row.text(1).lower()
                row.setHidden(not match)
                shown += match
            top.setHidden(not shown)
