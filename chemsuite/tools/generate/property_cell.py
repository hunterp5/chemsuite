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
"""The first cell of an objective row: what the endpoint is computed from.

The MPO dialog's first cell picks a column. This one cannot, because a molecule REINVENT has
just invented is in no table, so it picks what to *compute*: a descriptor, a saved model, a
permeability model, an alert set — or one of REINVENT's own scoring components, which is the one
kind chemsuite does not compute at all (:mod:`chemsuite.generate.components`).

A REINVENT component brings two things the other kinds do not. It may ask for one thing of its
own, a SMARTS or a set of reference structures, which is the third widget here; and its
desirability is drawn by REINVENT rather than by chemsuite, so only the curve shapes
:mod:`chemsuite.generate.scoring` renders exactly are allowed on such a row — the grid, not this
cell, is what narrows them.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Signal
from PySide6.QtWidgets import (
    QComboBox,
    QFileDialog,
    QHBoxLayout,
    QLineEdit,
    QPushButton,
    QWidget,
)

from chemsuite.generate.components import SMARTS, by_key
from chemsuite.generate.objective import (
    ALERTS,
    DESCRIPTOR,
    MODEL,
    PERMEABILITY,
    REINVENT,
    Endpoint,
    choices_for,
)
from chemsuite.qsar.model import SUFFIX

#: the kinds offered, in the order a chemist reaches for them
KINDS = (
    (DESCRIPTOR, "Descriptor"),
    (MODEL, "Model"),
    (PERMEABILITY, "Permeability"),
    (ALERTS, "Alerts"),
    (REINVENT, "REINVENT"),
)
MODEL_FILTER = f"chemsuite models (*{SUFFIX})"
PLACEHOLDERS = {SMARTS: "SMARTS", "smiles": "Reference SMILES, one per line or comma separated"}


class PropertyCell(QWidget):
    """What one endpoint is computed from: a kind, and either a choice or a model file."""

    changed = Signal()

    def __init__(self) -> None:
        super().__init__()
        self._generator = ""
        self.kind = QComboBox()
        for key, title in KINDS:
            self.kind.addItem(title, key)
        self.choice = QComboBox()
        self.file = QPushButton("Choose…")
        self.file.setAutoDefault(False)
        self.file.setToolTip(f"A model saved as a {SUFFIX} file")
        self.param = QLineEdit()
        self._path = ""

        box = QHBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(4)
        box.addWidget(self.kind, 1)
        box.addWidget(self.choice, 2)
        box.addWidget(self.file, 2)
        box.addWidget(self.param, 2)
        self.kind.currentIndexChanged.connect(self._follow_kind)
        self.choice.currentIndexChanged.connect(self._follow_choice)
        self.param.textChanged.connect(lambda _t: self.changed.emit())
        self.file.clicked.connect(self._browse)
        self._follow_kind()

    # -- what it holds -----------------------------------------------------------------------
    def kind_key(self) -> str:
        return str(self.kind.currentData())

    def key(self) -> str:
        """What the endpoint is computed from: a catalog key, or a model's path."""
        if self.kind_key() == MODEL:
            return self._path
        return str(self.choice.currentData() or "")

    def param_text(self) -> str:
        """What the chemist filled in for a component that asks for something."""
        return self.param.text().strip() if self.kind_key() == REINVENT else ""

    def title(self) -> str:
        """What to call it in the table and in REINVENT's config."""
        if self.kind_key() == MODEL:
            return Path(self._path).stem if self._path else ""
        return self.choice.currentText()

    def set_endpoint(self, item: Endpoint) -> None:
        self.kind.setCurrentIndex(max(0, self.kind.findData(item.kind)))
        self._follow_kind()
        if item.kind == MODEL:
            self._set_path(item.key)
            return
        found = self.choice.findData(item.key)
        if found < 0:  # an endpoint whose property this install does not have: shown, flagged
            self.choice.addItem(item.name or item.key, item.key)
            found = self.choice.count() - 1
        self.choice.setCurrentIndex(found)
        self.param.setText(item.param)

    def set_generator(self, key: str) -> None:
        """Narrow the components to the ones *key* can use, keeping the choice where possible."""
        if key == self._generator:
            return
        self._generator = key
        if self.kind_key() == REINVENT:
            wanted = self.key()
            self._fill()
            self._keep(wanted)
            self._follow_choice()

    def _keep(self, wanted: str) -> None:
        """Select *wanted* again after the list was rebuilt, adding it back if it has gone.

        A component this generator cannot use stays in the row rather than being swapped for
        whatever is first: the chemist sees what they chose, and the dialog's ⚠ says why it
        cannot run.
        """
        if not wanted:
            return
        found = self.choice.findData(wanted)
        if found < 0:
            component = by_key(wanted)
            self.choice.addItem(component.title if component else wanted, wanted)
            found = self.choice.count() - 1
        self.choice.setCurrentIndex(found)

    # -- behavior ----------------------------------------------------------------------------
    def _follow_kind(self) -> None:
        kind = self.kind_key()
        is_model = kind == MODEL
        self.choice.setVisible(not is_model)
        self.file.setVisible(is_model)
        if not is_model:
            self._fill()
        self._follow_choice()

    def _fill(self) -> None:
        self.choice.blockSignals(True)
        try:
            self.choice.clear()
            for key, title in choices_for(self.kind_key(), self._generator):
                self.choice.addItem(title, key)
        finally:
            self.choice.blockSignals(False)

    def _follow_choice(self) -> None:
        """Show the component's own box, if it has one, and say what the component is."""
        found = by_key(self.key()) if self.kind_key() == REINVENT else None
        wants = bool(found and found.param)
        self.param.setVisible(wants)
        if found is not None:
            self.param.setPlaceholderText(PLACEHOLDERS.get(found.param, ""))
            self.choice.setToolTip(found.tip())
        else:
            self.choice.setToolTip("")
        self.changed.emit()

    def _browse(self) -> None:
        path, _ = QFileDialog.getOpenFileName(self, "Choose Model", "", MODEL_FILTER)
        if path:
            self._set_path(path)

    def _set_path(self, path: str) -> None:
        self._path = str(path)
        name = Path(self._path).name
        self.file.setText(name or "Choose…")
        self.file.setToolTip(self._path or f"A model saved as a {SUFFIX} file")
        self.changed.emit()
