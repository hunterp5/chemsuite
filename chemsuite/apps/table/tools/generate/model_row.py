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
"""The Model row Generate and Optimize share: the stock prior, or one fine-tuned here.

The row lists only the models fine-tuned from the generator that is chosen, because REINVENT reads
a model's own vocabulary and architecture from the file: a Mol2Mol model cannot be sampled as a de
novo one. A model whose file has gone — another machine's document, or a cleared cache — is still
listed, and :meth:`ModelChoice.problem` is what stops the run.
"""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import Signal
from PySide6.QtWidgets import QComboBox, QFileDialog, QHBoxLayout, QPushButton, QWidget

from chemsuite.apps.table.document.tool_api import ToolContext

from .models import PART_KEY, TunedModels

#: what a model file is called; ``.chkpt`` is a campaign's checkpoint, which samples as a model
MODEL_FILTER = "REINVENT models (*.prior *.model *.chkpt);;All files (*)"
STOCK = "The prior REINVENT ships, or a model fine-tuned on this document's own molecules."


class ModelChoice(QWidget):
    """Which model a run starts from: the stock prior, or a fine-tuned one."""

    changed = Signal()

    def __init__(self, ctx: ToolContext) -> None:
        super().__init__()
        self.part: TunedModels = ctx.document_part(PART_KEY, TunedModels)
        self._generator = "denovo"
        self._browsed = ""

        self.which = QComboBox()
        self.which.currentIndexChanged.connect(lambda _i: self.changed.emit())
        self.browse_button = QPushButton("Browse…")
        self.browse_button.setToolTip("Choose a model file fine-tuned outside this document.")
        self.browse_button.clicked.connect(self.browse)

        box = QHBoxLayout(self)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(8)
        box.addWidget(self.which, 1)
        box.addWidget(self.browse_button)

        self.part.changed.connect(self._reload)
        self.reload()

    # -- what it offers ----------------------------------------------------------------------
    def set_generator(self, generator: str) -> None:
        """Only models fine-tuned from *generator* can be sampled by it."""
        if generator != self._generator:
            self._generator = generator
            self.reload()

    def reload(self) -> None:
        """Fill the list from the document, keeping the chosen model if it is still offered."""
        wanted = self.value()
        self.which.blockSignals(True)
        self.which.clear()
        self.which.addItem("Prior (stock)", "")
        for item in self.part.for_generator(self._generator):
            label = item.title if item.exists else f"{item.title} (missing)"
            self.which.addItem(label, item.path)
        if self._browsed and self.which.findData(self._browsed) < 0:
            self.which.addItem(Path(self._browsed).name, self._browsed)
        found = self.which.findData(wanted)
        self.which.setCurrentIndex(max(0, found))
        self.which.blockSignals(False)
        self.changed.emit()

    def _reload(self, _key: str) -> None:
        self.reload()

    def browse(self) -> None:
        path, _chosen = QFileDialog.getOpenFileName(self, "Choose Model", "", MODEL_FILTER)
        if not path:
            return
        self._browsed = path
        self.set_value(path)

    # -- what it says ------------------------------------------------------------------------
    def value(self) -> str:
        """The model file to run, or ``""`` for the generator's stock prior."""
        return str(self.which.currentData() or "")

    def set_value(self, path: str) -> None:
        wanted = str(path or "")
        if wanted and self.which.findData(wanted) < 0:
            self._browsed = wanted
            self.reload()
            return
        self.which.setCurrentIndex(max(0, self.which.findData(wanted)))

    def problem(self) -> str:
        """Why the chosen model cannot be run, or ``""``."""
        chosen = self.value()
        if not chosen:
            return ""
        if not Path(chosen).is_file():
            found = self.part.find_path(chosen)
            name = found.title if found is not None else Path(chosen).name
            return f"The model {name} is not on this computer any more."
        return ""
