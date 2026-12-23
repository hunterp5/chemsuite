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
"""The Models pane: the generators this document has fine-tuned, and what each one learned.

The pane draws the document's models; it does not own them (``models.py`` is the document part),
and it never owns the files either. Remove takes a model out of the document and leaves its file
where it is, because a run may be reading it and a chemist may have the path in another document.
"""

from __future__ import annotations

import math
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QComboBox,
    QFileDialog,
    QHBoxLayout,
    QLabel,
    QPushButton,
    QVBoxLayout,
)

from chemsuite.apps.table.document.tool_api import ToolContext, ToolPanel
from chemsuite.apps.table.generate.config import generator_for
from chemsuite.core.wording import plural

from .models import PART_KEY, TunedModel, TunedModels

TOOL_ID = "generate_models"


def open_models(ctx: ToolContext, state: dict | None = None):
    """Open the Models pane, or raise the one this document already has."""
    found = ctx.find_panel(TOOL_ID)
    if isinstance(found, ModelsPanel):
        if state:
            found.set_state(state)
        return found
    panel = ModelsPanel(ctx)
    if state:
        panel.set_state(state)
    ctx.add_panel(panel, panel.title())
    return panel


def _megabytes(size: int) -> str:
    return "—" if size <= 0 else f"{size / 1024 / 1024:.0f} MB"


class ModelsPanel(ToolPanel):
    """The fine-tuned models this document holds, and the one being looked at."""

    tool_id = TOOL_ID

    def __init__(self, ctx: ToolContext) -> None:
        super().__init__()
        self.ctx = ctx
        self.part: TunedModels = ctx.document_part(PART_KEY, TunedModels)
        self._showing = ""

        self.which = QComboBox()
        self.which.setMinimumWidth(220)
        self.which.currentIndexChanged.connect(lambda _i: self._follow_choice())
        self.forget_button = QPushButton("Remove")
        self.forget_button.setToolTip(
            "Take this model out of the document. Its file is left where it is."
        )
        self.forget_button.clicked.connect(self.forget_model)

        self.headline = QLabel()
        self.headline.setTextFormat(Qt.TextFormat.PlainText)
        self.detail = QLabel()
        self.detail.setTextFormat(Qt.TextFormat.PlainText)
        self.detail.setWordWrap(True)
        self.where = QLabel()
        self.where.setTextFormat(Qt.TextFormat.PlainText)
        self.where.setWordWrap(True)

        self.generate_button = QPushButton("Generate from This…")
        self.generate_button.setToolTip("Open Generate with this model chosen.")
        self.generate_button.clicked.connect(self.generate_from)
        self.copy_button = QPushButton("Save a Copy…")
        self.copy_button.setToolTip("Write the model file somewhere of your own.")
        self.copy_button.clicked.connect(self.save_copy)

        top = QHBoxLayout()
        top.setSpacing(8)
        top.addWidget(self.which, 1)
        top.addStretch(1)  # with one model the chooser is hidden: Remove keeps its own size
        top.addWidget(self.forget_button)
        actions = QHBoxLayout()
        actions.setSpacing(8)
        actions.addWidget(self.generate_button)
        actions.addWidget(self.copy_button)
        actions.addStretch(1)
        box = QVBoxLayout(self)
        box.setContentsMargins(12, 12, 12, 12)
        box.setSpacing(8)
        box.addLayout(top)
        box.addWidget(self.headline)
        box.addWidget(self.detail)
        box.addWidget(self.where)
        box.addStretch(1)
        box.addLayout(actions)

        self.part.changed.connect(self._changed)
        self.reload()

    # -- the panel ---------------------------------------------------------------------------
    def title(self) -> str:
        return "Models"

    def state(self) -> dict:
        """What reopens the pane with the document: which model was being looked at."""
        return {"showing": self._showing} if self._showing else {}

    def set_state(self, saved: dict) -> None:
        self.show_model(str(saved.get("showing", "")))

    def close_panel(self) -> None:
        self.part.changed.disconnect(self._changed)

    # -- what it draws -----------------------------------------------------------------------
    def reload(self) -> None:
        """Fill the chooser from the document, keeping the model being looked at."""
        kept = self.part.all()
        wanted = self._showing or (kept[-1].key if kept else "")
        self.which.blockSignals(True)
        self.which.clear()
        for item in reversed(kept):  # newest first
            self.which.addItem(item.title, item.key)
        found = self.which.findData(wanted)
        self.which.setCurrentIndex(max(0, found))
        self.which.blockSignals(False)
        self.which.setVisible(len(kept) > 1)
        self._follow_choice()

    def show_model(self, key: str) -> None:
        """Look at the model *key* names (the dialog calls this when a fine-tune ends)."""
        if key:
            self._showing = key
        self.reload()

    def current(self) -> TunedModel | None:
        key = str(self.which.currentData() or "")
        return self.part.find(key) if key else None

    def _follow_choice(self) -> None:
        model = self.current()
        self._showing = model.key if model is not None else ""
        self._draw(model)

    def _changed(self, key: str) -> None:
        known = {self.which.itemData(index) for index in range(self.which.count())}
        if key not in known or self.part.find(self._showing) is None:
            self.reload()  # a model was added or removed: the chooser changed too
        elif key == self._showing:
            self._draw(self.current())

    def _draw(self, model: TunedModel | None) -> None:
        if model is None:
            self.headline.setText("No fine-tuned model yet")
            self.detail.setText("")
            self.where.setText("")
            for button in (self.generate_button, self.copy_button, self.forget_button):
                button.setEnabled(False)
            self.titleChanged.emit(self.title())
            return

        generator = generator_for(model.generator).label
        when = model.made[:16].replace("T", " ")
        head = f"{model.title} · {generator}"
        if when:
            head += f" · {when}"
        self.headline.setText(head)

        detail = f"{plural(model.trained, 'molecule')}, {plural(model.epochs, 'epoch')}"
        if model.held_back:
            detail += f", {model.held_back:,} held back"
        if model.best_epoch:
            loss = f"{model.best_loss:.3f}" if math.isfinite(model.best_loss) else "—"
            detail += f" · kept epoch {model.best_epoch:,} (loss {loss})"
        detail += f" · {_megabytes(model.size)}"
        self.detail.setText(detail)
        self.where.setText(model.path if model.exists else f"{model.path} (missing)")

        self.generate_button.setEnabled(model.exists)
        self.copy_button.setEnabled(model.exists)
        self.forget_button.setEnabled(True)
        self.titleChanged.emit(f"{self.title()} · {model.title}")

    # -- the buttons -------------------------------------------------------------------------
    def generate_from(self) -> None:
        """Generate, with this model in place of the stock prior."""
        model = self.current()
        if model is None or not model.exists:
            return
        from .dialog import GenerateDialog

        dialog = GenerateDialog(self.ctx)
        dialog.generator.setCurrentIndex(max(0, dialog.generator.findData(model.generator)))
        dialog.model.set_value(model.path)
        self.ctx.show_dialog(dialog)

    def save_copy(self) -> None:
        """Copy the model file somewhere the cache being cleared will not reach."""
        import shutil

        model = self.current()
        if model is None or not model.exists:
            return
        suggested = f"{model.title}.prior".replace("/", "-")
        path, _chosen = QFileDialog.getSaveFileName(
            self, "Save a Copy", suggested, "REINVENT models (*.prior);;All files (*)"
        )
        if not path:
            return
        shutil.copy2(model.file, Path(path))
        self.ctx.show_message(f"{model.title} copied to {Path(path).name}")

    def forget_model(self) -> None:
        model = self.current()
        if model is not None:
            self.part.forget(model.key)
