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

"""File ▸ Export Image…: the drawing as a picture in a journal's style, at its printed size."""

from __future__ import annotations

from pathlib import Path

from PySide6.QtCore import QRectF, QSize, Qt
from PySide6.QtGui import QPainter
from PySide6.QtWidgets import QCheckBox, QComboBox, QDoubleSpinBox, QFileDialog, QLabel, QWidget

from chemsuite.chem.sketch.style import LIMITS, STYLES, TITLES, Style
from chemsuite.ui.shell import ask
from chemsuite.ui.sketcher import clipboard, drawing, export
from chemsuite.ui.sketcher.canvas import SketchCanvas
from chemsuite.ui.widgets.dialogs.kit import ToolDialog

MM = 25.4 / 72
HELP = {
    "bond": "The length of a bond on paper",
    "line": "The thickness of bonds and arrows",
    "bold": "The thickness of bold bonds; the wide end of a wedge is 1.5 times this",
    "margin": "The space between an atom's label and the bonds that end at it",
    "hash": "The distance between the lines of a hashed bond",
    "spacing": "The distance between the lines of a double bond, of its length",
    "label": "The type size of atom labels",
}


class _Preview(QWidget):
    """The picture on white, shrunk to fit (never enlarged past twice its size)."""

    def __init__(self) -> None:
        super().__init__()
        self.picture: export.Picture | None = None
        self.setMinimumSize(QSize(300, 200))

    def show_picture(self, picture: export.Picture) -> None:
        self.picture = picture
        self.update()

    def paintEvent(self, _event) -> None:
        p = QPainter(self)
        p.setRenderHint(QPainter.RenderHint.Antialiasing)
        p.fillRect(self.rect(), Qt.GlobalColor.white)
        if self.picture is not None:
            w, h = self.picture.width, self.picture.height
            by = min(2.0, self.width() / w, self.height() / h)
            box = QRectF(0, 0, w * by, h * by)
            box.moveCenter(QRectF(self.rect()).center())
            p.translate(box.topLeft())
            p.scale(by, by)
            drawing.draw(p, self.picture.page)
        p.end()


class ImageDialog(ToolDialog):
    """Asks for a style and a format, then for the file."""

    def __init__(self, parent: QWidget | None, canvas: SketchCanvas) -> None:
        super().__init__(parent, "Export Image", guide="the-sketcher")
        self.canvas = canvas
        self.part = clipboard.chosen(canvas)
        self.path = ""
        options = export.Options.load()
        self.custom = options.custom  # the last sizes typed that can be drawn

        look = self.section("Style")
        self.preview = _Preview()
        look.wide(self.preview)
        self.style_box = QComboBox()
        self.style_box.addItems([*STYLES, export.CUSTOM])
        look.row("Style", self.style_box, "A journal's sizes, or your own under Sizes")
        self.color_box = QComboBox()
        self.color_box.addItem("Black", False)
        self.color_box.addItem("By Element", True)
        look.row("Atom Labels", self.color_box, "Colors you gave atoms and bonds are kept")
        self.size_label = QLabel()
        look.row("Printed Size", self.size_label)

        sizes = self.section("Sizes", collapsed=options.style != export.CUSTOM)
        self.fields: dict[str, QDoubleSpinBox] = {}
        for name, title in TITLES.items():
            box = QDoubleSpinBox()
            box.setDecimals(2)
            box.setRange(*LIMITS[name])
            box.setSingleStep(0.1)
            box.setSuffix(" %" if name == "spacing" else " pt")
            sizes.row(title, box, HELP[name])
            self.fields[name] = box

        output = self.section("Output")
        self.format_box = QComboBox()
        for kind, title in export.FORMATS.items():
            self.format_box.addItem(title, kind)
        output.row("Format", self.format_box, "SVG and PDF stay sharp at any size")
        self.dpi_box = QComboBox()
        for dpi in sorted({300, 600, 1200, options.dpi}):
            self.dpi_box.addItem(f"{dpi} dpi", dpi)
        output.row("Resolution", self.dpi_box)
        self.clear_box = QCheckBox("Transparent background")
        output.row("", self.clear_box)
        self.output = output

        self.style_box.setCurrentText(options.style)
        self._show_sizes(options.sizes)
        self.color_box.setCurrentIndex(self.color_box.findData(options.by_element))
        self.format_box.setCurrentIndex(self.format_box.findData(options.format))
        self.dpi_box.setCurrentIndex(self.dpi_box.findData(options.dpi))
        self.clear_box.setChecked(options.transparent)
        self.style_box.currentTextChanged.connect(self._style_chosen)
        for box in self.fields.values():
            box.valueChanged.connect(self._size_typed)
        for choice in (self.color_box, self.format_box, self.dpi_box):
            choice.currentIndexChanged.connect(lambda _i: self.refresh())
        self.refresh()

    # -- fields ------------------------------------------------------------------------------

    def _show_sizes(self, style: Style) -> None:
        for name, value in style.sizes().items():
            box = self.fields[name]
            box.blockSignals(True)
            box.setValue(value)
            box.blockSignals(False)

    def _style_chosen(self, name: str) -> None:
        self._show_sizes(STYLES.get(name, self.custom))
        self.refresh()

    def _size_typed(self) -> None:
        self.style_box.blockSignals(True)
        self.style_box.setCurrentText(export.CUSTOM)
        self.style_box.blockSignals(False)
        typed = self._typed()
        if not typed.problem():
            self.custom = typed
        self.refresh()

    def _typed(self) -> Style:
        return Style(**{key: box.value() for key, box in self.fields.items()})

    def options(self) -> export.Options:
        name = self.style_box.currentText()
        return export.Options(
            style=name,
            custom=self._typed() if name == export.CUSTOM else self.custom,
            by_element=self.color_box.currentData(),
            format=self.format_box.currentData(),
            dpi=self.dpi_box.currentData(),
            transparent=self.clear_box.isChecked(),
        )

    # -- the kit -----------------------------------------------------------------------------

    def problem(self) -> str:
        return self.options().sizes.problem()

    def verb(self) -> str:
        return "Export…"

    def refresh(self) -> None:
        options = self.options()
        for field in (self.dpi_box, self.clear_box):
            self.output.set_row_visible(field, options.format == "png")
        if not options.sizes.problem():
            picture = export.lay_out(self.canvas, self.part, options)
            self.preview.show_picture(picture)
            self.size_label.setText(f"{picture.width * MM:.1f} × {picture.height * MM:.1f} mm")
        super().refresh()

    def ask_path(self, kind: str) -> str:
        title = export.FORMATS[kind]
        path, _filter = QFileDialog.getSaveFileName(
            self, "Export Image", f"structure.{kind}", f"{title} (*.{kind})"
        )
        if path and Path(path).suffix.lower() != f".{kind}":
            path += f".{kind}"
        return path

    def accept(self) -> None:
        if self.problem():
            self.refresh()
            return
        options = self.options()
        path = self.path or self.ask_path(options.format)
        if not path:
            return  # the dialog stays, to change something and try again
        picture = export.lay_out(self.canvas, self.part, options)
        try:
            data = export.file_bytes(picture, options.format, options.dpi, options.transparent)
            Path(path).write_bytes(data)
        except (ValueError, OSError) as err:
            ask.tell(self, "Export Image", "The image was not saved.", detail=str(err))
            return
        options.save()
        self.canvas.notify(f"Exported {Path(path).name}.")
        super().accept()
