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
"""The Export Image dialog: a drawing saved as a picture for slides and papers.

The picture keeps the view's shape and is drawn at the size asked for, not scaled up from the
screen: in pixels, or in centimeters or inches at a resolution, which is also written into the
file. The background can be left see-through. What is drawn is the caller's (:class:`Figure`).
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtGui import QGuiApplication, QImage, QPainter
from PySide6.QtWidgets import QCheckBox, QDialog, QDoubleSpinBox, QFileDialog, QSpinBox, QWidget

from .dialogs import Segmented, ToolDialog

PIXELS, CENTIMETERS, INCHES = "px", "cm", "in"
UNITS = ((PIXELS, "Pixels"), (CENTIMETERS, "cm"), (INCHES, "Inches"))
CM_PER_INCH = 2.54
MAX_PIXELS = 12_000  # a side; GPUs draw at least 16k, and a bigger PNG is no use
START_SCALE = 2  # the size first offered, in views
FORMATS = "PNG (*.png);;TIFF (*.tif *.tiff);;JPEG (*.jpg *.jpeg)"


@dataclass(frozen=True)
class Figure:
    """A view to export: its *width* and *height* on screen, and *draw*, which draws it at a
    width and height in pixels, see-through or not (a null image when it cannot). *problem*
    says why it cannot be exported at all."""

    width: int
    height: int
    draw: Callable[[int, int, bool], QImage]
    problem: str = ""


def save_image(image: QImage, path: str, dpi: int) -> bool:
    """Write *image* with its resolution recorded (JPEG has no transparency: white behind)."""
    dots_per_meter = round(dpi / CM_PER_INCH * 100)
    image.setDotsPerMeterX(dots_per_meter)
    image.setDotsPerMeterY(dots_per_meter)
    if Path(path).suffix.lower() in (".jpg", ".jpeg") and image.hasAlphaChannel():
        flat = QImage(image.size(), QImage.Format.Format_RGB32)
        flat.fill(Qt.GlobalColor.white)
        painter = QPainter(flat)
        painter.drawImage(0, 0, image)
        painter.end()
        flat.setDotsPerMeterX(dots_per_meter)
        flat.setDotsPerMeterY(dots_per_meter)
        image = flat
    return image.save(path)


class ExportImageDialog(ToolDialog):
    """Asks for a size, a background and a file, then saves *figure* there; *done_text* is told
    what was exported."""

    suffix = ".png"  # a file name typed without one
    filters = FORMATS

    def __init__(
        self,
        parent: QWidget | None,
        figure: Figure,
        *,
        guide: str = "",
        done_text: Callable[[str], None] | None = None,
    ) -> None:
        super().__init__(parent, "Export Image", guide=guide)
        self.figure = figure
        self.aspect = figure.width / max(figure.height, 1)
        self.path = ""
        self.suggested = "structure.png"
        self._done_text = done_text
        size = self.size_section = self.section("Size")
        self.units = Segmented(UNITS, PIXELS)
        size.row("Units", self.units, help="Size the picture in pixels, or in print units")
        self.width = _size_field()
        self.height = _size_field()
        size.row("Width", self.width)
        size.row("Height", self.height, help="Follows the width: the picture keeps the view's "
                 "shape, so labels and measurements stay where they are")  # fmt: skip
        self.dpi = QSpinBox()
        self.dpi.setRange(72, 2400)
        self.dpi.setValue(300)
        self.dpi.setSuffix(" dpi")
        size.row("Resolution", self.dpi, help="Dots per inch: turns cm or inches into pixels, "
                 "and is written into the file for page layout")  # fmt: skip
        output = self.output_section = self.section("Output")
        self.transparent = QCheckBox("See-through background")
        output.row("Background", self.transparent,
                   help="Leave the background out (PNG and TIFF), to lay the picture on a "
                   "colored slide")  # fmt: skip
        self._linking = False
        self.width.setValue(figure.width * START_SCALE)
        self._follow_width()
        self.width.valueChanged.connect(lambda _v: self._follow_width())
        self.height.valueChanged.connect(lambda _v: self._follow_height())
        self.units.changed.connect(self._convert)
        self.dpi.valueChanged.connect(lambda _v: self.refresh())
        self._unit = PIXELS
        self.refresh()

    # sizes
    def _to_pixels(self, value: float, unit: str | None = None) -> int:
        unit = unit or self.units.value()
        if unit == CENTIMETERS:
            return round(value / CM_PER_INCH * self.dpi.value())
        if unit == INCHES:
            return round(value * self.dpi.value())
        return round(value)

    def _from_pixels(self, pixels: float, unit: str) -> float:
        if unit == CENTIMETERS:
            return pixels / self.dpi.value() * CM_PER_INCH
        if unit == INCHES:
            return pixels / self.dpi.value()
        return pixels

    def pixel_size(self) -> tuple[int, int]:
        width = max(self._to_pixels(self.width.value()), 1)
        return width, max(round(width / self.aspect), 1)

    def _follow_width(self) -> None:
        if self._linking:
            return
        self._linking = True
        self.height.setValue(self.width.value() / self.aspect)
        self._linking = False
        self.refresh()

    def _follow_height(self) -> None:
        if self._linking:
            return
        self._linking = True
        self.width.setValue(self.height.value() * self.aspect)
        self._linking = False
        self.refresh()

    def _convert(self, unit: str) -> None:
        """Keep the picture's size when the units change."""
        pixels = self._to_pixels(self.width.value(), self._unit)
        self._unit = unit
        decimals = 0 if unit == PIXELS else 2
        for field in (self.width, self.height):
            field.setDecimals(decimals)
        self.width.setValue(self._from_pixels(pixels, unit))
        self.refresh()

    # the kit
    def problem(self) -> str:
        if self.figure.problem:
            return self.figure.problem
        width, height = self.pixel_size()
        if max(width, height) > MAX_PIXELS:
            return f"At most {MAX_PIXELS:,} pixels a side ({width:,} × {height:,} asked for)"
        return ""

    def verb(self) -> str:
        width, height = self.pixel_size()
        return f"Export {width:,} × {height:,} px"

    def accept(self) -> None:
        """Save the picture; the dialog stays open when no file is chosen or it fails."""
        self.refresh()
        if self.primary.isEnabled() and self.export():
            self.done(QDialog.DialogCode.Accepted)

    def export(self) -> bool:
        path = self.path
        if not path:
            path, _ = QFileDialog.getSaveFileName(
                self, self.windowTitle(), self.suggested, self.filters
            )
        if not path:
            return False
        if not Path(path).suffix:
            path += self.suffix
        width, height = self.pixel_size()
        QGuiApplication.setOverrideCursor(Qt.CursorShape.WaitCursor)
        try:
            saved = self.write(path, width, height)
        finally:
            QGuiApplication.restoreOverrideCursor()
        if not saved:
            self.report(f"Could not export {Path(path).name}")
        elif self._done_text is not None:
            self._done_text(f"Exported {Path(path).name} ({width:,} × {height:,} px)")
        return saved

    def write(self, path: str, width: int, height: int) -> bool:
        """Draw the figure at *width* × *height* pixels and save it at *path*."""
        image = self.figure.draw(width, height, self.transparent.isChecked())
        return not image.isNull() and save_image(image, path, self.dpi.value())


def _size_field() -> QDoubleSpinBox:
    field = QDoubleSpinBox()
    field.setRange(1, 100_000)
    field.setDecimals(0)
    return field
