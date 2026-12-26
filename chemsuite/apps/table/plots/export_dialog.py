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
"""The Export dialog of a plot: a picture (PNG, TIFF) or a drawing that stays sharp at any size
(SVG, PDF), as large as asked for."""

from __future__ import annotations

from collections.abc import Callable
from pathlib import Path

from PySide6.QtGui import QImage
from PySide6.QtWidgets import QWidget

from chemsuite.ui.widgets.dialogs import Segmented
from chemsuite.ui.widgets.export_image import (
    CENTIMETERS,
    CM_PER_INCH,
    PIXELS,
    UNITS,
    ExportImageDialog,
    Figure,
)

from .export import Output

FORMATS = {
    "png": ("PNG", "PNG (*.png)"),
    "tif": ("TIFF", "TIFF (*.tif *.tiff)"),
    "svg": ("SVG", "SVG (*.svg)"),
    "pdf": ("PDF", "PDF (*.pdf)"),
}
DRAWINGS = ("svg", "pdf")
MAX_3D_PIXELS = 8_000  # a side: the GPU draws the whole picture at once
MAX_CM = 500


class PlotExportDialog(ExportImageDialog):
    """*save* writes the plot at a path as an :class:`~.export.Output` says; False when it
    cannot."""

    formats: Segmented | None = None  # the base class asks for its texts before it is there

    def __init__(
        self,
        parent: QWidget | None,
        size: tuple[int, int],
        save: Callable[[Path, Output], bool],
        *,
        name: str,
        three: bool = False,
    ) -> None:
        self.three = three
        self.save = save
        figure = Figure(*size, lambda _width, _height, _clear: QImage())  # see write()
        super().__init__(parent, figure, guide="working-with-a-plot")
        self.setWindowTitle("Export Plot")
        self.name = name
        formats = Segmented([(key, title) for key, (title, _f) in FORMATS.items()], "png")
        self.formats = formats
        self.output_section.row(
            "Format",
            formats,
            help="PNG and TIFF are pictures of so many pixels. SVG and PDF are drawings, which "
            "stay sharp at any size and can be edited",
        )
        if three:
            for key in DRAWINGS:
                formats.set_enabled(key, False, "A 3D plot can only be saved as a picture")
        self.output_section.set_help(
            self.transparent, "Leave the background out, to lay the plot on a colored slide"
        )
        formats.changed.connect(self._format_changed)
        self._format_changed(formats.value())

    @property
    def drawing(self) -> bool:
        """Whether the format chosen has no pixels."""
        return self.formats is not None and self.formats.value() in DRAWINGS

    def _format_changed(self, kind: str) -> None:
        self.suffix, self.filters = f".{kind}", FORMATS[kind][1]
        self.suggested = f"{self.name}{self.suffix}"
        if self.drawing and self.units.value() == PIXELS:
            self.units.set_value(CENTIMETERS)
        why = f"{FORMATS[kind][0]} has no pixels"
        self.units.set_enabled(PIXELS, not self.drawing, why)
        self.size_section.set_row_visible(self.dpi, not self.drawing)
        self.refresh()

    def problem(self) -> str:
        if self.drawing:
            wide = self._to_pixels(self.width.value()) / self.dpi.value() * CM_PER_INCH
            return f"At most {MAX_CM} cm wide" if wide > MAX_CM else ""
        if self.three and max(self.pixel_size()) > MAX_3D_PIXELS:
            return f"At most {MAX_3D_PIXELS:,} pixels a side for a 3D plot"
        return super().problem()

    def verb(self) -> str:
        if self.drawing:
            unit = dict(UNITS)[self.units.value()].lower()
            return f"Export {self.width.value():.4g} × {self.height.value():.4g} {unit}"
        return super().verb()

    def write(self, path: str, width: int, height: int) -> bool:
        target = Path(path)
        if target.suffix.lower() not in (self.suffix, ".tiff" if self.suffix == ".tif" else ""):
            target = target.with_name(target.name + self.suffix)
        output = Output(width, height, self.dpi.value(), self.transparent.isChecked())
        return self.save(target, output)
