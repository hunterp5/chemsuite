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
"""The Browser's Export: the row shown, in 2D or 3D, as a picture for slides and papers, with
its caption."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtGui import QImage, QPainter

from chemsuite.ui.widgets.export_image import ExportImageDialog, Figure

from .caption import paint_caption
from .depiction import flat_picture

if TYPE_CHECKING:
    from .panel import StructureViewer


def picture(panel: StructureViewer, width: int, height: int, transparent: bool = False) -> QImage:
    """The view drawn at *width* x *height* pixels, its caption scaled with it (null when the
    view cannot draw)."""
    view = panel.drawing
    scale = width / max(view.width(), 1)
    if panel.renderer is not None and view is panel.renderer:
        image = panel.renderer.picture(width, height, transparent)
    else:
        base = panel.palette().base().color()
        page = panel.depiction
        image = flat_picture(
            page.mol, page.width(), page.height(), scale, base, page.marks, transparent
        )
    if not image.isNull() and panel.caption.lines:
        image.setDevicePixelRatio(scale)
        painter = QPainter(image)
        caption = panel.caption
        paint_caption(painter, caption.lines, view.width(), caption.font(), panel.palette())
        painter.end()
    image.setDevicePixelRatio(1.0)
    return image


def dialog(panel: StructureViewer) -> ExportImageDialog:
    view = panel.drawing
    return ExportImageDialog(
        panel.window(),
        Figure(
            view.width(),
            view.height(),
            lambda width, height, clear: picture(panel, width, height, clear),
        ),
        guide="browser",
    )
