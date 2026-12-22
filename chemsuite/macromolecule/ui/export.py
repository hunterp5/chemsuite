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
"""File ▸ Export ▸ Image… and Edit ▸ Copy Image: the view as a picture, for slides and papers,
its labels and measurements where they are on screen."""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import QPoint
from PySide6.QtGui import QGuiApplication, QImage, QPainter, QRegion
from PySide6.QtWidgets import QWidget

from chemsuite.app.widgets import export_image

if TYPE_CHECKING:
    from .panel import MacromoleculePanel

COPY_SCALE = 2  # Copy Image draws at twice the view's size


def picture(
    panel: MacromoleculePanel, width: int, height: int, transparent: bool = False
) -> QImage:
    """The view drawn at *width* x *height*, with its labels and measurements on top (null
    when the view cannot draw)."""
    view, overlay = panel.view, panel.overlay
    if view is None or overlay is None:
        return QImage()
    image = view.picture(width, height, transparent)
    if image.isNull():
        return image
    image.setDevicePixelRatio(1.0)
    painter = QPainter(image)
    painter.setRenderHint(QPainter.RenderHint.Antialiasing)
    painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)
    painter.scale(width / max(view.width(), 1), height / max(view.height(), 1))
    overlay.render(painter, QPoint(), QRegion(), QWidget.RenderFlag.DrawChildren)
    painter.end()
    return image


def copy_image(panel: MacromoleculePanel) -> bool:
    """Put the view on the clipboard at twice its size; False when it cannot be drawn."""
    if panel.view is None:
        return False
    width, height = panel.view.width() * COPY_SCALE, panel.view.height() * COPY_SCALE
    image = picture(panel, width, height)
    if image.isNull():
        panel.status.setText("The view could not be drawn")
        return False
    QGuiApplication.clipboard().setImage(image)
    panel.status.setText(f"Copied the view ({width:,} × {height:,} px)")
    return True


class ExportImageDialog(export_image.ExportImageDialog):
    def __init__(self, panel: MacromoleculePanel) -> None:
        view = panel.view
        super().__init__(
            panel.window(),
            export_image.Figure(
                view.width() if view is not None else 800,
                view.height() if view is not None else 600,
                lambda width, height, clear: picture(panel, width, height, clear),
                "" if view is not None else "3D drawing is not available on this computer",
            ),
            guide="macromolecules",
            done_text=panel.status.setText,
        )
