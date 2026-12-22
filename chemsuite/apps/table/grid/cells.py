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

"""How a table cell is drawn: structures as pictures, everything else as Qt's text.

:class:`StructureImages` renders and caches the pictures (one cache per window, within a byte
budget), :class:`CellDelegate` draws them and answers the hover preview, and :class:`Alignment`
is a column's chosen layout core. What a drawing *marks* is in :mod:`.highlights`.
"""

from __future__ import annotations

import time
from collections import OrderedDict
from dataclasses import dataclass
from functools import partial

import numpy as np
from PySide6.QtCore import QEvent, QModelIndex, QRect, QRectF, QSize, Qt
from PySide6.QtGui import QColor, QFont, QHelpEvent, QImage, QPainter, QPalette, QPen
from PySide6.QtWidgets import (
    QAbstractItemView,
    QApplication,
    QStyle,
    QStyledItemDelegate,
    QStyleOptionViewItem,
    QTableView,
    QToolTip,
    QWidget,
)
from rdkit import Chem

from chemsuite.apps.table.model.depict import aligned_mol, render_png, render_reaction_png
from chemsuite.apps.table.model.table.columns import REACTION, STRUCTURE, ParsedColumn
from chemsuite.core.mols import has_3d

from .drawing_queue import DrawingQueue
from .highlights import AtomHighlight, AtomSource, Highlight, marked, resolve
from .structure_preview import preview_html
from .table_model import DRAWN_ROLE, KIND_ROLE, STATUS_ROLE, STRUCTURE_ROLE

#: Column kinds whose cells are drawn as pictures and edited in the sketcher (a structure
#: column shown as SMILES is still edited there).
DRAWN = (STRUCTURE, REACTION)
#: The conformer-count badge a 3D cell carries, in device-independent pixels: how tall the
#: chip is, how far it sits from the corner, and the smallest cell that still gets one (a
#: badge over a thumbnail-sized cell would cover the structure it marks).
BADGE_HEIGHT, BADGE_MARGIN, BADGE_MIN_CELL = 13, 3, 44
#: the narrowest characters of common fonts, which bound how much text a cell can show
NARROW_GLYPHS = " .,'|!:;il"


def badge_text(mol: Chem.Mol | None) -> str:
    """What a cell's drawing is badged with: how many conformers it holds when it is 3D, else
    "" (a flat drawing says everything the cell has to say).

    A 3D column draws the same 2D picture as the column it was generated from, so without this
    the two are told apart only by their headers. The count is what the cell adds: whether it
    holds a single pose or an ensemble, and how big an ensemble.
    """
    if mol is None or not has_3d(mol):
        return ""
    return f"{mol.GetNumConformers():,}"


def badged(image: QImage, text: str, dpr: float, dark: bool) -> QImage:
    """*image* with *text* on a chip in its top-right corner.

    Drawn into the cached picture rather than at every paint: the count follows from the
    cell's blob, which the cache is already keyed on. A cell too small to carry the chip
    without hiding the structure keeps the picture as it is.

    The chip is a quiet neutral rather than black or white: a drawing runs edge to edge, so
    the badge has to read over bonds and atom labels without competing with them. It is the
    same gray in both themes, light text on it, at the weight the table's own text is drawn.
    """
    if image.isNull() or min(image.width(), image.height()) < BADGE_MIN_CELL * dpr:
        return image
    paintable = (
        QImage.Format.Format_ARGB32,
        QImage.Format.Format_ARGB32_Premultiplied,
        QImage.Format.Format_RGB32,
    )
    if image.format() not in paintable:
        image = image.convertToFormat(QImage.Format.Format_ARGB32_Premultiplied)
    height = BADGE_HEIGHT * dpr
    margin = BADGE_MARGIN * dpr
    painter = QPainter(image)
    try:
        painter.setRenderHint(QPainter.RenderHint.Antialiasing)
        painter.setRenderHint(QPainter.RenderHint.TextAntialiasing)
        font = painter.font()
        font.setPixelSize(max(8, round(height * 0.66)))
        font.setWeight(QFont.Weight.DemiBold)
        painter.setFont(font)
        width = max(height, painter.fontMetrics().horizontalAdvance(text) + height * 0.85)
        chip = QRectF(image.width() - width - margin, margin, width, height)
        # a hairline of the cell's own background separates the chip from a bond behind it
        painter.setPen(QPen(QColor(255, 255, 255, 46) if dark else QColor(255, 255, 255, 190),
                            max(1.0, dpr)))  # fmt: skip
        painter.setBrush(QColor(104, 108, 116, 236) if dark else QColor(124, 129, 138, 230))
        painter.drawRoundedRect(chip, height / 2, height / 2)
        painter.setPen(QColor(255, 255, 255))
        painter.drawText(chip, Qt.AlignmentFlag.AlignCenter, text)
    finally:
        painter.end()
    return image


@dataclass(frozen=True)
class Alignment:
    """Drawings in a structure column laid out to match *core* (display only)."""

    text: str  # the core as the user gave it (SMILES or SMARTS); also its cache key
    core: Chem.Mol


class StructureImages:
    """Rendered structure pictures, keyed by molecule, size and highlight, within a byte budget.

    Also remembers, for each drawing whatever its size, the key of the last one made, so a
    cell whose size changed can show its old drawing scaled until the new one is made
    (:meth:`stand_in`), and which drawings RDKit could not make, so they are not tried again.
    """

    def __init__(self, max_bytes: int = 192 * 1024**2) -> None:
        self._cache: OrderedDict[tuple, QImage] = OrderedDict()
        self._bytes = 0
        self.max_bytes = max_bytes
        #: the key without its size -> the key of the last drawing made at any size
        self._latest: dict[tuple, tuple] = {}
        self._failed: set[tuple] = set()

    @staticmethod
    def key(
        column: ParsedColumn,
        slot: int,
        size: QSize,
        dpr: float,
        dark: bool,
        highlight: Highlight | AtomHighlight | None = None,
        alignment: Alignment | None = None,
    ) -> tuple | None:
        """What a drawing is cached under; None for a cell with no structure."""
        if column.obj(slot) is None:  # parses a pending cell on first use
            return None
        return (
            column.blobs(np.array([slot]))[0],
            round(dpr, 2),
            dark,
            highlight.key if highlight else None,
            alignment.text if alignment and column.kind != REACTION else None,
            size.width(),
            size.height(),
        )

    def has(self, key: tuple) -> bool:
        """Whether the drawing under *key* is made (or could not be)."""
        return key in self._cache or key in self._failed

    def stand_in(self, key: tuple) -> QImage | None:
        """The same cell's drawing at another size, to scale while the right one is made."""
        latest = self._latest.get(key[:-2])
        return self._cache.get(latest) if latest is not None else None

    def image(
        self,
        column: ParsedColumn,
        slot: int,
        size: QSize,
        dpr: float,
        dark: bool,
        highlight: Highlight | AtomHighlight | None = None,
        alignment: Alignment | None = None,
    ):
        key = self.key(column, slot, size, dpr, dark, highlight, alignment)
        if key is None or key in self._failed:
            return None
        image = self._cache.get(key)
        if image is not None:
            self._cache.move_to_end(key)
            return image
        mol = column.obj(slot)
        width, height = int(size.width() * dpr), int(size.height() * dpr)
        if column.kind == REACTION:
            png = render_reaction_png(mol, width, height, scale=dpr, dark=dark)
            if png is None:
                self._failed.add(key)
                return None
        else:
            atoms: list[int] = []
            bonds: list[int] = []
            colors: dict[int, tuple[float, float, float]] = {}
            if alignment is not None:
                mol = aligned_mol(mol, alignment.core)
            if highlight is not None:
                mol, atoms, bonds, colors = marked(mol, highlight, dark)
            png = render_png(
                mol,
                width,
                height,
                scale=dpr,
                dark=dark,
                highlight_atoms=atoms,
                highlight_bonds=bonds,
                highlight_colors=colors,
            )
        image = QImage.fromData(png, "PNG")
        if column.kind != REACTION:
            # the cell's own molecule, not the aligned or highlighted copy drawn above: those
            # may carry conformers of their own making
            text = badge_text(column.obj(slot))
            if text:
                image = badged(image, text, dpr, dark)
        image.setDevicePixelRatio(dpr)
        self._cache[key] = image
        self._latest[key[:-2]] = key
        self._bytes += image.sizeInBytes()
        while self._bytes > self.max_bytes and self._cache:
            _, old = self._cache.popitem(last=False)
            self._bytes -= old.sizeInBytes()
        return image

    def clear(self) -> None:
        self._cache.clear()
        self._latest.clear()
        self._failed.clear()
        self._bytes = 0


def visible_text(text: str, option: QStyleOptionViewItem) -> str:
    """*text* cut to what its cell can show, each line to as many characters as the narrowest
    glyph fits across the cell (so a cut line still overflows and Qt still elides it with
    "…"), and no more lines than fit down it. Qt lays out a cell's whole text on every paint,
    so a 1,600-character sequence cost ten times what the cell shows.

    Each line keeps the part its elide mode shows: the start (elided on the right), the end
    (on the left) or both (in the middle)."""
    metrics = option.fontMetrics
    narrowest = max(1, min(metrics.horizontalAdvance(c) for c in NARROW_GLYPHS))
    per_line = option.rect.width() // narrowest + 2
    if len(text) <= per_line:
        return text
    lines = option.rect.height() // max(1, metrics.lineSpacing()) + 1
    mode = option.textElideMode
    return "\n".join(_shown(line, per_line, mode) for line in text.split("\n", lines)[:lines])


def _shown(line: str, keep: int, mode: Qt.TextElideMode) -> str:
    """The characters of *line* that eliding it to *keep* characters' width can show."""
    if mode == Qt.TextElideMode.ElideLeft:
        return line[-keep:]
    if mode == Qt.TextElideMode.ElideMiddle:
        return line if len(line) <= 2 * keep else line[:keep] + line[-keep:]
    return line[:keep]


def _paint_scaled(painter: QPainter, rect: QRect, image: QImage) -> None:
    """*image* (another size's drawing) fitted into *rect*, centered, its shape kept."""
    size = (
        image.deviceIndependentSize()
        .toSize()
        .scaled(rect.size(), Qt.AspectRatioMode.KeepAspectRatio)
    )
    target = QRect(rect.topLeft(), size)
    target.moveCenter(rect.center())
    painter.save()
    painter.setRenderHint(QPainter.RenderHint.SmoothPixmapTransform)
    painter.drawImage(target, image)
    painter.restore()


class CellDelegate(QStyledItemDelegate):
    """Draws structure cells as pictures (unless their column shows SMILES); every other cell is
    drawn by Qt as text."""

    def __init__(self, images: StructureImages, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._images = images
        self._painting = False
        #: drawings left over by a paint, made between frames
        self.drawings = DrawingQueue(self.draw_ahead, self)
        #: column name -> what to highlight in that column's drawings
        self.highlights: dict[str, Highlight | AtomSource] = {}
        #: column name -> the core its drawings are aligned to
        self.alignments: dict[str, Alignment] = {}

    def initStyleOption(self, option: QStyleOptionViewItem, index: QModelIndex) -> None:
        super().initStyleOption(option, index)
        if self._painting:  # not for sizeHint: fitting a column measures the whole text
            option.text = visible_text(option.text, option)

    def paint(self, painter: QPainter, option: QStyleOptionViewItem, index: QModelIndex) -> None:
        if not index.data(DRAWN_ROLE):
            self._painting = True
            try:
                super().paint(painter, option, index)
            finally:
                self._painting = False
            return
        opt = QStyleOptionViewItem(option)
        self.initStyleOption(opt, index)
        opt.text = ""
        widget = option.widget
        style = widget.style() if widget is not None else QApplication.style()
        style.drawControl(QStyle.ControlElement.CE_ItemViewItem, opt, painter, widget)

        status = index.data(STATUS_ROLE)
        rect = option.rect.adjusted(3, 3, -3, -3)
        if status == "blank" or rect.width() < 8 or rect.height() < 8:
            return
        column, slot = index.data(STRUCTURE_ROLE)
        if status != "invalid":
            dark = option.palette.color(QPalette.ColorRole.Base).lightness() < 128
            dpr = painter.device().devicePixelRatioF() if painter.device() else 1.0
            args = self._drawing_args(index, column, slot, rect.size(), dpr, dark)
            key = self._images.key(*args)
            view = widget if isinstance(widget, QTableView) else None
            waits = key is not None and view is not None and not self._images.has(key)
            if waits and not self.drawings.may_draw():
                self.drawings.wait(key, view, index, partial(self._images.image, *args))
                stand_in = self._images.stand_in(key)
                if stand_in is not None:
                    _paint_scaled(painter, rect, stand_in)
                return
            start = time.perf_counter()
            image = self._images.image(*args)
            self.drawings.drew(time.perf_counter() - start)
            if view is not None:
                self.drawings.painted(view)
            if image is not None:
                painter.drawImage(rect.topLeft(), image)
                return
        self._paint_invalid(painter, rect, column.display(slot))

    def _drawing_args(self, index: QModelIndex, column, slot: int, size: QSize, dpr, dark):
        """What :meth:`StructureImages.image` takes for *index*'s cell."""
        return (
            column, slot, size, dpr, dark, self.highlight_for(index, slot),
            self.alignment_for(index),
        )  # fmt: skip

    def draw_ahead(self, view: QTableView, deadline: float) -> int:
        """Draw the structures of the page above and the page below *view*'s visible rows,
        until *deadline* (a ``time.perf_counter`` time); returns how many it drew."""
        model, viewport = view.model(), view.viewport()
        first = view.rowAt(0)
        if first < 0:
            return 0
        last = view.rowAt(viewport.height() - 1)
        last = model.rowCount() - 1 if last < 0 else last
        page = last - first + 1
        rows = [*range(last + 1, min(last + 1 + page, model.rowCount())),
                *range(first - 1, max(first - 1 - page, -1), -1)]  # fmt: skip
        left, right = view.columnAt(0), view.columnAt(viewport.width() - 1)
        right = model.columnCount() - 1 if right < 0 else right
        columns = [
            c for c in range(max(left, 0), right + 1)
            if not view.isColumnHidden(c) and model.index(0, c).data(DRAWN_ROLE)
        ]  # fmt: skip
        dpr = viewport.devicePixelRatioF()
        dark = viewport.palette().color(QPalette.ColorRole.Base).lightness() < 128
        drawn = 0
        for row in rows:
            for c in columns:
                if time.perf_counter() >= deadline:
                    return drawn + 1  # more to do
                index = model.index(row, c)
                if index.data(STATUS_ROLE) != "ok":
                    continue
                column, slot = index.data(STRUCTURE_ROLE)
                size = view.visualRect(index).adjusted(3, 3, -3, -3).size()  # as painted
                if size.width() < 8 or size.height() < 8:
                    continue
                args = self._drawing_args(index, column, slot, size, dpr, dark)
                key = self._images.key(*args)
                if key is not None and not self._images.has(key):
                    self._images.image(*args)
                    drawn += 1
        return drawn

    def highlight_for(self, index: QModelIndex, slot: int) -> Highlight | AtomHighlight | None:
        """What to mark in the drawing of *index*'s cell, resolved for its row."""
        if not self.highlights:
            return None
        model = index.model()
        name = model.column_name(index.column())
        highlight = self.highlights.get(name)
        if isinstance(highlight, AtomSource):
            return resolve(model.table, name, highlight, slot)
        return highlight

    def alignment_for(self, index: QModelIndex) -> Alignment | None:
        """The core *index*'s column lays its drawings out on, if it has one."""
        if not self.alignments:
            return None
        return self.alignments.get(index.model().column_name(index.column()))

    def helpEvent(
        self,
        event: QHelpEvent,
        view: QAbstractItemView,
        option: QStyleOptionViewItem,
        index: QModelIndex,
    ) -> bool:
        """The pointer resting on a structure cell enlarges the drawing the cell shows: its
        marks and its alignment with it.

        A cell with neither falls through to the model's ``Qt.ToolTipRole``, which is where
        the plain preview comes from.
        """
        if (
            event.type() != QEvent.Type.ToolTip
            or index.data(KIND_ROLE) != STRUCTURE
            or index.data(STATUS_ROLE) != "ok"
        ):
            return super().helpEvent(event, view, option, index)
        column, slot = index.data(STRUCTURE_ROLE)
        highlight = self.highlight_for(index, slot)
        alignment = self.alignment_for(index)
        if highlight is None and alignment is None:
            return super().helpEvent(event, view, option, index)
        mol = column.obj(slot)
        if mol is None or not mol.GetNumAtoms():
            return super().helpEvent(event, view, option, index)
        QToolTip.showText(
            event.globalPos(),
            preview_html(mol, column.display(slot), highlight, alignment),
            view,
        )
        return True

    @staticmethod
    def _paint_invalid(painter: QPainter, rect: QRect, text: str) -> None:
        painter.save()
        painter.setPen(QColor(200, 40, 40))
        first_line = next((line for line in text.splitlines() if line.strip()), text)
        painter.drawText(
            rect,
            Qt.AlignmentFlag.AlignCenter | Qt.TextFlag.TextWordWrap,
            f"Invalid structure\n{first_line[:60]}",
        )
        painter.restore()
