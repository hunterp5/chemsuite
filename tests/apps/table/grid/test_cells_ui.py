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
"""How table cells are drawn: long text cut to what the cell can show, and structure drawings
made between frames when a paint cannot afford them."""

from __future__ import annotations

from PySide6.QtCore import QRect, QSize, Qt
from PySide6.QtGui import QColor, QImage, QPainter
from PySide6.QtWidgets import QStyledItemDelegate, QStyleOptionViewItem

from chemsuite.apps.table.grid.table_model import STRUCTURE_ROLE
from tests.gui import gui

pytestmark = gui

SEQUENCE = "MKTAYIAKQRQISFVKSHFSRQ LEERLGLIEV " * 50  # 1,700 characters, with spaces


def _paint(delegate, view, index, rect: QRect, elide=Qt.TextElideMode.ElideRight) -> QImage:
    image = QImage(rect.size(), QImage.Format.Format_ARGB32)
    image.fill(QColor("white"))
    option = QStyleOptionViewItem()
    option.initFrom(view.viewport())
    option.rect = rect
    option.textElideMode = elide  # as the view sets it (a bare option elides in the middle)
    painter = QPainter(image)
    delegate.paint(painter, option, index)
    painter.end()
    return image


def test_long_text_is_cut_to_what_the_cell_shows_and_looks_the_same(window) -> None:
    table = window.workspace.table
    table.add_column("Sequence", [SEQUENCE, "short", ""])
    view = window.view
    model = window.workspace.model
    index = model.index(0, model.column_index("Sequence"))
    delegate = view.itemDelegate()

    option = QStyleOptionViewItem()
    option.initFrom(view.viewport())
    option.rect = QRect(0, 0, 320, 24)
    delegate._painting = True
    delegate.initStyleOption(option, index)
    delegate._painting = False
    assert 0 < len(option.text) < 320  # a few hundred characters of 1,700

    modes = (Qt.TextElideMode.ElideRight, Qt.TextElideMode.ElideMiddle, Qt.TextElideMode.ElideLeft)
    for rect in (QRect(0, 0, 320, 24), QRect(0, 0, 90, 60)):
        for mode in modes:  # each keeps the part it shows: the start, both ends, the end
            mine = _paint(delegate, view, index, rect, mode)
            qt = _paint(QStyledItemDelegate(), view, index, rect, mode)  # Qt laying out all
            assert mine == qt, (rect, mode)

    # Fitting a column to its contents still measures the whole text.
    option = QStyleOptionViewItem()
    option.initFrom(view.viewport())
    assert delegate.sizeHint(option, index).width() > QSize(2000, 0).width()


SMILES = ["c1ccccc1" + "C" * n + "O" for n in range(40)]


def test_drawings_a_paint_cannot_afford_are_made_between_frames(window, qtbot, monkeypatch):
    import chemsuite.apps.table.grid.drawing_queue as queue
    from chemsuite.apps.table.document.main_window import Workspace
    from chemsuite.apps.table.model.table import Table

    table = Table()
    table.add_rows({"ID": [str(i) for i in range(40)], "Structure": SMILES}, undoable=False)
    table.convert_column("Structure", "structure")
    window._install(Workspace(table))
    window.resize(900, 500)
    window.show()
    qtbot.waitExposed(window)
    view = window.view
    delegate = view.itemDelegate()
    images = delegate._images
    col = window.workspace.model.column_index("Structure")
    view.verticalHeader().setDefaultSectionSize(80)
    view.setColumnWidth(col, 160)
    view.scrollToTop()

    def drawn(row: int) -> bool:
        index = window.workspace.model.index(row, col)
        rect = view.visualRect(index).adjusted(3, 3, -3, -3)
        column, slot = index.data(STRUCTURE_ROLE)
        key = images.key(column, slot, rect.size(), view.viewport().devicePixelRatioF(), False)
        return images.has(key)

    qtbot.waitUntil(lambda: drawn(0))
    images.clear()
    monkeypatch.setattr(queue, "BUDGET_MS", 0.0)  # a paint may draw nothing itself
    delegate.drawings._renew()
    view.viewport().repaint()
    assert not drawn(0)  # left for later, not drawn while painting
    visible = range(view.rowAt(0), view.rowAt(view.viewport().height() - 1) + 1)
    monkeypatch.setattr(queue, "BUDGET_MS", 6.0)
    qtbot.waitUntil(lambda: all(drawn(r) for r in visible))
    below = visible[-1] + 1
    qtbot.waitUntil(lambda: drawn(below))  # the next page, drawn ahead

    # A wider column shows the old drawing scaled until the new one is made.
    monkeypatch.setattr(queue, "BUDGET_MS", 0.0)
    delegate.drawings._renew()
    view.setColumnWidth(col, 220)
    view.viewport().repaint()
    assert not drawn(0)
    index = window.workspace.model.index(0, col)
    rect = view.visualRect(index).adjusted(3, 3, -3, -3)
    column, slot = index.data(STRUCTURE_ROLE)
    dpr = view.viewport().devicePixelRatioF()
    assert images.stand_in(images.key(column, slot, rect.size(), dpr, False)) is not None
    monkeypatch.setattr(queue, "BUDGET_MS", 6.0)
    qtbot.waitUntil(lambda: drawn(0))


def test_a_3d_cell_is_badged_with_its_conformer_count() -> None:
    """A 3D column draws the same 2D picture as the column it came from, so the cell carries
    its conformer count: a single pose and a 100-conformer ensemble are told apart, and both
    from the flat drawing beside them."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from chemsuite.apps.table.grid.cells import BADGE_MIN_CELL, badge_text, badged

    flat = Chem.MolFromSmiles("CCCCO")
    assert badge_text(flat) == "", "a flat structure says nothing"
    assert badge_text(None) == ""

    mol = Chem.AddHs(Chem.MolFromSmiles("CCCCO"))
    AllChem.EmbedMultipleConfs(mol, numConfs=5, randomSeed=7)
    assert badge_text(mol) == "5"
    one = Chem.Mol(mol)
    one.RemoveAllConformers()
    one.AddConformer(Chem.Conformer(mol.GetConformer(0)), assignId=True)
    assert badge_text(one) == "1", "a pose is 3D too, and says so"

    plain = QImage(120, 120, QImage.Format.Format_ARGB32)
    plain.fill(QColor("white"))
    marked_image = badged(plain.copy(), "5", 1.0, False)
    assert marked_image.size() == plain.size()
    corner = QRect(92, 2, 26, 26)  # top right
    assert marked_image.copy(corner) != plain.copy(corner), "the chip is in the top right"
    rest = QRect(0, 40, 120, 80)  # below it, where the structure is drawn
    assert marked_image.copy(rest) == plain.copy(rest), "nothing else is touched"

    small = QImage(BADGE_MIN_CELL - 8, BADGE_MIN_CELL - 8, QImage.Format.Format_ARGB32)
    small.fill(QColor("white"))
    assert badged(small.copy(), "5", 1.0, False) == small, "a tiny cell keeps its picture"


def test_the_badge_is_drawn_into_the_cached_picture(monkeypatch) -> None:
    """The count is baked into the drawing the cache holds, not painted at every repaint: it
    follows from the cell's blob, which the cache is keyed on."""
    from rdkit import Chem
    from rdkit.Chem import AllChem

    from chemsuite.apps.table.grid import cells
    from chemsuite.apps.table.model.table.columns import StructureColumn
    from chemsuite.core.mols import mol_to_blob

    mol = Chem.AddHs(Chem.MolFromSmiles("CCCCO"))
    AllChem.EmbedMultipleConfs(mol, numConfs=7, randomSeed=7)
    column = StructureColumn.from_parsed([mol_to_blob(mol)], ["CCCCO"])
    size = QSize(140, 140)

    with_badge = cells.StructureImages().image(column, 0, size, 1.0, False)
    monkeypatch.setattr(cells, "badge_text", lambda _mol: "")
    without = cells.StructureImages().image(column, 0, size, 1.0, False)
    assert with_badge is not None and without is not None
    assert with_badge != without, "the cell's drawing carries its conformer count"
    top = QRect(0, 0, 60, 60)
    assert with_badge.copy(top) == without.copy(top), "only the corner differs"
