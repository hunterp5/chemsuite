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
"""The Browser's controls: the options popup, the toolbar above the view and the row strip
under it, and the colors they take from the theme.

Each function here builds one part and hangs its widgets on the panel, which is where the rest
of the Browser reads them (``panel.column``, ``panel.style_box``, ``panel.position``…),
declared on ``StructureViewer`` so the panel shows what it holds. They
are functions rather than a widget-owning class on purpose: the controls are the panel's own
surface, used by its slots and its saved state, and a class between them would only rename
every one of them. What belongs in a class of its own is a part with behavior of its own, as
``ConformerBar`` and ``CaptionOverlay`` have.
"""

from __future__ import annotations

from typing import TYPE_CHECKING

from PySide6.QtCore import QSize, Qt
from PySide6.QtGui import QAction, QColor
from PySide6.QtWidgets import (
    QCheckBox,
    QComboBox,
    QLabel,
    QMenu,
    QSizePolicy,
    QSpinBox,
    QToolBar,
    QToolButton,
    QWidget,
)

from chemsuite.chem.molview.geometry import ALL_H, BALL_AND_STICK, HYDROGENS, STYLES
from chemsuite.ui.shell.glyphs import glyph
from chemsuite.ui.widgets.panel import OptionsPopup

from .conformer_list import ConformerBar
from .metabolism import SitesBar
from .scene3d import COLORS, ELEMENT, MAX_PARTS, THREE_D, TWO_D
from .torsions import TorsionBar

if TYPE_CHECKING:
    from .panel import StructureViewer


def combo(choices: dict[str, str], current: str, tip: str) -> QComboBox:
    """A box of *choices* (key -> label), each item carrying its key as its data."""
    box = QComboBox()
    for key, text in choices.items():
        box.addItem(text, key)
    box.setCurrentIndex(box.findData(current))
    box.setToolTip(tip)
    return box


def build_options(panel: StructureViewer) -> None:
    """The gear button's popup: what is browsed, which column, and how 3D is drawn."""
    panel.column = QComboBox()
    panel.column.setToolTip("The structure column to show")
    panel.caption_button = QToolButton()
    panel.caption_button.setPopupMode(QToolButton.ToolButtonPopupMode.InstantPopup)
    panel.caption_button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
    panel.caption_button.setToolTip("Column values drawn over the structure")
    panel.caption_menu = QMenu(panel.caption_button)
    panel.caption_menu.aboutToShow.connect(panel._fill_caption_menu)
    panel.caption_button.setMenu(panel.caption_menu)
    panel.style_box = combo(STYLES, BALL_AND_STICK, "How atoms and bonds are drawn")
    panel.hydrogens = combo(HYDROGENS, ALL_H, "Which hydrogens to show")
    carbons = "Element colors, or each conformer's (or row's) carbons in a color of its own"
    panel.color = combo(COLORS, ELEMENT, carbons)
    panel.browse_selected = QCheckBox("Browse Selected")
    panel.browse_selected.setToolTip("Step through the selected rows only")
    panel.browse_selected.setChecked(len(panel.selection) > 1)  # opened on a picked set
    panel.browse_visible = QCheckBox("Browse Visible")
    panel.browse_visible.setChecked(True)
    panel.browse_visible.setToolTip(
        "Step through the rows the filters and search show only; with both off, every row"
    )
    panel.align = QCheckBox("Align Conformers")
    panel.align.setChecked(True)
    panel.align.setToolTip("Fit every conformer onto the first, on the heavy atoms")
    panel.show_reference = QCheckBox("Show Reference")
    panel.show_reference.setChecked(True)
    panel.show_reference.setToolTip(
        "Draw what the row was fitted to: the reference of a superposed row, or the "
        "pharmacophore of a screened one"
    )
    panel.options = OptionsPopup(panel)
    form = panel.options.form
    form.addRow("", panel.browse_selected)
    form.addRow("", panel.browse_visible)
    form.addRow("Structure:", panel.column)
    form.addRow("Caption:", panel.caption_button)
    form.addRow("Style:", panel.style_box)
    form.addRow("Hydrogens:", panel.hydrogens)
    form.addRow("Color:", panel.color)
    form.addRow("", panel.align)
    form.addRow("", panel.show_reference)
    panel._three_d_rows = [panel.style_box, panel.hydrogens, panel.color, panel.align,
                           panel.show_reference]  # fmt: skip
    for box in (panel.style_box, panel.hydrogens, panel.color):
        box.currentIndexChanged.connect(panel._schedule)
    panel.column.currentIndexChanged.connect(panel._schedule)
    panel.align.toggled.connect(panel._schedule)
    panel.show_reference.toggled.connect(panel._schedule)
    panel.browse_selected.toggled.connect(panel._rescope_later)
    panel.browse_visible.toggled.connect(panel._rescope_later)
    panel._show_caption_names()


def build_toolbar(panel: StructureViewer) -> None:
    """The bar above the view: the 2D / 3D switch, then the actions 3D alone has."""
    bar = QToolBar()
    bar.setIconSize(QSize(15, 15))
    bar.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonIconOnly)
    bar.setMovable(False)
    panel.toolbar = bar
    panel._glyphs = {}
    panel.mode_buttons = {}
    for key, text, tip in (
        (TWO_D, "2D", "Draw the structure flat, as chemists draw it (Ctrl+Shift+B)"),
        (THREE_D, "3D", "Draw the structure in 3D: turn, step through conformers, measure"),
    ):
        button = QToolButton()
        button.setText(text)
        button.setCheckable(True)
        button.setAutoExclusive(True)
        button.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonTextOnly)
        button.setToolTip(tip)
        button.clicked.connect(lambda _on=False, k=key: panel.set_mode(k))
        bar.addWidget(button)
        panel.mode_buttons[key] = button
    bar.addSeparator()

    def add(name: str, text: str, tip: str, slot, *, checkable: bool = False) -> QAction:
        action = bar.addAction(text)
        action.setToolTip(f"{text}: {tip}")
        action.setCheckable(checkable)
        (action.toggled if checkable else action.triggered).connect(slot)
        panel._glyphs[action] = name
        return action

    # 2D only; the separator above stands before it, and before the 3D-only actions in 3D
    panel.sites = SitesBar(bar, add, panel._sites_changed, panel._site_picked)
    panel._three_d_actions = []
    panel.conformers = ConformerBar(bar, add, panel.step, panel._picked, panel._schedule)
    panel.overlay_action = add(
        "overlay",
        "Overlay",
        "every conformer at once, as thin sticks",
        panel._schedule,
        checkable=True,
    )
    panel.rows_action = add(
        "overlay_rows",
        "Overlay Rows",
        f"every row browsed at once (up to {MAX_PARTS}), as thin sticks: superposed rows "
        "show the conformations a series takes",
        panel._rows_toggled,
        checkable=True,
    )
    panel.measure_action = add(
        "ruler",
        "Measure",
        "click two, three or four atoms for a distance, angle or dihedral",
        panel.set_measuring,
        checkable=True,
    )
    panel.torsions = TorsionBar(add, panel._torsions_changed, panel._torsion_picked, run=panel._run)
    panel.reset_action = add(
        "fit", "Reset View", "turn the molecule square on and fit it to the view", panel._reset
    )
    panel._three_d_actions += [
        panel.overlay_action,
        panel.rows_action,
        panel.measure_action,
        panel.torsions.action,
        panel.reset_action,
        bar.addSeparator(),
    ]
    add("export", "Export…", "save the view as a picture, at any size", panel.export_dialog)


def build_rowbar(panel: StructureViewer) -> None:
    """Rows are stepped through under the view, centered, with the row's selection tick box
    at the right."""
    rowbar = QToolBar()
    rowbar.setIconSize(QSize(15, 15))
    rowbar.setMovable(False)
    panel.rowbar = rowbar
    panel.select_box = QCheckBox("Selected")
    panel.select_box.setToolTip("Add or remove this row from the selection (Space)")
    panel.select_box.clicked.connect(panel.set_selected)
    balance = QWidget()  # as wide as the tick box, so the buttons stay centered
    balance.setFixedWidth(panel.select_box.sizeHint().width())
    rowbar.addWidget(balance)
    rowbar.addWidget(_spacer())

    def add(name: str, text: str, tip: str, slot) -> QAction:
        action = rowbar.addAction(text)
        action.setToolTip(f"{text}: {tip}")
        action.triggered.connect(slot)
        panel._glyphs[action] = name
        return action

    panel.previous_row = add(
        "previous", "Previous Row", "one back (←; Home for the first)", lambda: panel.go_by(-1)
    )
    panel.position = QSpinBox()
    panel.position.setKeyboardTracking(False)
    panel.position.setMinimum(1)
    panel.position.setButtonSymbols(QSpinBox.ButtonSymbols.NoButtons)
    panel.position.setAlignment(Qt.AlignmentFlag.AlignCenter)
    panel.position.setToolTip("Row shown, of the rows browsed; type a number to jump to it")
    panel.position.valueChanged.connect(lambda value: panel.go(value - 1))
    rowbar.addWidget(panel.position)
    panel.count_label = QLabel()
    panel.count_label.setContentsMargins(4, 0, 4, 0)
    rowbar.addWidget(panel.count_label)
    panel.next_row = add("next", "Next Row", "one on (→; End for the last)", lambda: panel.go_by(1))
    rowbar.addWidget(_spacer())
    rowbar.addWidget(panel.select_box)


def _spacer() -> QWidget:
    spacer = QWidget()
    spacer.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred)
    return spacer


def restyle(panel: StructureViewer) -> None:
    """Take the colors of the current theme: the glyphs, the view's background and the bars."""
    palette = panel.palette()
    ink = palette.text().color()
    for action, name in panel._glyphs.items():
        action.setIcon(glyph(name, ink))
    base = palette.base().color()
    if panel.renderer is not None:
        panel.renderer.set_background(base)
    line = palette.mid().color().name()
    faint = palette.placeholderText().color()
    hover = QColor(ink)
    hover.setAlphaF(0.08)
    checked = QColor(palette.highlight().color())
    checked.setAlphaF(0.28)
    rgba = "rgba({}, {}, {}, {:.2f})".format
    if panel._header_attached:
        bar = "background: transparent; border: none; padding: 0px; spacing: 2px;"
    else:
        bar = f"background: {base.name()}; border: none; border-bottom: 1px solid {line};"
        bar += " padding: 2px 4px; spacing: 2px;"
    panel._frame.setStyleSheet(
        f"QFrame#ViewerFrame {{ border: none; background: {base.name()}; }}"
        f" QLabel#ViewerDepiction {{ background: {base.name()};"
        f" color: {rgba(*faint.getRgb()[:3], faint.alphaF())}; }}"
    )
    buttons = (
        " QToolButton { border: none; border-radius: 4px; padding: 2px 4px; }"
        f" QToolButton:hover {{ background: {rgba(*hover.getRgb()[:3], hover.alphaF())}; }}"
        " QToolButton:checked {"
        f" background: {rgba(*checked.getRgb()[:3], checked.alphaF())}; }}"
    )
    panel.toolbar.setStyleSheet(f"QToolBar {{ {bar} }}" + buttons)
    panel.rowbar.setStyleSheet(
        f"QToolBar {{ background: {base.name()}; border: none;"
        f" border-top: 1px solid {line}; padding: 2px 4px; spacing: 2px; }}" + buttons
    )
