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
"""The pieces every tool dialog is built from (the "sectioned form" design).

A tool dialog is a :class:`ToolDialog`:

* **sections** in a fixed order, *Input* (structures or columns, which rows), *Method*,
  *Output* (column names, what to do if they exist), each a :class:`Section` with one label
  column, fields of one width, and explanations in tooltips on the field and its label;
  Folded sections ("More Options") always come last;
* a **footer**: Guide (bottom left, opening the tool's section of the user guide), Cancel and
  the primary button, which names the action ("Cluster 1,204 Rows"). Above them, only when
  something must be fixed first, the problem with a warning mark, on a line kept free for it
  so the dialog does not jump. There is no header (the
  window title names the tool) and no explanatory text: no sentence describing what will
  happen, no heads-up notes. Explanations go in tooltips.

A dialog built around a large table or drawing is a **workbench** (:meth:`ToolDialog.workbench`):
its settings in a column at the left, the table at the right, and it can be resized.

Shared controls keep tools alike: :class:`RowsChoice` (All · Shown · Selected, with counts)
and :class:`OutputChoice` (write back into the input column, or to a named new one). Results
never replace an existing column unless the chemist chose Source: a taken name gets a new
column, “Name (2)”.

A subclass builds its sections in ``__init__``, calls :meth:`ToolDialog.refresh` when anything
changes, and overrides :meth:`~ToolDialog.problem`, :meth:`~ToolDialog.verb` and
:meth:`~ToolDialog.run`.
"""

from __future__ import annotations

from collections.abc import Callable, Mapping, Sequence
from pathlib import Path
from typing import Any

import numpy as np
import shiboken6
from PySide6.QtCore import QEvent, QObject, QSize, Qt, QUrl, Signal
from PySide6.QtGui import QDesktopServices, QFont, QPalette
from PySide6.QtWidgets import (
    QAbstractSpinBox,
    QButtonGroup,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFormLayout,
    QFrame,
    QHBoxLayout,
    QLabel,
    QLayout,
    QLineEdit,
    QListWidget,
    QPushButton,
    QScrollArea,
    QSizePolicy,
    QStyle,
    QToolButton,
    QVBoxLayout,
    QWidget,
)

from ...shell.glyphs import glyph
from ...shell.look import RADIUS, control_height, mark_primary, warning_color
from .capture import Captured, Field, Unfit, widget_field

#: every field (menu, number box, text box) has this width, so the right edges line up
FIELD_WIDTH = 300
#: the label column's minimum width, the same in every section of a dialog
LABEL_WIDTH = 116
#: between a label and its field
LABEL_GAP = 12
#: a section's fields and labels together: what goes across a whole section is this wide
FORM_WIDTH = LABEL_WIDTH + LABEL_GAP + FIELD_WIDTH
#: the user guide, when it ships beside the code (a source checkout or an unpacked install)
GUIDE = Path(__file__).resolve().parents[4] / "docs" / "USER_GUIDE.md"

_FIXED_WIDTH_FIELDS = (QComboBox, QLineEdit, QAbstractSpinBox, QListWidget)


def muted(label: QLabel) -> None:
    """Grey text that stays readable in every theme: the palette's placeholder colour."""
    label.setForegroundRole(QPalette.ColorRole.PlaceholderText)


class Section(QWidget):
    """A titled group of fields: a heading set into a hairline divider, over a form.

    The title (as written, at the normal size, semibold, as a pane's section headings are)
    interrupts the divider: the hairline runs from the title to the dialog's edge on the same
    line, so a section costs no extra row. Explanations are tooltips on the field and its
    label, not text in the dialog, so the dialog stays compact.
    """

    def __init__(self, title: str, *, collapsed: bool | None = None) -> None:
        """*collapsed* True or False makes the section foldable (folded or open to start);
        a foldable section holds optional settings whose defaults suit most runs. A dialog
        with one section leaves *title* empty: no heading repeats the window's title."""
        super().__init__()
        self._built = False
        self.title = QLabel(title)
        font = self.title.font()
        font.setWeight(QFont.Weight.DemiBold)
        self.title.setFont(font)
        rule = QFrame()  # runs on from the title to the edge, on the title's line
        rule.setFrameShape(QFrame.Shape.HLine)
        rule.setFrameShadow(QFrame.Shadow.Plain)
        rule.setEnabled(False)
        heading = QHBoxLayout()
        heading.setSpacing(8)
        #: the fold button of a foldable section (None otherwise)
        self.toggle: QToolButton | None = None
        if collapsed is not None:
            self.toggle = QToolButton()
            self.toggle.setAutoRaise(True)
            self.toggle.setCheckable(True)
            self.toggle.setChecked(not collapsed)
            self.toggle.setToolButtonStyle(Qt.ToolButtonStyle.ToolButtonIconOnly)
            self.toggle.setStyleSheet("QToolButton { border: none; padding: 0; }")
            self.toggle.setFixedSize(16, 16)
            self.toggle.setIconSize(QSize(16, 16))
            self.toggle.setToolTip("Show or hide these settings")
            self.toggle.toggled.connect(self.set_open)
            heading.addWidget(self.toggle)
            self.title.setCursor(Qt.CursorShape.PointingHandCursor)
            self.title.mousePressEvent = lambda _event: self.toggle.toggle()
        heading.addWidget(self.title)
        heading.addWidget(rule, 1)
        self.form = QFormLayout()
        self.form.setLabelAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        self.form.setFormAlignment(Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignTop)
        self.form.setFieldGrowthPolicy(QFormLayout.FieldGrowthPolicy.FieldsStayAtSizeHint)
        self.form.setRowWrapPolicy(QFormLayout.RowWrapPolicy.DontWrapRows)
        self.form.setHorizontalSpacing(LABEL_GAP)
        self.form.setVerticalSpacing(6)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 4, 0, 6)
        layout.setSpacing(8)
        if title:
            layout.addLayout(heading)
        else:
            self.title.hide()
            rule.hide()
        self.body = QWidget()
        self.body.setLayout(self.form)
        self.form.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self.body)
        self._captions: dict[QWidget, QLabel] = {}
        if self.toggle is not None:
            self.set_open(self.toggle.isChecked())
        self._built = True

    def set_open(self, on: bool) -> None:
        """Unfold or fold a foldable section."""
        if self.toggle is None:
            return
        if self.toggle.isChecked() != on:
            self.toggle.setChecked(on)  # calls back here
            return
        self._draw_toggle()
        self.body.setVisible(on)

    def _draw_toggle(self) -> None:
        if self.toggle is not None:
            name = "unfolded" if self.toggle.isChecked() else "folded"
            self.toggle.setIcon(glyph(name, self.palette().color(QPalette.ColorRole.WindowText)))

    def changeEvent(self, event: QEvent) -> None:
        super().changeEvent(event)
        if event.type() == QEvent.Type.PaletteChange and self._built:
            self._draw_toggle()

    def is_open(self) -> bool:
        return self.toggle is None or self.toggle.isChecked()

    def row(self, label: str, field: QWidget, help: str = "") -> QWidget:
        """Add *field* with *label* ("" for none); *help* becomes its tooltip. Returns *field*."""
        caption = QLabel(f"{label}:" if label else "")
        caption.setMinimumWidth(LABEL_WIDTH)
        caption.setFixedHeight(control_height())  # level with the first line of a taller field
        caption.setAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
        if isinstance(field, _FIXED_WIDTH_FIELDS):
            field.setFixedWidth(FIELD_WIDTH)
        if isinstance(field, QCheckBox):  # level with its label
            field.setMinimumHeight(control_height())
        self.form.addRow(caption, field)
        self._captions[field] = caption
        self.set_help(field, help)
        return field

    def wide(self, widget: QWidget) -> QWidget:
        """Add *widget* across the whole section, label column included (a grid of settings,
        a row of buttons under it). Returns *widget*."""
        self.form.addRow(widget)
        return widget

    def set_help(self, field: QWidget, text: str) -> None:
        """The explanation shown when hovering *field* or its label ("" for none)."""
        field.setToolTip(text)
        if field in self._captions:
            self._captions[field].setToolTip(text)

    def caption(self, field: QWidget) -> QLabel:
        """The label in front of *field* (to rename it as other settings change)."""
        return self._captions[field]

    def captions(self) -> list[QLabel]:
        return list(self._captions.values())

    def help(self, field: QWidget) -> str:
        return field.toolTip()

    def set_row_visible(self, field: QWidget, visible: bool) -> None:
        self.form.setRowVisible(field, visible)

    def is_row_visible(self, field: QWidget) -> bool:
        return self.form.isRowVisible(field)

    def has_visible_rows(self) -> bool:
        """Whether any of its rows is shown (a section with none is left out)."""
        return any(self.form.isRowVisible(row) for row in range(self.form.rowCount()))


def inline(
    *widgets: QWidget, stretch: int | None = None, width: int | None = FIELD_WIDTH
) -> QWidget:
    """Several widgets side by side as one field (a box and its number, a text box and its
    buttons). The widget at index *stretch* takes the spare width; without one, they sit at
    the left. *width* None leaves the field at its natural width."""
    field = QWidget()
    line = QHBoxLayout(field)
    line.setContentsMargins(0, 0, 0, 0)
    line.setSpacing(6)
    for i, widget in enumerate(widgets):
        line.addWidget(widget, 1 if i == stretch else 0)
    if stretch is None:
        line.addStretch(1)
    if width:
        field.setFixedWidth(width)
    return field


class Segmented(QWidget):
    """A few joined toggle buttons, one of them chosen (e.g. All · Shown · Selected)."""

    changed = Signal(str)

    def __init__(self, choices: Sequence[tuple[str, str]], current: str | None = None) -> None:
        super().__init__()
        layout = QHBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        self.group = QButtonGroup(self)
        self.group.setExclusive(True)
        self.buttons: dict[str, QToolButton] = {}
        count = len(choices)
        height = control_height()
        for i, (key, text) in enumerate(choices):
            button = QToolButton()
            button.setText(text)
            button.setCheckable(True)
            button.setSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Fixed)
            button.setStyleSheet(_segment_style(i, count))
            button.setFixedHeight(height)
            self.group.addButton(button, i)
            layout.addWidget(button)
            self.buttons[key] = button
            button.toggled.connect(lambda on, k=key: on and self.changed.emit(k))
        self.set_value(current if current in self.buttons else choices[0][0])
        self.setFixedWidth(FIELD_WIDTH)

    def value(self) -> str:
        return next(k for k, b in self.buttons.items() if b.isChecked())

    def set_value(self, key: str) -> None:
        self.buttons[key].setChecked(True)

    def set_enabled(self, key: str, enabled: bool, why: str = "") -> None:
        """Enable or disable one choice; a disabled chosen one hands over to the first."""
        button = self.buttons[key]
        button.setEnabled(enabled)
        button.setToolTip("" if enabled else why)
        if not enabled and button.isChecked():
            first = next((k for k, b in self.buttons.items() if b.isEnabled()), None)
            if first is not None:
                self.set_value(first)

    def set_text(self, key: str, text: str) -> None:
        self.buttons[key].setText(text)


def _segment_style(index: int, count: int) -> str:
    left = RADIUS if index == 0 else 0
    right = RADIUS if index == count - 1 else 0
    return (
        "QToolButton { border: 1px solid palette(dark); padding: 0 6px;"
        f" border-top-left-radius: {left}px; border-bottom-left-radius: {left}px;"
        f" border-top-right-radius: {right}px; border-bottom-right-radius: {right}px;"
        f"{' border-left: none;' if index else ''} background: palette(button); }}"
        " QToolButton:checked { background: palette(highlight);"
        " color: palette(highlighted-text); border-color: palette(highlight); }"
        " QToolButton:disabled { color: palette(dark); }"
    )


def follow_rows(widget: QWidget, ctx, update: Callable[[], None]) -> None:
    """Call *update* now and whenever the selection or table changes, while *widget* lives.

    Tool dialogs do not block the window, so anything showing row counts must keep up.
    """
    unsubscribe: list[Callable[[], None]] = []

    def stop() -> None:
        while unsubscribe:
            unsubscribe.pop()()

    def changed(*_args) -> None:
        if shiboken6.isValid(widget):
            update()
        else:
            stop()

    unsubscribe += [ctx.selection.subscribe(changed), ctx.table.subscribe(changed)]
    widget.destroyed.connect(lambda *_a: stop())
    update()


def selected_only(ctx, text: str = "Selected rows only") -> QCheckBox:
    """A "Selected rows only (N)" check box whose count follows the selection.

    It is unticked and disabled while nothing is selected.
    """
    box = QCheckBox()

    def update() -> None:
        count = len(ctx.selection)
        box.setText(f"{text} ({count:,})")
        box.setEnabled(count > 0)
        if not count:
            box.setChecked(False)

    follow_rows(box, ctx, update)
    return box


class RowsChoice(Segmented):
    """Which rows a tool works on: All · Shown · Selected, with counts that stay current.

    *ctx* is the tool's ``ToolContext``, or what has its ``table``, ``selection`` and
    ``scope_oids``. Dialogs do not block the window, so the counts follow
    the selection and filters while the dialog is open. Choosing Selected with nothing selected
    is allowed (you may be about to select rows); :meth:`problem` then says so.
    """

    def __init__(self, ctx, current: str = "all") -> None:
        super().__init__(
            (("all", "All"), ("shown", "Shown"), ("selected", "Selected")),
            current,
        )
        self.ctx = ctx
        self._unsubscribe = [
            ctx.selection.subscribe(lambda *_a: self._follow()),
            ctx.table.subscribe(lambda *_a: self._follow()),
        ]
        self.update_counts()

    def _follow(self) -> None:
        if not shiboken6.isValid(self):  # the dialog closed with its window
            self.detach()
            return
        self.update_counts()
        self.changed.emit(self.value())

    def detach(self) -> None:
        """Stop following the table and selection (the dialog is closing)."""
        for unsubscribe in self._unsubscribe:
            unsubscribe()
        self._unsubscribe = []

    def update_counts(self) -> None:
        counts = {
            "all": len(self.ctx.table),
            "shown": len(self.ctx.scope_oids("shown")),
            "selected": len(self.ctx.selection),
        }
        for key, title in (("all", "All"), ("shown", "Shown"), ("selected", "Selected")):
            self.set_text(key, f"{title} ({counts[key]:,})")

    def problem(self) -> str:
        if self.value() == "selected" and not len(self.ctx.selection):
            return "No rows are selected. Select rows in the table, or choose All or Shown."
        return ""

    def oids(self) -> np.ndarray:
        return self.ctx.scope_oids(self.value())

    def describe(self) -> str:
        return {"all": "", "shown": "shown ", "selected": "selected "}[self.value()]


SOURCE = "source"
NEW_COLUMN = "new"
SOURCE_HELP = (
    "Source writes back into the input column; a row that cannot be done keeps its structure. "
    "New Column writes a copy. Either way, Undo restores the table."
)
NAME_HELP = "The new column. A name already in the table is numbered rather than overwritten."


class OutputChoice(QObject):
    """Where a tool's results go: back into its input column (**Source**) or into a new column
    named in **Column name** (blank: *default*, a name or a function giving one). It adds its
    rows to *section*: "Write to" (left out with ``source=False``) and the name, shown only for
    a new column. A new column never replaces one: a taken name is numbered.

    The dialog writes to :meth:`target` with ``overwrite=``:meth:`overwrite`. Source is never
    remembered: each dialog opens on New Column. *source_help* and *name_help* replace the
    tooltips.
    """

    changed = Signal()

    def __init__(
        self,
        section: Section,
        default: str | Callable[[], str],
        *,
        source: bool = True,
        label: str = "Column name",
        source_help: str = SOURCE_HELP,
        name_help: str = NAME_HELP,
    ) -> None:
        super().__init__(section)
        self.section = section
        self._default = default
        self._shown = True
        self.write_to: Segmented | None = None
        if source:
            self.write_to = section.row(
                "Write to",
                Segmented(((SOURCE, "Source"), (NEW_COLUMN, "New Column")), NEW_COLUMN),
                help=source_help,
            )
            self.write_to.changed.connect(lambda _key: self._changed())
        self.name_field = QLineEdit()
        self.name_field.setClearButtonEnabled(True)
        section.row(label, self.name_field, help=name_help)
        self.name_field.textChanged.connect(lambda _text: self._changed())
        self.update()

    def _changed(self) -> None:
        self.update()
        self.changed.emit()

    def in_place(self) -> bool:
        """Whether the results go back into the input column."""
        return self.write_to is not None and self.write_to.value() == SOURCE

    def set_in_place(self, on: bool) -> None:
        if self.write_to is not None:
            self.write_to.set_value(SOURCE if on else NEW_COLUMN)

    def recorded(self) -> dict[str, QWidget | Field]:
        """Its settings, for a macro (see :meth:`ToolDialog.recordable`)."""
        fields: dict[str, QWidget | Field] = {"column_name": self.name_field}
        return fields if self.write_to is None else {"write_to": self.write_to, **fields}

    def default(self) -> str:
        return self._default() if callable(self._default) else self._default

    def name(self) -> str:
        """The new column's name: the one typed (trimmed), else the default."""
        return self.name_field.text().strip() or self.default()

    def set_name(self, text: str) -> None:
        self.name_field.setText(text)

    def target(self, source: str) -> str:
        """The column written: *source* in place, else the new column's name."""
        return source if self.in_place() else self.name()

    def overwrite(self, source: str) -> set[str] | bool:
        """``apply_results``' *overwrite*: *source* in place, else nothing."""
        return {source} if self.in_place() else False

    def set_visible(self, on: bool) -> None:
        """Show or hide the whole choice (e.g. while the tool writes no structures)."""
        self._shown = on
        self.update()

    def update(self) -> None:
        """Show the rows that apply, and the default as the name's placeholder (call when what
        the default depends on changes)."""
        self.name_field.setPlaceholderText(self.default())
        if self.write_to is not None:
            self.section.set_row_visible(self.write_to, self._shown)
        self.section.set_row_visible(self.name_field, self._shown and not self.in_place())


class _FitScroll(QScrollArea):
    """The sections at their full size, scrolling only when that would make the dialog
    taller than the screen it is on."""

    def __init__(self, dialog: ToolDialog, content: QWidget) -> None:
        super().__init__()
        self._dialog = dialog
        self.setFrameShape(QFrame.Shape.NoFrame)
        self.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.setWidgetResizable(True)
        self.setWidget(content)
        self.viewport().setAutoFillBackground(False)
        content.setAutoFillBackground(False)
        content.installEventFilter(self)

    def eventFilter(self, watched: QObject, event: QEvent) -> bool:
        if event.type() == QEvent.Type.LayoutRequest:  # rows shown, hidden or unfolded
            self.updateGeometry()
        return False

    def sizeHint(self) -> QSize:
        content = self.widget().sizeHint()
        room = self._dialog.room_for_sections()
        if content.height() <= room:
            return content
        bar = self.style().pixelMetric(QStyle.PixelMetric.PM_ScrollBarExtent, None, self)
        return QSize(content.width() + bar, room)

    def minimumSizeHint(self) -> QSize:
        return self.sizeHint()


class ToolDialog(QDialog):
    """A tool's dialog: sections and footer (see the module notes)."""

    #: around the run OK starts (never a macro's own), for the macro recorder
    aboutToRun = Signal()
    ran = Signal()

    def __init__(self, parent: QWidget | None, title: str, *, guide: str = "") -> None:
        super().__init__(parent)
        self._built = False
        self.setWindowTitle(title)
        self.job = None
        self.guide_anchor = guide
        self._folded = 0  # folded sections, kept below the others
        self._tail = 0  # what else ends the column of sections (a workbench's stretch)
        self.memory = None  # see remember()
        self.recorded: dict[str, Field] = {}  # see recordable()
        self._save_step: Callable[[Captured], object] | None = None  # see edit_step()

        content = QWidget()
        self.sections = QVBoxLayout(content)
        self.sections.setContentsMargins(0, 0, 0, 0)
        self.sections.setSpacing(6)
        self._scroll = _FitScroll(self, content)

        rule = QFrame()
        rule.setFrameShape(QFrame.Shape.HLine)
        rule.setFrameShadow(QFrame.Shadow.Plain)
        rule.setEnabled(False)
        self.warning_mark = QLabel()
        self.warning_mark.setFixedSize(16, 16)
        #: what must be fixed before running (hidden when nothing is wrong)
        self.status = QLabel()
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.TextFormat.PlainText)
        self.buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok | QDialogButtonBox.StandardButton.Cancel
        )
        self.primary = self.buttons.button(QDialogButtonBox.StandardButton.Ok)
        mark_primary(self.primary)
        self.guide_button = QPushButton("Guide")
        self.guide_button.setToolTip("Open this tool's section of the user guide")
        self.guide_button.setAutoDefault(False)
        self.guide_button.clicked.connect(self.open_guide)
        self.guide_button.setVisible(GUIDE.exists())
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        self.footer = QWidget()
        footer = QHBoxLayout(self.footer)
        footer.setContentsMargins(0, 0, 0, 0)
        footer.setSpacing(8)
        footer.addWidget(self.warning_mark, 0, Qt.AlignmentFlag.AlignTop)
        footer.addWidget(self.status)
        footer.addStretch(1)

        layout = QVBoxLayout(self)
        layout.setContentsMargins(20, 12, 20, 16)
        layout.setSpacing(8)
        layout.addWidget(self._scroll, 1)
        layout.addWidget(rule)
        layout.addWidget(self.footer)
        self._bottom = bottom = QHBoxLayout()
        bottom.addWidget(self.guide_button)
        bottom.addStretch(1)
        bottom.addWidget(self.buttons)
        layout.addLayout(bottom)
        # The dialog is always exactly as big as its contents: rows that appear or disappear
        # (another method's settings) resize it rather than leave gaps. Only past the screen's
        # height do the sections scroll instead (see _FitScroll).
        layout.setSizeConstraint(QLayout.SizeConstraint.SetFixedSize)
        # As wide as the sections, and its line kept while there is nothing to say, so a
        # problem coming or going never resizes the dialog (a second line of text still can).
        self.status.setFixedWidth(FORM_WIDTH - 16 - footer.spacing())
        self.footer.setMinimumHeight(max(16, self.status.fontMetrics().height()))
        keep = self.footer.sizePolicy()
        keep.setRetainSizeWhenHidden(True)
        self.footer.setSizePolicy(keep)
        self.footer.hide()
        self._warn_color()
        self._built = True

    def _warn_color(self) -> None:
        """The problem line in the theme's warning color."""
        color = warning_color(QDialog.palette(self))
        palette = self.status.palette()
        palette.setColor(QPalette.ColorRole.WindowText, color)
        self.status.setPalette(palette)
        self.warning_mark.setPixmap(glyph("warning", color).pixmap(16, 16))

    def changeEvent(self, event: QEvent) -> None:
        super().changeEvent(event)
        if event.type() == QEvent.Type.PaletteChange and self._built:
            self._warn_color()

    def room_for_sections(self) -> int:
        """The most height the sections may take for the dialog to fit on its screen."""
        # QWidget.screen explicitly: a dialog of a tool's own may have a screen() of its own
        screen = QWidget.screen(self)
        layout = self.layout()
        if screen is None or layout is None:
            return 1 << 20
        margins = layout.contentsMargins()
        used = margins.top() + margins.bottom()
        for i in range(layout.count()):
            item = layout.itemAt(i)
            if item.widget() is self._scroll:
                continue
            if item.spacerItem() is not None:
                used += item.sizeHint().height()
            elif not item.isEmpty():
                used += item.sizeHint().height() + layout.spacing()
        # the title bar (its real height once shown; before that, a generous guess)
        frame = self.frameGeometry().height() - self.geometry().height()
        used += max(frame, 40)
        return max(160, screen.availableGeometry().height() - used)

    def _align_labels(self) -> None:
        """One label column for every section, wide enough for the longest label, so all
        the fields line up."""
        captions = [c for s in self.findChildren(Section) for c in s.captions()]
        width = max([LABEL_WIDTH, *(c.sizeHint().width() for c in captions)])
        for caption in captions:
            caption.setMinimumWidth(width)
        self.status.setFixedWidth(FORM_WIDTH - LABEL_WIDTH + width - 16 - 8)

    def setVisible(self, visible: bool) -> None:
        if visible:
            self._align_labels()  # before it is laid out, so nothing moves on screen
        super().setVisible(visible)

    def showEvent(self, event) -> None:
        self._scroll.updateGeometry()  # now on its screen, with its title bar
        super().showEvent(event)

    # -- building ---------------------------------------------------------------------------
    def section(self, title: str, *, collapsed: bool | None = None) -> Section:
        """Add a section; ``collapsed=True`` makes a folded "More Options"-style section.
        Folded sections stay below the others, whatever order they are added in."""
        section = Section(title, collapsed=collapsed)
        if collapsed:
            self._folded += 1
            self.sections.insertWidget(self.sections.count() - self._tail, section)
        else:
            self.sections.insertWidget(self.sections.count() - self._folded - self._tail, section)
        return section

    def workbench(self) -> QVBoxLayout:
        """Lay the dialog out as a workbench, before any section is added: its sections in a
        column at the left; returns the layout of the space at the right, for the table or
        drawing the settings are about. The dialog can then be resized."""
        content = self._scroll.widget()
        old = content.layout()
        side, main = QWidget(), QWidget()
        self.sections = QVBoxLayout(side)
        self.sections.setContentsMargins(0, 0, 0, 0)
        self.sections.setSpacing(old.spacing())
        self.sections.addStretch(1)
        self._tail = 1
        stage = QVBoxLayout(main)
        stage.setContentsMargins(0, 0, 0, 0)
        stage.setSpacing(8)
        line = QFrame()
        line.setFrameShape(QFrame.Shape.VLine)
        line.setFrameShadow(QFrame.Shadow.Plain)
        line.setEnabled(False)
        across = QHBoxLayout()
        across.setSpacing(20)
        across.addWidget(side)
        across.addWidget(line)
        across.addWidget(main, 1)
        old.addLayout(across)
        self.layout().setSizeConstraint(QLayout.SizeConstraint.SetMinimumSize)
        return stage

    def remember(self, ctx, key: str, fields) -> None:
        """Open with the values *fields* (name -> widget) were last run with, keep them on
        each run, and add a Defaults button that sets them back (see ``memory.Memory``).
        Call it once the fields exist and are connected."""
        from .memory import Memory

        self.memory = Memory(ctx, key, fields)
        self.memory.restore()
        button = QPushButton("Defaults")
        button.setToolTip("Set every setting back to its default")
        button.setAutoDefault(False)
        button.clicked.connect(self.reset_defaults)
        self._bottom.insertWidget(1, button)
        self.defaults_button = button
        self.refresh()

    def reset_defaults(self) -> None:
        if self.memory is not None:
            self.memory.reset()
            self.refresh()

    # -- macros -----------------------------------------------------------------------------
    def recordable(self, **settings: QWidget | Field) -> None:
        """Name every setting a run depends on, so a macro can record this dialog and run it
        again (see :mod:`.capture`); those that decide what others offer come first."""
        self.recorded = {
            name: setting if isinstance(setting, Field) else widget_field(setting)
            for name, setting in settings.items()
        }

    def capture(self) -> Captured:
        """The settings as they stand."""
        settings: dict[str, Any] = {}
        columns: dict[str, None] = {}
        for name, field in self.recorded.items():
            if field.used():
                settings[name] = field.read()
                columns.update(dict.fromkeys(field.columns(settings[name])))
        return Captured(settings, tuple(columns))

    def apply_capture(
        self, settings: Mapping[str, Any], names: Mapping[str, str] | None = None
    ) -> None:
        """Put captured *settings* back, *names* giving the columns called otherwise here.
        Raises :class:`Unfit` when they do not fit exactly."""
        wanted = {
            name: self.recorded[name].rename(value, names or {}) if name in self.recorded else value
            for name, value in settings.items()
        }
        for _round in range(2):  # a setting can bring another's choices, or reset it
            for name, field in self.recorded.items():
                if name in wanted:
                    field.write(wanted[name])
        try:
            found = self.capture().settings
        except ValueError as err:  # half-entered settings (a profile's missing column)
            raise Unfit(str(err)) from None
        wrong = [n for n in {**wanted, **found} if n not in found or found[n] != wanted.get(n)]
        if wrong:
            title = wrong[0].replace("_", " ").capitalize()
            raise Unfit(f"“{title}” cannot be set as it was recorded.")

    def replay(self) -> None:
        """Run as a macro's step: what OK does, without the dialog being shown and without
        its settings becoming the ones it opens with. Raises :class:`Unfit` when it cannot."""
        self.refresh()
        problem = self._problem()
        if problem:
            raise Unfit(problem)
        self.job = self.run()
        if self.job is None and self.status.text():  # said on running (see report)
            raise Unfit(self.status.text())

    def edit_step(self, save: Callable[[Captured], object]) -> None:
        """Change a macro's step: OK hands the settings to *save* instead of running."""
        self._save_step = save
        self.refresh()

    def keep_settings(self) -> None:
        """The user ran the dialog: keep what it should open with next time (a dialog whose
        settings :meth:`remember` cannot hold). A macro's run never gets here."""

    # -- what subclasses say ----------------------------------------------------------------
    def problem(self) -> str:
        """What must be fixed before running ("" when it can run)."""
        return ""

    def verb(self) -> str:
        """The primary button's text: the action and its size ("Cluster 1,204 Rows")."""
        return "OK"

    def run(self):
        """Start the work; return the job (or None)."""
        return None

    # -- behaviour --------------------------------------------------------------------------
    def _problem(self) -> str:
        """The kit's own checks (rows to work on), then the tool's."""
        for choice in self.findChildren(RowsChoice):
            if choice.isVisibleTo(self) and choice.problem():
                return choice.problem()
        return self.problem()

    def refresh(self) -> None:
        """Bring the footer and the primary button up to date with the fields."""
        problem = self._problem()
        self.status.setText(problem)
        self.footer.setVisible(bool(problem))
        self.primary.setText(self.verb() if self._save_step is None else "Save Step")
        self.primary.setEnabled(not problem)

    def report(self, problem: str) -> None:
        """Show a problem found only on running (a file that does not load); the dialog
        stays open so it can be fixed."""
        self.status.setText(problem)
        self.footer.setVisible(bool(problem))

    def accept(self) -> None:
        if self._problem():
            self.refresh()
            return
        if self._save_step is not None:
            self._save_step(self.capture())
            super().accept()
            return
        self.aboutToRun.emit()
        try:
            self.job = self.run()
        finally:
            self.ran.emit()
        self.keep_settings()
        if self.memory is not None:
            self.memory.save()
        super().accept()

    def done(self, result: int) -> None:
        for choice in self.findChildren(RowsChoice):
            choice.detach()
        super().done(result)

    def open_guide(self) -> None:
        url = QUrl.fromLocalFile(str(GUIDE))
        if self.guide_anchor:
            url.setFragment(self.guide_anchor)
        QDesktopServices.openUrl(url)


__all__ = [
    "FIELD_WIDTH",
    "FORM_WIDTH",
    "LABEL_WIDTH",
    "RowsChoice",
    "Section",
    "Segmented",
    "ToolDialog",
    "follow_rows",
    "inline",
    "selected_only",
]
