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
"""Settings…: appearance, keyboard shortcuts, external tools and general options.

Changes preview live in every window; OK saves them, Cancel puts everything back. Settings the
IT policy fixes are shown disabled with a padlock.
"""

from __future__ import annotations

import os

from PySide6.QtCore import QSize, Qt
from PySide6.QtGui import QKeySequence
from PySide6.QtWidgets import (
    QAbstractItemView,
    QCheckBox,
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QFrame,
    QHBoxLayout,
    QHeaderView,
    QKeySequenceEdit,
    QLabel,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QStackedWidget,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from chemsuite.core.jobs.parallel import default_workers
from chemsuite.core.settings import (
    ALIGN_H,
    ALIGN_V,
    AUTO,
    BUILTIN_THEMES,
    GRAPHICS_AUTO,
    GRAPHICS_OFF,
    GRAPHICS_SOFTWARE,
    GROOVY,
    MAX_FONT_PT,
    MAX_ROW_HEIGHT,
    MIN_FONT_PT,
    MIN_ROW_HEIGHT,
    custom_theme_id,
    custom_theme_name,
    trim_recent,
)
from chemsuite.core.suite import App

from .commands import Portable, all_shortcuts, commands, conflicts
from .job_host import JobHost
from .look import mark_primary, warning_color
from .page_list import PageList
from .settings_hub import PAGES, settings_hub
from .settings_tools import LOCKED_TIP, ToolsPage, page_form

GRAPHICS_TEXT = {GRAPHICS_AUTO: "Automatic", GRAPHICS_SOFTWARE: "Software", GRAPHICS_OFF: "Off"}
THEME_TITLES = {
    "auto": "Automatic",
    "light": "Light",
    "dark": "Dark",
    "system": "System",
    "groovy": "Groovy",
}
THEME_HELP = (
    "Automatic is Light or Dark, as the computer is set. System uses the computer's own "
    "buttons and fields."
)


class SettingsDialog(QDialog):
    """The Settings window of *app*, opened at *page* (Settings ▸ Theme…, Hotkeys…, …). *tools* is
    its External page, which knows how to test the programs that application runs."""

    def __init__(
        self,
        parent: QWidget | None = None,
        jobs: JobHost | None = None,
        page: str = "appearance",
        *,
        app: App,
        tools: type[ToolsPage] = ToolsPage,
    ) -> None:
        super().__init__(parent)
        self.setWindowTitle("Settings")
        #: runs the dialog's own work (a download) as the document window's job
        self.jobs = jobs
        self.hub = settings_hub()
        self.user = self.hub.user.copy()
        #: as they were when it opened: what differs from them is what it saves
        self._opened = self.user.copy()
        self._reroll = False
        self.appearance = AppearancePage(self)
        self.keyboard = KeyboardPage(self)
        self.tools = tools(self, app.external)
        self.general = GeneralPage(self)
        self._widgets: dict[str, QWidget] = {
            "general": self.general,
            "appearance": self.appearance,
            "keyboard": self.keyboard,
            "tools": self.tools,
        }
        self.pages = PageList()
        self.stack = QStackedWidget()
        self._keys = list(app.settings)
        for key in self._keys:
            self.pages.addItem(PAGES[key])
            self.stack.addWidget(self._widgets[key])
        self.pages.currentRowChanged.connect(self.stack.setCurrentIndex)
        buttons = QDialogButtonBox(
            QDialogButtonBox.StandardButton.Ok
            | QDialogButtonBox.StandardButton.Cancel
            | QDialogButtonBox.StandardButton.RestoreDefaults
        )
        mark_primary(buttons.button(QDialogButtonBox.StandardButton.Ok))
        reset = buttons.button(QDialogButtonBox.StandardButton.RestoreDefaults)
        reset.setText("Reset")
        reset.setToolTip("Set this page back to its defaults")
        reset.clicked.connect(self.reset_page)
        buttons.accepted.connect(self.accept)
        buttons.rejected.connect(self.reject)
        buttons.setContentsMargins(20, 12, 20, 12)
        across = QHBoxLayout()
        across.setSpacing(0)
        across.addWidget(self.pages)
        across.addWidget(_rule(QFrame.Shape.VLine))
        across.addWidget(self.stack, 1)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.setSpacing(0)
        layout.addLayout(across, 1)
        layout.addWidget(_rule(QFrame.Shape.HLine))
        layout.addWidget(buttons)
        self.show_page(page)
        self.resize(self.sizeHint().expandedTo(QSize(860, 520)))

    @property
    def page(self) -> QWidget:
        """The page showing."""
        return self.stack.currentWidget()

    def show_page(self, page: str) -> None:
        self.pages.setCurrentRow(self._keys.index(page))

    # -- helpers for the pages -------------------------------------------------------------------
    def lock(self, widget: QWidget, key: str) -> bool:
        locked = self.hub.locked(key)
        if locked:
            widget.setEnabled(False)
            widget.setToolTip(f"{LOCKED_TIP}: {self.hub.store.policy.path}")
        return locked

    def changed(self) -> None:
        """A page edited ``self.user``: show it everywhere now."""
        self.hub.preview(self.user, reroll=self._reroll)
        self._reroll = False

    def reroll(self) -> None:
        self._reroll = True
        self.changed()

    def reset_page(self) -> None:
        self.page.reset()
        self.changed()

    # -- closing ----------------------------------------------------------------------------------
    def problem(self) -> str:
        clashes = conflicts(all_shortcuts(self.user))
        if clashes:
            sequence, ids = next(iter(clashes.items()))
            names = " and ".join(f"“{_title(i)}”" for i in ids)
            return f"{QKeySequence(sequence).toString()} is used by {names}."
        return ""

    def accept(self) -> None:
        # A clash that was there before does not keep the other pages from saving.
        edited = self.page is self.keyboard or self.user.shortcuts != self.hub.user.shortcuts
        problem = self.problem() if edited else ""
        if problem:
            self.show_page("keyboard")
            self.keyboard.status.setText(problem)
            return
        self.hub.save(self.user, since=self._opened)
        super().accept()

    def reject(self) -> None:
        self.hub.revert()
        super().reject()


def _title(command_id: str) -> str:
    known = {c.id: c for c in commands()}.get(command_id)
    return known.title if known else command_id


def _rule(shape: QFrame.Shape) -> QFrame:
    line = QFrame()
    line.setFrameShape(shape)
    line.setFrameShadow(QFrame.Shadow.Plain)
    line.setEnabled(False)
    return line


class AppearancePage(QWidget):
    def __init__(self, dialog: SettingsDialog) -> None:
        super().__init__()
        self.dialog = dialog
        a = dialog.user.appearance
        self.theme = QComboBox()
        self.theme.setToolTip(THEME_HELP)
        self.reroll = QPushButton("New Colors")
        self.reroll.setToolTip("Roll a new Groovy palette.")
        self.reroll.clicked.connect(dialog.reroll)
        edit = QPushButton("Custom Themes…")
        edit.clicked.connect(self.edit_custom)
        theme_row = QHBoxLayout()
        theme_row.setSpacing(8)
        theme_row.addWidget(self.theme, 1)
        theme_row.addWidget(self.reroll)
        theme_row.addWidget(edit)
        self.app_font = _font_spin("System size")
        self.table_font = _font_spin("Same as application")
        self.align_h = QComboBox()
        self.align_v = QComboBox()
        for combo, choices in ((self.align_h, ALIGN_H), (self.align_v, ALIGN_V)):
            for choice in choices:
                combo.addItem(choice.title(), choice)
        self.row_height = QSpinBox()
        self.row_height.setRange(MIN_ROW_HEIGHT, MAX_ROW_HEIGHT)
        self.row_height.setSuffix(" px")
        for combo in (self.align_h, self.align_v):
            combo.setToolTip("Applies to text cells; numbers stay right-aligned.")
        align = QHBoxLayout()
        align.setSpacing(8)
        align.addWidget(self.align_h)
        align.addWidget(self.align_v)
        form = page_form(self)
        form.addRow("Theme:", theme_row)
        form.addRow("Application font:", self.app_font)
        form.addRow("Table font:", self.table_font)
        form.addRow("Text alignment:", align)
        form.addRow("Structure row height:", self.row_height)
        self.load(a)
        for widget, key in (
            (self.theme, "appearance.theme"),
            (self.reroll, "appearance.theme"),
            (edit, "appearance.custom_themes"),
            (self.app_font, "appearance.app_font_pt"),
            (self.table_font, "appearance.table_font_pt"),
            (self.align_h, "appearance.table_align_h"),
            (self.align_v, "appearance.table_align_v"),
            (self.row_height, "appearance.structure_row_height"),
        ):
            dialog.lock(widget, key)
        self.theme.currentIndexChanged.connect(self._store)
        for spin in (self.app_font, self.table_font, self.row_height):
            spin.valueChanged.connect(self._store)
        for combo in (self.align_h, self.align_v):
            combo.currentIndexChanged.connect(self._store)

    def _fill_themes(self, current: str) -> None:
        self.theme.blockSignals(True)
        self.theme.clear()
        for key in BUILTIN_THEMES:
            self.theme.addItem(THEME_TITLES[key], key)
        names = sorted(self.dialog.user.appearance.custom_themes)
        if names:
            self.theme.insertSeparator(self.theme.count())
            for name in names:
                self.theme.addItem(name, custom_theme_id(name))
        self.theme.setCurrentIndex(max(0, self.theme.findData(current)))
        self.theme.blockSignals(False)

    def load(self, a) -> None:
        widgets = (self.app_font, self.table_font, self.row_height, self.align_h, self.align_v)
        for w in widgets:
            w.blockSignals(True)
        self._fill_themes(a.theme)
        self.app_font.setValue(a.app_font_pt or MIN_FONT_PT - 1)
        self.table_font.setValue(a.table_font_pt or MIN_FONT_PT - 1)
        self.align_h.setCurrentIndex(self.align_h.findData(a.table_align_h))
        self.align_v.setCurrentIndex(self.align_v.findData(a.table_align_v))
        self.row_height.setValue(a.structure_row_height)
        for w in widgets:
            w.blockSignals(False)
        self.reroll.setVisible(a.theme == GROOVY)

    def _store(self, *_args) -> None:
        a = self.dialog.user.appearance
        a.theme = self.theme.currentData() or a.theme
        a.app_font_pt = _font_value(self.app_font)
        a.table_font_pt = _font_value(self.table_font)
        a.table_align_h = self.align_h.currentData()
        a.table_align_v = self.align_v.currentData()
        a.structure_row_height = self.row_height.value()
        self.reroll.setVisible(a.theme == GROOVY)
        self.dialog.changed()

    def edit_custom(self) -> None:
        from .custom_theme_dialog import CustomThemeDialog

        a = self.dialog.user.appearance
        editor = CustomThemeDialog(a.custom_themes, custom_theme_name(a.theme), self)
        if editor.exec() != QDialog.DialogCode.Accepted:
            return
        a.custom_themes = editor.themes
        if editor.chosen:
            a.theme = custom_theme_id(editor.chosen)
        elif custom_theme_name(a.theme) not in (None, *a.custom_themes):
            a.theme = AUTO  # the theme in use was deleted
        self._fill_themes(a.theme)
        self.dialog.changed()

    def reset(self) -> None:
        from chemsuite.core.settings import Appearance

        a = self.dialog.user.appearance
        fresh = Appearance(custom_themes=a.custom_themes)  # keep saved custom themes
        for key in ("theme", "app_font_pt", "table_font_pt", "table_align_h", "table_align_v",
                    "structure_row_height"):  # fmt: skip
            setattr(a, key, getattr(fresh, key))
        self.load(a)


def _font_spin(zero: str) -> QSpinBox:
    spin = QSpinBox()
    spin.setRange(MIN_FONT_PT - 1, MAX_FONT_PT)
    spin.setSpecialValueText(zero)  # the minimum stands for "0: default"
    spin.setSuffix(" pt")
    return spin


def _font_value(spin: QSpinBox) -> int:
    return 0 if spin.value() < MIN_FONT_PT else spin.value()


class KeyboardPage(QWidget):
    COLUMNS = ("Command", "Menu", "Shortcut")

    def __init__(self, dialog: SettingsDialog) -> None:
        super().__init__()
        self.dialog = dialog
        self.search = QLineEdit()
        self.search.setPlaceholderText("Search commands or shortcuts")
        self.search.setClearButtonEnabled(True)
        self.table = QTableWidget(0, len(self.COLUMNS))
        self.table.setHorizontalHeaderLabels(list(self.COLUMNS))
        self.table.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.table.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.table.setSelectionMode(QAbstractItemView.SelectionMode.SingleSelection)
        self.table.verticalHeader().hide()
        header = self.table.horizontalHeader()
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        header.setSectionResizeMode(1, QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)
        self.table.verticalHeader().setDefaultSectionSize(self.fontMetrics().height() + 8)
        self.editor = QKeySequenceEdit()
        self.editor.setMaximumSequenceLength(1)
        add = QPushButton("Add")
        add.setToolTip("Add the recorded shortcut to the chosen command.")
        add.clicked.connect(self.add_recorded)
        remove = QPushButton("Remove All")
        remove.setToolTip("No shortcut for the chosen command.")
        remove.clicked.connect(lambda: self.set_shortcuts(self.current(), []))
        default = QPushButton("Default")
        default.clicked.connect(lambda: self.set_shortcuts(self.current(), None))
        row = QHBoxLayout()
        row.addWidget(QLabel("Press keys:"))
        row.addWidget(self.editor, 1)
        row.addWidget(add)
        row.addWidget(remove)
        row.addWidget(default)
        self.status = QLabel()
        self.status.setWordWrap(True)
        layout = QVBoxLayout(self)
        layout.setContentsMargins(20, 20, 20, 12)
        layout.setSpacing(8)
        layout.addWidget(self.search)
        layout.addWidget(self.table, 1)
        layout.addLayout(row)
        layout.addWidget(self.status)
        self.locked = dialog.lock(self.table, "shortcuts")
        if self.locked:
            for w in (self.editor, add, remove, default):
                w.setEnabled(False)
        self.search.textChanged.connect(lambda *_: self.fill())
        self.fill()

    def fill(self) -> None:
        needle = self.search.text().strip().lower()
        shortcuts = all_shortcuts(self.dialog.user)
        clashes = {cid for ids in conflicts(shortcuts).values() for cid in ids}
        rows = []
        for c in commands():
            native = ", ".join(QKeySequence(s).toString() for s in shortcuts[c.id])
            text = f"{c.title} {c.menu} {native}".lower()
            if needle and needle not in text:
                continue
            rows.append((c, native))
        current = self.current()
        self.table.setRowCount(len(rows))
        for r, (c, native) in enumerate(rows):
            for col, value in enumerate((c.title, c.menu, native)):
                item = QTableWidgetItem(value)
                item.setData(Qt.ItemDataRole.UserRole, c.id)
                if c.id in clashes:
                    item.setForeground(warning_color(self.palette()))
                    item.setToolTip("This shortcut is also used by another command.")
                elif c.id in self.dialog.user.shortcuts:
                    font = item.font()
                    font.setBold(col == 2)
                    item.setFont(font)
                self.table.setItem(r, col, item)
            if c.id == current:
                self.table.selectRow(r)
        self.status.setText(self.dialog.problem())

    def current(self) -> str | None:
        rows = self.table.selectionModel().selectedRows()
        if not rows:
            return None
        return self.table.item(rows[0].row(), 0).data(Qt.ItemDataRole.UserRole)

    def select(self, command_id: str) -> None:
        for r in range(self.table.rowCount()):
            if self.table.item(r, 0).data(Qt.ItemDataRole.UserRole) == command_id:
                self.table.selectRow(r)
                return

    def set_shortcuts(self, command_id: str | None, sequences: list[str] | None) -> None:
        """*sequences* None: back to the command's defaults."""
        if command_id is None or self.locked:
            return
        if sequences is None:
            self.dialog.user.shortcuts.pop(command_id, None)
        else:
            self.dialog.user.shortcuts[command_id] = sequences
        self.fill()
        self.dialog.changed()

    def add_recorded(self, sequence: QKeySequence | None = None) -> None:
        command_id = self.current()
        sequence = sequence or self.editor.keySequence()
        text = sequence.toString(Portable)
        if command_id is None or not text:
            return
        current = all_shortcuts(self.dialog.user)[command_id]
        if text not in current:
            self.set_shortcuts(command_id, [*current, text])
        self.editor.clear()

    def reset(self) -> None:
        if not self.locked:
            self.dialog.user.shortcuts.clear()
            self.fill()


class GeneralPage(QWidget):
    def __init__(self, dialog: SettingsDialog) -> None:
        super().__init__()
        self.dialog = dialog
        self.workers = QSpinBox()
        self.workers.setRange(0, max(64, os.cpu_count() or 1))
        self.workers.setSpecialValueText(f"Automatic ({default_workers()})")
        self.workers.setToolTip(
            "Processor cores used by heavy work (descriptors, fingerprints, conformers…). "
            "Automatic is one per physical core but one, fewer when memory is short. "
            "A change applies the next time the workers start: they close a minute after "
            "the last job ends."
        )
        self.graphics = QComboBox()
        for mode, text in GRAPHICS_TEXT.items():
            self.graphics.addItem(text, mode)
        self.graphics.setToolTip(
            "How 3D structures and 3D plots are drawn. Automatic uses the graphics card (on "
            "Windows, software drawing when the card cannot). Software, on Windows and Linux, "
            "is slower but works on remote desktops and virtual machines. Takes effect after "
            "restarting chemsuite."
        )
        self.recent_limit = QSpinBox()
        self.recent_limit.setRange(0, 50)
        clear = QPushButton("Clear Recent Files")
        clear.clicked.connect(self.clear_recent)
        self.notify = QCheckBox("Notify when a long job finishes")
        self.notify.setToolTip(
            "A desktop notification when a background job of more than 30 seconds ends "
            "while chemsuite is not in front."
        )
        self.status_bar = QCheckBox("Show the status bar")
        form = page_form(self)
        form.addRow("Window:", self.status_bar)
        form.addRow("Processor cores:", self.workers)
        form.addRow("3D graphics:", self.graphics)
        form.addRow("Recent files to keep:", self.recent_limit)
        recent = QHBoxLayout()
        recent.addWidget(clear)
        recent.addStretch()
        form.addRow("", recent)
        form.addRow("Jobs:", self.notify)
        self.load()
        dialog.lock(self.workers, "performance.max_workers")
        dialog.lock(self.graphics, "performance.graphics")
        dialog.lock(self.recent_limit, "files.recent_limit")
        dialog.lock(self.notify, "jobs.notify")
        dialog.lock(self.status_bar, "appearance.status_bar")
        self.workers.valueChanged.connect(self._store)
        self.graphics.currentIndexChanged.connect(self._store)
        self.recent_limit.valueChanged.connect(self._store)
        self.notify.toggled.connect(self._store)
        self.status_bar.toggled.connect(self._show_status_bar)

    def _show_status_bar(self, on: bool) -> None:
        self.dialog.user.appearance.status_bar = on
        self.dialog.changed()  # shown at once, as the menu's Status Bar does

    def load(self) -> None:
        user = self.dialog.user
        self.status_bar.blockSignals(True)
        self.status_bar.setChecked(user.appearance.status_bar)
        self.status_bar.blockSignals(False)
        self.workers.setValue(user.performance.max_workers)
        self.graphics.setCurrentIndex(max(0, self.graphics.findData(user.performance.graphics)))
        self.recent_limit.setValue(user.files.recent_limit)
        self.notify.setChecked(user.jobs.notify)

    def _store(self, *_args) -> None:
        user = self.dialog.user
        user.performance.max_workers = self.workers.value()
        user.performance.graphics = self.graphics.currentData()
        user.files.recent_limit = self.recent_limit.value()
        trim_recent(user)
        user.jobs.notify = self.notify.isChecked()

    def clear_recent(self) -> None:
        files = self.dialog.user.files
        files.recent, files.viewer_recent = [], []

    def reset(self) -> None:
        from chemsuite.core.settings import Appearance

        self.dialog.user.appearance.status_bar = Appearance().status_bar
        self.load()
        self.workers.setValue(0)
        self.graphics.setCurrentIndex(0)
        self.recent_limit.setValue(10)
        self.notify.setChecked(True)
