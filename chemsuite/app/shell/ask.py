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
"""The app's short questions and messages, in one layout on every OS.

A question's button says what it does ("Delete", "Convert"), never Yes or No, and a name is
checked as it is typed: what is wrong with it shows under the field and the button waits, so
there is no second box to say so. Call them through the module (``ask.confirm(...)``): tests
replace them there.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence

from PySide6.QtCore import Qt
from PySide6.QtGui import QFont
from PySide6.QtWidgets import (
    QComboBox,
    QDialog,
    QDialogButtonBox,
    QHBoxLayout,
    QLabel,
    QLayout,
    QLineEdit,
    QPushButton,
    QSpinBox,
    QVBoxLayout,
    QWidget,
)

from .look import control_height, mark_primary
from .warning_label import WarningLabel

FIELD_WIDTH = 300
TEXT_WIDTH = (300, 440)  # a message is at least and at most this wide

SAVE, DISCARD, CANCEL = "save", "discard", "cancel"
_Role = QDialogButtonBox.ButtonRole
#: what is wrong with a name ("" for nothing)
Check = Callable[[str], str]


class Prompt(QDialog):
    """The frame of every prompt: its content over a row of buttons."""

    def __init__(self, parent: QWidget | None, title: str) -> None:
        super().__init__(parent)
        self.setWindowTitle(title)
        self.content = QVBoxLayout()
        self.content.setSpacing(6)
        self.buttons = QDialogButtonBox()
        layout = QVBoxLayout(self)
        layout.setContentsMargins(20, 18, 20, 16)
        layout.setSpacing(18)
        layout.addLayout(self.content)
        layout.addWidget(self.buttons)
        layout.setSizeConstraint(QLayout.SizeConstraint.SetFixedSize)

    def add_button(self, text: str, role: QDialogButtonBox.ButtonRole) -> QPushButton:
        button = self.buttons.addButton(text, role)
        button.setAutoDefault(False)
        return button

    def make_main(self, button: QPushButton) -> None:
        """*button* is what Return presses, and is drawn so."""
        button.setDefault(True)
        mark_primary(button)


class MessagePrompt(Prompt):
    """A sentence, what else there is to know about it, and buttons to choose from."""

    def __init__(self, parent: QWidget | None, title: str, message: str, detail: str = "") -> None:
        super().__init__(parent, title)
        self.message = self._line(message, QFont.Weight.DemiBold)
        self.detail = self._line(detail, QFont.Weight.Normal)
        labels = [self.message, self.detail] if detail else [self.message]
        widest = max(
            label.fontMetrics().horizontalAdvance(line)
            for label in labels
            for line in label.text().splitlines()
        )
        low, high = TEXT_WIDTH
        for label in labels:
            label.setFixedWidth(min(max(widest + 2, low), high))
            self.content.addWidget(label)

    @staticmethod
    def _line(text: str, weight: QFont.Weight) -> QLabel:
        label = QLabel(text)
        font = label.font()
        font.setWeight(weight)
        label.setFont(font)
        label.setWordWrap(True)
        label.setTextFormat(Qt.TextFormat.PlainText)
        label.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)
        return label


class FieldPrompt(Prompt):
    """One field, with what is wrong with its value under it.

    *action* is the button's text, or a function of the value giving it.
    """

    def __init__(
        self,
        parent: QWidget | None,
        title: str,
        label: str,
        field: QWidget,
        action: str | Callable[[str], str],
        *,
        problem: Check | None = None,
        help: str = "",
    ) -> None:
        super().__init__(parent, title)
        self.field = field
        self._action = action
        self._check = problem
        field.setFixedWidth(FIELD_WIDTH)
        field.setToolTip(help)
        caption = QLabel(f"{label}:")
        caption.setMinimumHeight(control_height())
        caption.setToolTip(help)
        caption.setBuddy(field)
        row = QHBoxLayout()
        row.setSpacing(12)
        row.addWidget(caption)
        row.addWidget(field)
        self.content.addLayout(row)
        self.warning = WarningLabel()
        indent = caption.sizeHint().width() + row.spacing()
        self.warning.setContentsMargins(indent, 0, 0, 0)
        self.warning.setFixedWidth(indent + FIELD_WIDTH)
        self.warning.setMinimumHeight(self.warning.fontMetrics().height())
        self.content.addWidget(self.warning)
        self.ok = self.add_button("OK", _Role.AcceptRole)
        self.make_main(self.ok)
        self.add_button("Cancel", _Role.RejectRole)
        self.buttons.accepted.connect(self.accept)
        self.buttons.rejected.connect(self.reject)
        if isinstance(field, QComboBox):
            field.currentTextChanged.connect(self.refresh)
        elif isinstance(field, QLineEdit):
            field.textChanged.connect(self.refresh)
        self.refresh()
        field.setFocus()

    def value(self) -> str:
        if isinstance(self.field, QComboBox):
            return self.field.currentText().strip()
        if isinstance(self.field, QSpinBox):
            return str(self.field.value())
        return self.field.text().strip()

    def refresh(self, *_args) -> None:
        value = self.value()
        problem = self._check(value) if self._check is not None and value else ""
        self.warning.setText(problem)
        self.ok.setEnabled(bool(value) and not problem)
        self.ok.setText(self._action if isinstance(self._action, str) else self._action(value))


# -- the questions --------------------------------------------------------------------------------
def confirm(
    parent: QWidget | None,
    title: str,
    question: str,
    action: str,
    *,
    detail: str = "",
    risky: bool = False,
) -> bool:
    """Whether the user chose *action* over Cancel. *risky*: what it does cannot be undone, so
    Return presses Cancel."""
    prompt = confirm_prompt(parent, title, question, action, detail=detail, risky=risky)
    return prompt.exec() == QDialog.DialogCode.Accepted


def confirm_prompt(
    parent: QWidget | None,
    title: str,
    question: str,
    action: str,
    *,
    detail: str = "",
    risky: bool = False,
) -> MessagePrompt:
    prompt = MessagePrompt(parent, title, question, detail)
    act = prompt.add_button(action, _Role.AcceptRole)
    cancel = prompt.add_button("Cancel", _Role.RejectRole)
    if risky:
        cancel.setDefault(True)
        cancel.setFocus()
    else:
        prompt.make_main(act)
        act.setFocus()
    prompt.buttons.accepted.connect(prompt.accept)
    prompt.buttons.rejected.connect(prompt.reject)
    return prompt


def save_changes(parent: QWidget | None, name: str) -> str:
    """Whether to :data:`SAVE` or :data:`DISCARD` the changes to *name*, or :data:`CANCEL`."""
    prompt, answers = save_prompt(parent, name)
    prompt.exec()
    return answers[-1]


def save_prompt(parent: QWidget | None, name: str) -> tuple[MessagePrompt, list[str]]:
    """The prompt, and the list its answers go into (CANCEL to start with)."""
    prompt = MessagePrompt(parent, "Unsaved Changes", f"Save changes to {name} before closing?")
    answers = [CANCEL]
    for text, role, answer in (
        ("Save", _Role.AcceptRole, SAVE),
        ("Don't Save", _Role.DestructiveRole, DISCARD),
        ("Cancel", _Role.RejectRole, CANCEL),
    ):
        button = prompt.add_button(text, role)
        button.clicked.connect(lambda _c=False, a=answer: (answers.append(a), prompt.accept()))
        if answer == SAVE:
            prompt.make_main(button)
            button.setFocus()
    return prompt, answers


def tell(parent: QWidget | None, title: str, message: str, *, detail: str = "") -> None:
    """Say something the user must see before going on."""
    tell_prompt(parent, title, message, detail=detail).exec()


def about(parent: QWidget | None) -> None:
    """Which chemsuite this is."""
    import chemsuite

    tell(
        parent,
        "About chemsuite",
        f"chemsuite {chemsuite.__version__}",
        detail="Compound tables, chemistry and SAR tools.\n\n"
        "Free software under the GNU General Public License, version 3 or later.\n"
        "Built on RDKit, Qt (PySide6), NumPy and pyqtgraph.",
    )


def tell_prompt(
    parent: QWidget | None, title: str, message: str, *, detail: str = ""
) -> MessagePrompt:
    prompt = MessagePrompt(parent, title, message, detail)
    close = prompt.add_button("Close", _Role.RejectRole)
    prompt.make_main(close)
    close.setFocus()
    prompt.buttons.rejected.connect(prompt.reject)
    return prompt


def text(
    parent: QWidget | None,
    title: str,
    label: str,
    value: str = "",
    *,
    action: str | Callable[[str], str] = "OK",
    problem: Check | None = None,
    help: str = "",
) -> str | None:
    """A name or other short text, without the spaces around it; None when cancelled. It is
    never empty, and never one that *problem* has something against."""
    field = QLineEdit(value)
    field.selectAll()
    prompt = FieldPrompt(parent, title, label, field, action, problem=problem, help=help)
    return prompt.value() if prompt.exec() else None


def number(
    parent: QWidget | None,
    title: str,
    label: str,
    value: int,
    low: int,
    high: int,
    *,
    action: str = "OK",
) -> int | None:
    """A whole number from *low* to *high*; None when cancelled."""
    field = QSpinBox()
    field.setRange(low, high)
    field.setGroupSeparatorShown(True)
    field.setValue(value)
    field.selectAll()
    prompt = FieldPrompt(parent, title, label, field, action)
    return field.value() if prompt.exec() else None


def choose(
    parent: QWidget | None,
    title: str,
    label: str,
    names: Sequence[str],
    *,
    action: str = "OK",
    new: bool = False,
    help: str = "",
) -> str | None:
    """One of *names*, or with *new* a name typed instead; None when cancelled."""
    field = QComboBox()
    field.setEditable(new)
    field.addItems(list(names))
    prompt = FieldPrompt(parent, title, label, field, action, help=help)
    return prompt.value() if prompt.exec() else None
