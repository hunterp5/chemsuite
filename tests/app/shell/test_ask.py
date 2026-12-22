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
"""The app's questions: what the buttons say and do, and names checked as they are typed."""

from __future__ import annotations

from PySide6.QtWidgets import QLineEdit

from chemsuite.app.shell import ask
from tests.gui import gui

pytestmark = gui


def _buttons(prompt) -> dict:
    return {b.text().replace("&", ""): b for b in prompt.buttons.buttons()}


def test_a_question_names_its_action(qtbot) -> None:
    prompt = ask.confirm_prompt(None, "Convert", "Convert it?", "Convert", detail="Undoable.")
    qtbot.addWidget(prompt)
    buttons = _buttons(prompt)
    assert set(buttons) == {"Convert", "Cancel"} and buttons["Convert"].isDefault()
    buttons["Convert"].click()
    assert prompt.result() == prompt.DialogCode.Accepted


def test_return_cancels_what_cannot_be_undone(qtbot) -> None:
    prompt = ask.confirm_prompt(None, "Delete", "Delete it?", "Delete", risky=True)
    qtbot.addWidget(prompt)
    buttons = _buttons(prompt)
    assert buttons["Cancel"].isDefault() and not buttons["Delete"].isDefault()


def test_unsaved_changes_offer_three_answers(qtbot) -> None:
    for text, answer in (("Save", ask.SAVE), ("Don't Save", ask.DISCARD), ("Cancel", ask.CANCEL)):
        prompt, answers = ask.save_prompt(None, "“a.csd”")
        qtbot.addWidget(prompt)
        assert "“a.csd”" in prompt.message.text()
        _buttons(prompt)[text].click()
        assert answers[-1] == answer
    prompt, answers = ask.save_prompt(None, "x")
    qtbot.addWidget(prompt)
    prompt.reject()  # Esc, or the title bar's close button
    assert answers[-1] == ask.CANCEL


def test_a_taken_name_is_said_under_the_field(qtbot) -> None:
    prompt = ask.FieldPrompt(
        None,
        "Rename",
        "Name",
        QLineEdit("new"),
        lambda name: "Replace" if name == "old" else "Save",
        problem=lambda name: "Taken." if name == "taken" else "",
    )
    qtbot.addWidget(prompt)
    height = prompt.sizeHint().height()
    assert prompt.ok.isEnabled() and prompt.ok.text() == "Save" and not prompt.warning.text()
    prompt.field.setText(" taken ")
    assert prompt.warning.text() == "Taken." and not prompt.ok.isEnabled()
    assert prompt.sizeHint().height() == height  # nothing moves when it appears
    prompt.field.setText("  ")
    assert not prompt.ok.isEnabled() and not prompt.warning.text()
    prompt.field.setText(" old ")
    assert prompt.ok.text() == "Replace" and prompt.value() == "old"
