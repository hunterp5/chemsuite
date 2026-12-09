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

"""Extend… in the Simulations pane: more production for a run, from its last checkpoint
(MD_PLAN, D5). The work is :func:`.simulate.resume_run`'s."""

from __future__ import annotations

from PySide6.QtWidgets import QDoubleSpinBox

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.widgets.dialogs import ToolDialog

from ..tool import dialog_parent, macromolecule_workspace
from . import simulate
from .simulate_dialog import PLATFORM_HELP, chosen_platform, platform_box

#: ns a run is extended by unless changed
MORE_NS = 10.0


class ExtendDialog(ToolDialog):
    def __init__(self, ctx: ToolContext, key: str) -> None:
        super().__init__(dialog_parent(ctx), "Extend Run", guide="resuming-and-extending-a-run")
        self.ctx, self.key = ctx, key
        record = macromolecule_workspace(ctx).md_runs.get(key)
        self.protein = record.protein if record is not None else ""
        method = self.section("Method")
        self.more = QDoubleSpinBox()
        self.more.setRange(0.0, 1000.0)
        self.more.setDecimals(1)
        self.more.setSingleStep(1.0)
        self.more.setSuffix(" ns")
        self.more.setValue(MORE_NS)
        method.row("More Production", self.more,
                   help="How much longer production goes on, counted from the run's last "
                   "checkpoint; the new frames join its trajectory.")  # fmt: skip
        name, device = simulate.own_platform(record) if record is not None else ("", -1)
        self.platform = method.row("Platform", platform_box(name, device), help=PLATFORM_HELP)
        self.more.valueChanged.connect(lambda *_: self.refresh())
        self.refresh()

    def problem(self) -> str:
        if self.more.value() <= 0:
            return "Choose how much more production to run"
        return simulate.resume_problem(self.ctx, self.key, float(self.more.value()))

    def verb(self) -> str:
        return f"Extend {self.protein}" if self.protein else "Extend"

    def run(self):
        return simulate.resume_run(self.ctx, self.key, float(self.more.value()),
                                   chosen_platform(self.platform))  # fmt: skip


def open_extend(ctx: ToolContext, key: str):
    return ctx.show_dialog(ExtendDialog(ctx, key))
