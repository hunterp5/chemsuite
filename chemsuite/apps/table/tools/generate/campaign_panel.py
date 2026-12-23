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
"""The Campaign pane: what a generative run is doing, and whether it is working.

The pane draws the document's campaigns; it does not own them (``campaign.py`` is the document
part), so closing it does not stop a run, reopening it picks the run back up mid-flight, and a
campaign from last week comes back with its curve when the document does.
"""

from __future__ import annotations

import math
from pathlib import Path

from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QPushButton,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
)

from chemsuite.apps.table.document.tool_api import ToolContext, ToolPanel
from chemsuite.apps.table.generate.learn import read_learned
from chemsuite.apps.table.generate.stage import summary_csv
from chemsuite.core.wording import plural

from .campaign import PART_KEY, RUNNING, STATUS_TITLES, Campaign, Campaigns
from .curve import ScoreCurve

TOOL_ID = "generate_campaign"


def open_campaigns(ctx: ToolContext, state: dict | None = None):
    """Open the Campaign pane, or raise the one this document already has."""
    found = ctx.find_panel(TOOL_ID)
    if isinstance(found, CampaignPanel):
        if state:
            found.set_state(state)
        return found
    panel = CampaignPanel(ctx)
    if state:
        panel.set_state(state)
    ctx.add_panel(panel, panel.title())
    return panel


def _score(value: float) -> str:
    return "—" if not math.isfinite(value) else f"{value:.3f}"


class CampaignPanel(ToolPanel):
    """The campaigns this document holds, and the one being watched."""

    tool_id = TOOL_ID

    def __init__(self, ctx: ToolContext) -> None:
        super().__init__()
        self.ctx = ctx
        self.part: Campaigns = ctx.document_part(PART_KEY, Campaigns)
        self._showing = ""

        self.which = QComboBox()
        self.which.setMinimumWidth(220)
        self.which.currentIndexChanged.connect(lambda _i: self._follow_choice())
        self.forget_button = QPushButton("Remove")
        self.forget_button.setToolTip("Take this campaign out of the document.")
        self.forget_button.clicked.connect(self.forget_campaign)

        self.headline = QLabel()
        self.headline.setTextFormat(Qt.TextFormat.PlainText)
        self.detail = QLabel()
        self.detail.setTextFormat(Qt.TextFormat.PlainText)
        self.detail.setWordWrap(True)
        self.curve = ScoreCurve()

        self.endpoints = QTableWidget(0, 2)
        self.endpoints.setHorizontalHeaderLabels(["Endpoint", "Weight"])
        self.endpoints.verticalHeader().setVisible(False)
        self.endpoints.setEditTriggers(QAbstractItemView.EditTrigger.NoEditTriggers)
        self.endpoints.setSelectionBehavior(QAbstractItemView.SelectionBehavior.SelectRows)
        self.endpoints.horizontalHeader().setSectionResizeMode(0, QHeaderView.ResizeMode.Stretch)
        self.endpoints.setMaximumHeight(140)

        self.stop_button = QPushButton("Stop")
        self.stop_button.setToolTip("Stop the run; it keeps the molecules and the checkpoint.")
        self.stop_button.clicked.connect(self.stop_run)
        self.continue_button = QPushButton("Continue")
        self.continue_button.setToolTip(
            "Open Optimize with this campaign's objective and settings, carrying on from the "
            "checkpoint it left behind."
        )
        self.continue_button.clicked.connect(self.continue_run)
        self.molecules_button = QPushButton("Open Molecules")
        self.molecules_button.setToolTip(
            "Open every molecule this campaign sampled, best score first, from the run's folder."
        )
        self.molecules_button.clicked.connect(self.open_molecules)

        top = QHBoxLayout()
        top.setSpacing(8)
        top.addWidget(self.which, 1)
        top.addStretch(1)  # with one campaign the chooser is hidden: Remove keeps its own size
        top.addWidget(self.forget_button)
        actions = QHBoxLayout()
        actions.setSpacing(8)
        actions.addWidget(self.stop_button)
        actions.addWidget(self.continue_button)
        actions.addWidget(self.molecules_button)
        actions.addStretch(1)
        box = QVBoxLayout(self)
        box.setContentsMargins(12, 12, 12, 12)
        box.setSpacing(8)
        box.addLayout(top)
        box.addWidget(self.headline)
        box.addWidget(self.curve, 1)
        box.addWidget(self.detail)
        box.addWidget(self.endpoints)
        box.addLayout(actions)

        #: the jobs of campaigns started from this window, so Stop can reach them
        self._jobs: dict[str, object] = {}
        self.part.changed.connect(self._changed)
        self.reload()

    # -- the panel ---------------------------------------------------------------------------
    def title(self) -> str:
        return "Campaign"

    def state(self) -> dict:
        """What reopens the pane with the document: which campaign was being watched."""
        return {"showing": self._showing} if self._showing else {}

    def set_state(self, saved: dict) -> None:
        self.show_campaign(str(saved.get("showing", "")))

    def close_panel(self) -> None:
        self.part.changed.disconnect(self._changed)

    # -- what it draws -----------------------------------------------------------------------
    def reload(self) -> None:
        """Fill the chooser from the document, keeping the campaign being watched."""
        kept = self.part.all()
        wanted = self._showing or (kept[-1].key if kept else "")
        self.which.blockSignals(True)
        self.which.clear()
        for item in reversed(kept):  # newest first: the one a chemist just started
            self.which.addItem(self._name(item), item.key)
        found = self.which.findData(wanted)
        self.which.setCurrentIndex(max(0, found))
        self.which.blockSignals(False)
        self.which.setVisible(len(kept) > 1)
        self._follow_choice()

    def show_campaign(self, key: str) -> None:
        """Watch the campaign *key* names (the dialog calls this when a run starts)."""
        if key:
            self._showing = key
        self.reload()

    def current(self) -> Campaign | None:
        key = str(self.which.currentData() or "")
        return self.part.find(key) if key else None

    def _name(self, campaign: Campaign) -> str:
        when = campaign.started[:16].replace("T", " ")
        return f"{campaign.title} — {when}" if when else campaign.title

    def _follow_choice(self) -> None:
        campaign = self.current()
        self._showing = campaign.key if campaign is not None else ""
        self._draw(campaign)

    def _changed(self, key: str) -> None:
        known = {self.which.itemData(index) for index in range(self.which.count())}
        if key not in known or self.part.find(self._showing) is None:
            self.reload()  # a campaign was added or removed: the chooser changed too
        elif key == self._showing:
            self._draw(self.current())

    def _draw(self, campaign: Campaign | None) -> None:
        if campaign is None:
            self.headline.setText("No campaign yet")
            self.detail.setText("")
            self.curve.set_curve([], 1)
            self.endpoints.setRowCount(0)
            for button in (
                self.stop_button,
                self.continue_button,
                self.molecules_button,
                self.forget_button,
            ):
                button.setEnabled(False)
            self.titleChanged.emit(self.title())
            return

        running = campaign.status == RUNNING
        status = STATUS_TITLES.get(campaign.status, campaign.status)
        step = campaign.steps
        last = campaign.last
        head = f"{campaign.title} · {status} · step {step:,} of {campaign.wanted:,}"
        self.headline.setText(head)
        detail = f"Score {_score(last.score if last else math.nan)}, best {_score(campaign.best)}"
        if last is not None and math.isfinite(last.valid):
            detail += f", {last.valid * 100:.0f}% valid"
        if campaign.message:
            detail += f" · {campaign.message}"
        elif campaign.kept:
            detail += f" · {plural(campaign.kept, 'molecule')} kept"
        self.detail.setText(detail)
        self.curve.set_curve(campaign.curve, campaign.wanted)

        found = campaign.endpoints()
        self.endpoints.setRowCount(len(found))
        for row, (name, weight) in enumerate(found):
            self.endpoints.setItem(row, 0, QTableWidgetItem(name))
            cell = QTableWidgetItem(f"{weight:g}")
            cell.setTextAlignment(Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter)
            self.endpoints.setItem(row, 1, cell)

        self.stop_button.setEnabled(running and self._job_of(campaign) is not None)
        # A campaign can only be carried on where its checkpoint still is: the other machine's
        # copy of the document lists the campaign but has none of its files.
        self.continue_button.setEnabled(not running and campaign.checkpoint() is not None)
        self.molecules_button.setEnabled(summary_csv(Path(campaign.folder)).is_file())
        self.forget_button.setEnabled(not running)
        self.titleChanged.emit(f"{self.title()} · {status}")

    # -- the buttons -------------------------------------------------------------------------
    def watch_job(self, key: str, job) -> None:
        """The job running *key*'s campaign, so this pane's Stop can reach it.

        Only a campaign started from this window has one: the part belongs to the document and
        must not hold a window's job, and a pane opened later still shows the run through the
        part. The Jobs list can always stop it.
        """
        self._jobs[key] = job
        job.done.connect(lambda: self._jobs.pop(key, None))
        self._draw(self.current())

    def _job_of(self, campaign: Campaign):
        return self._jobs.get(campaign.key)

    def stop_run(self) -> None:
        campaign = self.current()
        if campaign is None:
            return
        job = self._job_of(campaign)
        if job is not None:
            job.cancel()

    def continue_run(self) -> None:
        """Carry this campaign on: the same objective and settings, from its own checkpoint.

        REINVENT takes the checkpoint as the agent and brings the diversity filter's memory back
        out of it (``docs/generate/phase6.md``). The dialog opens filled in rather than starting
        a run straight away, so the chemist can lengthen it or tighten the objective first,
        which is the usual reason to continue one.
        """
        campaign = self.current()
        if campaign is None:
            return
        checkpoint = campaign.checkpoint()
        if checkpoint is None:
            self.ctx.show_message("That campaign's checkpoint is not on this machine")
            return
        from .optimize_dialog import OptimizeDialog

        dialog = OptimizeDialog(self.ctx)
        said = dialog.continue_from(campaign, checkpoint)
        if said:
            self.ctx.show_message(said)
            return
        self.ctx.show_dialog(dialog)

    def open_molecules(self) -> None:
        """Every molecule the run sampled, read back from its folder."""
        campaign = self.current()
        if campaign is None:
            return
        made = read_learned(summary_csv(Path(campaign.folder)), limit=0)
        if not made.count:
            self.ctx.show_message("The run's folder has no molecules")
            return
        from chemsuite.apps.table.model.table import Table

        from .table import table_of

        text = f"{made.count:,} molecules from {campaign.title}"
        self.ctx.open_table(Table.from_values(table_of(made)), text)

    def forget_campaign(self) -> None:
        campaign = self.current()
        if campaign is not None:
            self.part.forget(campaign.key)
