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
"""The campaigns a document keeps, and the pane that draws them."""

from __future__ import annotations

from pathlib import Path

from chemsuite.apps.table.column_math.mpo import Desirability
from chemsuite.apps.table.generate.learn import StepLine
from chemsuite.apps.table.generate.objective import ALERTS, DESCRIPTOR, Endpoint, Objective
from chemsuite.apps.table.generate.stage import CHECKPOINT, LearnOptions
from chemsuite.apps.table.tools.generate.campaign import (
    DONE,
    PART_KEY,
    RUNNING,
    STOPPED,
    Campaign,
    Campaigns,
    new_campaign,
)
from tests.gui import gui

pytestmark = gui


def an_objective() -> Objective:
    return Objective(
        (
            Endpoint(DESCRIPTOR, "QED", Desirability("QED", "maximize", 0.3, 0.9, weight=2.0)),
            Endpoint(ALERTS, "PAINS", Desirability("PAINS", "minimize", 0, 1)),
        )
    )


def a_campaign(folder: Path, key: str = "now") -> Campaign:
    return new_campaign(key, "De novo", LearnOptions(steps=50), an_objective(), folder)


def context(window):
    from chemsuite.apps.table.document.tool_api import ToolContext

    return ToolContext(window)


class TestThePart:
    def test_a_campaign_is_saved_with_the_document_and_comes_back(self, tmp_path: Path) -> None:
        part = Campaigns()
        part.add(a_campaign(tmp_path))
        part.add_step("now", StepLine(1, 0.4, 36.0, 0.98))
        part.add_step("now", StepLine(2, 0.6, 35.0, 1.0))
        part.finish("now", DONE, "50 steps", kept=12, sampled=3200)

        again = Campaigns(part.capture())
        found = again.find("now")
        assert found is not None
        assert found.status == DONE
        assert [point.step for point in found.curve] == [1, 2]
        assert found.best == 0.6
        assert found.endpoints() == [("QED", 2.0), ("PAINS", 1.0)]
        assert found.learn_options().steps == 50

    def test_an_empty_part_saves_nothing(self) -> None:
        assert Campaigns().capture() == {}

    def test_every_change_bumps_the_revision_so_the_document_needs_saving(
        self, tmp_path: Path
    ) -> None:
        part = Campaigns()
        before = part.revision
        part.add(a_campaign(tmp_path))
        part.add_step("now", StepLine(1, 0.4))
        assert part.revision > before + 1

    def test_a_run_that_never_finished_is_not_still_running_next_time(self, tmp_path: Path) -> None:
        # The document was saved or the app closed mid-campaign: nothing is running now.
        part = Campaigns()
        part.add(a_campaign(tmp_path))
        again = Campaigns(part.capture())
        found = again.find("now")
        assert found is not None
        assert found.status == STOPPED

    def test_a_repeated_step_is_not_added_twice(self, tmp_path: Path) -> None:
        part = Campaigns()
        part.add(a_campaign(tmp_path))
        part.add_step("now", StepLine(1, 0.4))
        part.add_step("now", StepLine(1, 0.4))
        found = part.find("now")
        assert found is not None
        assert len(found.curve) == 1

    def test_nonsense_in_a_document_is_skipped(self) -> None:
        part = Campaigns({"campaigns": ["not a campaign", {}, {"key": "ok"}]})
        assert [item.key for item in part.all()] == ["ok"]

    def test_a_checkpoint_is_found_when_the_run_left_one(self, tmp_path: Path) -> None:
        campaign = a_campaign(tmp_path)
        assert campaign.checkpoint() is None
        (tmp_path / CHECKPOINT).write_bytes(b"a checkpoint")
        assert campaign.checkpoint() == tmp_path / CHECKPOINT

    def test_a_campaign_can_be_taken_out_of_the_document(self, tmp_path: Path) -> None:
        part = Campaigns()
        part.add(a_campaign(tmp_path))
        part.forget("now")
        assert part.all() == []


class TestThePane:
    def _pane(self, window, tmp_path: Path):
        from chemsuite.apps.table.tools.generate.campaign_panel import CampaignPanel

        ctx = context(window)
        part: Campaigns = ctx.document_part(PART_KEY, Campaigns)
        part.add(a_campaign(tmp_path))
        return CampaignPanel(ctx), part

    def test_it_draws_the_campaign_it_is_shown(self, window, tmp_path: Path) -> None:
        pane, part = self._pane(window, tmp_path)
        part.add_step("now", StepLine(3, 0.72, 33.0, 0.98))
        assert "step 3 of 50" in pane.headline.text()
        assert "0.720" in pane.detail.text()
        assert "98% valid" in pane.detail.text()
        assert pane.endpoints.rowCount() == 2

    def test_a_step_reaches_the_pane_through_the_part(self, window, tmp_path: Path) -> None:
        pane, part = self._pane(window, tmp_path)
        assert "step 0 of 50" in pane.headline.text()
        part.add_step("now", StepLine(1, 0.4))
        assert "step 1 of 50" in pane.headline.text()

    def test_the_pane_reopens_on_the_campaign_it_was_watching(self, window, tmp_path: Path) -> None:
        pane, part = self._pane(window, tmp_path)
        part.add(a_campaign(tmp_path, "later"))
        pane.show_campaign("now")
        state = pane.state()
        assert state == {"showing": "now"}

        from chemsuite.apps.table.tools.generate.campaign_panel import CampaignPanel

        again = CampaignPanel(context(window))
        again.set_state(state)
        assert again.current() is not None
        assert again.current().key == "now"

    def test_stop_is_offered_only_while_a_job_of_this_window_is_running(
        self, window, tmp_path: Path
    ) -> None:
        pane, part = self._pane(window, tmp_path)
        assert part.find("now").status == RUNNING
        assert not pane.stop_button.isEnabled()  # nothing of this window's is running it

        stopped: list[bool] = []

        class FakeJob:
            def __init__(self) -> None:
                from PySide6.QtCore import QObject, Signal

                class Holder(QObject):
                    done = Signal()

                self.holder = Holder()
                self.done = self.holder.done

            def cancel(self) -> None:
                stopped.append(True)

        pane.watch_job("now", FakeJob())
        assert pane.stop_button.isEnabled()
        pane.stop_run()
        assert stopped == [True]

    def test_removing_is_offered_only_once_the_run_has_ended(self, window, tmp_path: Path) -> None:
        pane, part = self._pane(window, tmp_path)
        assert not pane.forget_button.isEnabled()
        part.finish("now", DONE, "50 steps")
        assert pane.forget_button.isEnabled()
        pane.forget_campaign()
        assert part.all() == []
        assert "No campaign yet" in pane.headline.text()

    def test_the_molecules_can_be_opened_again_from_the_runs_folder(
        self, window, tmp_path: Path
    ) -> None:
        from chemsuite.apps.table.generate.stage import summary_csv

        pane, _ = self._pane(window, tmp_path)
        assert not pane.molecules_button.isEnabled()
        summary_csv(tmp_path).write_text(
            "Agent,Prior,Target,Score,SMILES,SMILES_state,step\n"
            "39,38,36,0.900,CCO,1,1\n"
            "39,38,36,0.500,CCN,1,2\n",
            encoding="utf-8",
        )
        pane.reload()
        assert pane.molecules_button.isEnabled()
        opened: list = []
        window.open_table = lambda table, message="", parts=None: opened.append((table, message))
        pane.open_molecules()
        table, message = opened[0]
        assert len(table) == 2
        assert "2 molecules" in message
