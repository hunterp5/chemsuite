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
"""The campaigns a document remembers.

A campaign is half an hour of a chemist's afternoon and a model that moved: what it optimized for,
how the score climbed, and where the run's files are. That belongs to the **document**, not to the
pane that happened to be open (``docs/ARCHITECTURE.md``), so it is a document part — saved whether
or not the pane is open, and still there after the document is closed and reopened next week.

It holds no molecules. Those go to the table, which is where every plot, model and chemical-space
view in the app can reach them; the run's folder keeps the whole summary CSV for anyone who wants
the ones that did not make the cut.
"""

from __future__ import annotations

import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from PySide6.QtCore import QObject, Signal

from chemsuite.apps.table.generate.constraints import Constraints
from chemsuite.apps.table.generate.learn import StepLine
from chemsuite.apps.table.generate.objective import Objective, ObjectiveError
from chemsuite.apps.table.generate.stage import CHECKPOINT, LearnOptions

#: the part's key in the document
PART_KEY = "generate_campaigns"

RUNNING = "running"
DONE = "done"
STOPPED = "stopped"
FAILED = "failed"
#: what each status is called in the pane
STATUS_TITLES = {
    RUNNING: "Running",
    DONE: "Finished",
    STOPPED: "Stopped",
    FAILED: "Failed",
}


@dataclass
class Campaign:
    """One reinforcement-learning run: what it was asked for, and how it went."""

    key: str
    title: str
    #: :meth:`chemsuite.apps.table.generate.stage.LearnOptions.to_json`
    options: dict[str, Any] = field(default_factory=dict)
    #: the objective as :meth:`chemsuite.apps.table.generate.objective.Objective.to_json` writes it
    objective: dict[str, Any] = field(default_factory=dict)
    #: the penalty and filter that are not endpoints
    #: (:meth:`chemsuite.apps.table.generate.constraints.Constraints.to_json`)
    constraints: dict[str, Any] = field(default_factory=dict)
    #: the run's folder, as this machine sees it (another machine's document will not have it)
    folder: str = ""
    status: str = RUNNING
    started: str = ""
    ended: str = ""
    curve: list[StepLine] = field(default_factory=list)
    #: molecules written to a table, and molecules REINVENT sampled in all
    kept: int = 0
    sampled: int = 0
    message: str = ""

    # -- what it was asked for ----------------------------------------------------------------
    def learn_options(self) -> LearnOptions:
        return LearnOptions.from_json(self.options)

    def endpoints(self) -> list[tuple[str, float]]:
        """Each endpoint's name and weight, for the pane's list; ``[]`` if it cannot be read."""
        found = self.as_objective()
        if found is None:
            return []
        return [(item.name, float(item.desirability.weight)) for item in found.endpoints]

    def as_objective(self) -> Objective | None:
        """The objective this campaign ran against, or None when the document's copy is not one."""
        try:
            return Objective.from_json(json.dumps(self.objective))
        except ObjectiveError:
            return None

    def checkpoint(self) -> Path | None:
        """The checkpoint the run left behind, if it is still on this machine.

        Kept so a later phase can continue a campaign from it, and so the pane can say it is
        there: a stopped campaign keeps one (``docs/generate/phase0.md`` §5).
        """
        if not self.folder:
            return None
        path = Path(self.folder) / CHECKPOINT
        return path if path.is_file() else None

    # -- how it went --------------------------------------------------------------------------
    @property
    def steps(self) -> int:
        """How far it got."""
        return self.curve[-1].step if self.curve else 0

    @property
    def wanted(self) -> int:
        """How many steps it was asked for."""
        return max(1, int(self.learn_options().steps))

    @property
    def best(self) -> float:
        """The best mean score any step reached, or NaN before the first one."""
        scores = [point.score for point in self.curve if math.isfinite(point.score)]
        return max(scores) if scores else math.nan

    @property
    def last(self) -> StepLine | None:
        return self.curve[-1] if self.curve else None

    # -- the document -------------------------------------------------------------------------
    def as_json(self) -> dict[str, Any]:
        return {
            "key": self.key,
            "title": self.title,
            "options": dict(self.options),
            "objective": dict(self.objective),
            "folder": self.folder,
            "status": self.status,
            "started": self.started,
            "ended": self.ended,
            "curve": [point.to_json() for point in self.curve],
            "kept": int(self.kept),
            "sampled": int(self.sampled),
            "message": self.message,
        }

    @classmethod
    def from_json(cls, raw: object) -> Campaign | None:
        """One campaign back from a document, or None for anything that is not one."""
        if not isinstance(raw, dict):
            return None
        key = str(raw.get("key", "")).strip()
        if not key:
            return None
        status = raw.get("status")
        points = raw.get("curve")
        curve = [] if not isinstance(points, list) else [StepLine.from_json(p) for p in points]
        return cls(
            key=key,
            title=str(raw.get("title", "")),
            options=raw["options"] if isinstance(raw.get("options"), dict) else {},
            objective=raw["objective"] if isinstance(raw.get("objective"), dict) else {},
            folder=str(raw.get("folder", "")),
            # a run interrupted by a crash or a closed document is no longer running
            status=status if status in STATUS_TITLES and status != RUNNING else STOPPED,
            started=str(raw.get("started", "")),
            ended=str(raw.get("ended", "")),
            curve=[point for point in curve if point is not None],
            kept=_an_int(raw.get("kept")),
            sampled=_an_int(raw.get("sampled")),
            message=str(raw.get("message", "")),
        )


def _an_int(value: object) -> int:
    return value if isinstance(value, int) and not isinstance(value, bool) else 0


class Campaigns(QObject):
    """The document's campaigns, oldest first.

    It is a ``QObject`` so a pane opened halfway through a run follows it: the dialog writes each
    step here, and whoever is drawing hears about it. The part outlives every pane.
    """

    #: a campaign was added, advanced, finished or removed (its key)
    changed = Signal(str)

    def __init__(self, saved: Any = None) -> None:
        super().__init__()
        self._kept: list[Campaign] = []
        self._revision = 0
        if isinstance(saved, dict):
            for entry in saved.get("campaigns", ()):
                found = Campaign.from_json(entry)
                if found is not None:
                    self._kept.append(found)

    # -- the part ----------------------------------------------------------------------------
    @property
    def revision(self) -> int:
        return self._revision

    def capture(self) -> dict[str, Any]:
        if not self._kept:
            return {}
        return {"campaigns": [item.as_json() for item in self._kept]}

    def close(self) -> None:
        """The document is closing: nothing is held but the campaigns themselves."""

    # -- the campaigns -----------------------------------------------------------------------
    def all(self) -> list[Campaign]:
        return list(self._kept)

    def find(self, key: str) -> Campaign | None:
        return next((item for item in self._kept if item.key == key), None)

    def add(self, campaign: Campaign) -> Campaign:
        self._kept.append(campaign)
        self._touch(campaign.key)
        return campaign

    def add_step(self, key: str, point: StepLine) -> None:
        """One step of *key*'s campaign, as its log line reported it."""
        found = self.find(key)
        if found is None:
            return
        if found.curve and found.curve[-1].step >= point.step:
            return  # REINVENT counts up; a repeated step is a line read twice
        found.curve.append(point)
        self._touch(key)

    def finish(
        self, key: str, status: str, message: str = "", *, kept: int = 0, sampled: int = 0
    ) -> None:
        found = self.find(key)
        if found is None:
            return
        found.status = status if status in STATUS_TITLES else DONE
        found.message = message
        found.kept = kept
        found.sampled = sampled
        found.ended = _now()
        self._touch(key)

    def forget(self, key: str) -> None:
        self._kept = [item for item in self._kept if item.key != key]
        self._touch(key)

    def _touch(self, key: str) -> None:
        self._revision += 1
        self.changed.emit(key)


def _now() -> str:
    from datetime import datetime

    return datetime.now().isoformat(timespec="seconds")


def new_campaign(
    key: str,
    title: str,
    options: LearnOptions,
    objective: Objective,
    folder: Path,
    constraints: Constraints | None = None,
) -> Campaign:
    """A campaign about to start, ready to be added to the document."""
    return Campaign(
        key=key,
        title=title,
        options=options.to_json(),
        objective=json.loads(objective.to_json()),
        constraints=(constraints or Constraints()).to_json(),
        folder=str(folder),
        status=RUNNING,
        started=_now(),
    )
