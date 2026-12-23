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
"""Recording a macro: the tool dialogs the user runs, in order, with what each one wrote.

A dialog's settings are taken as OK is pressed; the columns it wrote are known when its jobs end,
each edit being traced to the job whose result makes it (``JobHost.applying``). A step that is
undone, fails, or is cancelled before it writes anything is left out. An edit that cannot be
replayed is kept by name, so the user is told and not left to find out.
"""

from __future__ import annotations

import weakref
from collections.abc import Callable
from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING

from PySide6.QtCore import QObject, QTimer, Signal

from chemsuite.apps.table.macros.model import TOOL, Step
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table import events as ev
from chemsuite.core.history import Command
from chemsuite.ui.shell.jobs import CANCELLED, FAILED, Job
from chemsuite.ui.widgets.dialogs import ToolDialog

from ..tools import Tool

if TYPE_CHECKING:
    from ..main_window import MainWindow


@dataclass(eq=False)
class Entry:
    """Something done while recording; ``step`` is None for what cannot be replayed."""

    title: str
    step: Step | None = None
    jobs: list[Job] = field(default_factory=list)
    #: its edits, held weakly: the undo history decides how long their data lives
    commands: list[weakref.ref[Command]] = field(default_factory=list)
    outputs: list[str] = field(default_factory=list)
    undone: bool = False

    @property
    def pending(self) -> bool:
        return any(job.running and not job.background for job in self.jobs)

    @property
    def counts(self) -> bool:
        if self.undone:
            return False
        ended = {job.state for job in self.jobs}
        return bool(self.commands) or not ended & {FAILED, CANCELLED}

    def finished_step(self) -> Step | None:
        return None if self.step is None else replace(self.step, outputs=tuple(self.outputs))


class Recorder(QObject):
    changed = Signal()
    #: stopped, and every step's results are in
    finished = Signal()

    def __init__(self, window: MainWindow) -> None:
        super().__init__(window)
        self.window = window
        self.active = False
        self.stopping = False
        self._entries: list[Entry] = []
        self._current: Entry | None = None
        self._table: Table | None = None
        self._seen: weakref.WeakSet[Command] = weakref.WeakSet()
        self._stop: list[Callable[[], None]] = []

    # -- what was recorded -----------------------------------------------------------------------
    def steps(self) -> list[Step]:
        steps = (entry.finished_step() for entry in self._entries if entry.counts)
        return [step for step in steps if step is not None]

    def not_recorded(self) -> list[str]:
        return [entry.title for entry in self._entries if entry.counts and entry.step is None]

    # -- start and stop --------------------------------------------------------------------------
    def start(self) -> None:
        self._entries = []
        self.resume()

    def resume(self) -> None:
        """Go on recording, after what is there."""
        self.active, self.stopping = True, False
        self._listen()
        self.changed.emit()

    def stop(self) -> None:
        """Take no more steps; ``finished`` follows once the running ones have ended."""
        self.stopping = True
        self.changed.emit()
        self._settle()

    def discard(self) -> None:
        self._entries = []
        self.active = self.stopping = False
        self._deafen()
        self.changed.emit()

    def attach(self, table: Table) -> None:
        """The window shows *table* now (a file opened in it): go on recording there."""
        self._table = table
        if self.active:
            self._listen()

    def _listen(self) -> None:
        self._deafen()
        assert self._table is not None
        self._seen = weakref.WeakSet(self._table.history.commands())
        self._stop = [
            self._table.subscribe(self._on_table),
            self.window.jobs.watch(self._on_job),
        ]

    def _deafen(self) -> None:
        while self._stop:
            self._stop.pop()()

    # -- what happens ----------------------------------------------------------------------------
    def watch(self, tool: Tool, dialog: ToolDialog) -> None:
        """Record *dialog*'s runs, if it is still open when recording starts."""
        dialog.aboutToRun.connect(lambda: self._about_to_run(tool, dialog))
        dialog.ran.connect(lambda: self._ran(dialog))

    def _about_to_run(self, tool: Tool, dialog: ToolDialog) -> None:
        if not self.active or self.stopping:
            return
        entry = Entry(tool.title.rstrip("…"))
        if tool.dialog is not None and dialog.recorded:
            found = dialog.capture()
            table = self.window.workspace.table
            inputs = {name: table.kind(name) for name in found.columns}
            entry.step = Step(f"{TOOL}{tool.id}", entry.title, found.settings, inputs)
        self._entries.append(entry)
        self._current = entry

    def _ran(self, dialog: ToolDialog) -> None:
        entry, self._current = self._current, None
        if entry is None:
            return
        if not entry.jobs and not entry.commands and dialog.status.text():
            self._entries.remove(entry)  # it said why it could not run
        self.changed.emit()

    def _owner(self) -> Entry | None:
        """Whose work is going on just now: the dialog being run, or a job's."""
        if self._current is not None:
            return self._current
        applying = self.window.jobs.applying
        if applying is None:
            return None
        return next((e for e in self._entries if any(j is applying for j in e.jobs)), None)

    def _on_job(self, job: Job) -> None:
        owner = self._owner()
        if owner is not None:
            owner.jobs.append(job)
            job.done.connect(self._job_ended)

    def _job_ended(self) -> None:
        self.changed.emit()
        if self.stopping:  # later: a job's result may have started another
            QTimer.singleShot(0, self, self._settle)

    def _settle(self) -> None:
        if self.active and self.stopping and not any(entry.pending for entry in self._entries):
            self.active = self.stopping = False
            self._deafen()
            self.finished.emit()

    def _on_table(self, event: ev.TableEvent) -> None:
        if not isinstance(event, ev.Changed) or self._table is None:
            return
        history = self._table.history
        for entry in self._entries:
            first = entry.commands[0]() if entry.commands else None
            applied = history.applied(first) if first is not None else None
            if applied is not None:  # None: dropped from the history, so it stays as it was
                entry.undone = not applied
        fresh = [command for command in history.commands() if command not in self._seen]
        if fresh:
            self._seen.update(fresh)
            self._edited(fresh, event)
        self.changed.emit()

    def _edited(self, commands: list[Command], event: ev.Changed) -> None:
        owner = self._owner()
        if owner is None:
            if self.stopping:
                return
            owner = Entry(commands[-1].label)
            self._entries.append(owner)
        owner.commands += [weakref.ref(command) for command in commands]
        owner.outputs += [c.name for c in event.changes if isinstance(c, ev.ColumnInserted)]


__all__ = ["Entry", "Recorder"]
