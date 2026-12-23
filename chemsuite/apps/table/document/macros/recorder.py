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
"""Recording a macro: the tool dialogs the user runs, the columns they change and the filters and
sorting they set, in order, with what each step wrote.

A dialog's settings are taken as OK is pressed; the columns it wrote are known when its jobs end,
each edit being traced to the job whose result makes it (``JobHost.applying``). A step that is
undone, fails, or is cancelled before it writes anything is left out. An edit that cannot be
replayed is kept by name, so the user is told and not left to find out.

Filters and sorting are not edits: what counts is how they stand when the next step runs. So a
run of changes becomes one step, taken just before the next one or at the end.
"""

from __future__ import annotations

import weakref
from collections.abc import Callable, Iterator, Mapping
from contextlib import contextmanager
from dataclasses import dataclass, field, replace
from typing import TYPE_CHECKING, Any

import numpy as np
from PySide6.QtCore import QObject, QTimer, Signal

from chemsuite.apps.table.macros import edits
from chemsuite.apps.table.macros.model import TOOL, Step
from chemsuite.apps.table.model.table import Table
from chemsuite.apps.table.model.table import events as ev
from chemsuite.core.history import Command
from chemsuite.ui.shell.jobs import CANCELLED, FAILED, Job
from chemsuite.ui.widgets.dialogs import ToolDialog

from ..tools import Tool
from . import filters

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


@dataclass(frozen=True)
class Shown:
    """Which rows are shown and in what order: the steps that would set it."""

    filters: Step
    sort: Step
    #: a filter on that no other table can have, named ("" with none)
    unrepeatable: str


def _without_repeats(steps: list[Step]) -> list[Step]:
    """*steps* without the filters and sorts that are replaced before anything uses them."""
    kept: list[Step] = []
    replaced: set[str] = set()
    for step in reversed(steps):
        if step.kind not in (filters.FILTERS, edits.SORT):
            replaced.clear()
        elif step.kind in replaced:
            continue
        else:
            replaced.add(step.kind)
        kept.append(step)
    return kept[::-1]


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
        #: how the rows were shown as of the last step; None until a document just opened is ready
        self._shown: Shown | None = None
        # as the table was before the change being made
        self._shown_before: Shown | None = None
        self._rows_before: np.ndarray | None = None

    # -- what was recorded -----------------------------------------------------------------------
    def steps(self) -> list[Step]:
        steps = (entry.finished_step() for entry in self._all() if entry.counts)
        return _without_repeats([step for step in steps if step is not None])

    def not_recorded(self) -> list[str]:
        return [entry.title for entry in self._all() if entry.counts and entry.step is None]

    def _all(self) -> list[Entry]:
        """The entries, with the filters and sorting set since the last one."""
        if not self.active or self.stopping:
            return self._entries
        return [*self._entries, *self._newly_shown(self._look())]

    # -- start and stop --------------------------------------------------------------------------
    def start(self) -> None:
        self._entries = []
        self._shown = self._look()
        self.resume()

    def resume(self) -> None:
        """Go on recording, after what is there."""
        self.active, self.stopping = True, False
        self._listen()
        self.changed.emit()

    def stop(self) -> None:
        """Take no more steps; ``finished`` follows once the running ones have ended."""
        self._take_shown(self._look())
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
            self._shown = None
            self._listen()
            QTimer.singleShot(0, self, self._document_ready)

    def _document_ready(self) -> None:
        """The filters saved with the document are on: they are not the user's steps."""
        if self.active and self._shown is None:
            self._shown = self._look()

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

    # -- which rows are shown --------------------------------------------------------------------
    def _look(self) -> Shown:
        table = self.window.workspace.table
        return Shown(
            filters.read(self.window), edits.sort_step(table), filters.unrepeatable(self.window)
        )

    def _newly_shown(self, now: Shown) -> list[Entry]:
        """What was done to get from the last step's rows to *now*."""
        last = self._shown
        if last is None:
            return []
        found = []
        new = now.unrepeatable != last.unrepeatable
        if now.filters.settings != last.filters.settings or (new and not now.unrepeatable):
            found.append(Entry(now.filters.title, now.filters))
        if new and now.unrepeatable:
            found.append(Entry(now.unrepeatable))
        if now.sort.settings != last.sort.settings:
            found.append(Entry(now.sort.title, now.sort))
        return found

    def _take_shown(self, now: Shown) -> None:
        self._entries += self._newly_shown(now)
        if self._shown is not None:
            self._shown = now

    def _follow_shown(self, before: Shown, after: Shown) -> None:
        """A step or its undoing changed how the rows are shown (a search that sorts by its
        score, a renamed column): running it again does so too, so it is no step of its own."""
        last = self._shown
        if last is None:
            return
        same = last.filters.settings == before.filters.settings
        self._shown = Shown(
            after.filters if same else last.filters,
            after.sort if last.sort.settings == before.sort.settings else last.sort,
            after.unrepeatable if last.unrepeatable == before.unrepeatable else last.unrepeatable,
        )

    # -- what happens ----------------------------------------------------------------------------
    def watch(self, tool: Tool, dialog: ToolDialog) -> None:
        """Record *dialog*'s runs, if it is still open when recording starts."""
        kind = f"{TOOL}{tool.id}" if tool.dialog is not None else ""
        self.follow(dialog, kind, tool.title.rstrip("…"))

    def follow(
        self, dialog: ToolDialog, kind: str, title: str, more: Mapping[str, Any] | None = None
    ) -> None:
        """Record *dialog*'s runs as steps of *kind* ("" for one that is only named), with *more*
        settings than its own."""
        dialog.aboutToRun.connect(lambda: self._about_to_run(dialog, kind, title, more or {}))
        dialog.ran.connect(lambda: self._ran(dialog))

    def _about_to_run(
        self, dialog: ToolDialog, kind: str, title: str, more: Mapping[str, Any]
    ) -> None:
        if not self.active or self.stopping:
            return
        self._take_shown(self._look())
        entry = Entry(title)
        if kind and dialog.recorded:
            found = dialog.capture()
            entry.step = self.step(kind, title, {**more, **found.settings}, *found.columns)
        self._entries.append(entry)
        self._current = entry

    def step(self, kind: str, title: str, settings: Mapping[str, Any], *columns: str) -> Step:
        """A step that uses *columns* of the table shown."""
        table = self.window.workspace.table
        return Step(kind, title, settings, {name: table.kind(name) for name in columns})

    @contextmanager
    def doing(self, step: Step) -> Iterator[None]:
        """What is done inside is *step*, with the jobs it starts."""
        if not self.active or self.stopping:
            yield
            return
        self._take_shown(self._look())
        entry = Entry(step.title, step)
        self._entries.append(entry)
        before, self._current = self._current, entry
        try:
            yield
        finally:
            self._current = before
            self.changed.emit()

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
        table = self._table
        if table is None or self.window.workspace.table is not table:
            return
        if isinstance(event, ev.AboutToChange):
            self._shown_before = self._look()
            self._rows_before = table.visible_oids() if table.filters else None
            return
        before = self._shown_before
        history = table.history
        for entry in self._entries:
            first = entry.commands[0]() if entry.commands else None
            applied = history.applied(first) if first is not None else None
            if applied is not None:  # None: dropped from the history, so it stays as it was
                entry.undone = not applied
        fresh = [command for command in history.commands() if command not in self._seen]
        owner = self._owner()
        if fresh:
            self._seen.update(fresh)
            if owner is None and before is not None and not self.stopping:
                self._take_shown(before)
            self._edited(owner, fresh, event)
        edited = any(not isinstance(change, ev.ViewChanged) for change in event.changes)
        if before is not None and (edited or owner is not None):
            self._follow_shown(before, self._look())
        self.changed.emit()

    def _edited(self, owner: Entry | None, commands: list[Command], event: ev.Changed) -> None:
        if owner is None:
            if not self.stopping:
                self._entries += [self._by_hand(command) for command in commands]
            return
        owner.commands += [weakref.ref(command) for command in commands]
        owner.outputs += [c.name for c in event.changes if isinstance(c, ev.ColumnInserted)]

    def _by_hand(self, command: Command) -> Entry:
        """An edit made in the table itself; a job's of no recorded step is only named."""
        assert self._table is not None
        step = None
        if self.window.jobs.applying is None:
            step = edits.step_of(command, self._table, self._rows_before)
        if step is not None and step.kind == edits.DELETE_SHOWN:
            shown = self._shown_before
            if shown is None or shown.unrepeatable:
                step = None  # another table would show, and lose, other rows
        entry = Entry(command.label if step is None else step.title, step)
        entry.commands = [weakref.ref(command)]
        entry.outputs = [] if step is None else list(step.outputs)
        return entry


__all__ = ["Entry", "Recorder"]
