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
"""Running a macro: a tool's step through its own dialog, built but never shown, a table edit and
the filters directly.

A step ends when no job it started is running any more, those started by another job's result
included; work made ahead in the background does not count. Whatever ends a run early (a cancel,
a failed job, a step that does not fit) leaves the steps before it done, each its own undo step.
"""

from __future__ import annotations

from collections.abc import Callable, Iterable, Mapping
from dataclasses import dataclass
from pathlib import Path
from typing import TYPE_CHECKING

import shiboken6
from PySide6.QtCore import QObject, QTimer, Signal

from chemsuite.apps.table.macros import edits
from chemsuite.apps.table.macros.columns import follow
from chemsuite.apps.table.macros.files import FILE_KINDS, file_name, files_of, written_by
from chemsuite.apps.table.macros.model import Macro, MacroError, Step
from chemsuite.ui.shell.jobs import CANCELED, FAILED, Job
from chemsuite.ui.widgets.dialogs import ToolDialog, Unfit

from ..tool_api import Tool, ToolContext
from . import file_steps, filters

if TYPE_CHECKING:
    from ..main_window import MainWindow

DONE, STOPPED, ERROR = "done", "stopped", "error"


@dataclass(frozen=True)
class Outcome:
    """How a run ended: ``step`` is the one it ended at and ``problem`` why ("" when done).
    ``told`` is True when a failed job has already said so."""

    state: str
    step: int
    problem: str = ""
    told: bool = False


def knows(step: Step, find_tool: Callable[[str], Tool | None]) -> bool:
    """Whether this version of chemsuite can run *step*."""
    if step.tool_id:
        tool = find_tool(step.tool_id)
        return tool is not None and tool.dialog is not None
    return step.kind in (filters.FILTERS, *FILE_KINDS, *edits.KINDS)


class MacroRunner(QObject):
    """One run of *macro* on the document in *window*, from step *first*.

    *names* gives this table's columns for the ones the macro was recorded with, where they
    differ, and *replace* the files the user agreed to replace. A run is over once ``ended`` is
    emitted.
    """

    stepStarted = Signal(int)
    ended = Signal(object)  # the Outcome

    def __init__(
        self,
        window: MainWindow,
        macro: Macro,
        find_tool: Callable[[str], Tool | None],
        *,
        names: Mapping[str, str] | None = None,
        first: int = 0,
        lost: Iterable[str] = (),
        replace: Iterable[Path] = (),
    ) -> None:
        super().__init__(window)
        self.window = window
        self.macro = macro
        self.names = dict(names or {})
        self.outcome: Outcome | None = None
        self._find_tool = find_tool
        self._workspace = window.workspace
        self._at = first
        self._lost = set(lost)  # recorded columns that this run's steps did not write
        self._replace = set(replace)  # and what this run has written itself
        self._before: set[str] = set()
        self._made: dict[str, str] | None = None  # what an edit's columns are called here
        self._jobs: list[Job] = []
        self._dialog: ToolDialog | None = None
        self._unwatch: Callable[[], None] | None = None

    @property
    def running(self) -> bool:
        return self.outcome is None

    def onward(self) -> MacroRunner:
        """A new run from the step this one ended at, with the columns it has written."""
        assert self.outcome is not None
        first, lost = self.outcome.step, self._lost
        return MacroRunner(self.window, self.macro, self._find_tool, names=self.names,
                           first=first, lost=lost, replace=self._replace)  # fmt: skip

    def here(self) -> bool:
        """Whether the window still shows the document the run began on."""
        return shiboken6.isValid(self.window) and self.window._workspace is self._workspace

    def start(self) -> None:
        self._later(self._next)

    def cancel(self) -> None:
        """Stop, keeping what is finished; a running per-row step writes its finished rows."""
        if not self.running:
            return
        live = [job for job in self._jobs if job.running]
        for job in live:
            job.cancel()
        if not live:
            self._end(STOPPED)

    # -- steps ---------------------------------------------------------------------------------
    def _later(self, then: Callable[[], None]) -> None:
        """*then* from the event loop, so that the window keeps up and steps never nest."""
        QTimer.singleShot(0, self, then)

    def _next(self) -> None:
        if not self.running:
            return
        if not self.here():
            self._end(STOPPED, "The document was closed.")
            return
        steps = self.macro.steps
        while self._at < len(steps) and not steps[self._at].enabled:
            self._at += 1
        if self._at >= len(steps):
            self._end(DONE)
            return
        self._jobs = []
        self.stepStarted.emit(self._at)
        if not self.running:  # canceled by who was told
            return
        self._before = set(self._workspace.table.column_names)
        self._made = None
        self._unwatch = self.window.jobs.watch(self._started)
        problem = "The step could not be run; the Log has the details."
        try:
            self._run(steps[self._at])
            problem = ""
        except (Unfit, MacroError) as err:
            problem = str(err)
        finally:  # an unexpected error is reported by the window, and still ends the run
            if problem:
                self._end(ERROR, problem)
        self._later(self._check)

    def _run(self, step: Step) -> None:
        table = self._workspace.table
        for name in step.inputs:
            if name in self._lost:
                raise Unfit(f"No earlier step wrote the column “{name}”.")
            here = self.names.get(name, name)
            if here not in table:
                raise Unfit(f"There is no column named “{here}”.")
        self._check_files(step)
        if step.kind in FILE_KINDS:
            file_steps.run(self.window, step, self.names, self._refuse)
            return
        if step.kind == filters.FILTERS:
            filters.apply(self.window, step, self.names)
            return
        if not step.tool_id:
            self._made = edits.apply(table, step, self.names)
            return
        tool = self._find_tool(step.tool_id)
        if tool is None or tool.dialog is None:
            raise Unfit("This version of chemsuite has no such step.")
        unavailable = tool.unavailable(table)
        if unavailable:
            raise Unfit(f"{unavailable}.")
        self._dialog = tool.dialog(ToolContext(self.window))
        self._dialog.apply_capture(step.settings, self.names)
        self._dialog.replay()

    def _check_files(self, step: Step) -> None:
        """Files can come and go while a macro runs, or waits to be continued."""
        out = set(written_by(step))
        for text in files_of(step).values():
            path = Path(text)
            if not path.is_absolute():
                raise MacroError(f"No file was chosen for “{step.title}”.")
            if path not in out and not path.is_file():
                raise MacroError(f"{file_name(text)} was not found.")
            if path in out and path.exists() and path not in self._replace:
                raise MacroError(f"{file_name(text)} already exists, and was not there before.")

    def _refuse(self, problem: str) -> None:
        """The step does not fit, as its file shows."""
        self._end(ERROR, problem)

    def _started(self, job: Job) -> None:
        self._jobs.append(job)
        job.done.connect(self._check)

    def _check(self) -> None:
        """Go on once every job of the step has ended."""
        if not self.running or self._unwatch is None:
            return
        jobs = [job for job in self._jobs if not job.background]
        if any(job.running for job in jobs):
            return
        if not self.here():
            self._end(STOPPED, "The document was closed.")
            return
        failed = next((job for job in jobs if job.state == FAILED), None)
        if failed is not None:
            self._end(ERROR, f"{failed.name} failed.", told=True)
            return
        if any(job.state == CANCELED for job in jobs):
            self._end(STOPPED)
            return
        step = self.macro.steps[self._at]
        if step.kind == filters.FILTERS:
            filters.settle(self.window)
        if step.kind in FILE_KINDS:  # a file's columns keep their names, new here or not
            self._made = {n: n for n in step.outputs if n in self._workspace.table}
        self._replace.update(written_by(step))
        if self._made is not None:
            names, lost = self._made, set(step.outputs) - set(self._made)
        else:
            written = [n for n in self._workspace.table.column_names if n not in self._before]
            inputs = {name: self.names.get(name, name) for name in step.inputs}
            names, lost = follow(step.outputs, written, step.called, inputs)
        self.names.update(names)
        self._lost = (self._lost - set(names)) | lost
        self._finish_step()
        self._at += 1
        self._later(self._next)

    def _finish_step(self) -> None:
        if self._unwatch is not None:
            self._unwatch()
            self._unwatch = None
        dialog, self._dialog = self._dialog, None
        if dialog is not None and shiboken6.isValid(dialog):
            dialog.done(0)  # lets go of the table and the selection
            dialog.deleteLater()

    def _end(self, state: str, problem: str = "", *, told: bool = False) -> None:
        if not self.running:
            return
        self._finish_step()
        self.outcome = Outcome(state, self._at, problem, told)
        self.ended.emit(self.outcome)


__all__ = ["DONE", "ERROR", "STOPPED", "MacroRunner", "Outcome", "knows"]
