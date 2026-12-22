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

"""The molecular dynamics runs a document has made (Simulation ▸ Simulate…).

A run's frames are far too large for a document, so they stay in the cache folder and a record
here points to them by path (MD_PLAN, decision 2): :class:`MdRunRecord` keeps what the run was,
how it ended and where its files are, and says when they have gone (another machine's document,
or a cleared cache). Each record is a plain JSON form of the run (``simulate.pipeline.MdRun``),
read by the bridge, so the workspace never imports the engine.

They are saved under ``md_runs`` of the protein workspace's state, a list in the order they were
started. A record keeps naming its protein while the protein is gone, so undoing a protein's
removal brings its runs back; those of proteins that are gone are left out only when the
document is saved (:meth:`MdRuns.to_json`). A run still going when the document was saved reads
back as stopped: nothing is running it any more. Forgetting a run never deletes its files.
"""

from __future__ import annotations

import logging
from collections.abc import Callable, Collection, Iterator
from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any, Generic, Protocol, TypeVar

from .events import Event

log = logging.getLogger(__name__)

RUNNING, DONE, STOPPED, FAILED = "running", "done", "stopped", "failed"
STATUSES = (RUNNING, DONE, STOPPED, FAILED)
#: the file in a run's folder that holds its frames (``simulate.pipeline.TRAJECTORY``)
TRAJECTORY = "trajectory.dcd"


@dataclass(frozen=True)
class MdRunRecord:
    """One run kept with the document: its protein, what it was asked to do, how it ended."""

    key: str  # unique in the document, and the name of its folder
    protein: str
    folder: str  # where its files are, as text (a path on the machine that ran it)
    status: str = RUNNING
    #: what was run: ``{"protocol": MdSpec JSON, "solvation": SolvationSpec JSON}``
    spec: dict | None = None
    #: how it went (``MdRun.to_json()``, the trajectory's per-atom uids left in the folder's
    #: ``run.json``); None until it ends
    run: dict | None = None
    warnings: tuple[str, ...] = ()
    error: str = ""  # why it failed
    started: str = ""  # ISO 8601, local time
    ended: str = ""

    @property
    def trajectory(self) -> Path:
        return Path(self.folder) / TRAJECTORY

    @property
    def missing(self) -> bool:
        """Whether its frames are not on this machine (a failed run may never have had any)."""
        return not self.trajectory.is_file()

    @property
    def protocol(self) -> dict:
        found = (self.spec or {}).get("protocol")
        return found if isinstance(found, dict) else {}

    def ended_as(self, status: str, **changes: Any) -> MdRunRecord:
        return replace(self, status=status, **changes)

    def to_json(self) -> dict[str, Any]:
        out: dict[str, Any] = {
            "key": self.key,
            "protein": self.protein,
            "folder": self.folder,
            "status": self.status,
        }
        optional = {
            "spec": self.spec,
            "run": self.run,
            "warnings": list(self.warnings),
            "error": self.error,
            "started": self.started,
            "ended": self.ended,
        }
        out.update({name: value for name, value in optional.items() if value})
        return out

    @classmethod
    def from_json(cls, saved: Any) -> MdRunRecord:
        """The record *saved* holds; :exc:`ValueError` for anything that is not one. A run
        saved as running reads back as stopped."""
        if not isinstance(saved, dict):
            raise ValueError("an MD run must be an object")
        texts = {}
        for name in ("key", "protein", "folder"):
            value = saved.get(name)
            if not isinstance(value, str) or not value:
                raise ValueError(f"an MD run must have its {name}")
            texts[name] = value
        status = saved.get("status")
        status = status if status in STATUSES else STOPPED
        if status == RUNNING:
            status = STOPPED
        spec, run, warnings = saved.get("spec"), saved.get("run"), saved.get("warnings")
        return cls(
            **texts,
            status=status,
            spec=spec if isinstance(spec, dict) else None,
            run=run if isinstance(run, dict) else None,
            warnings=tuple(w for w in warnings if isinstance(w, str))
            if isinstance(warnings, list)
            else (),
            error=_text(saved.get("error")),
            started=_text(saved.get("started")),
            ended=_text(saved.get("ended")),
        )


def _text(value: Any) -> str:
    return value if isinstance(value, str) else ""


R = TypeVar("R", bound="Record")


class Record(Protocol):
    """What a store keeps: a record with a key and the protein it is of."""

    key: str
    protein: str

    def to_json(self) -> dict[str, Any]: ...


class Records(Generic[R]):
    """Records of a document's (runs, built systems), by key, in the order they were made.

    *read* makes a record from its JSON, raising :exc:`ValueError` for one that is not;
    *noun* names one in the log."""

    def __init__(self, read: Callable[[Any], R], noun: str) -> None:
        self._records: dict[str, R] = {}
        self._read = read
        self._noun = noun
        #: emitted with a record's key when it is added, changes or is forgotten
        self.changed = Event()

    def __iter__(self) -> Iterator[R]:
        return iter(tuple(self._records.values()))

    def __len__(self) -> int:
        return len(self._records)

    def __bool__(self) -> bool:
        return bool(self._records)

    def get(self, key: str) -> R | None:
        return self._records.get(key)

    def of(self, protein: str) -> tuple[R, ...]:
        """*protein*'s records, oldest first."""
        return tuple(r for r in self._records.values() if r.protein == protein)

    # -- changing -------------------------------------------------------------------------------
    def add(self, record: R) -> R:
        """Keep *record* (its key must be new here)."""
        if record.key in self._records:
            raise ValueError(f"an {self._noun} {record.key!r} is kept already")
        self._records[record.key] = record
        self.changed.emit(record.key)
        return record

    def put(self, record: R) -> bool:
        """Put *record* in place of the one with its key (a run that ended)."""
        if record.key not in self._records or self._records[record.key] == record:
            return False
        self._records[record.key] = record
        self.changed.emit(record.key)
        return True

    def forget(self, key: str) -> bool:
        """Forget a record; its files stay where they are."""
        if self._records.pop(key, None) is None:
            return False
        self.changed.emit(key)
        return True

    def clear(self) -> None:
        if self._records:
            self._records.clear()
            self.changed.emit("")

    # -- saving ---------------------------------------------------------------------------------
    def load(self, saved: Any) -> None:
        """The records *saved* lists, damaged entries left out."""
        if not isinstance(saved, list):
            return
        for entry in saved:
            try:
                record = self._read(entry)
            except ValueError as err:
                log.warning("left out a damaged %s: %s", self._noun, err)
                continue
            self._records.setdefault(record.key, record)

    def to_json(self, here: Collection[str]) -> list[dict]:
        """The records of the proteins *here*, as the document saves them."""
        return [r.to_json() for r in self._records.values() if r.protein in here]


class MdRuns(Records[MdRunRecord]):
    """A document's MD runs, in the order they were started."""

    def __init__(self) -> None:
        super().__init__(MdRunRecord.from_json, "MD run")
