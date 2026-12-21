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

"""The solvated systems a document has built (Simulation ▸ Build System…), ready to simulate.

A built system is a prepared complex minimized and put in a box of water with ions, its files in
the cache folder like a run's (``simulate.pipeline.build_system``: ``system.json``,
``start.npy``, ``build.json``). A record here points to them by path and keeps what was asked
for, as plain JSON the bridge reads, so the workspace never imports the engine.

They are saved under ``md_systems`` of the protein workspace's state, in the order they were
built, and behave as the runs do (:mod:`.md_runs`): a record keeps naming its protein while the
protein is gone, those of proteins that are gone are left out when the document is saved, and
one still building when the document was saved reads back as failed. *source* fingerprints the
structure it was built from, so a system built before the protein was prepared again can be
told apart.
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from pathlib import Path
from typing import Any

from .md_runs import Records

BUILDING, READY, FAILED = "building", "ready", "failed"
STATUSES = (BUILDING, READY, FAILED)
#: the file in a system's folder that says how it was built (``simulate.pipeline.BUILD``)
BUILD = "build.json"


@dataclass(frozen=True)
class MdSystemRecord:
    """One built system kept with the document."""

    key: str  # unique in the document, and the name of its folder
    protein: str
    folder: str  # where its files are, as text (a path on the machine that built it)
    status: str = BUILDING
    #: what was asked for: ``{"forcefield": …, "solvation": …, "minimize": bool}``
    spec: dict | None = None
    #: what was built (``BuiltSystem.to_json()``); None until it is ready
    built: dict | None = None
    source: str = ""  # the structure's fingerprint when it was built
    error: str = ""  # why it failed
    made: str = ""  # ISO 8601, local time

    @property
    def missing(self) -> bool:
        """Whether its files are not on this machine."""
        return not (Path(self.folder) / BUILD).is_file()

    @property
    def ready(self) -> bool:
        return self.status == READY and not self.missing

    def ended_as(self, status: str, **changes: Any) -> MdSystemRecord:
        return replace(self, status=status, **changes)

    def to_json(self) -> dict[str, Any]:
        out: dict[str, Any] = {"key": self.key, "protein": self.protein,
                               "folder": self.folder, "status": self.status}  # fmt: skip
        optional = {"spec": self.spec, "built": self.built, "source": self.source,
                    "error": self.error, "made": self.made}  # fmt: skip
        out.update({name: value for name, value in optional.items() if value})
        return out

    @classmethod
    def from_json(cls, saved: Any) -> MdSystemRecord:
        """The record *saved* holds; :exc:`ValueError` for anything that is not one. A system
        saved while it was building reads back as failed: nothing is building it any more."""
        if not isinstance(saved, dict):
            raise ValueError("a built system must be an object")
        texts = {}
        for name in ("key", "protein", "folder"):
            value = saved.get(name)
            if not isinstance(value, str) or not value:
                raise ValueError(f"a built system must have its {name}")
            texts[name] = value
        status = saved.get("status")
        status = FAILED if status not in STATUSES or status == BUILDING else status
        spec, built = saved.get("spec"), saved.get("built")
        return cls(
            **texts,
            status=status,
            spec=spec if isinstance(spec, dict) else None,
            built=built if isinstance(built, dict) else None,
            source=_text(saved.get("source")),
            error=_text(saved.get("error")),
            made=_text(saved.get("made")),
        )


def _text(value: Any) -> str:
    return value if isinstance(value, str) else ""


class MdSystems(Records[MdSystemRecord]):
    """A document's built systems, in the order they were built."""

    def __init__(self) -> None:
        super().__init__(MdSystemRecord.from_json, "built system")
