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
"""A macro: a named list of steps, as plain JSON.

A :class:`Step` holds what a tool's dialog was run with, never code: reading a macro runs
nothing. ``inputs`` are the columns its settings name and ``outputs`` the columns it wrote when it
was recorded; both are what lets it run on a table whose columns are named otherwise
(:mod:`.columns`).
"""

from __future__ import annotations

import json
from collections.abc import Mapping
from dataclasses import dataclass, field, replace
from typing import Any

FORMAT = "chemsuite-macro"
VERSION = 1
#: the largest macro read: settings are short, so a larger file is not one
MAX_BYTES = 5 * 1024 * 1024
#: what a tool's step kind starts with, before the tool's id
TOOL = "tool."
#: an input's kind when a column of any kind will do (deleting it, sorting by it)
ANY = "any"


class MacroError(ValueError):
    """What is wrong with a macro, in words for the user."""


@dataclass(frozen=True)
class Step:
    """One thing a macro does. ``inputs`` gives each column's kind, so a missing one is only
    offered columns it can be. ``outputs`` are the columns as they were recorded, which is what
    later steps know them by; ``called`` has the new names of those renamed in the step's
    settings since."""

    kind: str
    title: str
    settings: Mapping[str, Any]
    inputs: Mapping[str, str]
    outputs: tuple[str, ...] = ()
    enabled: bool = True
    called: Mapping[str, str] = field(default_factory=dict)

    @property
    def tool_id(self) -> str:
        """The tool that runs it ("" for a step that is not a tool's)."""
        return self.kind.removeprefix(TOOL) if self.kind.startswith(TOOL) else ""

    def to_dict(self) -> dict[str, Any]:
        return {
            "kind": self.kind,
            "title": self.title,
            "settings": dict(self.settings),
            "inputs": dict(self.inputs),
            "outputs": list(self.outputs),
            "enabled": self.enabled,
            "called": dict(self.called),
        }

    @classmethod
    def from_dict(cls, raw: Any) -> Step:
        if not isinstance(raw, dict):
            raise MacroError("A step is not readable.")
        kind, title = raw.get("kind"), raw.get("title")
        settings, inputs = raw.get("settings"), raw.get("inputs", {})
        outputs, enabled = raw.get("outputs", []), raw.get("enabled", True)
        if not (isinstance(kind, str) and kind and isinstance(title, str)):
            raise MacroError("A step has no name.")
        if not isinstance(settings, dict):
            raise MacroError(f"“{title}” has no settings.")
        if not (isinstance(inputs, dict) and all(_text(k) and _text(v) for k, v in inputs.items())):
            raise MacroError(f"“{title}” does not say which columns it uses.")
        if not (isinstance(outputs, list) and all(_text(o) for o in outputs)):
            raise MacroError(f"“{title}” does not say which columns it writes.")
        if not isinstance(enabled, bool):
            raise MacroError(f"“{title}” is neither on nor off.")
        called = raw.get("called", {})
        if not (isinstance(called, dict) and all(_text(k) and _text(v) for k, v in called.items())):
            raise MacroError(f"“{title}” does not say what its columns are called.")
        return cls(kind, title, settings, inputs, tuple(outputs), enabled, called)


@dataclass(frozen=True)
class Macro:
    name: str
    steps: tuple[Step, ...]

    def renamed(self, name: str) -> Macro:
        return replace(self, name=name)

    def to_json(self) -> str:
        return json.dumps(
            {
                "format": FORMAT,
                "version": VERSION,
                "name": self.name,
                "steps": [step.to_dict() for step in self.steps],
            },
            indent=2,
            ensure_ascii=False,
            allow_nan=False,
        )

    @classmethod
    def from_json(cls, text: str) -> Macro:
        """The macro in *text*; raises :class:`MacroError` for anything else."""
        if len(text) > MAX_BYTES:
            raise MacroError("The file is too large to be a macro.")
        try:
            raw = json.loads(text)
        except (ValueError, RecursionError):
            raise MacroError("The file is not a macro.") from None
        if not isinstance(raw, dict) or raw.get("format") != FORMAT:
            raise MacroError("The file is not a macro.")
        version = raw.get("version")
        if not isinstance(version, int) or version < 1:
            raise MacroError("The macro does not say which version it is.")
        if version > VERSION:
            raise MacroError("The macro was made with a newer version of chemsuite.")
        name, steps = raw.get("name"), raw.get("steps")
        if not isinstance(name, str) or not name.strip():
            raise MacroError("The macro has no name.")
        if not isinstance(steps, list):
            raise MacroError("The macro has no steps.")
        return cls(name.strip(), tuple(Step.from_dict(step) for step in steps))


def _text(value: object) -> bool:
    return isinstance(value, str) and bool(value)
