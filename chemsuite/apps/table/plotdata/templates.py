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
"""Plot templates: a plot's settings kept under a name for other tables, one ``.json`` file each in
a folder of the user's.

A template names its columns. On a table without one of them the plot keeps its own column, and with
it what describes that column's values: the axis's title, range and reference lines
(:func:`for_columns_found`)."""

from __future__ import annotations

import json
import logging
import uuid
from collections.abc import Collection, Mapping
from dataclasses import dataclass
from pathlib import Path

from chemsuite.chem.io.formats import atomic_write

log = logging.getLogger(__name__)
SUFFIX = ".json"
MAX_BYTES = 1_000_000
#: settings holding one column's name, and those holding several
ONE_COLUMN = (
    "x",
    "y",
    "z",
    "color",
    "size",
    "structure",
    "edge_groups",
    "gtm_value",
    "row_labels",
    "shape",
    "label_column",
    "error_column",
    "replicates",
    "split",
)
MANY_COLUMNS = ("columns", "more_y", "right_y")
#: the axis each column setting is drawn along
AXIS_OF = {"x": "x", "y": "y", "z": "z", "right_y": "right"}
#: the settings that describe a column's values, besides ``axes`` and ``references``
DESCRIBES = {
    "x": ("x_label", "log_x"),
    "y": ("y_label", "log_y"),
    "z": ("z_label",),
    "right_y": ("right_label",),
    "color": ("color_range",),
    "size": ("size_range",),
}


@dataclass(frozen=True)
class Template:
    name: str
    settings: Mapping[str, object]

    @classmethod
    def from_json(cls, text: str) -> Template:
        """Raises :class:`ValueError` for anything that is not a template."""
        try:
            found = json.loads(text)
        except RecursionError:
            raise ValueError("nested too deeply") from None
        if not isinstance(found, dict):
            raise ValueError("not a plot template")
        name, settings = found.get("name"), found.get("settings")
        if not isinstance(name, str) or not name.strip() or not isinstance(settings, dict):
            raise ValueError("not a plot template")
        return cls(name.strip(), settings)

    def to_json(self) -> str:
        return json.dumps({"name": self.name, "settings": dict(self.settings)}, indent=1)


class TemplateFolder:
    def __init__(self, folder: Path) -> None:
        self.folder = folder

    def templates(self) -> dict[str, Template]:
        """``{id: template}`` by name. A file that cannot be read is left out and left alone."""
        found: dict[str, Template] = {}
        for path in sorted(self.folder.glob(f"*{SUFFIX}")):
            try:
                if path.stat().st_size > MAX_BYTES:
                    raise ValueError("too large")
                found[path.stem] = Template.from_json(path.read_text(encoding="utf-8"))
            except (OSError, ValueError) as err:
                log.warning("skipped the plot template %s: %s", path.name, err)
        return dict(sorted(found.items(), key=lambda item: item[1].name.casefold()))

    def named(self, name: str) -> str | None:
        """The id of the template called *name*, in any case."""
        wanted = name.casefold()
        return next((k for k, t in self.templates().items() if t.name.casefold() == wanted), None)

    def save(self, template: Template, template_id: str | None = None) -> str:
        """Write *template* (over *template_id*'s, if given); returns its id."""
        template_id = template_id or uuid.uuid4().hex[:12]
        self.folder.mkdir(parents=True, exist_ok=True)
        with atomic_write(self._path(template_id), encoding="utf-8", newline="\n") as file:
            file.write(template.to_json())
        return template_id

    def delete(self, template_id: str) -> None:
        self._path(template_id).unlink(missing_ok=True)

    def _path(self, template_id: str) -> Path:
        return self.folder / f"{template_id}{SUFFIX}"


def for_columns_found(
    settings: Mapping[str, object], current: Mapping[str, object], missing: Collection[str]
) -> dict[str, object]:
    """*settings* without what describes the columns of the *missing* settings: there the plot
    keeps what it has, in *current*."""
    left_out = {name for key in missing for name in DESCRIBES.get(key, ())}
    found = {key: value for key, value in settings.items() if key not in left_out}
    axes = {AXIS_OF[key] for key in missing if key in AXIS_OF}
    looks = found.get("axes")
    if isinstance(looks, Mapping):  # an axis that is not in it keeps its look
        found["axes"] = {axis: look for axis, look in looks.items() if axis not in axes}
    if axes and "references" in found:
        kept = [r for r in _references(current) if r.get("axis") in axes]
        found["references"] = kept + [r for r in _references(settings) if r.get("axis") not in axes]
    return found


def _references(settings: Mapping[str, object]) -> list[dict]:
    listed = settings.get("references")
    return [r for r in listed if isinstance(r, dict)] if isinstance(listed, list) else []
