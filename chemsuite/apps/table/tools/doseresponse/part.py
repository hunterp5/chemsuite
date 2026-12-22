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
"""How a result document's curves were fitted, kept with the document (a document part)."""

from __future__ import annotations

from typing import Any

from chemsuite.apps.table.doseresponse.batch import Settings
from chemsuite.apps.table.doseresponse.report import Naming, settings_from_json


class FitSettings:
    """The settings Fit Curves seeded the document with (report.settings_json). Nothing
    edits them, so the part saves back exactly what it was given."""

    def __init__(self, saved: Any = None) -> None:
        self._saved = saved if isinstance(saved, dict) else {}
        self.settings, self.naming = settings_from_json(self._saved or None)

    @property
    def present(self) -> bool:
        """Whether the document holds settings (a result of Fit Curves)."""
        return bool(self._saved)

    @property
    def revision(self) -> int:
        return 0

    def capture(self) -> dict[str, Any]:
        return dict(self._saved)

    def close(self) -> None:
        """Nothing is held but the settings."""

    def for_unit(self, unit: str) -> tuple[Settings, Naming]:
        """The settings, named for the points column's *unit* (which wins over the saved
        one if the column was renamed)."""
        return self.settings, Naming(self.naming.potency, unit)
