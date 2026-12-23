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
"""Tool dialogs built from one kit, so every tool's dialog is laid out the same way.

See :mod:`chemsuite.ui.widgets.dialogs.kit` for the layout rules.
"""

from ...shell import ask
from ...shell.look import success_color, warning_color
from .capture import Captured, Field, Unfit, column_field, columns_field
from .kit import (
    FIELD_WIDTH,
    FORM_WIDTH,
    LABEL_WIDTH,
    NEW_COLUMN,
    SOURCE,
    OutputChoice,
    RowsChoice,
    Section,
    Segmented,
    ToolDialog,
    follow_rows,
    inline,
    selected_only,
)
from .memory import FitChoice, Memory

__all__ = [
    "Captured",
    "Field",
    "Unfit",
    "column_field",
    "columns_field",
    "FIELD_WIDTH",
    "FORM_WIDTH",
    "LABEL_WIDTH",
    "FitChoice",
    "Memory",
    "NEW_COLUMN",
    "OutputChoice",
    "RowsChoice",
    "SOURCE",
    "ask",
    "Section",
    "Segmented",
    "ToolDialog",
    "follow_rows",
    "inline",
    "selected_only",
    "success_color",
    "warning_color",
]
