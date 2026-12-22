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
"""Writing structures back into their own column, or into a new one (the kit's
``OutputChoice``)."""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from chemsuite.apps.table.model.table.columns import StructureColumn


def structure_results(
    oids: np.ndarray, blobs: Sequence[bytes], displays: Sequence[str], in_place: bool
) -> tuple[np.ndarray, StructureColumn]:
    """``(oids, column)`` for ``apply_results``: a blob per row (``b""`` where the row could
    not be done) and the text each shows. In place, a row that was not done is left out, so it
    keeps its own structure rather than being blanked; in a new column it is blank."""
    blobs, displays = list(blobs), list(displays)
    if in_place:
        keep = [i for i, blob in enumerate(blobs) if blob]
        oids = np.asarray(oids)[keep]
        blobs = [blobs[i] for i in keep]
        displays = [displays[i] for i in keep]
    return oids, StructureColumn.from_parsed(blobs, displays)
