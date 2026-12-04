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

"""Permeability for many structures: chunked, cancellable, in the job's own thread.

The loop itself is :func:`chemsuite.qsar.shipped.predict`, which every package that ships a
``.csqm`` endpoint model uses; this module is the permeability-shaped door onto it. The names
re-exported below are the ones callers and tests already use.

:data:`CHUNK_ROWS` and :func:`shipped_model` are read at call time, not captured, so a test can
replace either on this module and :func:`predict_permeability` will use it.
"""

from __future__ import annotations

from collections.abc import Sequence
from concurrent.futures import Executor

from chemsuite.core.jobs import CancelToken
from chemsuite.qsar.shipped import (
    CHUNK_ROWS,
    Cell,
    EndpointResults,
    Progress,
    Results,
    is_blank,
)
from chemsuite.qsar.shipped import predict as predict_endpoints
from chemsuite.qsar.shipped import predict_chunk as predict_endpoint_chunk

from . import ENDPOINTS, Endpoint
from .models import model as shipped_model

__all__ = [
    "CHUNK_ROWS",
    "Cell",
    "EndpointResults",
    "Progress",
    "Results",
    "is_blank",
    "predict_chunk",
    "predict_permeability",
    "shipped_model",
]


def predict_chunk(
    cells: Sequence[Cell],
    endpoints: Sequence[Endpoint],
    *,
    executor: Executor | None = None,
) -> Results:
    """One chunk of cells, for each endpoint."""
    return predict_endpoint_chunk(cells, endpoints, model_for=shipped_model, executor=executor)


def predict_permeability(
    cells: Sequence[Cell],
    endpoints: Sequence[Endpoint] = ENDPOINTS,
    *,
    executor: Executor | None = None,
    progress: Progress | None = None,
    cancel: CancelToken | None = None,
) -> Results:
    """Every chosen endpoint's prediction for each cell, in order.

    If *cancel* is set, raises :class:`~chemsuite.core.jobs.Cancelled` whose ``partial`` holds
    the results for the rows finished so far (the first rows, in order), or None if none were.
    """
    return predict_endpoints(
        cells,
        endpoints,
        model_for=shipped_model,
        executor=executor,
        progress=progress,
        cancel=cancel,
        chunk_rows=CHUNK_ROWS,
    )
