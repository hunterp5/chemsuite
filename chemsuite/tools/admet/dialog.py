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

"""The ADMET dialog: :class:`EndpointDialog` with hERG and clearance."""

from __future__ import annotations

from collections.abc import Sequence
from concurrent.futures import Executor

from chemsuite.admet import COMMON, ENDPOINTS
from chemsuite.admet import models as shipped
from chemsuite.admet.predict import predict_admet
from chemsuite.core.jobs import CancelToken
from chemsuite.qsar.model import Model
from chemsuite.qsar.shipped import Cell, Endpoint, Progress, Results
from chemsuite.tools.qsar.endpoint_dialog import EndpointDialog


class AdmetDialog(EndpointDialog):
    label = "ADMET"
    guide = "admet"
    available = ENDPOINTS
    common = COMMON
    noun = "ADMET"
    running = "Predicting ADMET endpoints…"

    def installed(self, endpoint: Endpoint) -> bool:
        return shipped.installed(endpoint)

    def model(self, endpoint: Endpoint) -> Model:
        return shipped.model(endpoint)

    def predict(
        self,
        cells: Sequence[Cell],
        endpoints: Sequence[Endpoint],
        *,
        executor: Executor | None,
        progress: Progress | None,
        cancel: CancelToken | None,
    ) -> Results:
        return predict_admet(cells, endpoints, executor=executor, progress=progress, cancel=cancel)
