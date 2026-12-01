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

"""Settings for the whole suite."""

import os

# One OpenMP/BLAS thread per test worker, set before numpy or scikit-learn loads: the workers
# already fill the cores, and a pool per worker on top made the QSAR tests 40% slower. numba is
# left alone (its thread count is under test).
for _name in (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMEXPR_NUM_THREADS",
):
    os.environ.setdefault(_name, "1")

from hypothesis import HealthCheck, settings  # noqa: E402

# Parallel workers and a busy machine slow input generation and examples: neither is a failure
settings.register_profile("chemsuite", suppress_health_check=[HealthCheck.too_slow], deadline=None)
settings.load_profile("chemsuite")
