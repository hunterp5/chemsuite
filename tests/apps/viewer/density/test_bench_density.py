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
"""Gate 5 of ``docs/density/v0-review.md``: a whole re-contour of a 10 Å box (sub-box, surface
nets, to_world, normals, carve) under 100 ms on every real map. The maps are fetched into
``samples/density/maps`` by ``scripts/review/density_bench.py fetch`` and never committed, so
this skips without them. Run with ``pytest -m bench``."""

from __future__ import annotations

import time
from pathlib import Path

import numpy as np
import pytest

from chemsuite.apps.viewer.density import read
from chemsuite.apps.viewer.look import contour

MAPS = Path(__file__).resolve().parents[4] / "samples" / "density" / "maps"
NAMES = ["1o08.ccp4", "1o08_diff.ccp4", "3eiy.ccp4", "6lu7.ccp4", "emd_3488.map.gz"]
LIMIT = 0.100  # s
RUNS = 7

pytestmark = pytest.mark.bench


@pytest.mark.parametrize("name", NAMES)
def test_recontour_a_10_angstrom_box(name):
    path = MAPS / name
    if not path.exists():
        pytest.skip(f"{path} is not fetched (scripts/review/density_bench.py fetch)")
    found = read.read(path, xray=not name.startswith("emd"))
    # around the highest node, so the box holds density
    center = found.world(np.unravel_index(int(np.argmax(found.values)), found.shape))
    best, made = float("inf"), None
    for _ in range(RUNS):
        began = time.perf_counter()
        made = contour.contour(found, found.level(1.5), center, 10.0)
        best = min(best, time.perf_counter() - began)
    print(f"{name}: best of {RUNS} {best * 1000:.1f} ms, {len(made):,} vertices")
    assert len(made) and best < LIMIT
