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
"""The fixtures the engine's tests share with the viewer's pharmacophore tests.

A hypothesis is worked out in a pocket, so even the shared engine's tests are measured against
real complexes, which only the viewer can read: the fixtures stay in one place
(``tests/apps/viewer/pharmacophore/conftest.py``) and are taken from there rather than copied.
"""

from __future__ import annotations

from tests.apps.viewer.pharmacophore.conftest import (  # noqa: F401
    DATA,
    egfr,
    embedded,
    kinase,
    load,
    lysozyme,
)
