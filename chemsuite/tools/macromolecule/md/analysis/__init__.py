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

"""Trajectory Analysis in the app (``docs/MD_ANALYSIS_PLAN.md``): the bridge between the
document's measures, the run's frames and the table.

- :mod:`.pane`: the pane, its presets and the viewer's measurements as measures;
- :mod:`.measure_dialog`: adding or editing one measure;
- :mod:`.run`: reading a run's frames and measuring them in the background;
- :mod:`.outputs`: the results as tables, plots, colors and cluster rows.
"""
