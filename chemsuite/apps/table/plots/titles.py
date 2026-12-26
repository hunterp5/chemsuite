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
"""The automatic title of a plot: what its pane is called before the user renames it.

It names the columns drawn ("pIC50 vs MW", "Histogram: MW"), so it follows the settings; a plot
the user has named keeps that name (:attr:`~.panel.PlotPanel.custom_title`).
"""

from __future__ import annotations

from chemsuite.apps.table.chemspace.medchem_space import GUIDES
from chemsuite.apps.table.plotdata.stats import AGGREGATES
from chemsuite.apps.table.sar.constellation import SUMMARIES

from .graph import GRAPH_KINDS, TMAP
from .gtm import GTM
from .kind_rows import CONSTELLATION, KINDS
from .spec import PlotSpec


def automatic_title(spec: PlotSpec) -> str:
    """The title from the plotted columns; the kind's own name when it draws nothing yet."""
    if spec.kind in GUIDES:
        return GUIDES[spec.kind].title
    if spec.kind == "scatter" and spec.x and spec.y:
        return f"{', '.join(spec.ys)} vs {spec.x}"
    if spec.kind == "scatter3d" and spec.x and spec.y and spec.z:
        return f"3D: {spec.x}, {spec.y}, {spec.z}"
    if spec.kind == "landscape" and spec.x and spec.y and spec.z:
        return f"Landscape: {spec.z} over {spec.x}, {spec.y}"
    if spec.kind == "box" and spec.y:
        return f"{spec.y} by {spec.x}" if spec.x else f"Box Plot: {spec.y}"
    if spec.kind == "histogram" and spec.x:
        return f"Histogram: {spec.x}"
    if spec.kind == "line" and spec.x and spec.y:
        return f"{', '.join(spec.ys)} by {spec.x}"
    if spec.kind == "density" and spec.x and spec.y:
        return f"Density: {spec.y} vs {spec.x}"
    if spec.kind == "bar" and spec.x:
        if spec.y:
            return f"{AGGREGATES[spec.aggregate]} {spec.y} by {spec.x}"
        return f"Rows by {spec.x}"
    if spec.kind in GRAPH_KINDS and spec.structure:
        what = "TMAP" if spec.kind == TMAP else "Network"
        return f"{what}: {spec.color}" if spec.color else f"{what}: {spec.structure}"
    if spec.kind == GTM:
        return f"GTM: {spec.gtm_value}" if spec.gtm_value else "GTM: Density"
    if spec.kind == CONSTELLATION and spec.structure:
        if spec.color:
            return f"Constellation: {SUMMARIES[spec.summary]} {spec.color}"
        return f"Constellation: {spec.structure}"
    return KINDS[spec.kind]
