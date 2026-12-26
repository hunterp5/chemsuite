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

:data:`TITLES` holds one function per kind, which returns None while the kind has nothing to
name yet; the kind's own name is then used. A kind without an entry is always called by name.
"""

from __future__ import annotations

from collections.abc import Callable

from chemsuite.apps.table.chemspace.medchem_space import GUIDES
from chemsuite.apps.table.plotdata.distribution import VIEWS
from chemsuite.apps.table.plotdata.ranking import CURVES
from chemsuite.apps.table.plotdata.stats import AGGREGATES
from chemsuite.apps.table.sar.constellation import SUMMARIES

from .graph import NETWORK, TMAP
from .gtm import GTM
from .kind_rows import CONSTELLATION, KINDS
from .spec import DISTRIBUTION, PIE, RANKING, WATERFALL, PlotSpec


def _both(spec: PlotSpec, how: str) -> str | None:
    return how.format(x=spec.x, ys=", ".join(spec.ys)) if spec.x and spec.y else None


def _bar(spec: PlotSpec) -> str | None:
    if not spec.x:
        return None
    if spec.y:
        return f"{AGGREGATES[spec.aggregate]} {spec.y} by {spec.x}"
    return f"Rows by {spec.x}"


def _box(spec: PlotSpec) -> str | None:
    if not spec.y:
        return None
    return f"{spec.y} by {spec.x}" if spec.x else f"Box Plot: {spec.y}"


def _in_3d(spec: PlotSpec) -> str | None:
    if not (spec.x and spec.y and spec.z):
        return None
    if spec.kind == "landscape":
        return f"Landscape: {spec.z} over {spec.x}, {spec.y}"
    return f"3D: {spec.x}, {spec.y}, {spec.z}"


def _graph(spec: PlotSpec) -> str | None:
    if not spec.structure:
        return None
    what = "TMAP" if spec.kind == TMAP else "Network"
    return f"{what}: {spec.color}" if spec.color else f"{what}: {spec.structure}"


def _constellation(spec: PlotSpec) -> str | None:
    if not spec.structure:
        return None
    if spec.color:
        return f"Constellation: {SUMMARIES[spec.summary]} {spec.color}"
    return f"Constellation: {spec.structure}"


#: how each kind names itself from the columns it draws
TITLES: dict[str, Callable[[PlotSpec], str | None]] = {
    "scatter": lambda spec: _both(spec, "{ys} vs {x}"),
    "line": lambda spec: _both(spec, "{ys} by {x}"),
    "density": lambda spec: _both(spec, "Density: {ys} vs {x}"),
    "histogram": lambda spec: f"Histogram: {spec.x}" if spec.x else None,
    "bar": _bar,
    "box": _box,
    WATERFALL: lambda spec: f"Waterfall: {spec.y}" if spec.y else None,
    PIE: lambda spec: (
        (f"{spec.y} by {spec.x}" if spec.y else f"Rows by {spec.x}") if spec.x else None
    ),
    RANKING: lambda spec: (
        f"{CURVES[spec.ranking]}: {', '.join(spec.columns)}" if spec.columns else None
    ),
    DISTRIBUTION: lambda spec: f"{VIEWS[spec.view]}: {spec.y}" if spec.y else None,
    "scatter3d": _in_3d,
    "landscape": _in_3d,
    TMAP: _graph,
    NETWORK: _graph,
    GTM: lambda spec: f"GTM: {spec.gtm_value}" if spec.gtm_value else "GTM: Density",
    CONSTELLATION: _constellation,
}


def automatic_title(spec: PlotSpec) -> str:
    """The title from the plotted columns; the kind's own name when it draws nothing yet."""
    if spec.kind in GUIDES:
        return GUIDES[spec.kind].title
    named = TITLES.get(spec.kind)
    return (named and named(spec)) or KINDS[spec.kind]
