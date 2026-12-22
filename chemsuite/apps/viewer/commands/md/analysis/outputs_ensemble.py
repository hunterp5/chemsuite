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

"""What a PCA and a cross-correlation open (MD_ANALYSIS_PLAN, T4a).

* On the frames table: each PCA's first two scores against each other, colored by time, and the
  density of the same (the free-energy landscape chemists read off PC1 and PC2).
* A **PCA** table: each component's eigenvalue, its share of the variance and the running total,
  with a bar plot of the shares.
* A **modes** table: each residue's share of each component, with a bar plot of the first's;
  Color Protein grades the residues by it.
* A **cross-correlation** table per measure: a row and a column per atom (or residue), opened as
  a heatmap from −1 (blue) to 1 (red).
"""

from __future__ import annotations

from collections.abc import Mapping

import numpy as np

from chemsuite.apps.viewer.simulate.analysis import engine
from chemsuite.bridge.protocols import Plot

from ...context import ViewerContext

#: a residue's share of the first component, as a fraction of the largest share, at which each
#: next grade starts (RMSF's grades: still blue to moving red)
SHARE_BOUNDS = (0.1, 0.25, 0.5, 0.75)
EIGENVALUE, VARIANCE, CUMULATIVE = "Eigenvalue", "Variance (%)", "Cumulative (%)"
RESIDUE = "Residue"


def frame_plots(results: engine.Results, columns: Mapping[str, str]) -> list[Plot]:
    """Each PCA's PC1 against PC2 on the frames table, as points colored by time and as a
    density; *columns* names each series' column in the table."""
    plots: list[Plot] = []
    for made in results.components:
        names = made.score_names()
        if len(names) < 2:
            continue
        x, y = columns.get(names[0]), columns.get(names[1])
        if x is None or y is None:
            continue
        spec = {"x": x, "y": y, "plot_title": made.name}
        plots += [Plot("scatter", {**spec, "color": engine.TIME}), Plot("density", spec)]
    return plots


def pca_columns(results: engine.Results) -> dict[str, list]:
    """A row per eigenvalue kept, of each PCA."""
    out: dict[str, list] = {"Measure": [], "PC": [], EIGENVALUE: [], VARIANCE: [],
                            CUMULATIVE: []}  # fmt: skip
    for made in results.components:
        shares = made.found.variance
        running = np.cumsum(shares)
        for j, value in enumerate(made.found.eigenvalues):
            out["Measure"].append(made.name)
            out["PC"].append(f"PC{j + 1}")
            out[EIGENVALUE].append(round(float(value), 6))
            out[VARIANCE].append(round(float(shares[j]), 3))
            out[CUMULATIVE].append(round(float(running[j]), 3))
    return out


def mode_columns(results: engine.Results) -> dict[str, list]:
    """A row per residue of each PCA: its share (%) of each component projected."""
    widest = max(len(made.found.sigma) for made in results.components)
    out: dict[str, list] = {"Measure": [], RESIDUE: []}
    for j in range(widest):
        out[f"PC{j + 1} (%)"] = []
    for made in results.components:
        out["Measure"].extend([made.name] * len(made.labels))
        out[RESIDUE].extend(made.labels)
        for j in range(widest):
            column = out[f"PC{j + 1} (%)"]
            if j < len(made.shares):
                column.extend(round(float(v), 4) for v in made.shares[j])
            else:
                column.extend([None] * len(made.labels))
    return out


def correlation_columns(found: engine.Correlation) -> dict[str, list]:
    """The matrix as a table: a label column, then a column per atom (or residue)."""
    out: dict[str, list] = {RESIDUE: list(found.labels)}
    for j, label in enumerate(found.labels):
        name, n = label, 2
        while name in out:
            name, n = f"{label} {n}", n + 1
        out[name] = [round(float(v), 4) for v in found.matrix[:, j]]
    return out


def open_tables(ctx: ViewerContext, results: engine.Results, name: str) -> None:
    """The PCA, modes and cross-correlation tables, each with its plot."""
    if results.components:
        ctx.bridge.open_table(pca_columns(results), f"PCA of {name}",
                              [Plot("bar", {"x": "PC", "y": VARIANCE})])  # fmt: skip
        ctx.bridge.open_table(mode_columns(results), f"Modes of {name}",
                              [Plot("bar", {"x": RESIDUE, "y": "PC1 (%)"})])  # fmt: skip
    for found in results.correlations:
        columns = correlation_columns(found)
        heatmap = Plot("heatmap", {
            "columns": tuple(c for c in columns if c != RESIDUE), "row_labels": RESIDUE,
            "cmap": "coolwarm", "color_range": (-1.0, 1.0), "plot_title": found.name,
        })  # fmt: skip
        ctx.bridge.open_table(columns, f"{found.name} of {name}", [heatmap])


def share_grades(made: engine.Components) -> np.ndarray:
    """Each residue's share of the first component as a fraction of the largest, for
    :data:`SHARE_BOUNDS`."""
    first = np.asarray(made.shares[0], dtype=np.float64)
    top = float(first.max()) if len(first) else 0.0
    return first / top if top > 0 else first
