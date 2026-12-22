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

"""What several runs of one protein, analyzed together, open (MD_ANALYSIS_PLAN, T4b).

The same tables as one run's (:mod:`.outputs`), each with a **Run** column first and every
run's rows one after another:

* the frames table's line plots and its PC1–PC2 scatter draw a line (or points) per run;
* the summary has a row per measure per run, where each settled read from that run alone;
* the PCA, modes and cross-correlation tables are one each: a PCA's components are found over
  every run's frames together, so the runs' scores lie on the same axes.

The protein is colored by each residue's value averaged over the runs (its secondary structure:
the state most runs found), and each run's Overview adds its own cluster rows.
"""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence

import numpy as np

from chemsuite.apps.viewer.simulate import frames_analysis as fa
from chemsuite.apps.viewer.simulate.analysis import engine
from chemsuite.apps.viewer.simulate.analysis.structure_measures import Colors
from chemsuite.apps.viewer.workspace.md_measures import SECONDARY
from chemsuite.bridge.protocols import Plot

from ...context import ViewerContext
from . import modes, outputs
from . import outputs_ensemble as t4

RUN = "Run"


def joined(tables: Sequence[dict[str, list]], labels: Sequence[str]) -> dict[str, list]:
    """*tables* one after another, a Run column first; a column one table lacks is blank in
    its rows."""
    names = list(dict.fromkeys(name for table in tables for name in table))
    out: dict[str, list] = {RUN: [], **{name: [] for name in names}}
    for table, label in zip(tables, labels, strict=True):
        rows = len(next(iter(table.values()))) if table else 0
        out[RUN].extend([label] * rows)
        for name in names:
            out[name].extend(table.get(name, [""] * rows))
    return out


def show(ctx: ViewerContext, records, each, components, *, fresh: bool) -> list[str]:
    """Color the protein by several runs and keep their modes to play, in the viewer; returns
    what to say. *each* holds a run's results, its scores on the joint *components* among
    them, and its Overviews."""
    session_ = outputs._session(ctx)
    protein = records[0].protein
    results = [found for found, _o in each]
    now = session_.display(protein)
    modes.remember(protein, now.structure if fresh and now is not None else None,
                   tuple(components) if fresh else ())  # fmt: skip
    overviewed = [item for _r, items in each for item in items]
    mean = averaged(results)
    wants_color = any(m.get("color") for m, _f, _r in overviewed) or outputs._wants_color(mean)
    if not fresh and (wants_color or any(rows for _m, _f, rows in overviewed)):
        return [f"{protein} changed meanwhile, so it was not colored and no cluster rows were "
                "added"]  # fmt: skip
    said = []
    for record, (_r, items) in zip(records, each, strict=True):
        for measure, found, rows in items:
            said.extend(outputs._overview(session_, record, measure, found, rows))
    said.extend(outputs._color(session_, protein, mean))
    if wants_color:
        said.append("colors are averaged over the runs")
    if components:
        said.append("its modes can be played from the pane")
    return said


def open_tables(
    ctx: ViewerContext, records, labels: Sequence[str], each, components, correlations, *,
    fresh: bool,
) -> None:  # fmt: skip
    """Open the tables of several runs, and add each one's cluster rows."""
    protein = records[0].protein
    name = f"{len(records)} runs of {protein}"
    results = [found for found, _o in each]
    frames_table(ctx, each, labels, name)
    if results[0].profiles:
        ctx.bridge.open_table(joined([r.profile_columns() for r in results], labels),
                              f"RMSF of {name}",
                              [Plot("bar", {"x": "Residue", "y": outputs.RMSF_VALUE})])  # fmt: skip
    if any(found.held.pairs for r in results for found in r.contacts):
        ctx.bridge.open_table(joined([r.contact_columns() for r in results], labels),
                              f"Contacts of {name}",
                              [Plot("bar", {"x": "Pair", "y": engine.OCCUPANCY})])  # fmt: skip
    for title in results[0].table_columns():
        columns = joined([r.table_columns().get(title, {}) for r in results], labels)
        outputs.open_items_table(ctx, title, columns, name)
    first = results[0]
    t4.open_tables(ctx, engine.Results(first.frame_ps, 0, 1, 0, components=tuple(components),
                                       correlations=tuple(correlations)), name)  # fmt: skip
    if first.series:
        outputs.summary_table(ctx, joined([r.summary_columns() for r in results], labels), name)
    if fresh:
        for _results, items in each:
            for _measure, _found, rows in items:
                outputs.add_cluster_rows(ctx, protein, rows)


def frames_table(ctx: ViewerContext, each, labels: Sequence[str], name: str) -> None:
    """Every run's frames, a Run column first, with each measure's line per run and each PCA's
    scores colored by run."""
    tables, measured = [], []
    for results, items in each:
        columns, names = outputs.frame_columns(results, [found for _m, found, _r in items])
        tables.append(columns)
        measured = names
    columns = joined(tables, labels)
    first, items = each[0]
    plots: list[Plot] = []
    if items:
        y = fa.RMSD_LIGAND if fa.RMSD_LIGAND in columns else fa.RMSD_PROTEIN
        plots.append(Plot("line", {"x": engine.TIME, "y": y, "color": RUN}))
    named = dict(zip((s.name for s in first.series), measured, strict=False))
    for series in first.series:
        if series.plot and series.name in named:
            plots.append(Plot("line", {"x": engine.TIME, "y": named[series.name], "color": RUN}))
    plots = plots[: outputs.MOST_PLOTS]
    for made in first.components:
        names = made.score_names()
        if len(names) >= 2 and names[0] in named and names[1] in named:
            x, y = named[names[0]], named[names[1]]
            spec = {"x": x, "y": y, "plot_title": made.name}
            plots += [Plot("scatter", {**spec, "color": RUN}), Plot("density", spec)]
    ctx.bridge.open_table(columns, f"Frames of {name}", plots)


def averaged(results: Sequence[engine.Results]) -> engine.Results:
    """The first run's results with each per-residue value to color by averaged over the runs:
    RMSF, occupancy (a contact a run never made counts as 0), SASA; and a residue's secondary
    structure the state most runs found it in (ties: the first run's)."""
    first = results[0]
    profiles = tuple(
        engine.replace(p, values=np.mean([r.profiles[i].values for r in results], axis=0))
        for i, p in enumerate(first.profiles)
    )
    contacts = tuple(
        engine.replace(c, held=_ResidueShares(c.held, [r.contacts[i].held for r in results]))
        for i, c in enumerate(first.contacts)
    )
    colors = []
    for i, made in enumerate(first.colors):
        stack = [r.colors[i].values for r in results]
        if made.kind == SECONDARY:
            values = tuple(
                Counter(column).most_common(1)[0][0] for column in zip(*stack, strict=True)
            )
        else:
            values = tuple(float(v) for v in np.mean(stack, axis=0))
        colors.append(Colors(made.name, made.kind, made.residues, values))
    return engine.replace(first, profiles=profiles, contacts=contacts, colors=tuple(colors))


class _ResidueShares:
    """Stands in for a Contacts measure's ``held`` when coloring: each residue's highest
    occupancy, averaged over the runs."""

    def __init__(self, first, held) -> None:
        self.pairs = [pair for h in held for pair in h.pairs]
        totals: dict[int, float] = {}
        for h in held:
            for residue, share in h.by_residue().items():
                totals[residue] = totals.get(residue, 0.0) + float(share)
        self._shares = {residue: total / len(held) for residue, total in totals.items()}

    def by_residue(self) -> dict[int, float]:
        return dict(self._shares)
