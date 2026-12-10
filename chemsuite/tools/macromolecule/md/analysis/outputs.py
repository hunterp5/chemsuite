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

"""A run's measures as the chemist sees them (MD_ANALYSIS_PLAN, T1).

- **The frames table**: a new, unsaved window with a row per frame: Frame, Time, a column per
  RMSD, distance, angle and dihedral, and each Overview's (its RMSDs, cluster and a 0/1 column
  per interaction held often enough). A line plot of each over time, and a histogram of each
  measure with a cutoff, at most :data:`MOST_PLOTS` plots.
- **The RMSF table**: a row per residue (or atom) of each RMSF, with a bar plot.
- **The summary table**: a row per measure over time: mean, SD, min, max and the share of
  frames within its cutoff.
- **Colors**: an Overview colors each residue of the protein by how far its α-carbon moved, and
  so does an RMSF set to, in fixed grades (:data:`RMSF_GRADES`, custom colors, so they are
  saved with the document).
- **Cluster rows**: each Overview's ligand clusters as rows of the document's table, linked to
  the protein as a docked pose is, with the run and frame each came from.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from chemsuite.app.document.tools import ToolContext
from chemsuite.core.table import Table
from chemsuite.core.wording import plural
from chemsuite.macromolecule.simulate import frames_analysis as fa
from chemsuite.macromolecule.simulate.analysis import engine
from chemsuite.macromolecule.workspace.md_measures import Measure
from chemsuite.macromolecule.workspace.session import SET

from ...rows import LIGAND_COLUMN

#: RMSF (Å) at which each next grade starts, and the grades' colors (blue, white, red)
RMSF_BOUNDS = (0.75, 1.25, 2.0, 3.0)
RMSF_GRADES = ((0.19, 0.39, 0.82), (0.55, 0.69, 0.92), (0.92, 0.92, 0.92), (0.95, 0.6, 0.5),
               (0.84, 0.19, 0.15))  # fmt: skip
#: the most plots a frames table opens with (each column can be plotted from the table)
MOST_PLOTS = 6
RMSF_VALUE = "RMSF (Å)"


def show(
    ctx: ToolContext, record, results: engine.Results, overviewed, *, fresh: bool
) -> list[str]:
    """Open the tables, color the protein and add the cluster rows; returns what to say.
    *overviewed* holds each Overview's measure, :class:`~fa.RunAnalysis` and cluster rows;
    *fresh* is False when the protein was edited while the run was measured (its residues may
    have moved, so it is not colored and gets no rows)."""
    session_ = _session(ctx)
    name = f"{record.protein} · {record.started[:16]}"
    said: list[str] = []
    open_frames_table(ctx, results, [found for _m, found, _rows in overviewed], name)
    if results.profiles:
        open_rmsf_table(ctx, results, name)
    if results.series:
        open_summary_table(ctx, results, name)
    wants_colour = any(m.get("colour") for m, _f, _r in overviewed)
    wants_colour = wants_colour or any(p.colour for p in results.profiles)
    wants_rows = any(rows for _m, _f, rows in overviewed)
    if not fresh and (wants_colour or wants_rows):
        said.append(f"{record.protein} changed meanwhile, so it was not colored and no "
                    "cluster rows were added")  # fmt: skip
        return said
    for measure, found, rows in overviewed:
        said.extend(_overview(ctx, session_, record, measure, found, rows))
    for profile in results.profiles:
        if profile.colour and colour_by(session_, record.protein, profile.residues,
                                        profile.values):  # fmt: skip
            said.append(f"colored by {profile.name}")
    return said


def _session(ctx: ToolContext):
    from ...tool import macromolecule_workspace

    return macromolecule_workspace(ctx).session()


def _overview(ctx, session, record, measure: Measure, found: fa.RunAnalysis, rows) -> list[str]:
    said = []
    if measure.get("colour") and colour_by(session, record.protein, found.rmsf_residues,
                                           found.rmsf):  # fmt: skip
        s = session.display(record.protein).structure
        labels = ", ".join(s.residue_label(r) for r in found.most_mobile())
        said.append(f"most mobile {labels}")
    if rows and rows.get(LIGAND_COLUMN):
        ctx.add_rows(rows, f"Clusters of {record.protein}'s run", structures=[LIGAND_COLUMN])
        said.append(plural(len(rows[LIGAND_COLUMN]), "cluster"))
    return said


# -- tables --------------------------------------------------------------------------------------
def frame_columns(
    results: engine.Results, overviews: Sequence[fa.RunAnalysis]
) -> tuple[dict[str, list], list[str]]:
    """The frames table's columns (Frame, Time, each Overview's, then each series'), and the
    names the series took."""
    measured = results.frame_columns()
    out = {engine.FRAME: measured.pop(engine.FRAME), engine.TIME: measured.pop(engine.TIME)}
    for k, found in enumerate(overviews):
        for column, values in found.to_columns().items():
            if column not in (fa.FRAME, fa.TIME):
                out[column if k == 0 else f"{column} {k + 1}"] = values
    names = []
    for column, values in measured.items():
        named, n = column, 2
        while named in out:
            named, n = f"{column} {n}", n + 1
        out[named] = values
        names.append(named)
    return out, names


def open_frames_table(ctx: ToolContext, results: engine.Results, overviews, name: str):
    """The frames in a window of their own, with a plot of each Overview's ligand RMSD (else
    its protein's), each series over time and a histogram of each with a cutoff."""
    columns, measured = frame_columns(results, overviews)
    window = ctx.open_table(Table.from_values(columns), f"Frames of {name}")
    plots: list[tuple[str, dict]] = []
    if overviews:
        y = fa.RMSD_LIGAND if fa.RMSD_LIGAND in columns else fa.RMSD_PROTEIN
        plots.append(("line", {"x": engine.TIME, "y": y}))
    for series, column in zip(results.series, measured, strict=True):
        plots.append(("line", {"x": engine.TIME, "y": column}))
        if series.cutoff > 0:
            plots.append(("histogram", {"x": column}))
    for kind, spec in plots[:MOST_PLOTS]:
        window.open_tool(kind).set_spec(**spec)
    return window


def open_rmsf_table(ctx: ToolContext, results: engine.Results, name: str):
    """A row per residue (or atom) of each RMSF, with a bar plot of the first."""
    columns = results.profile_columns()
    window = ctx.open_table(Table.from_values(columns), f"RMSF of {name}")
    window.open_tool("bar").set_spec(x="Residue", y=RMSF_VALUE)
    return window


def open_summary_table(ctx: ToolContext, results: engine.Results, name: str):
    """A row per measure over time: its mean, SD, min, max and share within its cutoff."""
    columns = results.summary_columns()
    cut = "Frames Within Cutoff (%)"
    if all(v is None for v in columns[cut]):
        del columns[cut]
    else:
        columns[cut] = ["" if v is None else v for v in columns[cut]]
    return ctx.open_table(Table.from_values(columns), f"Summary of {name}")


# -- colors --------------------------------------------------------------------------------------
def rmsf_grade(values: np.ndarray) -> np.ndarray:
    """Each RMSF's grade, an index into :data:`RMSF_GRADES`."""
    return np.searchsorted(np.asarray(RMSF_BOUNDS), np.asarray(values), side="right")


def colour_by(session, protein: str, residues: Sequence[int], values: Sequence[float]) -> int:
    """Color each of *residues* of *protein* by the grade of its RMSF in *values*; the selection
    is kept. Returns how many residues were colored."""
    shown = session.display(protein)
    if shown is None or not len(values):
        return 0
    s = shown.structure
    residues = np.asarray(residues)
    grade = rmsf_grade(np.asarray(values))
    was = session.selection()
    for g, rgb in enumerate(RMSF_GRADES):
        chosen = residues[grade == g]
        if len(chosen):
            session.select({protein: np.isin(s.residue_of, chosen) & shown.active}, SET)
            session.colour(rgb)
    session.select(was, SET)
    return len(residues)
