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
- **The contacts table**: a row per interaction of each Contacts measure that held in any frame,
  the most held first, with a bar plot of their occupancy (T2).
- **T3's tables** (:data:`TABLE_PLOTS`): SASA per residue with a bar plot, the secondary
  structure's shares per residue, the backbone torsions per residue, and the residue-by-frame
  φ and ψ with a scatter plot (a Ramachandran plot).
- **The summary table**: a row per measure over time: mean, SD, min, max, the share of
  frames within its cutoff, and (not for an angle) where it settled, its effective samples,
  standard error and drift.
- **Colors**: an Overview colors each residue of the protein by how far its α-carbon moved, and
  so does an RMSF set to, in fixed grades (:data:`RMSF_GRADES`, custom colors, so they are
  saved with the document). A Contacts measure set to colors each residue in its interactions
  by the highest occupancy among them (:data:`OCCUPANCY_GRADES`). A SASA set to colors each
  residue by its mean area (:data:`SASA_BOUNDS`), and a Secondary Structure by the state it is
  in most often (:data:`STATE_GRADES`).
- **T4's** (:mod:`.outputs_ensemble`): each PCA's scores in the frames table with PC1 against
  PC2 plotted, its eigenvalues and each residue's share of each component, colors by the first
  component, and its modes kept for Play Mode (:mod:`.modes`); each cross-correlation as a
  heatmap.
- **Cluster rows**: each Overview's ligand clusters as rows of the document's table, linked to
  the protein as a docked pose is, with the run and frame each came from.
"""

from __future__ import annotations

from collections.abc import Sequence

import numpy as np

from chemsuite.apps.viewer.simulate import frames_analysis as fa
from chemsuite.apps.viewer.simulate.analysis import engine
from chemsuite.apps.viewer.simulate.analysis import structure_measures as t3
from chemsuite.apps.viewer.workspace.md_measures import SASA, SECONDARY, Measure
from chemsuite.apps.viewer.workspace.session import SET
from chemsuite.bridge.columns import LIGAND_COLUMN
from chemsuite.bridge.protocols import Plot
from chemsuite.core.wording import plural

from ...context import ViewerContext
from . import modes
from . import outputs_ensemble as t4

#: RMSF (Å) at which each next grade starts, and the grades' colors (blue, white, red)
RMSF_BOUNDS = (0.75, 1.25, 2.0, 3.0)
RMSF_GRADES = ((0.19, 0.39, 0.82), (0.55, 0.69, 0.92), (0.92, 0.92, 0.92), (0.95, 0.6, 0.5),
               (0.84, 0.19, 0.15))  # fmt: skip
#: the most plots a frames table opens with (each column can be plotted from the table)
MOST_PLOTS = 6
RMSF_VALUE = "RMSF (Å)"
#: occupancy at which each next grade starts, and the grades' colors (pale yellow to dark red)
OCCUPANCY_BOUNDS = (0.25, 0.5, 0.75)
OCCUPANCY_GRADES = ((1.0, 0.93, 0.7), (0.99, 0.7, 0.3), (0.89, 0.3, 0.15), (0.6, 0.05, 0.1))
#: mean SASA (Å²) at which each next grade starts, in RMSF's grades (buried blue, exposed red)
SASA_BOUNDS = (10.0, 30.0, 60.0, 100.0)
#: coil, helix and strand (the codes 0, 1 and 2), in the cartoon's usual colors
STATE_BOUNDS = (0.5, 1.5)
STATE_GRADES = ((0.85, 0.85, 0.85), (0.9, 0.3, 0.4), (0.95, 0.8, 0.25))
#: the plot each of T3's tables opens with, if any
TABLE_PLOTS = {
    "SASA": ("bar", {"x": "Residue", "y": t3.SASA_MEAN}),
    "Ramachandran": ("scatter", {"x": "φ (°)", "y": "ψ (°)", "plot_title": "Ramachandran"}),
}
#: each graded kind's bounds and grades
GRADED = {SASA: (SASA_BOUNDS, RMSF_GRADES), SECONDARY: (STATE_BOUNDS, STATE_GRADES)}


def show(
    ctx: ViewerContext, record, results: engine.Results, overviewed, *, fresh: bool
) -> list[str]:
    """Color the protein and keep the modes to play, in the viewer; returns what to say.
    *overviewed* holds each Overview's measure, :class:`~fa.RunAnalysis` and cluster rows;
    *fresh* is False when the protein was edited while the run was measured (its residues may
    have moved, so it is not colored and gets no rows)."""
    session_ = _session(ctx)
    now = session_.display(record.protein)
    modes.remember(record.protein, now.structure if fresh and now is not None else None,
                   results.components if fresh else ())  # fmt: skip
    wants_color = any(m.get("color") for m, _f, _r in overviewed) or _wants_color(results)
    wants_rows = any(rows for _m, _f, rows in overviewed)
    if not fresh and (wants_color or wants_rows):
        return [f"{record.protein} changed meanwhile, so it was not colored and no "
                "cluster rows were added"]  # fmt: skip
    said: list[str] = []
    for measure, found, rows in overviewed:
        said.extend(_overview(session_, record, measure, found, rows))
    said.extend(_color(session_, record.protein, results))
    if results.components:
        said.append("its modes can be played from the pane")
    return said


def open_tables(
    ctx: ViewerContext, record, results: engine.Results, overviewed, *, fresh: bool
) -> None:
    """Open the tables and add the cluster rows (as :func:`show` was given them)."""
    name = f"{record.protein} · {record.started[:16]}"
    open_frames_table(ctx, results, [found for _m, found, _rows in overviewed], name)
    if results.profiles:
        open_rmsf_table(ctx, results, name)
    if any(found.held.pairs for found in results.contacts):
        open_contacts_table(ctx, results, name)
    for title, columns in results.table_columns().items():
        open_items_table(ctx, title, columns, name)
    t4.open_tables(ctx, results, name)
    if results.series:
        open_summary_table(ctx, results, name)
    if fresh:
        for _measure, _found, rows in overviewed:
            add_cluster_rows(ctx, record.protein, rows)


def add_cluster_rows(ctx: ViewerContext, protein: str, rows: dict[str, list]) -> None:
    if rows and rows.get(LIGAND_COLUMN):
        ctx.bridge.add_rows(rows, f"Clusters of {protein}'s run", structures=[LIGAND_COLUMN])


def _wants_color(results: engine.Results) -> bool:
    """Whether a measure (other than an Overview) colors the protein."""
    return (any(p.color for p in results.profiles)
            or any(c.color and c.held.pairs for c in results.contacts)
            or bool(results.colors) or any(made.color for made in results.components))  # fmt: skip


def _color(session_, protein: str, results: engine.Results) -> list[str]:
    """Color *protein* as its measures ask; what was colored by, in words."""
    said = []
    for profile in results.profiles:
        if profile.color and color_by(session_, protein, profile.residues,
                                        profile.values):  # fmt: skip
            said.append(f"colored by {profile.name}")
    for found in results.contacts:
        occupied = found.held.by_residue()
        if found.color and color_by(session_, protein, list(occupied),
                                    list(occupied.values()), OCCUPANCY_BOUNDS,
                                    OCCUPANCY_GRADES):  # fmt: skip
            said.append(f"colored by {found.name}'s occupancy")
    for colors in results.colors:
        bounds, grades = GRADED[colors.kind]
        if color_by(session_, protein, colors.residues, colors.values, bounds, grades):
            said.append(f"colored by {colors.name}")
    for made in results.components:
        if made.color and color_by(session_, protein, made.residues, t4.share_grades(made),
                                   t4.SHARE_BOUNDS):  # fmt: skip
            said.append(f"colored by {made.name}'s first component")
    return said


def _session(ctx: ViewerContext):
    from ...window import macromolecule_workspace

    return macromolecule_workspace(ctx).session()


def _overview(session, record, measure: Measure, found: fa.RunAnalysis, rows) -> list[str]:
    said = []
    if measure.get("color") and color_by(session, record.protein, found.rmsf_residues,
                                           found.rmsf):  # fmt: skip
        s = session.display(record.protein).structure
        labels = ", ".join(s.residue_label(r) for r in found.most_mobile())
        said.append(f"most mobile {labels}")
    if rows and rows.get(LIGAND_COLUMN):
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


def open_frames_table(ctx: ViewerContext, results: engine.Results, overviews, name: str) -> None:
    """The frames in a window of their own, with a plot of each Overview's ligand RMSD (else
    its protein's), each series over time and a histogram of each with a cutoff."""
    columns, measured = frame_columns(results, overviews)
    plots: list[Plot] = []
    measured = measured[: len(results.series)]  # each held contact's 0/1 column is not plotted
    if overviews:
        y = fa.RMSD_LIGAND if fa.RMSD_LIGAND in columns else fa.RMSD_PROTEIN
        plots.append(Plot("line", {"x": engine.TIME, "y": y}))
    for series, column in zip(results.series, measured, strict=True):
        if not series.plot:
            continue
        plots.append(Plot("line", {"x": engine.TIME, "y": column}))
        if series.cutoff > 0:
            plots.append(Plot("histogram", {"x": column}))
    scores = t4.frame_plots(results, {s.name: c for s, c in zip(results.series, measured,
                                                                strict=True)})  # fmt: skip
    ctx.bridge.open_table(columns, f"Frames of {name}", [*plots[:MOST_PLOTS], *scores])


def open_rmsf_table(ctx: ViewerContext, results: engine.Results, name: str) -> None:
    """A row per residue (or atom) of each RMSF, with a bar plot of the first."""
    columns = results.profile_columns()
    ctx.bridge.open_table(columns, f"RMSF of {name}",
                          [Plot("bar", {"x": "Residue", "y": RMSF_VALUE})])  # fmt: skip


def open_contacts_table(ctx: ViewerContext, results: engine.Results, name: str) -> None:
    """A row per interaction of each Contacts measure, the most held first, with a bar plot
    of their occupancy."""
    columns = results.contact_columns()
    ctx.bridge.open_table(columns, f"Contacts of {name}",
                          [Plot("bar", {"x": "Pair", "y": engine.OCCUPANCY})])  # fmt: skip


def open_items_table(ctx: ViewerContext, title: str, columns: dict[str, list], name: str) -> None:
    """One of T3's tables (SASA, Secondary Structure, Torsions, Ramachandran), with its plot."""
    plots = [Plot(*TABLE_PLOTS[title])] if title in TABLE_PLOTS else []
    ctx.bridge.open_table(columns, f"{title} of {name}", plots)


def open_summary_table(ctx: ViewerContext, results: engine.Results, name: str) -> None:
    """A row per measure over time: its mean, SD, min, max, share within its cutoff, and where
    it settled, its effective samples, standard error and drift."""
    summary_table(ctx, results.summary_columns(), name)


def summary_table(ctx: ViewerContext, columns: dict[str, list], name: str) -> None:
    """The summary *columns* in a window, those empty in every row left out."""
    for column in list(columns):
        if all(v is None for v in columns[column]):
            del columns[column]
        else:
            columns[column] = ["" if v is None else v for v in columns[column]]
    ctx.bridge.open_table(columns, f"Summary of {name}")


# -- colors --------------------------------------------------------------------------------------
def rmsf_grade(values: np.ndarray, bounds: Sequence[float] = RMSF_BOUNDS) -> np.ndarray:
    """Each value's grade, an index into the grades of *bounds* (RMSF's by default)."""
    return np.searchsorted(np.asarray(bounds), np.asarray(values), side="right")


def color_by(
    session,
    protein: str,
    residues: Sequence[int],
    values: Sequence[float],
    bounds: Sequence[float] = RMSF_BOUNDS,
    grades: Sequence[tuple[float, float, float]] = RMSF_GRADES,
) -> int:
    """Color each of *residues* of *protein* by the grade of its value in *values* (RMSF's
    grades by default); the selection is kept. Returns how many residues were colored."""
    shown = session.display(protein)
    if shown is None or not len(values):
        return 0
    s = shown.structure
    residues = np.asarray(residues)
    grade = rmsf_grade(np.asarray(values), bounds)
    was = session.selection()
    for g, rgb in enumerate(grades):
        chosen = residues[grade == g]
        if len(chosen):
            session.select({protein: np.isin(s.residue_of, chosen) & shown.active}, SET)
            session.color(rgb)
    session.select(was, SET)
    return len(residues)
