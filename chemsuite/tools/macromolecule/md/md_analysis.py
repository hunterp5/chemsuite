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

"""Analyze… in the Simulations pane: what a run did, as rows, plots and colors (MD_PLAN, D4).

The run's frames are read as the player reads them (:mod:`.played`: mapped onto the structure,
fitted on its α-carbons) and measured by :func:`chemsuite.macromolecule.simulate.frames_analysis.
analyse_frames`. What comes out, each optional:

- **a frames table**: a new, unsaved window with a row per frame (the RMSDs, the cluster, and a
  0/1 column per interaction held often enough), and a line plot of the ligand's RMSD over time;
- **colors by RMSF**: each residue of the protein colored by how far its α-carbon moved, in
  :data:`RMSF_GRADES` (custom colors, so they are saved with the document);
- **cluster rows**: each cluster's representative pose of the ligand as a row of the document's
  table, linked to the protein as a docked pose is, with the run and frame it came from. While
  the protein plays that run, making the row current shows its frame (:mod:`.follow`).

Nothing is written into the protein: the frames stay beside it, as when a run plays.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from chemsuite.app.document.tools import ToolContext
from chemsuite.app.shell.jobs import Job
from chemsuite.core.table import Table
from chemsuite.core.wording import plural
from chemsuite.macromolecule.chem import ligands
from chemsuite.macromolecule.simulate import frames_analysis as fa
from chemsuite.macromolecule.simulate import trajectory
from chemsuite.macromolecule.structure import store
from chemsuite.macromolecule.structure.model import Structure
from chemsuite.macromolecule.workspace.session import SET

from ..rows import FRAME_COLUMN, LIGAND_COLUMN, RUN_COLUMN, ligand_rows
from ..tool import ccd, macromolecule_workspace, say
from . import played
from .played import PlayError

#: columns a cluster row carries beside a ligand row's own (and RUN_COLUMN, FRAME_COLUMN)
#: named apart from the Cluster tool's own "Cluster" column, which a compound table may hold
CLUSTER_COLUMN, SIZE_COLUMN, SHARE_COLUMN = "MD Cluster", "MD Cluster Size", "MD Share (%)"
#: RMSF (Å) at which each next grade starts, and the grades' colors (blue, white, red)
RMSF_BOUNDS = (0.75, 1.25, 2.0, 3.0)
RMSF_GRADES = ((0.19, 0.39, 0.82), (0.55, 0.69, 0.92), (0.92, 0.92, 0.92), (0.95, 0.6, 0.5),
               (0.84, 0.19, 0.15))  # fmt: skip
#: the fewest heavy atoms a ligand is measured with (the gate's rule)
LIGAND_ATOMS = 4


@dataclass(frozen=True)
class AnalysisSettings:
    ligand: str = ""  # its residue label; "" the first one
    skip_ns: float = 0.0
    cutoff: float = fa.CUTOFF
    table: bool = True
    colour: bool = True
    clusters: bool = True


def ligand_choices(s: Structure) -> list[tuple[int, str]]:
    """The ligands a run's analysis can follow: residue and label."""
    out = []
    for residue in ligands.row_residues(s):
        heavy = int(((s.residue_of == residue) & (s.element != 1)).sum())
        if heavy >= LIGAND_ATOMS:
            out.append((int(residue), s.residue_label(int(residue))))
    return out


def problem(ctx: ToolContext, key: str, settings: AnalysisSettings) -> str:
    """Why the run *key* cannot be analyzed so, or ""."""
    record = macromolecule_workspace(ctx).md_runs.get(key)
    if record is None:
        return "Choose a run"
    if record.protein not in ctx.table.assets:
        return f"{record.protein} is not in this document"
    if not played.can_play(ctx, key):
        return "This run has no frames on this machine"
    if not (settings.table or settings.colour or settings.clusters):
        return "Choose something to make"
    if settings.skip_ns > 0 and skipped(record, settings.skip_ns) >= written(record):
        return "Skip First leaves no frame to analyze"
    return ""


def written(record) -> int:
    """How many frames of the run are on disk."""
    try:
        return trajectory.count_frames(record.trajectory)
    except (OSError, ValueError):
        return 0


def skip_frames(skip_ns: float, frame_ps: float) -> int:
    """How many frames *skip_ns* of production leaves out, frames *frame_ps* apart."""
    return int(round(skip_ns * 1000.0 / frame_ps)) if frame_ps > 0 else 0


def skipped(record, skip_ns: float) -> int:
    """How many of the run's frames on disk *skip_ns* leaves out."""
    try:
        interval = trajectory.read_header(record.trajectory).interval_ps
    except (OSError, ValueError):
        return 0
    return skip_frames(skip_ns, interval)


def analyse_run(ctx: ToolContext, key: str, settings: AnalysisSettings) -> Job | None:
    """Analyze the run *key* in the background; the results come out as *settings* asks."""
    if problem(ctx, key, settings):
        return None
    workspace = macromolecule_workspace(ctx)
    record = workspace.md_runs.get(key)
    session = workspace.session()
    shown = session.display(record.protein)
    # the structure shown where there is one: unpacking a reopened document's bytes makes a
    # new object, which "edited meanwhile" below would take for an edit
    s = (
        shown.structure
        if shown is not None
        else store.as_structure(ctx.table.assets[record.protein].payload)
    )
    active = shown.active.copy() if shown is not None else s.active()
    try:
        made = played.reader(record, s, shown.model if shown is not None else 0)
    except PlayError as err:
        say(ctx, str(err))
        return None
    ran = np.zeros(s.n_atoms, bool)  # atoms the run lacked stand still in every frame
    ran[made.into] = True
    active = active & ran
    choices = ligand_choices(s)
    named = [r for r, label in choices if label == settings.ligand]
    ligand = named[0] if named else (choices[0][0] if choices else -1)
    cache = ccd(ctx)

    def work(job: Job):
        frames = made.more()
        skip = skip_frames(settings.skip_ns, made.frame_ps)
        if skip >= len(frames):
            raise ValueError("Skip First leaves no frame to analyze")
        result = fa.analyse_frames(
            s, frames[skip:], made.frame_ps, ligand=ligand, active=active, first=skip,
            cutoff=settings.cutoff, progress=job.report, cancel=job.cancel_token,
        )  # fmt: skip
        rows = cluster_rows(s, frames, result, ligand, record.protein, key, cache, job)
        return result, rows

    def done(found) -> None:
        result, rows = found
        said = [f"Analyzed {plural(result.n_frames, 'frame')} of {record.protein}"]
        now = session.display(record.protein)
        fresh = now is not None and now.structure is s  # edited meanwhile: its residues moved
        if not fresh and (settings.colour or settings.clusters):
            said.append(f"{record.protein} changed meanwhile, so it was not colored and no "
                        "cluster rows were added")  # fmt: skip
        if fresh and settings.colour and colour_by_rmsf(session, record.protein, result):
            labels = ", ".join(s.residue_label(r) for r in result.most_mobile())
            said.append(f"most mobile {labels}")
        if fresh and settings.clusters and rows and rows[LIGAND_COLUMN]:
            ctx.add_rows(rows, f"Clusters of {record.protein}'s run", structures=[LIGAND_COLUMN])
            said.append(plural(len(rows[LIGAND_COLUMN]), "cluster"))
        if settings.table:
            open_frames_table(ctx, result, f"{record.protein} · {record.started[:16]}")
        say(ctx, "; ".join(said))

    return ctx.run(f"Analyzing the run of {record.protein}…", work, done)


def cluster_rows(s, frames, result, ligand, protein, key, cache, job) -> dict[str, list]:
    """A ligand row per cluster, largest first: its representative pose, the run and frame."""
    out: dict[str, list] = {}
    if ligand < 0:
        return out
    for cluster in result.clusters:
        index = result.first + cluster.center
        rows = ligand_rows(s.with_coords(frames[index]), protein, [ligand], ccd=cache,
                           cancel=job.cancel_token)  # fmt: skip
        if not rows[LIGAND_COLUMN]:
            continue
        rows.update({
            RUN_COLUMN: [key],
            FRAME_COLUMN: [str(result.frame_number(cluster.center))],
            CLUSTER_COLUMN: [str(cluster.number)],
            SIZE_COLUMN: [str(cluster.size)],
            SHARE_COLUMN: [f"{100.0 * cluster.share:.1f}"],
        })  # fmt: skip
        for name, values in rows.items():
            out.setdefault(name, []).extend(values)
    return out


def rmsf_grade(values: np.ndarray) -> np.ndarray:
    """Each RMSF's grade, an index into :data:`RMSF_GRADES`."""
    return np.searchsorted(np.asarray(RMSF_BOUNDS), np.asarray(values), side="right")


def colour_by_rmsf(session, protein: str, result: fa.RunAnalysis) -> int:
    """Color each residue of *protein* with an α-carbon by its RMSF grade; the selection is
    kept. Returns how many residues were colored."""
    shown = session.display(protein)
    if shown is None or not result.rmsf:
        return 0
    s = shown.structure
    residues = np.asarray(result.rmsf_residues)
    grade = rmsf_grade(result.rmsf)
    was = session.selection()
    for g, rgb in enumerate(RMSF_GRADES):
        chosen = residues[grade == g]
        if len(chosen):
            session.select({protein: np.isin(s.residue_of, chosen) & shown.active}, SET)
            session.colour(rgb)
    session.select(was, SET)
    return len(residues)


def open_frames_table(ctx: ToolContext, result: fa.RunAnalysis, name: str):
    """The frames in a window of their own, with the ligand's RMSD (else the protein's)
    plotted over time."""
    columns = result.to_columns()
    window = ctx.open_table(Table.from_values(columns), f"Frames of {name}")
    y = fa.RMSD_LIGAND if fa.RMSD_LIGAND in columns else fa.RMSD_PROTEIN
    plot = window.open_tool("line")
    plot.set_spec(x=fa.TIME, y=y)
    return window
